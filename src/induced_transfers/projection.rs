//! Projecting the complete species tree onto the sampled subtree.
//!
//! [`SampleProjection`] is the shared piece: it maps every complete-tree node to
//! the nearest node that survives sampling. `ghost_lengths` and the
//! `Projection` algorithm are its two direct consumers; `damien` uses it to map
//! its own rows back onto the sampled tree.

use super::event::transfer_events_from_dtl;
use super::InducedTransfer;
use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::node::FlatTree;
use crate::sampling::{
    extract_induced_subtree, find_leaf_indices_by_names, mark_nodes_postorder, NodeMark,
};

pub(super) struct SampleProjection {
    pub(super) sampled_tree: FlatTree,
    pub(super) marks: Vec<NodeMark>,
    pub(super) projection: Vec<Option<usize>>,
    pub(super) complete_to_sampled: Vec<Option<usize>>,
}

impl SampleProjection {
    pub(super) fn new(
        complete_tree: &FlatTree,
        sampled_leaf_names: &[String],
    ) -> Result<Self, RustreeError> {
        let keep_indices = find_leaf_indices_by_names(complete_tree, sampled_leaf_names);
        let (sampled_tree, old_to_new) = extract_induced_subtree(complete_tree, &keep_indices)?
            .ok_or_else(|| {
                RustreeError::Tree("Failed to extract induced subtree from leaf names".to_string())
            })?;

        let mut marks = vec![NodeMark::Discard; complete_tree.nodes.len()];
        mark_nodes_postorder(complete_tree, complete_tree.root, &keep_indices, &mut marks);

        let projection = compute_projection(complete_tree, &marks);
        let complete_to_sampled = projection
            .iter()
            .map(|proj| proj.and_then(|keep_idx| old_to_new[keep_idx]))
            .collect();

        Ok(Self {
            sampled_tree,
            marks,
            projection,
            complete_to_sampled,
        })
    }

    pub(super) fn sampled_index(&self, complete_idx: usize) -> Result<Option<usize>, RustreeError> {
        self.complete_to_sampled
            .get(complete_idx)
            .copied()
            .ok_or_else(|| {
                RustreeError::Index(format!(
                    "species index {} is out of bounds for complete tree projection",
                    complete_idx
                ))
            })
    }
}

/// Returns the sibling of `node_idx` (the other child of its parent).
pub(super) fn get_sibling(tree: &FlatTree, node_idx: usize) -> Option<usize> {
    let parent_idx = tree.nodes[node_idx].parent?;
    let parent = &tree.nodes[parent_idx];
    if parent.left_child == Some(node_idx) {
        parent.right_child
    } else {
        parent.left_child
    }
}

/// One step of the walk that projects a node onto the nearest Keep node.
///
/// - **Keep**: the node projects onto itself.
/// - **HasDescendant**: step down to the child that has kept descendants.
/// - **Discard**: step to the sibling; if the sibling is also Discard, step up
///   to the parent.
///
/// The step depends only on the current node, so the walk starting at any node
/// on a path is the suffix of the walk that reached it — which is what makes
/// the memoisation in `compute_projection` sound.
pub(super) enum ProjectionStep {
    /// The walk ends here; this node is the projection.
    Arrived(usize),
    /// Continue the walk from this node.
    Continue(usize),
    /// Dead end: no projection exists.
    None,
}

pub(super) fn projection_step(
    tree: &FlatTree,
    marks: &[NodeMark],
    node_idx: usize,
) -> ProjectionStep {
    match marks[node_idx] {
        NodeMark::Keep => ProjectionStep::Arrived(node_idx),
        NodeMark::HasDescendant => {
            let left = tree.nodes[node_idx].left_child;
            let right = tree.nodes[node_idx].right_child;
            match (left, right) {
                (Some(l), _) if marks[l] != NodeMark::Discard => ProjectionStep::Continue(l),
                (_, Some(r)) => ProjectionStep::Continue(r),
                _ => ProjectionStep::None,
            }
        }
        NodeMark::Discard => match get_sibling(tree, node_idx) {
            Some(s) if marks[s] != NodeMark::Discard => ProjectionStep::Continue(s),
            // Sibling is Discard or doesn't exist — go up to parent
            _ => match tree.nodes[node_idx].parent {
                Some(parent) => ProjectionStep::Continue(parent),
                None => ProjectionStep::None,
            },
        },
    }
}

/// Computes the projection of every node in the complete tree onto the nearest
/// Keep node (a node that is present in the sampled tree).
///
/// Returns a `Vec<Option<usize>>` indexed by complete-tree node index, where
/// each entry is the index (in the complete tree) of the Keep node it projects
/// onto, or `None` if no projection exists.
///
/// The walk is iterative (depth costs no stack) and memoised: every node passed
/// on the way to an answer gets that same answer written into it, so the whole
/// vector is filled in O(n) rather than O(n·h).
pub(super) fn compute_projection(
    complete_tree: &FlatTree,
    marks: &[NodeMark],
) -> Vec<Option<usize>> {
    let n = complete_tree.nodes.len();
    let mut computed: Vec<Option<Option<usize>>> = vec![None; n];
    let mut path: Vec<usize> = Vec::new();

    for start in 0..n {
        if computed[start].is_some() {
            continue;
        }
        path.clear();
        let mut cur = start;
        let answer = loop {
            if let Some(known) = computed[cur] {
                break known;
            }
            path.push(cur);
            // A well-formed arena cannot revisit a node (the walk only moves up
            // through Discard nodes and then strictly down), so exceeding the
            // node count means the arena is cyclic: report "no projection"
            // rather than spinning forever.
            if path.len() > n {
                break None;
            }
            match projection_step(complete_tree, marks, cur) {
                ProjectionStep::Arrived(idx) => break Some(idx),
                ProjectionStep::Continue(next) => cur = next,
                ProjectionStep::None => break None,
            }
        };
        for &node in &path {
            computed[node] = Some(answer);
        }
    }

    computed.into_iter().map(Option::flatten).collect()
}

/// Computes the ghost length for each branch of the sampled tree.
///
/// The ghost length of a sampled-tree branch is the sum of branch lengths of all
/// non-sampled nodes (HasDescendant and Discard) in the complete tree that project
/// onto that branch.
///
/// # Arguments
/// * `complete_tree` - The complete species tree
/// * `sampled_leaf_names` - Names of leaves to keep
///
/// # Returns
/// A tuple of `(sampled_tree, ghost_lengths)` where `ghost_lengths` is a `Vec<f64>`
/// indexed by sampled-tree node index.
pub fn ghost_lengths(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
) -> Result<(FlatTree, Vec<f64>), RustreeError> {
    let projection = SampleProjection::new(complete_tree, sampled_leaf_names)?;
    let mut ghost = vec![0.0; projection.sampled_tree.nodes.len()];

    for (complete_idx, mark) in projection.marks.iter().enumerate() {
        if *mark == NodeMark::Keep {
            continue;
        }
        if let Some(sampled_idx) = projection.complete_to_sampled[complete_idx] {
            ghost[sampled_idx] += complete_tree.nodes[complete_idx].length;
        }
    }

    Ok((projection.sampled_tree, ghost))
}

/// Computes induced transfers by projecting each transfer's donor and recipient
/// from a complete species tree onto a sampled subtree.
///
/// # Arguments
/// * `complete_tree` - The complete species tree (must have depths assigned)
/// * `sampled_leaf_names` - Names of leaves to keep (must be a subset of complete tree leaves)
/// * `events` - DTL events from a gene tree simulation on the complete tree
///
/// # Returns
/// A vector of `InducedTransfer` — one per Transfer event in `events`, sorted
/// by event time.
pub(super) fn induced_transfers(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
    events: &[DTLEvent],
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let projection = SampleProjection::new(complete_tree, sampled_leaf_names)?;
    let transfer_events = transfer_events_from_dtl(events, complete_tree.nodes.len())?;
    let mut out = Vec::with_capacity(transfer_events.len());

    for transfer in transfer_events {
        out.push(InducedTransfer {
            time: transfer.time,
            gene_id: transfer.gene_id,
            from_species_complete: transfer.from_species,
            to_species_complete: transfer.to_species,
            from_species_sampled: projection.sampled_index(transfer.from_species)?,
            to_species_sampled: projection.sampled_index(transfer.to_species)?,
        });
    }

    // All three algorithms feed the same DataFrame, so they all emit
    // time-ordered rows. `sort_by` is stable, so equal times keep event order.
    out.sort_by(|a, b| a.time.total_cmp(&b.time));
    Ok(out)
}
