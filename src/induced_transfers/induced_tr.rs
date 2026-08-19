//! The `induced_tr` algorithm: resolve each transfer against the complete
//! copy-resolved gene history.
//!
//! For a transfer, `B_e` is the set of sampled gene leaves below the
//! transferred copy and `Y_e` the sampled leaves outside it. Walking up from the
//! transfer node until the lineage first meets `Y_e` gives the witnessing donor
//! leaves `C_e`; the induced donor and recipient are the species LCAs of `C_e`
//! and `B_e`. See `simulations/induced_tr.md`.

use super::event::{
    transfer_events_from_dtl, undefined_induced_transfer, validate_gene_transfer_event,
    RawTransferEvent,
};
use super::projection::SampleProjection;
use super::InducedTransfer;
use crate::error::RustreeError;
use crate::node::{Event, FlatTree, RecTree, TraversalOrder};
use std::collections::{HashMap, HashSet};

/// Computes induced transfers from a complete copy-resolved gene history.
///
/// This implements the algorithm in `simulations/induced_tr.md`, projected into
/// the current `InducedTransfer` record type: gene-side donor/recipient nodes
/// are converted to species-side complete and sampled-tree node indices.
pub(super) fn induced_transfers_induced_tr(
    rec_tree: &RecTree,
    sampled_leaf_names: &[String],
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let events = rec_tree.dtl_events.as_ref().ok_or_else(|| {
        RustreeError::Validation(
            "induced_tr mode requires DTL events from a simulated gene history".to_string(),
        )
    })?;
    let projection = SampleProjection::new(&rec_tree.species_tree, sampled_leaf_names)?;
    let transfer_events = transfer_events_from_dtl(events, rec_tree.species_tree.nodes.len())?;
    let sampled_gene_leaves = sampled_gene_leaves(rec_tree, sampled_leaf_names)?;
    let descendant_sets = descendant_sampled_gene_leaves(&rec_tree.gene_tree, &sampled_gene_leaves);

    let mut out = Vec::with_capacity(transfer_events.len());
    for transfer in transfer_events {
        validate_gene_transfer_event(rec_tree, &transfer)?;

        let Some((from_complete, to_complete)) =
            resolve_induced_species(rec_tree, &transfer, &sampled_gene_leaves, &descendant_sets)?
        else {
            if !remove_undetectable {
                out.push(undefined_induced_transfer(&transfer));
            }
            continue;
        };

        let from_sampled = projection.sampled_index(from_complete)?;
        let to_sampled = projection.sampled_index(to_complete)?;

        if remove_undetectable {
            if let Some(vertical_parent) = transfer.vertical_recipient_parent {
                if !visible_counterfactual(
                    rec_tree,
                    &transfer,
                    &sampled_gene_leaves,
                    vertical_parent,
                )? {
                    continue;
                }
            }
            if from_sampled.is_none() || to_sampled.is_none() {
                continue;
            }
        }

        out.push(InducedTransfer {
            time: transfer.time,
            gene_id: transfer.gene_id,
            from_species_complete: from_complete,
            to_species_complete: to_complete,
            from_species_sampled: from_sampled,
            to_species_sampled: to_sampled,
        });
    }

    out.sort_by(|a, b| a.time.total_cmp(&b.time));
    Ok(out)
}

/// The complete-tree donor and recipient species that a transfer induces, or
/// `None` when the sampled leaves cannot witness it at all.
///
/// `None` is the algorithm's four dead ends, all of which the caller reports the
/// same way: the transferred copy leaves no sampled descendant (`B_e` empty),
/// every sampled leaf descends from it (`Y_e` empty), no ancestor of the
/// transfer node reaches outside the transferred copy, and the witnessing donor
/// set `C_e` coming out empty.
fn resolve_induced_species(
    rec_tree: &RecTree,
    transfer: &RawTransferEvent,
    sampled_gene_leaves: &HashSet<usize>,
    descendant_sets: &[HashSet<usize>],
) -> Result<Option<(usize, usize)>, RustreeError> {
    let b_e = &descendant_sets[transfer.recipient_child];
    if b_e.is_empty() {
        return Ok(None);
    }

    let y_e: HashSet<usize> = sampled_gene_leaves.difference(b_e).copied().collect();
    if y_e.is_empty() {
        return Ok(None);
    }

    // Walk up from the transfer node until the lineage first reaches a sampled
    // leaf outside the transferred copy.
    let mut donor_node = transfer.gene_id;
    while descendant_sets[donor_node]
        .intersection(&y_e)
        .next()
        .is_none()
    {
        let Some(parent) = rec_tree.gene_tree.nodes[donor_node].parent else {
            return Ok(None);
        };
        donor_node = parent;
    }

    let c_e: HashSet<usize> = descendant_sets[donor_node]
        .intersection(&y_e)
        .copied()
        .collect();
    if c_e.is_empty() {
        return Ok(None);
    }

    Ok(Some((
        species_lca_for_gene_leaves(rec_tree, &c_e)?,
        species_lca_for_gene_leaves(rec_tree, b_e)?,
    )))
}

fn visible_counterfactual(
    rec_tree: &RecTree,
    transfer: &RawTransferEvent,
    sampled_gene_leaves: &HashSet<usize>,
    vertical_parent: usize,
) -> Result<bool, RustreeError> {
    let realized = reduced_gene_topology(
        &rec_tree.gene_tree,
        sampled_gene_leaves,
        transfer.gene_id,
        transfer.recipient_child,
        None,
    )?;
    let counterfactual = reduced_gene_topology(
        &rec_tree.gene_tree,
        sampled_gene_leaves,
        transfer.gene_id,
        transfer.recipient_child,
        Some(vertical_parent),
    )?;
    Ok(realized != counterfactual)
}

/// The children of `idx` under the (possibly counterfactual) rewiring: the
/// transferred child is detached from the transfer parent and re-attached under
/// `counterfactual_parent`.
fn reduction_children(
    tree: &FlatTree,
    idx: usize,
    transfer_parent: usize,
    transferred_child: usize,
    counterfactual_parent: Option<usize>,
) -> Vec<usize> {
    let mut children = Vec::new();
    if let Some(left) = tree.nodes[idx].left_child {
        children.push(left);
    }
    if let Some(right) = tree.nodes[idx].right_child {
        children.push(right);
    }
    if counterfactual_parent.is_some() && idx == transfer_parent {
        children.retain(|&child| child != transferred_child);
    }
    if counterfactual_parent == Some(idx) && !children.contains(&transferred_child) {
        children.push(transferred_child);
    }
    children
}

/// Canonical Newick-ish string of the gene tree restricted to the sampled
/// leaves, optionally with the transferred subtree moved to where it would have
/// gone had the transfer not happened.
///
/// Iterative post-order: gene-tree depth costs heap, not call stack. `on_path`
/// mirrors the `seen` set of the recursive version — it holds the nodes on the
/// current root-to-node path only, so a genuinely repeated node is reported as
/// a cycle while the same node reached twice through the graft is not.
pub(super) fn reduced_gene_topology(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
    transfer_parent: usize,
    transferred_child: usize,
    counterfactual_parent: Option<usize>,
) -> Result<Option<String>, RustreeError> {
    enum Phase {
        Enter(usize),
        Exit(usize),
    }

    let mut stack = vec![Phase::Enter(gene_tree.root)];
    let mut on_path: HashSet<usize> = HashSet::new();
    let mut rendered: HashMap<usize, Option<String>> = HashMap::new();

    while let Some(phase) = stack.pop() {
        match phase {
            Phase::Enter(idx) => {
                if !on_path.insert(idx) {
                    return Err(RustreeError::Tree(format!(
                        "cycle while reducing counterfactual gene topology at node {}",
                        idx
                    )));
                }

                if sampled_gene_leaves.contains(&idx) {
                    on_path.remove(&idx);
                    rendered.insert(idx, Some(gene_tree.nodes[idx].name.clone()));
                    continue;
                }

                stack.push(Phase::Exit(idx));
                for child in reduction_children(
                    gene_tree,
                    idx,
                    transfer_parent,
                    transferred_child,
                    counterfactual_parent,
                ) {
                    stack.push(Phase::Enter(child));
                }
            }
            Phase::Exit(idx) => {
                on_path.remove(&idx);
                let mut parts: Vec<String> = reduction_children(
                    gene_tree,
                    idx,
                    transfer_parent,
                    transferred_child,
                    counterfactual_parent,
                )
                .into_iter()
                .filter_map(|child| rendered.get(&child).cloned().flatten())
                .collect();

                let value = match parts.len() {
                    0 => None,
                    1 => parts.pop(),
                    _ => {
                        parts.sort();
                        Some(format!("({})", parts.join(",")))
                    }
                };
                rendered.insert(idx, value);
            }
        }
    }

    Ok(rendered.remove(&gene_tree.root).flatten())
}

pub(super) fn sampled_gene_leaves(
    rec_tree: &RecTree,
    sampled_leaf_names: &[String],
) -> Result<HashSet<usize>, RustreeError> {
    let sampled_names: HashSet<&str> = sampled_leaf_names.iter().map(String::as_str).collect();
    let mut leaves = HashSet::new();

    for (idx, node) in rec_tree.gene_tree.nodes.iter().enumerate() {
        if node.left_child.is_some() || node.right_child.is_some() {
            continue;
        }
        if rec_tree.event_mapping.get(idx) != Some(&Event::Leaf) {
            continue;
        }
        let Some(species_idx) = rec_tree.node_mapping.get(idx).copied().flatten() else {
            continue;
        };
        let species = rec_tree
            .species_tree
            .nodes
            .get(species_idx)
            .ok_or_else(|| {
                RustreeError::Index(format!(
                    "gene node {} maps to species index {}, but the species tree has {} nodes",
                    idx,
                    species_idx,
                    rec_tree.species_tree.nodes.len()
                ))
            })?;
        if sampled_names.contains(species.name.as_str()) {
            leaves.insert(idx);
        }
    }

    Ok(leaves)
}

/// For every gene node, the set of sampled gene leaves below it.
///
/// One iterative post-order sweep, accumulating each node's set into its
/// parent, so gene-tree depth costs heap rather than call stack.
pub(super) fn descendant_sampled_gene_leaves(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
) -> Vec<HashSet<usize>> {
    let mut out: Vec<HashSet<usize>> = vec![HashSet::new(); gene_tree.nodes.len()];

    for idx in gene_tree.iter_indices(TraversalOrder::PostOrder) {
        let mut acc = std::mem::take(&mut out[idx]);
        if sampled_gene_leaves.contains(&idx) {
            acc.insert(idx);
        }
        for child in [
            gene_tree.nodes[idx].left_child,
            gene_tree.nodes[idx].right_child,
        ]
        .into_iter()
        .flatten()
        {
            acc.extend(out[child].iter().copied());
        }
        out[idx] = acc;
    }

    out
}

fn species_lca_for_gene_leaves(
    rec_tree: &RecTree,
    gene_leaves: &HashSet<usize>,
) -> Result<usize, RustreeError> {
    let mut species_iter = gene_leaves.iter().map(|&gene_idx| {
        rec_tree
            .node_mapping
            .get(gene_idx)
            .copied()
            .flatten()
            .ok_or_else(|| {
                RustreeError::Tree(format!(
                    "sampled gene leaf {} has no species mapping",
                    gene_idx
                ))
            })
    });

    let mut lca = species_iter.next().ok_or_else(|| {
        RustreeError::Tree("cannot compute LCA of an empty leaf set".to_string())
    })??;

    for species_idx in species_iter {
        let species_idx = species_idx?;
        lca = rec_tree.species_tree.find_lca(lca, species_idx)?;
    }

    Ok(lca)
}
