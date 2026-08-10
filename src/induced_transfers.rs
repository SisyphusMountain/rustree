//! Compute induced transfers: project transfer donors/recipients from a complete
//! species tree onto a sampled subtree.
//!
//! Given a complete species tree, a subset of sampled leaf names, and a list of
//! DTL events, we compute for each transfer the "induced donor" and "induced
//! recipient" — the branches of the sampled tree that the original donor and
//! recipient project onto.

use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::node::{Event, FlatTree, RecTree};
use crate::sampling::{
    extract_induced_subtree, find_leaf_indices_by_names, mark_nodes_postorder, NodeMark,
};
use std::collections::{HashMap, HashSet};

/// An induced transfer: a transfer event with both complete-tree and
/// sampled-tree donor/recipient species.
#[derive(Clone, Debug)]
pub struct InducedTransfer {
    pub time: f64,
    pub gene_id: usize,
    /// Donor species index in the complete tree.
    pub from_species_complete: usize,
    /// Recipient species index in the complete tree.
    pub to_species_complete: usize,
    /// Induced donor: index in the sampled tree (None if projection fails).
    pub from_species_sampled: Option<usize>,
    /// Induced recipient: index in the sampled tree (None if projection fails).
    pub to_species_sampled: Option<usize>,
}

/// Algorithm mode for induced transfers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InducedTransferAlgorithm {
    /// Current rustree behavior: project every transfer event independently.
    Projection,
    /// Damien-style induced transfer inference on sampled lineages.
    DamienStyle,
    /// Copy-resolved induced transfer inference from `simulations/induced_tr.md`.
    InducedTr,
}

impl InducedTransferAlgorithm {
    pub fn parse_mode(mode: &str) -> Result<Self, String> {
        match mode.to_ascii_lowercase().as_str() {
            "projection" => Ok(Self::Projection),
            "damien" | "damien_style" | "damien-style" => Ok(Self::DamienStyle),
            "induced_tr" | "induced-tr" | "inducedtr" => Ok(Self::InducedTr),
            other => Err(format!(
                "Unknown mode '{}'. Expected 'projection', 'damien', or 'induced_tr'",
                other
            )),
        }
    }
}

struct SampleProjection {
    sampled_tree: FlatTree,
    marks: Vec<NodeMark>,
    projection: Vec<Option<usize>>,
    complete_to_sampled: Vec<Option<usize>>,
}

impl SampleProjection {
    fn new(complete_tree: &FlatTree, sampled_leaf_names: &[String]) -> Result<Self, RustreeError> {
        let keep_indices = find_leaf_indices_by_names(complete_tree, sampled_leaf_names);
        let (sampled_tree, old_to_new) = extract_induced_subtree(complete_tree, &keep_indices)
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

    fn sampled_index(&self, complete_idx: usize) -> Result<Option<usize>, RustreeError> {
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

#[derive(Clone, Copy, Debug)]
struct RawTransferEvent {
    time: f64,
    gene_id: usize,
    from_species: usize,
    to_species: usize,
    donor_child: usize,
    recipient_child: usize,
    vertical_recipient_parent: Option<usize>,
}

#[derive(Clone, Copy, Debug)]
struct RawInducedTransfer {
    time: f64,
    gene_id: usize,
    donor: ExtendedNodeId,
    recipient: ExtendedNodeId,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
struct ExtendedNodeId(i64);

impl ExtendedNodeId {
    fn original(idx: usize) -> Self {
        Self(idx as i64)
    }

    fn donor_transfer(idx: i64) -> Self {
        Self(idx)
    }

    fn recipient_transfer(idx: i64) -> Self {
        Self(-idx)
    }

    fn is_recipient_side(self) -> bool {
        self.0 < 0
    }

    fn counterpart(self) -> Self {
        Self(-self.0)
    }

    fn canonical_path_key(self) -> Self {
        Self(self.0.abs())
    }

    fn is_transfer(self, transfer_offset: i64) -> bool {
        self.0.abs() >= transfer_offset
    }

    fn as_original_index(self) -> Result<usize, RustreeError> {
        if self.0 < 0 {
            return Err(RustreeError::Tree(format!(
                "Unexpected negative non-transfer node {}",
                self
            )));
        }
        Ok(self.0 as usize)
    }
}

impl std::fmt::Display for ExtendedNodeId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        self.0.fmt(f)
    }
}

/// Returns the sibling of `node_idx` (the other child of its parent).
fn get_sibling(tree: &FlatTree, node_idx: usize) -> Option<usize> {
    let parent_idx = tree.nodes[node_idx].parent?;
    let parent = &tree.nodes[parent_idx];
    if parent.left_child == Some(node_idx) {
        parent.right_child
    } else {
        parent.left_child
    }
}

/// Projects a single node onto the nearest Keep node by walking through the tree.
///
/// - **Keep**: returns itself.
/// - **HasDescendant**: walks down to the child that has kept descendants.
/// - **Discard**: walks to sibling; if sibling is also Discard, walks up to parent.
fn project_node(tree: &FlatTree, marks: &[NodeMark], node_idx: usize) -> Option<usize> {
    match marks[node_idx] {
        NodeMark::Keep => Some(node_idx),
        NodeMark::HasDescendant => {
            let left = tree.nodes[node_idx].left_child;
            let right = tree.nodes[node_idx].right_child;
            let next = match (left, right) {
                (Some(l), _) if marks[l] != NodeMark::Discard => l,
                (_, Some(r)) => r,
                _ => return None,
            };
            project_node(tree, marks, next)
        }
        NodeMark::Discard => {
            let sibling = get_sibling(tree, node_idx);
            match sibling {
                Some(s) if marks[s] != NodeMark::Discard => project_node(tree, marks, s),
                _ => {
                    // Sibling is Discard or doesn't exist — go up to parent
                    let parent = tree.nodes[node_idx].parent?;
                    project_node(tree, marks, parent)
                }
            }
        }
    }
}

/// Computes the projection of every node in the complete tree onto the nearest
/// Keep node (a node that is present in the sampled tree).
///
/// Returns a `Vec<Option<usize>>` indexed by complete-tree node index, where
/// each entry is the index (in the complete tree) of the Keep node it projects
/// onto, or `None` if no projection exists.
pub(crate) fn compute_projection(
    complete_tree: &FlatTree,
    marks: &[NodeMark],
) -> Vec<Option<usize>> {
    (0..complete_tree.nodes.len())
        .map(|idx| project_node(complete_tree, marks, idx))
        .collect()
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
/// A vector of `InducedTransfer` — one per Transfer event in `events`.
pub fn induced_transfers(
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

    Ok(out)
}

/// Computes induced transfers from a complete copy-resolved gene history.
///
/// This implements the algorithm in `simulations/induced_tr.md`, projected into
/// the current `InducedTransfer` record type: gene-side donor/recipient nodes
/// are converted to species-side complete and sampled-tree node indices.
pub fn induced_transfers_induced_tr(
    rec_tree: &RecTree,
    sampled_leaf_names: &[String],
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    // Reconciliations carry DTL events whether they were simulated or parsed
    // from RecPhyloXML (the parsing constructors reconstruct them). None only
    // occurs for event-less trees, e.g. after sampling/pruning.
    let events = rec_tree.dtl_events.as_ref().ok_or_else(|| {
        RustreeError::Validation(
            "induced transfers require a reconciliation that carries DTL events".to_string(),
        )
    })?;
    let projection = SampleProjection::new(&rec_tree.species_tree, sampled_leaf_names)?;
    let transfer_events = transfer_events_from_dtl(events, rec_tree.species_tree.nodes.len())?;
    let sampled_gene_leaves = sampled_gene_leaves(rec_tree, sampled_leaf_names)?;
    let descendant_sets = descendant_sampled_gene_leaves(&rec_tree.gene_tree, &sampled_gene_leaves);

    let mut out = Vec::with_capacity(transfer_events.len());
    for transfer in transfer_events {
        validate_gene_transfer_event(rec_tree, &transfer)?;

        let b_e = &descendant_sets[transfer.recipient_child];
        if b_e.is_empty() {
            if !remove_undetectable {
                out.push(undefined_induced_transfer(&transfer));
            }
            continue;
        }

        let y_e: HashSet<usize> = sampled_gene_leaves.difference(b_e).copied().collect();
        if y_e.is_empty() {
            if !remove_undetectable {
                out.push(undefined_induced_transfer(&transfer));
            }
            continue;
        }

        let mut donor_node = transfer.gene_id;
        while descendant_sets[donor_node]
            .intersection(&y_e)
            .next()
            .is_none()
        {
            let Some(parent) = rec_tree.gene_tree.nodes[donor_node].parent else {
                donor_node = usize::MAX;
                break;
            };
            donor_node = parent;
        }

        if donor_node == usize::MAX {
            if !remove_undetectable {
                out.push(undefined_induced_transfer(&transfer));
            }
            continue;
        }

        let c_e: HashSet<usize> = descendant_sets[donor_node]
            .intersection(&y_e)
            .copied()
            .collect();
        if c_e.is_empty() {
            if !remove_undetectable {
                out.push(undefined_induced_transfer(&transfer));
            }
            continue;
        }

        let from_complete = species_lca_for_gene_leaves(rec_tree, &c_e)?;
        let to_complete = species_lca_for_gene_leaves(rec_tree, b_e)?;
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

fn transfer_events_from_dtl(
    events: &[DTLEvent],
    node_count: usize,
) -> Result<Vec<RawTransferEvent>, RustreeError> {
    let mut transfers = Vec::new();
    for event in events {
        if let DTLEvent::Transfer {
            time,
            gene_id,
            from_species,
            to_species,
            donor_child,
            recipient_child,
            vertical_recipient_parent,
            ..
        } = event
        {
            validate_species_index(*from_species, node_count, "donor species")?;
            validate_species_index(*to_species, node_count, "recipient species")?;
            transfers.push(RawTransferEvent {
                time: *time,
                gene_id: *gene_id,
                from_species: *from_species,
                to_species: *to_species,
                donor_child: *donor_child,
                recipient_child: *recipient_child,
                vertical_recipient_parent: *vertical_recipient_parent,
            });
        }
    }
    Ok(transfers)
}

fn validate_species_index(idx: usize, node_count: usize, label: &str) -> Result<(), RustreeError> {
    if idx >= node_count {
        return Err(RustreeError::Index(format!(
            "{} index {} is out of bounds for complete tree with {} nodes",
            label, idx, node_count
        )));
    }
    Ok(())
}

fn validate_gene_transfer_event(
    rec_tree: &RecTree,
    transfer: &RawTransferEvent,
) -> Result<(), RustreeError> {
    let gene_count = rec_tree.gene_tree.nodes.len();
    for (idx, label) in [
        (transfer.gene_id, "transfer gene_id"),
        (transfer.donor_child, "transfer donor_child"),
        (transfer.recipient_child, "transfer recipient_child"),
    ] {
        if idx >= gene_count {
            return Err(RustreeError::Index(format!(
                "{} index {} is out of bounds for gene tree with {} nodes",
                label, idx, gene_count
            )));
        }
    }
    if let Some(idx) = transfer.vertical_recipient_parent {
        if idx >= gene_count {
            return Err(RustreeError::Index(format!(
                "transfer vertical_recipient_parent index {} is out of bounds for gene tree with {} nodes",
                idx, gene_count
            )));
        }
    }

    if rec_tree.gene_tree.nodes[transfer.donor_child].parent != Some(transfer.gene_id) {
        return Err(RustreeError::Tree(format!(
            "transfer donor_child {} is not a child of gene_id {}",
            transfer.donor_child, transfer.gene_id
        )));
    }
    if rec_tree.gene_tree.nodes[transfer.recipient_child].parent != Some(transfer.gene_id) {
        return Err(RustreeError::Tree(format!(
            "transfer recipient_child {} is not a child of gene_id {}",
            transfer.recipient_child, transfer.gene_id
        )));
    }

    Ok(())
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

fn reduced_gene_topology(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
    transfer_parent: usize,
    transferred_child: usize,
    counterfactual_parent: Option<usize>,
) -> Result<Option<String>, RustreeError> {
    fn visit(
        tree: &FlatTree,
        idx: usize,
        sampled_gene_leaves: &HashSet<usize>,
        transfer_parent: usize,
        transferred_child: usize,
        counterfactual_parent: Option<usize>,
        seen: &mut HashSet<usize>,
    ) -> Result<Option<String>, RustreeError> {
        if !seen.insert(idx) {
            return Err(RustreeError::Tree(format!(
                "cycle while reducing counterfactual gene topology at node {}",
                idx
            )));
        }

        if sampled_gene_leaves.contains(&idx) {
            seen.remove(&idx);
            return Ok(Some(tree.nodes[idx].name.clone()));
        }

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

        let mut parts = Vec::new();
        for child in children {
            if let Some(part) = visit(
                tree,
                child,
                sampled_gene_leaves,
                transfer_parent,
                transferred_child,
                counterfactual_parent,
                seen,
            )? {
                parts.push(part);
            }
        }

        seen.remove(&idx);
        match parts.len() {
            0 => Ok(None),
            1 => Ok(parts.pop()),
            _ => {
                parts.sort();
                Ok(Some(format!("({})", parts.join(","))))
            }
        }
    }

    visit(
        gene_tree,
        gene_tree.root,
        sampled_gene_leaves,
        transfer_parent,
        transferred_child,
        counterfactual_parent,
        &mut HashSet::new(),
    )
}

fn sampled_gene_leaves(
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

fn descendant_sampled_gene_leaves(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
) -> Vec<HashSet<usize>> {
    fn fill(
        tree: &FlatTree,
        idx: usize,
        sampled_gene_leaves: &HashSet<usize>,
        out: &mut [HashSet<usize>],
    ) {
        if sampled_gene_leaves.contains(&idx) {
            out[idx].insert(idx);
        }
        if let Some(left) = tree.nodes[idx].left_child {
            fill(tree, left, sampled_gene_leaves, out);
            let child = out[left].clone();
            out[idx].extend(child);
        }
        if let Some(right) = tree.nodes[idx].right_child {
            fill(tree, right, sampled_gene_leaves, out);
            let child = out[right].clone();
            out[idx].extend(child);
        }
    }

    let mut out = vec![HashSet::new(); gene_tree.nodes.len()];
    if !gene_tree.nodes.is_empty() {
        fill(gene_tree, gene_tree.root, sampled_gene_leaves, &mut out);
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
        lca = rec_tree
            .species_tree
            .find_lca(lca, species_idx)
            .map_err(RustreeError::Tree)?;
    }

    Ok(lca)
}

fn undefined_induced_transfer(transfer: &RawTransferEvent) -> InducedTransfer {
    InducedTransfer {
        time: transfer.time,
        gene_id: transfer.gene_id,
        from_species_complete: transfer.from_species,
        to_species_complete: transfer.to_species,
        from_species_sampled: None,
        to_species_sampled: None,
    }
}

/// Computes induced transfers with explicit algorithm selection.
///
/// `remove_undetectable` affects `DamienStyle` and `InducedTr` modes.
pub fn induced_transfers_with_algorithm(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
    events: &[DTLEvent],
    algorithm: InducedTransferAlgorithm,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    match algorithm {
        InducedTransferAlgorithm::Projection => {
            induced_transfers(complete_tree, sampled_leaf_names, events)
        }
        InducedTransferAlgorithm::DamienStyle => induced_transfers_damien_style(
            complete_tree,
            sampled_leaf_names,
            events,
            remove_undetectable,
        ),
        InducedTransferAlgorithm::InducedTr => Err(RustreeError::Validation(
            "induced_tr mode requires a complete RecTree gene history; use induced_transfers_with_algorithm_from_rec_tree".to_string(),
        )),
    }
}

/// Computes induced transfers with explicit algorithm selection when the
/// complete copy-resolved gene history is available.
pub fn induced_transfers_with_algorithm_from_rec_tree(
    rec_tree: &RecTree,
    sampled_leaf_names: &[String],
    algorithm: InducedTransferAlgorithm,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    match algorithm {
        InducedTransferAlgorithm::Projection | InducedTransferAlgorithm::DamienStyle => {
            let events = rec_tree.dtl_events.as_ref().ok_or_else(|| {
                RustreeError::Validation(
                    "induced transfers require a reconciliation that carries DTL events"
                        .to_string(),
                )
            })?;
            induced_transfers_with_algorithm(
                &rec_tree.species_tree,
                sampled_leaf_names,
                events,
                algorithm,
                remove_undetectable,
            )
        }
        InducedTransferAlgorithm::InducedTr => {
            induced_transfers_induced_tr(rec_tree, sampled_leaf_names, remove_undetectable)
        }
    }
}

fn induced_transfers_damien_style(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
    events: &[DTLEvent],
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let mut transfer_events = transfer_events_from_dtl(events, complete_tree.nodes.len())?;
    transfer_events.sort_by(|a, b| a.time.total_cmp(&b.time));

    if transfer_events.is_empty() {
        return Ok(Vec::new());
    }

    let projection = SampleProjection::new(complete_tree, sampled_leaf_names)?;
    let leaf_partition = LeafPartition::new(complete_tree, sampled_leaf_names);
    let graph = ExtendedTransferGraph::new(complete_tree, &transfer_events)?;
    let extinct_nodes = compute_extinct_nodes(complete_tree, &graph, &leaf_partition);
    let tr_lists = collect_damien_rows(
        complete_tree.root,
        &leaf_partition.non_ghost_leaf_indices,
        &graph,
        &extinct_nodes,
        remove_undetectable,
    )?;

    if tr_lists.is_empty() {
        return Ok(Vec::new());
    }

    let mut all_rows: Vec<RawInducedTransfer> = tr_lists.into_iter().flatten().collect();
    induced_transfers_from_damien_rows(&mut all_rows, &graph, &projection, remove_undetectable)
}

struct LeafPartition {
    ghost_leaf_indices: HashSet<usize>,
    non_ghost_leaf_indices: Vec<usize>,
}

impl LeafPartition {
    fn new(tree: &FlatTree, sampled_leaf_names: &[String]) -> Self {
        let sampled_name_set: HashSet<&str> =
            sampled_leaf_names.iter().map(|s| s.as_str()).collect();
        let mut ghost_leaf_indices = HashSet::new();
        let mut non_ghost_leaf_indices = Vec::new();
        let mut leaf_order = Vec::new();

        collect_leaf_order(tree, tree.root, &mut leaf_order);
        for idx in leaf_order {
            if sampled_name_set.contains(tree.nodes[idx].name.as_str()) {
                non_ghost_leaf_indices.push(idx);
            } else {
                ghost_leaf_indices.insert(idx);
            }
        }

        Self {
            ghost_leaf_indices,
            non_ghost_leaf_indices,
        }
    }
}

struct ExtendedTransferGraph {
    edges: Vec<(ExtendedNodeId, ExtendedNodeId)>,
    child_to_parent: HashMap<ExtendedNodeId, ExtendedNodeId>,
    transfer_node_info: HashMap<ExtendedNodeId, (f64, usize)>,
    original_count: i64,
}

impl ExtendedTransferGraph {
    fn new(tree: &FlatTree, transfer_events: &[RawTransferEvent]) -> Result<Self, RustreeError> {
        let original_count = tree.nodes.len() as i64;
        let mut edges: Vec<(ExtendedNodeId, ExtendedNodeId)> = tree
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(child, n)| {
                n.parent
                    .map(|p| (ExtendedNodeId::original(p), ExtendedNodeId::original(child)))
            })
            .collect();

        let mut transfer_node_info = HashMap::new();
        for (curr_transfer_node, tr) in (original_count..).zip(transfer_events.iter()) {
            split_edge_with_transfer_nodes(
                &mut edges,
                tr.from_species,
                tr.to_species,
                curr_transfer_node,
            )?;
            transfer_node_info.insert(
                ExtendedNodeId::recipient_transfer(curr_transfer_node),
                (tr.time, tr.gene_id),
            );
        }

        let child_to_parent = edges.iter().map(|&(p, c)| (c, p)).collect();

        Ok(Self {
            edges,
            child_to_parent,
            transfer_node_info,
            original_count,
        })
    }

    fn all_nodes(&self, root: usize) -> HashSet<ExtendedNodeId> {
        let mut nodes = HashSet::new();
        for &(parent, child) in &self.edges {
            nodes.insert(parent);
            nodes.insert(child);
        }
        nodes.insert(ExtendedNodeId::original(root));
        nodes
    }

    fn transfer_metadata(&self, recipient: ExtendedNodeId) -> Result<(f64, usize), RustreeError> {
        self.transfer_node_info
            .get(&recipient)
            .copied()
            .ok_or_else(|| {
                RustreeError::Tree(format!(
                    "Missing transfer metadata for recipient-side transfer node {}",
                    recipient
                ))
            })
    }
}

fn compute_extinct_nodes(
    complete_tree: &FlatTree,
    graph: &ExtendedTransferGraph,
    leaf_partition: &LeafPartition,
) -> HashSet<ExtendedNodeId> {
    let all_extended_nodes = graph.all_nodes(complete_tree.root);
    let non_ghost_tips: HashSet<ExtendedNodeId> = leaf_partition
        .non_ghost_leaf_indices
        .iter()
        .copied()
        .map(ExtendedNodeId::original)
        .collect();
    let mut extinct_nodes: HashSet<ExtendedNodeId> = leaf_partition
        .ghost_leaf_indices
        .iter()
        .copied()
        .map(ExtendedNodeId::original)
        .collect();

    // Damien-style extinction mask on the extended graph:
    // nodes that are not ancestors of any non-ghost tip are extinct.
    let mut non_extinct_extended: HashSet<ExtendedNodeId> = HashSet::new();
    for &tip in &leaf_partition.non_ghost_leaf_indices {
        let mut cur = ExtendedNodeId::original(tip);
        while let Some(parent) = graph.child_to_parent.get(&cur).copied() {
            non_extinct_extended.insert(parent);
            cur = parent;
        }
    }

    for &node in &all_extended_nodes {
        if !non_extinct_extended.contains(&node) && !non_ghost_tips.contains(&node) {
            extinct_nodes.insert(node);
        }
    }

    extinct_nodes
}

fn collect_damien_rows(
    root: usize,
    non_ghost_leaf_indices: &[usize],
    graph: &ExtendedTransferGraph,
    extinct_nodes: &HashSet<ExtendedNodeId>,
    remove_undetectable: bool,
) -> Result<Vec<Vec<RawInducedTransfer>>, RustreeError> {
    let root = ExtendedNodeId::original(root);
    let mut already_dealt: HashSet<ExtendedNodeId> = HashSet::new();
    already_dealt.insert(root);
    let mut the_path: HashMap<ExtendedNodeId, ExtendedNodeId> = HashMap::new();
    the_path.insert(root, root);
    let mut tr_lists = Vec::new();

    for &tip in non_ghost_leaf_indices {
        let mut local_rows = collect_damien_rows_for_tip(
            ExtendedNodeId::original(tip),
            graph,
            extinct_nodes,
            &mut already_dealt,
            &mut the_path,
        )?;

        if !local_rows.is_empty() {
            if remove_undetectable {
                simplify_cross_back_transfers(&mut local_rows);
            }
            if !local_rows.is_empty() {
                tr_lists.push(local_rows);
            }
        }
    }

    Ok(tr_lists)
}

fn collect_damien_rows_for_tip(
    tip: ExtendedNodeId,
    graph: &ExtendedTransferGraph,
    extinct_nodes: &HashSet<ExtendedNodeId>,
    already_dealt: &mut HashSet<ExtendedNodeId>,
    the_path: &mut HashMap<ExtendedNodeId, ExtendedNodeId>,
) -> Result<Vec<RawInducedTransfer>, RustreeError> {
    let mut s = tip;
    let mut transfer_mode = false;
    let mut recipient = None;
    let mut extinct_mode = false;
    let mut extinct_path: Vec<ExtendedNodeId> = Vec::new();
    let mut local_rows = Vec::new();

    loop {
        let up = if s.is_recipient_side() {
            let u = s.counterpart();
            if !transfer_mode {
                recipient = Some(s);
                transfer_mode = true;
            }
            u
        } else if let Some(u) = graph.child_to_parent.get(&s).copied() {
            u
        } else {
            break;
        };

        if !extinct_nodes.contains(&up) {
            if transfer_mode {
                push_damien_transfer_row(&mut local_rows, graph, up, recipient)?;
                transfer_mode = false;
                recipient = None;
            }
            if extinct_mode {
                extinct_path.push(up);
                for &node in &extinct_path {
                    the_path.insert(node.canonical_path_key(), up);
                }
                extinct_mode = false;
            }
        } else if !extinct_mode {
            extinct_path.clear();
            extinct_path.push(up);
            extinct_mode = true;
        } else {
            extinct_path.push(up);
        }

        if already_dealt.contains(&up) {
            if transfer_mode {
                let donor = the_path.get(&up).copied().unwrap_or(up);
                push_damien_transfer_row(&mut local_rows, graph, donor, recipient)?;
            }
            if extinct_mode {
                let map_to = the_path.get(&up).copied().unwrap_or(up);
                for &node in &extinct_path {
                    the_path.insert(node.canonical_path_key(), map_to);
                }
            }
            break;
        }

        already_dealt.insert(up);
        s = up;
    }

    Ok(local_rows)
}

fn push_damien_transfer_row(
    rows: &mut Vec<RawInducedTransfer>,
    graph: &ExtendedTransferGraph,
    donor: ExtendedNodeId,
    recipient: Option<ExtendedNodeId>,
) -> Result<(), RustreeError> {
    let recipient = recipient.ok_or_else(|| {
        RustreeError::Tree("Transfer mode had no recipient-side transfer node".to_string())
    })?;
    let (time, gene_id) = graph.transfer_metadata(recipient)?;
    rows.push(RawInducedTransfer {
        time,
        gene_id,
        donor,
        recipient,
    });
    Ok(())
}

fn induced_transfers_from_damien_rows(
    all_rows: &mut [RawInducedTransfer],
    graph: &ExtendedTransferGraph,
    projection: &SampleProjection,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let transfer_desc_map = closest_existing_desc_map(&graph.edges, graph.original_count);
    all_rows.sort_by(|a, b| a.time.total_cmp(&b.time));
    let mut out = Vec::with_capacity(all_rows.len());

    for row in all_rows.iter().copied() {
        let from_complete = map_damien_node_to_complete_keep(
            row.donor,
            graph.original_count,
            &transfer_desc_map,
            &projection.projection,
        )?;
        let to_complete = map_damien_node_to_complete_keep(
            row.recipient,
            graph.original_count,
            &transfer_desc_map,
            &projection.projection,
        )?;

        let from_sampled = projection.sampled_index(from_complete)?;
        let to_sampled = projection.sampled_index(to_complete)?;

        if remove_undetectable {
            let (Some(fs), Some(ts)) = (from_sampled, to_sampled) else {
                continue;
            };
            if fs == ts {
                continue;
            }
            if are_sister_in_sampled_tree(&projection.sampled_tree, fs, ts)
                || are_direct_edge_in_sampled_tree(&projection.sampled_tree, fs, ts)
            {
                continue;
            }
        }

        out.push(InducedTransfer {
            time: row.time,
            gene_id: row.gene_id,
            from_species_complete: from_complete,
            to_species_complete: to_complete,
            from_species_sampled: from_sampled,
            to_species_sampled: to_sampled,
        });
    }

    Ok(out)
}

fn collect_leaf_order(tree: &FlatTree, idx: usize, out: &mut Vec<usize>) {
    let n = &tree.nodes[idx];
    if n.left_child.is_none() && n.right_child.is_none() {
        out.push(idx);
        return;
    }
    if let Some(l) = n.left_child {
        collect_leaf_order(tree, l, out);
    }
    if let Some(r) = n.right_child {
        collect_leaf_order(tree, r, out);
    }
}

fn split_edge_with_transfer_nodes(
    edges: &mut Vec<(ExtendedNodeId, ExtendedNodeId)>,
    from: usize,
    to: usize,
    transfer_node: i64,
) -> Result<(), RustreeError> {
    let from = ExtendedNodeId::original(from);
    let to = ExtendedNodeId::original(to);
    let recipient_node = ExtendedNodeId::recipient_transfer(transfer_node);
    let donor_node = ExtendedNodeId::donor_transfer(transfer_node);

    // Recipient split: p->to => p->(-k), (-k)->to
    let rec_pos = edges
        .iter()
        .position(|&(_, c)| c == to)
        .ok_or_else(|| RustreeError::Tree(format!("Cannot find recipient edge for node {}", to)))?;
    let (rec_parent, _) = edges[rec_pos];
    edges.swap_remove(rec_pos);
    edges.push((rec_parent, recipient_node));
    edges.push((recipient_node, to));

    // Donor split: p->from => p->k, k->from
    let don_pos = edges
        .iter()
        .position(|&(_, c)| c == from)
        .ok_or_else(|| RustreeError::Tree(format!("Cannot find donor edge for node {}", from)))?;
    let (don_parent, _) = edges[don_pos];
    edges.swap_remove(don_pos);
    edges.push((don_parent, donor_node));
    edges.push((donor_node, from));

    Ok(())
}

fn closest_existing_desc_map(
    edges: &[(ExtendedNodeId, ExtendedNodeId)],
    transfer_offset: i64,
) -> HashMap<ExtendedNodeId, ExtendedNodeId> {
    let sub: Vec<(ExtendedNodeId, ExtendedNodeId)> = edges
        .iter()
        .copied()
        .filter(|(p, _)| p.is_transfer(transfer_offset))
        .collect();
    let next: HashMap<ExtendedNodeId, ExtendedNodeId> = sub.iter().map(|(p, c)| (*p, *c)).collect();

    let mut map = HashMap::new();
    for (start, first_child) in sub {
        let mut end = first_child;
        while let Some(n) = next.get(&end).copied() {
            end = n;
        }
        map.insert(start, end);
    }
    map
}

fn map_damien_node_to_complete_keep(
    node: ExtendedNodeId,
    transfer_offset: i64,
    transfer_desc_map: &HashMap<ExtendedNodeId, ExtendedNodeId>,
    projection: &[Option<usize>],
) -> Result<usize, RustreeError> {
    let mut cur = node;
    let mut seen = HashSet::new();

    loop {
        if !seen.insert(cur) {
            return Err(RustreeError::Tree(format!(
                "Cycle while remapping transfer node {}",
                cur
            )));
        }

        if cur.is_transfer(transfer_offset) {
            if let Some(next) = transfer_desc_map.get(&cur).copied() {
                cur = next;
                continue;
            }
            return Err(RustreeError::Tree(format!(
                "No descendant mapping for transfer node {}",
                cur
            )));
        }
        let idx = cur.as_original_index()?;
        if idx >= projection.len() {
            return Err(RustreeError::Index(format!(
                "mapped complete-tree node {} is out of bounds for projection with {} nodes",
                idx,
                projection.len()
            )));
        }
        return projection[idx].ok_or_else(|| {
            RustreeError::Tree(format!("Node {} did not project onto sampled tree", idx))
        });
    }
}

fn simplify_cross_back_transfers(rows: &mut Vec<RawInducedTransfer>) {
    if rows.len() < 2 {
        return;
    }
    let mut keep = vec![true; rows.len()];
    for i in 0..rows.len() - 1 {
        if rows[i].donor == rows[i + 1].recipient && rows[i].recipient == rows[i + 1].donor {
            keep[i] = false;
        }
    }
    let mut new_rows = Vec::with_capacity(rows.len());
    for (i, r) in rows.iter().enumerate() {
        if keep[i] {
            new_rows.push(*r);
        }
    }
    *rows = new_rows;
}

fn are_sister_in_sampled_tree(tree: &FlatTree, from_idx: usize, to_idx: usize) -> bool {
    tree.nodes[from_idx].parent.is_some()
        && tree.nodes[from_idx].parent == tree.nodes[to_idx].parent
}

fn are_direct_edge_in_sampled_tree(tree: &FlatTree, from_idx: usize, to_idx: usize) -> bool {
    tree.nodes[from_idx].parent == Some(to_idx) || tree.nodes[to_idx].parent == Some(from_idx)
}

#[cfg(test)]
#[path = "induced_transfers_tests.rs"]
mod tests;
