//! Reconciled tree structure for DTL (Duplication-Transfer-Loss) model.

use super::{FlatNode, FlatTree};
use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use std::sync::Arc;

/// Events that can occur during DTL reconciliation.
#[derive(Clone, Debug, PartialEq, Eq, Hash)]
pub enum Event {
    /// Speciation event - gene tree lineage follows species tree split
    Speciation,
    /// Duplication event - gene duplicates within a species
    Duplication,
    /// Horizontal gene transfer event
    Transfer,
    /// Gene loss event
    Loss,
    /// Leaf node (extant gene)
    Leaf,
}

impl Event {
    /// Codes shared by compact event records and numeric exports.
    #[inline]
    pub(crate) fn code(&self) -> u8 {
        match self {
            Self::Speciation => 0,
            Self::Duplication => 1,
            Self::Transfer => 2,
            Self::Leaf => 3,
            Self::Loss => 4,
        }
    }

    pub(crate) const BY_CODE: [Self; 5] = [
        Self::Speciation,
        Self::Duplication,
        Self::Transfer,
        Self::Leaf,
        Self::Loss,
    ];

    /// Event label used by the tabular exporters and language bindings.
    pub fn as_str(&self) -> &'static str {
        match self {
            Self::Speciation => "Speciation",
            Self::Duplication => "Duplication",
            Self::Transfer => "Transfer",
            Self::Loss => "Loss",
            Self::Leaf => "Leaf",
        }
    }
}

/// Reconciled tree structure for DTL model.
///
/// Represents a gene tree reconciled with a species tree, storing the mapping
/// between gene tree nodes and species tree nodes, as well as the evolutionary
/// events (Duplication, Transfer, Loss) at each node.
///
/// The species tree is shared via `Arc<FlatTree>`, allowing multiple gene trees
/// to reference the same species tree without cloning.
#[derive(Clone, Debug)]
pub struct RecTree {
    /// The species tree (shared via Arc)
    pub species_tree: Arc<FlatTree>,
    /// The gene tree
    pub gene_tree: FlatTree,
    /// Maps each gene tree node index to its corresponding species tree node index.
    /// `None` means the mapping is unknown (e.g., after pruning/sampling).
    pub node_mapping: Vec<Option<usize>>,
    /// Maps each gene tree node index to its evolutionary event
    pub event_mapping: Vec<Event>,
    /// Detailed DTL events from simulation (if available).
    /// `None` for trees parsed from files or after sampling operations.
    /// Set it with [`set_dtl_events`](Self::set_dtl_events), which also fills `transfer_recipient`.
    pub dtl_events: Option<Vec<DTLEvent>>,
    /// For each gene tree node that is a transfer, the species tree node the transferred copy landed in (the
    /// recipient); `None` for the other nodes, and when it is not known (a tree read from a file whose event
    /// history could not be rebuilt). At a simulated transfer the left child is the copy that stays in the donor
    /// (the node's own species) and the right child the copy that lands in the recipient
    /// (`DTLState::handle_transfer`); the recipient is kept here because, once the tree is pruned to some of its
    /// genes (`sample_extant`), the right child is the next surviving node below, which can lie further down.
    pub transfer_recipient: Vec<Option<usize>>,
}

/// The recipient of every transfer in `events`, per gene node of a tree of `nodes` nodes (`RecTree::transfer_recipient`).
fn recipients_of(events: &[DTLEvent], nodes: usize) -> Vec<Option<usize>> {
    let mut recipients = vec![None; nodes];
    for event in events {
        if let DTLEvent::Transfer {
            gene_id,
            to_species,
            ..
        } = event
        {
            recipients[*gene_id] = Some(*to_species);
        }
    }
    recipients
}

fn validate_mappings(
    species_tree: &FlatTree,
    gene_tree: &FlatTree,
    node_mapping: &[Option<usize>],
    event_mapping: &[Event],
) -> Result<(), RustreeError> {
    if gene_tree.nodes.len() != node_mapping.len() {
        return Err(RustreeError::Validation(format!(
            "node_mapping length {} must match gene_tree node count {}",
            node_mapping.len(),
            gene_tree.nodes.len()
        )));
    }
    if gene_tree.nodes.len() != event_mapping.len() {
        return Err(RustreeError::Validation(format!(
            "event_mapping length {} must match gene_tree node count {}",
            event_mapping.len(),
            gene_tree.nodes.len()
        )));
    }

    let sp_len = species_tree.nodes.len();
    for (i, mapping) in node_mapping.iter().enumerate() {
        if let Some(sp_idx) = mapping {
            if *sp_idx >= sp_len {
                return Err(RustreeError::Index(format!(
                    "node_mapping[{i}] = {sp_idx} is out of bounds for species tree with {sp_len} nodes"
                )));
            }
        }
    }

    Ok(())
}

impl RecTree {
    /// Creates a new RecTree with a shared species tree.
    ///
    /// # Panics
    /// Panics if the mappings don't match the gene tree size or if
    /// node_mapping contains indices out of bounds for the species tree.
    pub fn new(
        species_tree: Arc<FlatTree>,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
    ) -> Self {
        Self::try_new(species_tree, gene_tree, node_mapping, event_mapping)
            .expect("invalid RecTree mappings")
    }

    /// Creates a new RecTree with checked reconciliation mappings.
    pub fn try_new(
        species_tree: Arc<FlatTree>,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
    ) -> Result<Self, RustreeError> {
        validate_mappings(&species_tree, &gene_tree, &node_mapping, &event_mapping)?;

        let nodes = gene_tree.nodes.len();
        Ok(RecTree {
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
            dtl_events: None,
            transfer_recipient: vec![None; nodes],
        })
    }

    /// Creates a new RecTree with DTL events.
    ///
    /// # Panics
    /// Panics if the mappings don't match the gene tree size or if
    /// node_mapping contains indices out of bounds for the species tree.
    pub fn with_dtl_events(
        species_tree: Arc<FlatTree>,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
        dtl_events: Vec<DTLEvent>,
    ) -> Self {
        Self::try_with_dtl_events(
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
            dtl_events,
        )
        .expect("invalid RecTree mappings")
    }

    /// Creates a new RecTree with checked reconciliation mappings and DTL events.
    pub fn try_with_dtl_events(
        species_tree: Arc<FlatTree>,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
        dtl_events: Vec<DTLEvent>,
    ) -> Result<Self, RustreeError> {
        validate_mappings(&species_tree, &gene_tree, &node_mapping, &event_mapping)?;

        let transfer_recipient = recipients_of(&dtl_events, gene_tree.nodes.len());
        Ok(RecTree {
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
            dtl_events: Some(dtl_events),
            transfer_recipient,
        })
    }

    /// This tree with `transfer_recipient` replaced: a pruned tree keeps the recipients of the tree it was cut from
    /// (`remap_transfer_recipients`).
    ///
    /// # Panics
    /// Panics if `recipients` does not have one entry per gene tree node.
    #[must_use]
    pub fn with_transfer_recipient(mut self, recipients: Vec<Option<usize>>) -> Self {
        assert_eq!(
            recipients.len(),
            self.gene_tree.nodes.len(),
            "one recipient entry per gene tree node"
        );
        self.transfer_recipient = recipients;
        self
    }

    /// Sets `dtl_events`, and `transfer_recipient` from their transfers.
    pub fn set_dtl_events(&mut self, events: Vec<DTLEvent>) {
        self.transfer_recipient = recipients_of(&events, self.gene_tree.nodes.len());
        self.dtl_events = Some(events);
    }

    /// Creates a new RecTree, wrapping the species tree in an Arc.
    ///
    /// Convenience constructor for when you have an owned FlatTree.
    pub fn new_owned(
        species_tree: FlatTree,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
    ) -> Self {
        Self::new(
            Arc::new(species_tree),
            gene_tree,
            node_mapping,
            event_mapping,
        )
    }

    /// Reconstructs the per-node DTL event list from this reconciliation's
    /// `event_mapping`, `node_mapping`, and gene-tree topology, so a
    /// reconciliation parsed from RecPhyloXML (AleRax, ALE, GeneRax, ...) carries
    /// the same `dtl_events` a simulated one does and is usable by every
    /// downstream function.
    ///
    /// A `Transfer` node must have exactly one child mapped to a *different*
    /// species than the donor — one copy stays on the donor branch, the other
    /// moves — so a same-species ("self") transfer is malformed and is rejected.
    /// `vertical_recipient_parent` is left `None` (replacing-transfer bookkeeping
    /// is not represented in RecPhyloXML); event times come from gene-node depths
    /// when present (0.0 otherwise, e.g. undated AleRax output).
    pub fn reconstruct_dtl_events(&self) -> Result<Vec<DTLEvent>, RustreeError> {
        let gt = &self.gene_tree;
        let binary = |i: usize, kind: &str| -> Result<(usize, usize), RustreeError> {
            match (gt.nodes[i].left_child, gt.nodes[i].right_child) {
                (Some(l), Some(r)) => Ok((l, r)),
                _ => Err(RustreeError::Tree(format!(
                    "gene node {i} has a {kind} event but is not binary"
                ))),
            }
        };

        let mut events = Vec::with_capacity(gt.nodes.len());
        for idx in 0..gt.nodes.len() {
            let event = self.event_mapping.get(idx).ok_or_else(|| {
                RustreeError::Tree(format!("gene node {idx} has no event mapping"))
            })?;
            let species_id = self
                .node_mapping
                .get(idx)
                .copied()
                .flatten()
                .ok_or_else(|| {
                    RustreeError::Tree(format!("gene node {idx} has no species mapping"))
                })?;
            let time = gt.nodes[idx].depth.unwrap_or(0.0);

            let dtl_event = match event {
                Event::Leaf => DTLEvent::Leaf {
                    time,
                    gene_id: idx,
                    species_id,
                },
                Event::Loss => DTLEvent::Loss {
                    time,
                    gene_id: idx,
                    species_id,
                },
                Event::Speciation => {
                    let (left_child, right_child) = binary(idx, "speciation")?;
                    DTLEvent::Speciation {
                        time,
                        gene_id: idx,
                        species_id,
                        left_child,
                        right_child,
                    }
                }
                Event::Duplication => {
                    let (child1, child2) = binary(idx, "duplication")?;
                    DTLEvent::Duplication {
                        time,
                        gene_id: idx,
                        species_id,
                        child1,
                        child2,
                    }
                }
                Event::Transfer => {
                    let (left, right) = binary(idx, "transfer")?;
                    let left_sp = self.node_mapping.get(left).copied().flatten();
                    let right_sp = self.node_mapping.get(right).copied().flatten();
                    // The donor copy stays on the donor branch; the recipient is
                    // the unique child mapped to a different species.
                    let (donor_child, recipient_child, to_species) = match (left_sp, right_sp) {
                        (Some(ls), Some(rs)) if ls == species_id && rs != species_id => {
                            (left, right, rs)
                        }
                        (Some(ls), Some(rs)) if rs == species_id && ls != species_id => {
                            (right, left, ls)
                        }
                        _ => {
                            return Err(RustreeError::Tree(format!(
                                "transfer at gene node {idx} is malformed: one copy must move to a \
                                 different species while the other stays on the donor (donor species \
                                 {species_id}, child species {left_sp:?}/{right_sp:?})"
                            )))
                        }
                    };
                    DTLEvent::Transfer {
                        time,
                        gene_id: idx,
                        species_id,
                        from_species: species_id,
                        to_species,
                        donor_child,
                        recipient_child,
                        vertical_recipient_parent: None,
                    }
                }
            };
            events.push(dtl_event);
        }
        Ok(events)
    }

    /// Consumes the RecTree, populating `dtl_events` via
    /// [`reconstruct_dtl_events`](Self::reconstruct_dtl_events).
    ///
    /// Fails if the reconciliation does not carry enough information to rebuild
    /// the event history. Call this when downstream code *requires* the events.
    pub fn with_reconstructed_dtl_events(mut self) -> Result<Self, RustreeError> {
        let events = self.reconstruct_dtl_events()?;
        self.set_dtl_events(events);
        Ok(self)
    }

    /// Consumes the RecTree, populating `dtl_events` when they can be rebuilt and
    /// leaving them as `None` when they cannot.
    ///
    /// Used by the RecPhyloXML parsing constructors. Reading a reconciliation must
    /// not fail just because its event history cannot be rebuilt: RecPhyloXML marks
    /// the arrival of a transfer with a `transferBack` tag that this parser does not
    /// retain, so for some files there is no way to tell which child of a transfer is
    /// the donor copy and which is the recipient. Such files still parse; they simply
    /// carry no `dtl_events`, and a warning is logged.
    pub fn with_best_effort_dtl_events(mut self) -> Self {
        match self.reconstruct_dtl_events() {
            Ok(events) => self.set_dtl_events(events),
            Err(e) => {
                log::warn!(
                    "Parsed reconciliation but could not rebuild its DTL event history, \
                     so `dtl_events` is unset: {e}"
                );
                self.dtl_events = None;
            }
        }
        self
    }

    /// Gets the species tree node index for a given gene tree node.
    /// Returns `None` inside `Ok` if the mapping is unknown (e.g., after pruning).
    ///
    /// # Errors
    /// Returns an error if `gene_node_idx` is out of bounds.
    pub fn species_node_for(&self, gene_node_idx: usize) -> Result<Option<usize>, RustreeError> {
        self.node_mapping
            .get(gene_node_idx)
            .copied()
            .ok_or_else(|| {
                RustreeError::Index(format!(
                    "gene_node_idx {} is out of bounds (gene tree has {} nodes)",
                    gene_node_idx,
                    self.node_mapping.len()
                ))
            })
    }

    /// Gets the event type for a given gene tree node.
    ///
    /// # Errors
    /// Returns an error if `gene_node_idx` is out of bounds.
    pub fn event_for(&self, gene_node_idx: usize) -> Result<&Event, RustreeError> {
        self.event_mapping.get(gene_node_idx).ok_or_else(|| {
            RustreeError::Index(format!(
                "gene_node_idx {} is out of bounds (gene tree has {} nodes)",
                gene_node_idx,
                self.event_mapping.len()
            ))
        })
    }

    /// Gets the gene tree node and its corresponding species node and event.
    ///
    /// # Errors
    /// Returns an error if `gene_node_idx` is out of bounds.
    pub fn get_full_info(
        &self,
        gene_node_idx: usize,
    ) -> Result<(&FlatNode, Option<usize>, &Event), RustreeError> {
        let gene_node = self.gene_tree.nodes.get(gene_node_idx).ok_or_else(|| {
            RustreeError::Index(format!(
                "gene_node_idx {} is out of bounds (gene tree has {} nodes)",
                gene_node_idx,
                self.gene_tree.nodes.len()
            ))
        })?;
        let species_idx = self
            .node_mapping
            .get(gene_node_idx)
            .copied()
            .ok_or_else(|| {
                RustreeError::Index(format!(
                    "gene_node_idx {} is out of bounds for node_mapping (len {})",
                    gene_node_idx,
                    self.node_mapping.len()
                ))
            })?;
        let event = self.event_mapping.get(gene_node_idx).ok_or_else(|| {
            RustreeError::Index(format!(
                "gene_node_idx {} is out of bounds for event_mapping (len {})",
                gene_node_idx,
                self.event_mapping.len()
            ))
        })?;
        Ok((gene_node, species_idx, event))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn one_node_tree(name: &str) -> FlatTree {
        FlatTree {
            nodes: vec![FlatNode {
                name: name.to_string(),
                left_child: None,
                right_child: None,
                parent: None,
                depth: Some(0.0),
                length: 0.0,
                bd_event: None,
            }],
            root: 0,
        }
    }

    #[test]
    fn try_new_rejects_mapping_length_mismatch() {
        let species_tree = Arc::new(one_node_tree("sp"));
        let gene_tree = one_node_tree("gene");
        let err =
            RecTree::try_new(species_tree, gene_tree, Vec::new(), vec![Event::Leaf]).unwrap_err();

        assert!(matches!(err, RustreeError::Validation(_)));
    }

    #[test]
    fn try_new_rejects_species_index_out_of_bounds() {
        let species_tree = Arc::new(one_node_tree("sp"));
        let gene_tree = one_node_tree("gene");
        let err = RecTree::try_new(species_tree, gene_tree, vec![Some(1)], vec![Event::Leaf])
            .unwrap_err();

        assert!(matches!(err, RustreeError::Index(_)));
    }
}
