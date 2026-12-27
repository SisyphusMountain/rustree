//! The Gillespie loop only needs live copies and the event log. Build the
//! reconciled tree after the draw, when we know its exact size. Abandoned
//! histories never allocate nodes or names.

use super::copies::{Copies, CopyBuffers, Genes, Population};
use super::event::DTLEvent;
use super::gillespie::DTLMode;
use super::DTLConfig;
use crate::node::view::Label;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
mod view;
use std::sync::Arc;

pub(super) struct SimulationState<'a, G: Population> {
    pub copies: Copies<'a, G>,
    history: DtlHistory,
}

/// One complete DTL draw in chronological order. The log describes the tree
/// without allocating a name and a flat node for every gene. Obtain a history
/// with [`DtlSimIter::next_history`](super::DtlSimIter::next_history).
#[derive(Debug)]
pub struct DtlHistory {
    species_tree: Arc<FlatTree>,
    events: Vec<DTLEvent>,
    nodes: usize,
    extant: usize,
    duplications: usize,
    transfers: usize,
    origin: usize,
    start: f64,
}

impl<'a, G: Population> SimulationState<'a, G> {
    pub fn new(
        mode: DTLMode,
        species_tree: &Arc<FlatTree>,
        config: &'a DTLConfig,
        buffers: &mut CopyBuffers,
        origin: usize,
        start: f64,
    ) -> Self {
        let species = species_tree.nodes.len();
        let rates = config
            .branch_rates
            .as_ref()
            .map(|r| r.lambda_total.as_slice());
        let mut copies = Copies::new(mode, species, rates, buffers);
        // Under net loss most families die out early. A full species-sized
        // buffer per attempt would keep mostly empty pages in a large batch.
        let capacity = if !G::RECORD {
            0
        } else if rates.is_none()
            && config.lambda_l > config.lambda_d + config.lambda_t + config.near_rate()
        {
            species.min(16)
        } else {
            species
        };
        copies.push(origin, 0);
        Self {
            copies,
            history: DtlHistory {
                species_tree: Arc::clone(species_tree),
                nodes: 1,
                extant: 0,
                duplications: 0,
                transfers: 0,
                events: Vec::with_capacity(capacity),
                origin,
                start,
            },
        }
    }

    fn split_copy(&mut self, species: usize, slot: usize, target: usize) -> (usize, usize, usize) {
        let first = self.history.nodes;
        self.history.nodes += 2;
        let parent = self.copies.replace(species, slot, first);
        self.copies.push(target, first + 1);
        (parent, first, first + 1)
    }

    #[inline]
    fn record(&mut self, event: DTLEvent) {
        if G::RECORD {
            self.history.events.push(event);
        }
    }

    pub fn handle_duplication(&mut self, slot: usize, species_id: usize, time: f64) {
        let (gene_id, child1, child2) = self.split_copy(species_id, slot, species_id);
        self.history.duplications += 1;
        self.record(DTLEvent::Duplication {
            time,
            gene_id,
            species_id,
            child1,
            child2,
        });
    }

    pub fn handle_transfer(
        &mut self,
        slot: usize,
        species_id: usize,
        to_species: usize,
        time: f64,
        vertical_recipient_parent: Option<usize>,
    ) {
        let (gene_id, donor_child, recipient_child) = self.split_copy(species_id, slot, to_species);
        self.history.transfers += 1;
        self.record(DTLEvent::Transfer {
            time,
            gene_id,
            species_id,
            from_species: species_id,
            to_species,
            donor_child,
            recipient_child,
            vertical_recipient_parent,
        });
    }

    pub fn handle_loss(&mut self, gene_id: usize, species_id: usize, time: f64) {
        self.record(DTLEvent::Loss {
            time,
            gene_id,
            species_id,
        });
    }

    pub fn finish_species(&mut self, species_id: usize, time: f64, extant: bool) {
        let copies = self.copies.take(species_id);
        if extant {
            self.history.extant += copies.size();
        }
        self.history.events.reserve(copies.ids().len());
        for &gene_id in copies.ids() {
            if extant {
                self.record(DTLEvent::Leaf {
                    time,
                    gene_id,
                    species_id,
                });
            } else {
                self.handle_loss(gene_id, species_id, time);
            }
        }
    }

    pub fn handle_speciation(&mut self, species_id: usize, left: usize, right: usize, time: f64) {
        let parents = self.copies.take(species_id);
        if parents.size() == 0 {
            return;
        }
        let first = self.history.nodes;
        self.history.nodes += 2 * parents.size();
        self.history.events.reserve(parents.ids().len());
        for (i, &gene_id) in parents.ids().iter().enumerate() {
            let left_child = first + i * 2;
            self.history.events.push(DTLEvent::Speciation {
                time,
                gene_id,
                species_id,
                left_child,
                right_child: left_child + 1,
            });
        }
        self.copies.inherit(left, right, first, parents);
    }
}

impl SimulationState<'_, Genes> {
    pub fn finish(self, buffers: &mut CopyBuffers) -> DtlHistory {
        self.copies.recycle(buffers);
        self.history
    }
}

#[cfg(feature = "python")]
impl SimulationState<'_, super::copies::Count> {
    /// Only a complete binary tree has exactly one more terminal event
    /// than split events. Leave unresolved zero-time edges to the full path.
    pub fn finish_counts(self, buffers: &mut CopyBuffers) -> Option<[usize; 5]> {
        if self.copies.total != 0 {
            return None;
        }
        self.copies.recycle(buffers);
        let h = self.history;
        let splits = h.nodes / 2;
        Some([
            splits - h.duplications - h.transfers,
            h.duplications,
            h.transfers,
            splits + 1 - h.extant,
            h.extant,
        ])
    }
}

impl DtlHistory {
    /// Events in simulation order, with gene and species node indices.
    pub fn events(&self) -> &[DTLEvent] {
        &self.events
    }

    /// Species and initial time of the root edge, including non-root origins.
    #[cfg(feature = "python")]
    pub(crate) fn root_edge(&self) -> (usize, f64) {
        (self.origin, self.start)
    }

    /// The species tree referenced by the event log.
    pub fn species_tree(&self) -> &Arc<FlatTree> {
        &self.species_tree
    }

    /// Number of gene nodes, including losses.
    pub fn num_nodes(&self) -> usize {
        self.nodes
    }

    /// Number of surviving gene copies.
    pub fn num_extant(&self) -> usize {
        self.extant
    }

    /// Counts of speciation, duplication, transfer, loss and leaf events,
    /// in the same order as [`count_events`](super::count_events).
    pub fn count_events(&self) -> (usize, usize, usize, usize, usize) {
        // Each split creates two nodes. All other events terminate a copy.
        let splits = self.nodes / 2;
        let speciations = splits - self.duplications - self.transfers;
        let losses = self.events.len() - splits - self.extant;
        (
            speciations,
            self.duplications,
            self.transfers,
            losses,
            self.extant,
        )
    }

    /// The finished node, its end time and kind, and the species of
    /// the two new genes, if this event splits a lineage.
    #[inline]
    pub(crate) fn step(
        event: &DTLEvent,
        species: &FlatTree,
    ) -> (usize, f64, Event, Option<[usize; 2]>) {
        let (id, time, kind, species_id) = event.node();
        let children = match *event {
            DTLEvent::Leaf { .. } | DTLEvent::Loss { .. } => None,
            DTLEvent::Duplication { .. } => Some([species_id, species_id]),
            DTLEvent::Transfer { to_species, .. } => Some([species_id, to_species]),
            DTLEvent::Speciation { .. } => {
                let sp = &species.nodes[species_id];
                let left = sp.left_child.expect("validated by the speciation event");
                let right = sp.right_child.expect("validated by the speciation event");
                Some([left, right])
            }
        };
        (id, time, kind, children)
    }

    /// Build a reconciled tree with the complete event log and transfer
    /// recipients attached. This consumes no additional random numbers.
    pub fn into_tree(self) -> RecTree {
        let (mut tree, events) = self.build(true);
        tree.dtl_events = Some(events);
        tree
    }

    /// Return the same tree and separate event vector as the standard iterator.
    pub fn into_parts(self) -> (RecTree, Vec<DTLEvent>) {
        self.build(false)
    }

    fn build(self, attach_recipients: bool) -> (RecTree, Vec<DTLEvent>) {
        // Events are chronological. Each split appends its two children in
        // order, fixing node IDs, names and the initial depth of each edge.
        let species = self.species_tree;
        let mut nodes = Vec::with_capacity(self.nodes);
        let mut mapping = Vec::with_capacity(self.nodes);
        let mut kinds = Vec::with_capacity(self.nodes);
        let mut transfer_recipient = vec![None; self.nodes];
        nodes.push(new_node(&species, self.origin, 0, None, self.start));
        mapping.push(Some(self.origin));
        kinds.push(Event::Speciation);
        for event in &self.events {
            let (id, time, kind, children) = Self::step(event, &species);
            let next = nodes.len();
            let node = &mut nodes[id];
            node.length = time
                - node
                    .depth
                    .replace(time)
                    .expect("all simulated nodes have depths");
            kinds[id] = kind;
            if let Some(pair) = children {
                if attach_recipients && kinds[id] == Event::Transfer {
                    transfer_recipient[id] = Some(pair[1]);
                }
                node.left_child = Some(next);
                node.right_child = Some(next + 1);
                for sp in pair {
                    nodes.push(new_node(&species, sp, nodes.len(), Some(id), time));
                    mapping.push(Some(sp));
                    kinds.push(kinds[id].clone());
                }
            }
        }
        // Each call to new_node indexes the species tree and appends exactly
        // one mapping and one kind. The log is private and immutable.
        debug_assert_eq!(nodes.len(), self.nodes);
        debug_assert_eq!(mapping.len(), self.nodes);
        debug_assert_eq!(kinds.len(), self.nodes);
        let tree = RecTree {
            species_tree: species,
            gene_tree: FlatTree { nodes, root: 0 },
            node_mapping: mapping,
            event_mapping: kinds,
            dtl_events: None,
            transfer_recipient,
        };
        (tree, self.events)
    }
}

#[inline]
fn new_node(tree: &FlatTree, sp: usize, id: usize, parent: Option<usize>, start: f64) -> FlatNode {
    let name = Label::Simulated(&tree.nodes[sp].name, id).into_string();
    FlatNode {
        name,
        parent,
        left_child: None,
        right_child: None,
        depth: Some(start),
        length: 0.0,
        bd_event: None,
    }
}
