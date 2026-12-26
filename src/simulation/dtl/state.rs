//! The Gillespie loop only needs live copies and the event log. Build the
//! reconciled tree after the draw, when we know its exact size. Abandoned
//! histories never allocate nodes or names.

use super::copies::Copies;
use super::event::DTLEvent;
use super::gillespie::DTLMode;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use std::sync::Arc;

pub(super) struct SimulationState<'a> {
    pub copies: Copies<'a>,
    pub history: DtlHistory,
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

impl<'a> SimulationState<'a> {
    pub fn new(
        mode: DTLMode,
        species_tree: &Arc<FlatTree>,
        branch_total_rates: Option<&'a [f64]>,
        origin: usize,
        start: f64,
    ) -> Self {
        let species = species_tree.nodes.len();
        let mut copies = Copies::new(mode, species, branch_total_rates);
        copies.push(origin, 0);
        Self {
            copies,
            history: DtlHistory {
                species_tree: Arc::clone(species_tree),
                nodes: 1,
                extant: 0,
                duplications: 0,
                transfers: 0,
                events: Vec::with_capacity(species),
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

    pub fn handle_duplication(&mut self, slot: usize, species_id: usize, time: f64) {
        let (gene_id, child1, child2) = self.split_copy(species_id, slot, species_id);
        self.history.duplications += 1;
        self.history.events.push(DTLEvent::Duplication {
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
        self.history.events.push(DTLEvent::Transfer {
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
        self.history.events.push(DTLEvent::Loss {
            time,
            gene_id,
            species_id,
        });
    }

    pub fn handle_leaf(&mut self, gene_id: usize, species_id: usize, time: f64) {
        self.history.extant += 1;
        self.history.events.push(DTLEvent::Leaf {
            time,
            gene_id,
            species_id,
        });
    }

    pub fn handle_speciation(&mut self, species_id: usize, left: usize, right: usize, time: f64) {
        let parents = self.copies.take(species_id);
        if parents.is_empty() {
            return;
        }
        let first = self.history.nodes;
        self.history.events.reserve(parents.len());
        for &gene_id in &parents {
            let left_child = self.history.nodes;
            self.history.nodes += 2;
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

impl DtlHistory {
    /// Events in simulation order, with gene and species node indices.
    pub fn events(&self) -> &[DTLEvent] {
        &self.events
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

    /// Serialize the gene tree directly from the log. Like
    /// [`FlatTree::to_newick`], this returns a fragment without a semicolon.
    /// No named nodes or reconciliation vectors are allocated.
    pub fn to_newick(&self) -> Result<String, crate::RustreeError> {
        // A split creates consecutive children. The root (0) cannot
        // itself be a child, so it doubles as the leaf sentinel.
        struct Edge {
            species: usize,
            left: usize,
            end: f64,
        }
        fn append(
            edges: &[Edge],
            id: usize,
            start: f64,
            species: &FlatTree,
            out: &mut Vec<u8>,
        ) -> Result<(), crate::RustreeError> {
            let edge = &edges[id];
            if edge.left != 0 {
                out.push(b'(');
                append(edges, edge.left, edge.end, species, out)?;
                out.push(b',');
                append(edges, edge.left + 1, edge.end, species, out)?;
                out.push(b')');
            }
            out.extend_from_slice(species.nodes[edge.species].name.as_bytes());
            out.push(b'_');
            out.extend_from_slice(itoa::Buffer::new().format(id).as_bytes());
            out.push(b':');
            crate::newick::push_length_fixed6(out, edge.end - start)
        }
        let mut edges = Vec::with_capacity(self.nodes);
        edges.push(Edge {
            species: self.origin,
            left: 0,
            end: self.start,
        });
        for event in &self.events {
            let (id, time, _, children) = Self::step(event, &self.species_tree);
            edges[id].end = time;
            if let Some(pair) = children {
                edges[id].left = edges.len();
                for species in pair {
                    edges.push(Edge {
                        species,
                        left: 0,
                        end: time,
                    });
                }
            }
        }
        let mut out = Vec::with_capacity(self.nodes.saturating_mul(20));
        append(&edges, 0, self.start, &self.species_tree, &mut out)?;
        String::from_utf8(out).map_err(|e| crate::RustreeError::Tree(e.to_string()))
    }

    /// The finished node, its end time and kind, and the species of
    /// the two new genes, if this event splits a lineage.
    #[inline]
    fn step(event: &DTLEvent, species: &FlatTree) -> (usize, f64, Event, Option<[usize; 2]>) {
        match *event {
            DTLEvent::Leaf { gene_id, time, .. } => (gene_id, time, Event::Leaf, None),
            DTLEvent::Loss { gene_id, time, .. } => (gene_id, time, Event::Loss, None),
            DTLEvent::Duplication {
                gene_id,
                time,
                species_id,
                ..
            } => (
                gene_id,
                time,
                Event::Duplication,
                Some([species_id, species_id]),
            ),
            DTLEvent::Transfer {
                gene_id,
                time,
                species_id,
                to_species,
                ..
            } => (
                gene_id,
                time,
                Event::Transfer,
                Some([species_id, to_species]),
            ),
            DTLEvent::Speciation {
                gene_id,
                time,
                species_id,
                ..
            } => {
                let sp = &species.nodes[species_id];
                let left = sp.left_child.expect("validated by the speciation event");
                let right = sp.right_child.expect("validated by the speciation event");
                (gene_id, time, Event::Speciation, Some([left, right]))
            }
        }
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
    let prefix = &tree.nodes[sp].name;
    let mut buffer = itoa::Buffer::new();
    let suffix = buffer.format(id);
    let mut name = String::with_capacity(prefix.len() + 1 + suffix.len());
    name.push_str(prefix);
    name.push('_');
    name.push_str(suffix);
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
