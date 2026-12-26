//! The Gillespie loop only needs live copies and the event log. Build the
//! reconciled tree after the draw, when we know its exact size. Abandoned
//! histories never allocate nodes or names.

use super::copies::Copies;
use super::event::DTLEvent;
use super::gillespie::DTLMode;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use crate::RustreeError;
use std::sync::Arc;

pub(super) struct SimulationState<'a> {
    pub copies: Copies<'a>,
    pub history: History,
}

pub(crate) struct History {
    pub events: Vec<DTLEvent>,
    pub nodes: usize,
    pub extant: usize,
    origin: usize,
    start: f64,
}

impl<'a> SimulationState<'a> {
    pub fn new(
        mode: DTLMode,
        species: usize,
        branch_total_rates: Option<&'a [f64]>,
        origin: usize,
        start: f64,
    ) -> Self {
        let mut copies = Copies::new(mode, species, branch_total_rates);
        copies.push(origin, 0);
        Self {
            copies,
            history: History {
                nodes: 1,
                extant: 0,
                events: Vec::with_capacity(species),
                origin,
                start,
            },
        }
    }

    fn children(&mut self, left: usize, right: usize) -> (usize, usize) {
        let first = self.history.nodes;
        self.history.nodes += 2;
        self.copies.push(left, first);
        self.copies.push(right, first + 1);
        (first, first + 1)
    }

    pub fn handle_duplication(&mut self, gene_id: usize, species_id: usize, time: f64) {
        let (child1, child2) = self.children(species_id, species_id);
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
        gene_id: usize,
        species_id: usize,
        to_species: usize,
        time: f64,
        vertical_recipient_parent: Option<usize>,
    ) {
        let (donor_child, recipient_child) = self.children(species_id, to_species);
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

    pub fn handle_speciation(
        &mut self,
        gene_id: usize,
        species_id: usize,
        left: usize,
        right: usize,
        time: f64,
    ) {
        let (left_child, right_child) = self.children(left, right);
        self.history.events.push(DTLEvent::Speciation {
            time,
            gene_id,
            species_id,
            left_child,
            right_child,
        });
    }
}

impl History {
    /// Events are chronological. A split appends its two children in order,
    /// so the log also fixes node IDs, names and the initial depth of each edge.
    pub fn into_tree(
        self,
        species: Arc<FlatTree>,
    ) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
        let mut nodes = Vec::with_capacity(self.nodes);
        let mut mapping = Vec::with_capacity(self.nodes);
        let mut kinds = Vec::with_capacity(self.nodes);
        nodes.push(new_node(&species, self.origin, 0, None, self.start));
        mapping.push(Some(self.origin));
        kinds.push(Event::Speciation);
        for event in &self.events {
            let (id, time, kind, children) = match *event {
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
            };
            let next = nodes.len();
            let node = &mut nodes[id];
            node.length = time
                - node
                    .depth
                    .replace(time)
                    .expect("all simulated nodes have depths");
            kinds[id] = kind;
            if let Some(pair) = children {
                node.left_child = Some(next);
                node.right_child = Some(next + 1);
                for sp in pair {
                    nodes.push(new_node(&species, sp, nodes.len(), Some(id), time));
                    mapping.push(Some(sp));
                    kinds.push(kinds[id].clone());
                }
            }
        }
        let tree = RecTree::try_new(species, FlatTree { nodes, root: 0 }, mapping, kinds)?;
        Ok((tree, self.events))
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
