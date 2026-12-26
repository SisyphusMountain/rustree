//! Unified simulation state for both per-gene and per-species DTL models

use super::copies::Copies;
use super::event::DTLEvent;
use super::gillespie::DTLMode;
use crate::node::{Event, FlatNode, FlatTree};

/// Holds the mutable state during DTL simulation.
///
/// Used by both per-gene and per-species simulation models via the shared
/// Gillespie loop. Tracks gene nodes, their mapping to species, and which
/// genes are alive in each species.
pub(crate) struct SimulationState<'a> {
    pub species_tree: &'a FlatTree,
    pub gene_nodes: Vec<FlatNode>,
    pub node_mapping: Vec<Option<usize>>,
    pub event_mapping: Vec<Event>,
    pub events: Vec<DTLEvent>,
    pub copies: Copies<'a>,
}

impl<'a> SimulationState<'a> {
    pub fn with_branch_total_rates(
        mode: DTLMode,
        species_tree: &'a FlatTree,
        branch_total_rates: Option<&'a [f64]>,
    ) -> Self {
        let capacity = species_tree.nodes.len();
        Self {
            species_tree,
            gene_nodes: Vec::with_capacity(capacity),
            node_mapping: Vec::with_capacity(capacity),
            event_mapping: Vec::with_capacity(capacity),
            events: Vec::with_capacity(capacity),
            copies: Copies::new(mode, capacity, branch_total_rates),
        }
    }

    /// Creates a new gene node and returns its index.
    pub fn create_gene_node(
        &mut self,
        parent: Option<usize>,
        species_idx: usize,
        event: Event,
        time: f64,
    ) -> usize {
        let idx = self.gene_nodes.len();
        let species = &self.species_tree.nodes[species_idx].name;
        let mut buffer = itoa::Buffer::new();
        let suffix = buffer.format(idx);
        let mut name = String::with_capacity(species.len() + 1 + suffix.len());
        name.push_str(species);
        name.push('_');
        name.push_str(suffix);
        self.gene_nodes.push(FlatNode {
            name,
            left_child: None,
            right_child: None,
            parent,
            depth: Some(time),
            length: 0.0,
            bd_event: None,
        });
        self.node_mapping.push(Some(species_idx));
        self.event_mapping.push(event);
        idx
    }

    /// Update gene's branch length and depth up to the given time
    fn update_gene_to_time(&mut self, gene_idx: usize, current_time: f64) {
        let gene_start = self.gene_nodes[gene_idx]
            .depth
            .expect("gene node should have depth set at creation time");
        self.gene_nodes[gene_idx].length = current_time - gene_start;
        self.gene_nodes[gene_idx].depth = Some(current_time);
    }

    /// Handles a duplication event: creates two children and records the event.
    pub fn handle_duplication(
        &mut self,
        parent_idx: usize,
        species_idx: usize,
        event_time: f64,
    ) -> (usize, usize) {
        self.update_gene_to_time(parent_idx, event_time);
        self.event_mapping[parent_idx] = Event::Duplication;

        let child1_idx = self.create_gene_node(
            Some(parent_idx),
            species_idx,
            Event::Duplication,
            event_time,
        );
        let child2_idx = self.create_gene_node(
            Some(parent_idx),
            species_idx,
            Event::Duplication,
            event_time,
        );

        self.gene_nodes[parent_idx].left_child = Some(child1_idx);
        self.gene_nodes[parent_idx].right_child = Some(child2_idx);

        self.copies.push(species_idx, child1_idx);
        self.copies.push(species_idx, child2_idx);

        self.events.push(DTLEvent::Duplication {
            time: event_time,
            gene_id: parent_idx,
            species_id: species_idx,
            child1: child1_idx,
            child2: child2_idx,
        });

        (child1_idx, child2_idx)
    }

    /// Handles a transfer event: creates donor and recipient children.
    pub fn handle_transfer(
        &mut self,
        parent_idx: usize,
        donor_species: usize,
        recipient_species: usize,
        event_time: f64,
        vertical_recipient_parent: Option<usize>,
    ) -> (usize, usize) {
        self.update_gene_to_time(parent_idx, event_time);
        self.event_mapping[parent_idx] = Event::Transfer;

        let donor_child_idx =
            self.create_gene_node(Some(parent_idx), donor_species, Event::Transfer, event_time);
        let recipient_child_idx = self.create_gene_node(
            Some(parent_idx),
            recipient_species,
            Event::Transfer,
            event_time,
        );

        self.gene_nodes[parent_idx].left_child = Some(donor_child_idx);
        self.gene_nodes[parent_idx].right_child = Some(recipient_child_idx);

        self.copies.push(donor_species, donor_child_idx);
        self.copies.push(recipient_species, recipient_child_idx);

        self.events.push(DTLEvent::Transfer {
            time: event_time,
            gene_id: parent_idx,
            species_id: donor_species,
            from_species: donor_species,
            to_species: recipient_species,
            donor_child: donor_child_idx,
            recipient_child: recipient_child_idx,
            vertical_recipient_parent,
        });

        (donor_child_idx, recipient_child_idx)
    }

    /// Handles a loss event: marks the gene as lost.
    pub fn handle_loss(&mut self, gene_idx: usize, species_idx: usize, event_time: f64) {
        self.update_gene_to_time(gene_idx, event_time);
        self.event_mapping[gene_idx] = Event::Loss;

        self.events.push(DTLEvent::Loss {
            time: event_time,
            gene_id: gene_idx,
            species_id: species_idx,
        });
    }

    /// Handles reaching a leaf species: gene survives as extant.
    pub fn handle_leaf(&mut self, gene_idx: usize, species_idx: usize, event_time: f64) {
        self.update_gene_to_time(gene_idx, event_time);
        self.event_mapping[gene_idx] = Event::Leaf;

        self.events.push(DTLEvent::Leaf {
            time: event_time,
            gene_id: gene_idx,
            species_id: species_idx,
        });
    }

    /// Handles a speciation event: gene follows both children species.
    pub fn handle_speciation(
        &mut self,
        parent_idx: usize,
        parent_species: usize,
        left_species: usize,
        right_species: usize,
        event_time: f64,
    ) -> (usize, usize) {
        self.update_gene_to_time(parent_idx, event_time);
        self.event_mapping[parent_idx] = Event::Speciation;

        let left_gene_idx = self.create_gene_node(
            Some(parent_idx),
            left_species,
            Event::Speciation,
            event_time,
        );
        let right_gene_idx = self.create_gene_node(
            Some(parent_idx),
            right_species,
            Event::Speciation,
            event_time,
        );

        self.gene_nodes[parent_idx].left_child = Some(left_gene_idx);
        self.gene_nodes[parent_idx].right_child = Some(right_gene_idx);

        self.copies.push(left_species, left_gene_idx);
        self.copies.push(right_species, right_gene_idx);

        self.events.push(DTLEvent::Speciation {
            time: event_time,
            gene_id: parent_idx,
            species_id: parent_species,
            left_child: left_gene_idx,
            right_child: right_gene_idx,
        });

        (left_gene_idx, right_gene_idx)
    }
}
