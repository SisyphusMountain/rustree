//! Unified simulation state for both per-gene and per-species DTL models

use super::event::DTLEvent;
use crate::node::{Event, FlatNode, FlatTree};
use rand::Rng;
use std::collections::BTreeMap;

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
    /// Maps species_idx -> Vec of gene node indices alive in that species.
    /// Uses BTreeMap for deterministic iteration order (ensures reproducibility with seeds).
    pub genes_per_species: BTreeMap<usize, Vec<usize>>,
    /// Incrementally maintained total count of alive gene copies across all species.
    /// Avoids O(n_species) summation on every query.
    total_gene_count: usize,
    /// Optional branch-specific total DTL rates, indexed by species node.
    /// Present only when branch-rate mode is active.
    branch_total_rates: Option<&'a [f64]>,
    /// Incrementally maintained sum of branch total rates over alive gene copies.
    /// Used only when branch_total_rates is present.
    total_gene_weighted_rate: f64,
}

impl<'a> SimulationState<'a> {
    pub fn with_branch_total_rates(
        capacity: usize,
        species_tree: &'a FlatTree,
        branch_total_rates: Option<&'a [f64]>,
    ) -> Self {
        Self {
            species_tree,
            gene_nodes: Vec::with_capacity(capacity),
            node_mapping: Vec::with_capacity(capacity),
            event_mapping: Vec::with_capacity(capacity),
            events: Vec::with_capacity(capacity),
            genes_per_species: BTreeMap::new(),
            total_gene_count: 0,
            branch_total_rates,
            total_gene_weighted_rate: 0.0,
        }
    }

    fn cached_branch_rate(&self, species_idx: usize) -> Option<f64> {
        self.branch_total_rates
            .as_ref()
            .map(|rates| rates.get(species_idx).copied().unwrap_or(0.0))
    }

    fn increment_gene_tracking(&mut self, species_idx: usize, count: usize) {
        self.total_gene_count += count;
        if let Some(rate) = self.cached_branch_rate(species_idx) {
            self.total_gene_weighted_rate += rate * count as f64;
        }
    }

    fn decrement_gene_tracking(&mut self, species_idx: usize, count: usize) {
        self.total_gene_count -= count;
        if let Some(rate) = self.cached_branch_rate(species_idx) {
            if self.total_gene_count == 0 {
                self.total_gene_weighted_rate = 0.0;
            } else {
                self.total_gene_weighted_rate -= rate * count as f64;
            }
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
        self.gene_nodes.push(FlatNode {
            name: format!("{}_{}", self.species_tree.nodes[species_idx].name, idx),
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

    /// Add gene to a species (per-species mode only, no-op otherwise)
    pub fn add_gene_to_species(&mut self, species_idx: usize, gene_idx: usize) {
        self.genes_per_species
            .entry(species_idx)
            .or_default()
            .push(gene_idx);
        self.increment_gene_tracking(species_idx, 1);
    }

    /// Remove gene from a species (per-species mode only, no-op otherwise)
    fn remove_gene_from_species(&mut self, species_idx: usize, gene_idx: usize) {
        let removed = if let Some(genes) = self.genes_per_species.get_mut(&species_idx) {
            if let Some(pos) = genes.iter().position(|&g| g == gene_idx) {
                genes.swap_remove(pos);
                true
            } else {
                false
            }
        } else {
            false
        };

        if removed {
            self.decrement_gene_tracking(species_idx, 1);
        }
    }

    /// Remove all genes for a species from tracking and return them.
    /// Used during species-level events (speciation, extinction, leaf) where
    /// the entire species entry is consumed at once.
    pub fn take_genes_for_species(&mut self, species_idx: usize) -> Option<Vec<usize>> {
        if let Some(genes) = self.genes_per_species.remove(&species_idx) {
            self.decrement_gene_tracking(species_idx, genes.len());
            return Some(genes);
        }
        None
    }

    /// Handles a duplication event: creates two children and records the event.
    pub fn handle_duplication(
        &mut self,
        parent_idx: usize,
        species_idx: usize,
        event_time: f64,
    ) -> (usize, usize) {
        self.update_gene_to_time(parent_idx, event_time);
        self.remove_gene_from_species(species_idx, parent_idx);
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

        self.add_gene_to_species(species_idx, child1_idx);
        self.add_gene_to_species(species_idx, child2_idx);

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
        self.remove_gene_from_species(donor_species, parent_idx);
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

        self.add_gene_to_species(donor_species, donor_child_idx);
        self.add_gene_to_species(recipient_species, recipient_child_idx);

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
        self.remove_gene_from_species(species_idx, gene_idx);
        self.event_mapping[gene_idx] = Event::Loss;

        self.events.push(DTLEvent::Loss {
            time: event_time,
            gene_id: gene_idx,
            species_id: species_idx,
        });
    }

    /// Picks a random gene in a species.
    /// Used by replacement transfers to find a victim gene before adding the transferred copy.
    pub fn random_gene_in_species<R: Rng>(&self, species_idx: usize, rng: &mut R) -> Option<usize> {
        if let Some(genes) = self.genes_per_species.get(&species_idx) {
            if !genes.is_empty() {
                return Some(genes[rng.gen_range(0..genes.len())]);
            }
        }
        None
    }

    /// Picks a random gene copy from all alive copies across all species.
    /// Used by per-gene Gillespie to select which copy experiences the next event.
    /// Uses the cached total_gene_count to avoid a counting pass, then does a
    /// single iteration to find the selected copy.
    pub fn random_gene_copy<R: Rng>(&self, rng: &mut R) -> Option<(usize, usize)> {
        if self.total_gene_count == 0 {
            return None;
        }
        let mut target = rng.gen_range(0..self.total_gene_count);
        for (&species, genes) in self.genes_per_species.iter() {
            if target < genes.len() {
                return Some((species, genes[target]));
            }
            target -= genes.len();
        }
        None
    }

    /// Sum branch-specific rates over all alive gene copies.
    pub fn total_gene_weighted_rate<F>(&self, mut rate_for_species: F) -> f64
    where
        F: FnMut(usize) -> f64,
    {
        if self.branch_total_rates.is_some() {
            return self.total_gene_weighted_rate;
        }

        self.genes_per_species
            .iter()
            .map(|(&species, genes)| rate_for_species(species) * genes.len() as f64)
            .sum()
    }

    /// Picks a random gene copy with probability proportional to its branch rate.
    pub fn random_gene_copy_weighted<R: Rng, F>(
        &self,
        mut rate_for_species: F,
        rng: &mut R,
    ) -> Option<(usize, usize)>
    where
        F: FnMut(usize) -> f64,
    {
        let total_rate = self.total_gene_weighted_rate(&mut rate_for_species);
        if total_rate <= 0.0 {
            return None;
        }

        let mut threshold = rng.gen::<f64>() * total_rate;
        let mut last_eligible = None;

        for (&species, genes) in self.genes_per_species.iter() {
            let species_rate = rate_for_species(species);
            if species_rate <= 0.0 || genes.is_empty() {
                continue;
            }

            let species_weight = species_rate * genes.len() as f64;
            if threshold < species_weight {
                let gene = genes[(threshold / species_rate).floor() as usize];
                return Some((species, gene));
            }

            threshold -= species_weight;
            last_eligible = genes.last().map(|&gene| (species, gene));
        }

        last_eligible
    }

    /// Returns the total number of alive gene copies across all species.
    /// O(1) via the incrementally maintained counter.
    pub fn total_gene_copies(&self) -> usize {
        self.total_gene_count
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

        self.add_gene_to_species(left_species, left_gene_idx);
        self.add_gene_to_species(right_species, right_gene_idx);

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
