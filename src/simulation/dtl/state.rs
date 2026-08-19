// Unified simulation state for both per-gene and per-species DTL models

use super::event::DTLEvent;
use crate::node::{Event, FlatNode, FlatTree};
use crate::simulation::utils::{sample_weighted, weighted_offset};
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
    pub fn handle_duplication(&mut self, parent_idx: usize, species_idx: usize, event_time: f64) {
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
    }

    /// Handles a transfer event: creates donor and recipient children.
    pub fn handle_transfer(
        &mut self,
        parent_idx: usize,
        donor_species: usize,
        recipient_species: usize,
        event_time: f64,
        vertical_recipient_parent: Option<usize>,
    ) {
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
    ///
    /// Only meaningful in branch-rate mode; without a branch-rate table every
    /// copy carries the same scalar rate and callers use
    /// [`total_gene_copies`](Self::total_gene_copies) instead, so this returns
    /// `0.0` there.
    pub fn total_gene_weighted_rate(&self) -> f64 {
        if self.branch_total_rates.is_none() {
            return 0.0;
        }
        self.total_gene_weighted_rate
    }

    /// Picks a random gene copy with probability proportional to its branch rate.
    ///
    /// Species are the weighted buckets (weight = branch rate x copies in the
    /// species); the copy inside the drawn species is read off the residual
    /// threshold, so the whole draw costs one random number.
    /// Returns `None` outside branch-rate mode or when no copy carries a
    /// positive rate.
    pub fn random_gene_copy_weighted<R: Rng>(&self, rng: &mut R) -> Option<(usize, usize)> {
        let branch_total_rates = self.branch_total_rates?;
        let total_rate = self.total_gene_weighted_rate();

        let ((species, genes), residual) = sample_weighted(
            self.genes_per_species.iter(),
            |(&species, genes)| {
                branch_total_rates.get(species).copied().unwrap_or(0.0) * genes.len() as f64
            },
            total_rate,
            rng,
        )?;

        let species_rate = branch_total_rates.get(*species).copied().unwrap_or(0.0);
        Some((
            *species,
            genes[weighted_offset(residual, species_rate, genes.len())],
        ))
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
    ) {
        // Unlike duplication and transfer, the parent copy is *not* removed from
        // `genes_per_species` here: speciation is driven from the species-event
        // path in `gillespie.rs`, which has already emptied the parent species'
        // entry via `take_genes_for_species` before calling this. The same holds
        // for `handle_leaf`.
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
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::node::FlatNode;
    use rand::rngs::StdRng;
    use rand::{RngCore, SeedableRng};

    /// RNG that always hands out `u64::MAX`, so `gen::<f64>()` returns the
    /// largest value it can produce, `1.0 - 2^-53`. That is the draw that pushes
    /// the weighted gene selection to the very top of the last weight band.
    struct MaxRng;

    impl RngCore for MaxRng {
        fn next_u32(&mut self) -> u32 {
            u32::MAX
        }
        fn next_u64(&mut self) -> u64 {
            u64::MAX
        }
        fn fill_bytes(&mut self, dest: &mut [u8]) {
            dest.fill(0xff);
        }
        fn try_fill_bytes(&mut self, dest: &mut [u8]) -> Result<(), rand::Error> {
            self.fill_bytes(dest);
            Ok(())
        }
    }

    fn species_tree(n: usize) -> FlatTree {
        FlatTree {
            nodes: (0..n)
                .map(|i| FlatNode {
                    name: format!("s{i}"),
                    left_child: None,
                    right_child: None,
                    parent: None,
                    depth: Some(1.0),
                    length: 1.0,
                    bd_event: None,
                })
                .collect(),
            root: 0,
        }
    }

    /// Populate one species with `len` gene copies, all at branch rate `rate`.
    fn state_with<'a>(
        tree: &'a FlatTree,
        rates: &'a [f64],
        genes: &[(usize, usize)],
    ) -> SimulationState<'a> {
        let mut state = SimulationState::with_branch_total_rates(8, tree, Some(rates));
        for &(species, count) in genes {
            for _ in 0..count {
                let idx = state.create_gene_node(None, species, Event::Speciation, 0.0);
                state.add_gene_to_species(species, idx);
            }
        }
        state
    }

    /// Regression for the out-of-bounds index in weighted gene selection:
    /// `rate = 1e-6`, `len = 3` and the maximal draw give
    /// `threshold = 2.9999999999999997e-6`, whose quotient floors to exactly
    /// `3.0` -- one past the end of the gene vector.
    #[test]
    fn weighted_gene_selection_does_not_index_past_the_last_gene() {
        let tree = species_tree(1);
        let rates = [1e-6_f64];
        let state = state_with(&tree, &rates, &[(0, 3)]);

        // The draw this RNG produces is exactly the brute-forced failing case.
        let threshold = (1.0_f64 - f64::powi(2.0, -53)) * (1e-6 + 1e-6 + 1e-6);
        assert_eq!(threshold, 2.9999999999999997e-6);
        assert_eq!((threshold / 1e-6).floor(), 3.0);

        let (species, gene) = state.random_gene_copy_weighted(&mut MaxRng).unwrap();
        assert_eq!(species, 0);
        assert_eq!(gene, 2, "must clamp to the last gene, not index past it");
    }

    /// The same clamp has to hold when the threshold has been decremented
    /// across earlier species, which is where the cancellation error builds up.
    #[test]
    fn weighted_gene_selection_stays_in_bounds_across_species() {
        let tree = species_tree(4);
        let rates = [1e-6_f64, 1e-6, 1e-6, 1e-6];
        let state = state_with(&tree, &rates, &[(0, 3), (1, 1), (2, 5), (3, 2)]);

        let (species, gene) = state.random_gene_copy_weighted(&mut MaxRng).unwrap();
        let genes = &state.genes_per_species[&species];
        assert!(
            genes.contains(&gene),
            "selected gene must belong to its species"
        );

        // And over a large random sweep nothing goes out of bounds either.
        let mut rng = StdRng::seed_from_u64(2024);
        for _ in 0..20_000 {
            let (species, gene) = state.random_gene_copy_weighted(&mut rng).unwrap();
            assert!(state.genes_per_species[&species].contains(&gene));
        }
    }

    /// Zero-rate species hold gene copies but must never be selected.
    #[test]
    fn weighted_gene_selection_skips_zero_rate_species() {
        let tree = species_tree(3);
        let rates = [0.0_f64, 1.0, 0.0];
        let state = state_with(&tree, &rates, &[(0, 4), (1, 2), (2, 4)]);

        let mut rng = StdRng::seed_from_u64(7);
        for _ in 0..5_000 {
            let (species, _) = state.random_gene_copy_weighted(&mut rng).unwrap();
            assert_eq!(species, 1, "zero-rate species must never be selected");
        }
        // Including on the fallback path.
        assert_eq!(state.random_gene_copy_weighted(&mut MaxRng).unwrap().0, 1);
    }

    #[test]
    fn weighted_gene_selection_is_none_without_branch_rates() {
        let tree = species_tree(1);
        let mut state = SimulationState::with_branch_total_rates(4, &tree, None);
        let idx = state.create_gene_node(None, 0, Event::Speciation, 0.0);
        state.add_gene_to_species(0, idx);
        assert!(state.random_gene_copy_weighted(&mut MaxRng).is_none());
        assert_eq!(state.total_gene_weighted_rate(), 0.0);
    }
}
