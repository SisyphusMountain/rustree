// Shared Gillespie-style DTL simulation loop
// Both per-gene and per-species DTL models use the same chronological
// event loop, differing only in how the total event rate is computed
// and how the affected gene copy is selected.

use crate::bd::{BDEvent, TreeEvent};
use crate::error::RustreeError;
use crate::node::{Event, RecTree};
use rand::Rng;

use super::event::DTLEvent;
use super::state::SimulationState;
use super::utils::{
    finalize_simulation, find_time_index, select_transfer_recipient,
    select_transfer_recipient_assortative, PreparedDtlSimulation,
};
use super::DTLConfig;
use crate::simulation::utils::{draw_waiting_time, sample_weighted};

/// Determines how DTL event rates scale with the simulation state, and so what
/// the rates in a [`DTLConfig`] mean.
///
/// Set by the [`DTLConfig`] constructor rather than passed separately:
/// [`DTLConfig::per_gene`](super::DTLConfig::per_gene) and
/// [`DTLConfig::per_species`](super::DTLConfig::per_species).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum DTLMode {
    /// Rate proportional to the number of gene copies (per-gene model); rates
    /// are per gene copy per unit time.
    PerGene,
    /// Rate proportional to the number of alive species (per-species/Zombi
    /// model); rates are per species per unit time.
    PerSpecies,
}

/// Immutable inputs shared by every step of one Gillespie run.
struct GillespieContext<'a> {
    prepared: &'a PreparedDtlSimulation,
    config: &'a DTLConfig,
}

impl GillespieContext<'_> {
    /// Total rate at which DTL events are proposed at `current_time`.
    fn total_event_rate(&self, state: &SimulationState<'_>, current_time: f64) -> f64 {
        let runtime = &self.prepared.runtime;
        match self.config.mode {
            DTLMode::PerGene => {
                if runtime.branch_total_rates.is_some() {
                    state.total_gene_weighted_rate()
                } else {
                    state.total_gene_copies() as f64 * self.config.branch_total_rate(0)
                }
            }
            DTLMode::PerSpecies => {
                let time_idx = find_time_index(&self.prepared.depths, current_time);
                if let Some(interval_rates) = runtime.per_species_interval_total_rates.as_ref() {
                    interval_rates[time_idx]
                } else {
                    self.prepared.contemporaneity[time_idx].len() as f64
                        * self.config.branch_total_rate(0)
                }
            }
        }
    }

    /// Pick the `(species, gene)` pair affected by a proposed DTL event.
    fn select_affected_gene<R: Rng>(
        &self,
        state: &SimulationState<'_>,
        current_time: f64,
        rng: &mut R,
    ) -> Option<(usize, usize)> {
        let runtime = &self.prepared.runtime;
        match self.config.mode {
            DTLMode::PerGene => {
                if runtime.branch_total_rates.is_some() {
                    state.random_gene_copy_weighted(rng)
                } else {
                    state.random_gene_copy(rng)
                }
            }
            DTLMode::PerSpecies => {
                let time_idx = find_time_index(&self.prepared.depths, current_time);
                let alive_species = &self.prepared.contemporaneity[time_idx];
                if alive_species.is_empty() {
                    return None;
                }

                let species = if let Some(branch_total_rates) = runtime.branch_total_rates.as_ref()
                {
                    let total_rate = runtime
                        .per_species_interval_total_rates
                        .as_ref()
                        .map_or_else(
                            || {
                                alive_species
                                    .iter()
                                    .map(|&species| branch_total_rates[species])
                                    .sum::<f64>()
                            },
                            |rates| rates[time_idx],
                        );
                    sample_weighted(
                        alive_species.iter().copied(),
                        |&species| branch_total_rates[species],
                        total_rate,
                        rng,
                    )?
                    .0
                } else {
                    alive_species[rng.gen_range(0..alive_species.len())]
                };

                state
                    .genes_per_species
                    .get(&species)
                    .filter(|genes| !genes.is_empty())
                    .map(|genes| (species, genes[rng.gen_range(0..genes.len())]))
            }
        }
    }

    fn transfer_recipient<R: Rng>(
        &self,
        donor: usize,
        current_time: f64,
        rng: &mut R,
    ) -> Option<usize> {
        match (
            self.config.transfer_alpha,
            self.prepared.lca_depths.as_deref(),
        ) {
            (Some(alpha), Some(lca_depths)) => select_transfer_recipient_assortative(
                &self.prepared.depths,
                &self.prepared.contemporaneity,
                lca_depths,
                current_time,
                donor,
                alpha,
                rng,
            ),
            _ => select_transfer_recipient(
                &self.prepared.depths,
                &self.prepared.contemporaneity,
                current_time,
                donor,
                rng,
            ),
        }
    }

    /// Apply one proposed DTL event. A proposal may be a no-op when no valid
    /// affected gene or transfer recipient exists.
    fn process_dtl_event<R: Rng>(
        &self,
        state: &mut SimulationState<'_>,
        current_time: f64,
        rng: &mut R,
    ) {
        let Some((species, gene)) = self.select_affected_gene(state, current_time, rng) else {
            return;
        };
        let (lambda_d, lambda_t, lambda_l) = self.config.branch_event_rates(species);
        let total_rate = lambda_d + lambda_t + lambda_l;
        if total_rate <= 0.0 {
            return;
        }

        let event_draw = rng.gen::<f64>() * total_rate;
        if event_draw < lambda_d {
            state.handle_duplication(gene, species, current_time);
        } else if event_draw < lambda_d + lambda_t {
            let Some(recipient) = self.transfer_recipient(species, current_time, rng) else {
                return;
            };
            let replace = self
                .config
                .replacement_transfer
                .is_some_and(|probability| probability > 0.0 && rng.gen::<f64>() < probability);
            let vertical_recipient_parent = replace
                .then(|| state.random_gene_in_species(recipient, rng))
                .flatten();
            if let Some(victim) = vertical_recipient_parent {
                state.handle_loss(victim, recipient, current_time);
            }
            state.handle_transfer(
                gene,
                species,
                recipient,
                current_time,
                vertical_recipient_parent,
            );
        } else {
            state.handle_loss(gene, species, current_time);
        }
    }
}

fn process_species_event(
    state: &mut SimulationState<'_>,
    event: &TreeEvent,
    current_time: f64,
) -> Result<(), RustreeError> {
    let speciation_children = match event.event_type {
        BDEvent::Speciation => Some((
            event.child1.ok_or_else(|| {
                RustreeError::Simulation(format!(
                    "Speciation event for node {} has no child1",
                    event.node_id
                ))
            })?,
            event.child2.ok_or_else(|| {
                RustreeError::Simulation(format!(
                    "Speciation event for node {} has no child2",
                    event.node_id
                ))
            })?,
        )),
        _ => None,
    };

    let genes = state.take_genes_for_species(event.node_id);
    for gene in genes.into_iter().flatten() {
        match event.event_type {
            BDEvent::Speciation => {
                let (child1, child2) = speciation_children.expect("validated above");
                state.handle_speciation(gene, event.node_id, child1, child2, current_time);
            }
            BDEvent::Extinction => {
                state.handle_loss(gene, event.node_id, current_time);
            }
            BDEvent::Leaf => {
                state.handle_leaf(gene, event.node_id, current_time);
            }
        }
    }
    Ok(())
}

/// Runs the shared per-gene or per-species Gillespie loop.
///
/// Tree- and rate-derived data is supplied through `prepared` so repeated
/// simulations reuse the same preprocessing.
pub(crate) fn simulate_dtl_gillespie<R: Rng>(
    prepared: &PreparedDtlSimulation,
    origin_species: usize,
    config: &DTLConfig,
    rng: &mut R,
) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
    let context = GillespieContext { prepared, config };
    let species_tree = &prepared.species_tree;
    let species_events = &prepared.species_events;
    let origin_species = config.sample_origin(origin_species, rng);

    // Preallocate as many gene nodes as species nodes (for the default case where
    // there are no transfers, no duplications, no losses).
    let estimated_capacity = species_tree.nodes.len();
    let mut state = SimulationState::with_branch_total_rates(
        estimated_capacity,
        species_tree,
        prepared.runtime.branch_total_rates.as_deref(),
    );

    // When the origin species starts (beginning of its branch). Bounds and
    // finiteness of the underlying `depth - length` were already validated while
    // preparing the runtime.
    let origin_start_time = prepared.runtime.origin_start_time(origin_species);

    let mut current_time = origin_start_time;

    // Skip species events before origin time.
    // The following assumes species_events are sorted by time, which should always be the case.
    let mut species_event_idx = 0;
    while species_event_idx < species_events.len()
        && species_events[species_event_idx].time < origin_start_time
    {
        species_event_idx += 1;
    }

    // Create initial gene at origin.
    // We don't have an "Origination" like in ALE_dated or ALE_undated, so we just use a
    // speciation event with no parent, on the origination species.
    let initial_gene_idx =
        state.create_gene_node(None, origin_species, Event::Speciation, origin_start_time);
    state.add_gene_to_species(origin_species, initial_gene_idx);

    // Nudge past origin so the rate computation sees the stem interval
    // (same half-open boundary issue as speciations).
    current_time = current_time.next_up();

    // Main Gillespie loop
    loop {
        // We can enter here with species_event_idx out of bounds, i.e. every species
        // event has been processed; in that case the next event time is infinity.
        let next_species_event_time = species_events
            .get(species_event_idx)
            .map_or(f64::INFINITY, |e| e.time);

        // Check if all genes are lost
        if state.total_gene_copies() == 0 {
            break;
        }

        let dtl_total_rate = context.total_event_rate(&state, current_time);

        let next_dtl_time = current_time + draw_waiting_time(dtl_total_rate, rng);

        if next_species_event_time == f64::INFINITY && next_dtl_time == f64::INFINITY {
            break;
        }
        // The next DTL event was supposed to occur AFTER the next species event, so we
        // don't do the DTL event and instead process a species-level event which will
        // affect genes.
        if next_species_event_time <= next_dtl_time && species_event_idx < species_events.len() {
            let species_event = &species_events[species_event_idx];
            current_time = species_event.time;
            process_species_event(&mut state, species_event, current_time)?;
            species_event_idx += 1;

            // Nudge time past the event boundary so the next rate computation
            // uses post-event contemporaneity (children instead of parent after
            // speciations, excludes extinct/leaf species after those events).
            current_time = current_time.next_up();
        } else {
            current_time = next_dtl_time;
            context.process_dtl_event(&mut state, current_time, rng);
        }
    }

    // Finalize tree
    let rec_tree = finalize_simulation(
        species_tree.clone(),
        state.gene_nodes,
        state.node_mapping,
        state.event_mapping,
        origin_species,
        origin_start_time,
    )?;
    Ok((rec_tree, state.events))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse_newick;

    #[test]
    fn malformed_speciation_does_not_consume_genes() {
        let species_tree = parse_newick("(A,B);").unwrap();
        let mut state = SimulationState::with_branch_total_rates(1, &species_tree, None);
        let gene = state.create_gene_node(None, species_tree.root, Event::Speciation, 0.0);
        state.add_gene_to_species(species_tree.root, gene);
        let event = TreeEvent {
            time: 1.0,
            node_id: species_tree.root,
            event_type: BDEvent::Speciation,
            child1: species_tree[species_tree.root].left_child,
            child2: None,
        };

        assert!(process_species_event(&mut state, &event, event.time).is_err());
        assert_eq!(state.total_gene_copies(), 1);
        assert_eq!(state.genes_per_species[&species_tree.root], [gene]);
        assert!(state.events.is_empty());
    }
}
