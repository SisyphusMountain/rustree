#![allow(clippy::too_many_arguments)]
//! Shared Gillespie-style DTL simulation loop
//! Both per-gene and per-species DTL models use the same chronological
//! event loop, differing only in how the total event rate is computed
//! and how the affected gene copy is selected.

use crate::bd::BDEvent;
use crate::error::RustreeError;
use crate::node::{Event, RecTree};
use rand::Rng;

use super::event::DTLEvent;
use super::state::SimulationState;
use super::utils::{
    finalize_simulation, find_time_index, select_transfer_recipient,
    select_transfer_recipient_assortative, PreparedDtlRuntime, PreparedDtlSimulation,
};
use super::DTLConfig;
use crate::simulation::utils::draw_waiting_time;

/// Determines how DTL event rates scale with the simulation state.
#[derive(Clone, Copy)]
pub(crate) enum DTLMode {
    /// Rate proportional to number of gene copies (per-gene model)
    PerGene,
    /// Rate proportional to number of alive species (per-species/Zombi model)
    PerSpecies,
}

fn total_event_rate(
    mode: DTLMode,
    state: &SimulationState<'_>,
    depths: &[f64],
    contemporaneity: &[Vec<usize>],
    current_time: f64,
    config: &DTLConfig,
    runtime: &PreparedDtlRuntime,
) -> f64 {
    match mode {
        DTLMode::PerGene => {
            if let Some(branch_total_rates) = runtime.branch_total_rates.as_ref() {
                state.total_gene_weighted_rate(|species| branch_total_rates[species])
            } else {
                state.total_gene_copies() as f64 * config.branch_total_rate(0)
            }
        }
        DTLMode::PerSpecies => {
            let time_idx = find_time_index(depths, current_time);
            if let Some(interval_rates) = runtime.per_species_interval_total_rates.as_ref() {
                interval_rates[time_idx]
            } else {
                contemporaneity[time_idx].len() as f64 * config.branch_total_rate(0)
            }
        }
    }
}

fn select_affected_gene<R: Rng>(
    mode: DTLMode,
    state: &SimulationState<'_>,
    depths: &[f64],
    contemporaneity: &[Vec<usize>],
    current_time: f64,
    runtime: &PreparedDtlRuntime,
    rng: &mut R,
) -> Option<(usize, usize)> {
    match mode {
        DTLMode::PerGene => {
            if let Some(branch_total_rates) = runtime.branch_total_rates.as_ref() {
                state.random_gene_copy_weighted(|species| branch_total_rates[species], rng)
            } else {
                state.random_gene_copy(rng)
            }
        }
        DTLMode::PerSpecies => {
            let time_idx = find_time_index(depths, current_time);
            let alive_species = &contemporaneity[time_idx];
            if alive_species.is_empty() {
                return None;
            }

            let species = if let Some(branch_total_rates) = runtime.branch_total_rates.as_ref() {
                let total_rate = runtime
                    .per_species_interval_total_rates
                    .as_ref()
                    .map_or_else(
                        || {
                            alive_species
                                .iter()
                                .map(|&sp| branch_total_rates[sp])
                                .sum::<f64>()
                        },
                        |rates| rates[time_idx],
                    );
                if total_rate <= 0.0 {
                    return None;
                }

                let mut threshold = rng.gen::<f64>() * total_rate;
                let mut species = *alive_species.last()?;
                for &candidate in alive_species {
                    let rate = branch_total_rates[candidate];
                    if rate <= 0.0 {
                        continue;
                    }
                    if threshold < rate {
                        species = candidate;
                        break;
                    }
                    threshold -= rate;
                }
                species
            } else {
                alive_species[rng.gen_range(0..alive_species.len())]
            };

            match state.genes_per_species.get(&species) {
                Some(genes) if !genes.is_empty() => {
                    let gene = genes[rng.gen_range(0..genes.len())];
                    Some((species, gene))
                }
                _ => None,
            }
        }
    }
}

/// Run one history, abandoning it as soon as more than
/// `max_alive_copies` gene copies are alive at once (checked before each event, so the random
/// stream is consumed exactly as without a ceiling until then). Returns `Ok(None)` for an
/// abandoned history; with `max_alive_copies = None` it never abandons.
pub(crate) fn simulate_dtl_gillespie_until<R: Rng>(
    mode: DTLMode,
    prepared: &PreparedDtlSimulation,
    config: &DTLConfig,
    max_alive_copies: Option<usize>,
    rng: &mut R,
) -> Result<Option<(RecTree, Vec<DTLEvent>)>, RustreeError> {
    let species_tree = &prepared.species_tree;
    let species_events = &prepared.species_events;
    let depths = &prepared.depths;
    let contemporaneity = &prepared.contemporaneity;
    let lca_depths = prepared.lca_depths.as_deref();
    let runtime = &prepared.runtime;
    let origin_species = config.sample_origin(prepared.origin_species, rng);
    let origin_start_time = runtime.origin_start_time(origin_species);
    let mut state = SimulationState::with_branch_total_rates(
        species_tree.nodes.len(),
        species_tree,
        runtime.branch_total_rates.as_deref(),
    );
    let mut species_event_idx =
        species_events.partition_point(|event| event.time < origin_start_time);

    // Create initial gene at origin
    // We don't have an "Origination" like in ALE_dated or ALE_undated, so we just use a speciation event with no parent,
    // on the origination species.
    let initial_gene_idx =
        state.create_gene_node(None, origin_species, Event::Speciation, origin_start_time);
    state.add_gene_to_species(origin_species, initial_gene_idx);

    // Nudge past origin so the rate computation sees the stem interval
    // (same half-open boundary issue as speciations).
    let mut current_time = origin_start_time.next_up();

    // Main Gillespie loop
    loop {
        let next_species_event_time = species_events
            .get(species_event_idx)
            .map_or(f64::INFINITY, |e| e.time);

        // Check if all genes are lost
        if state.total_gene_copies() == 0 {
            break;
        }
        if max_alive_copies.is_some_and(|ceiling| state.total_gene_copies() > ceiling) {
            return Ok(None);
        }

        let dtl_total_rate = total_event_rate(
            mode,
            &state,
            depths,
            contemporaneity,
            current_time,
            config,
            runtime,
        );

        let next_dtl_time = current_time + draw_waiting_time(dtl_total_rate, rng);

        if next_species_event_time == f64::INFINITY && next_dtl_time == f64::INFINITY {
            break;
        }
        // next DTL event was supposed to occur AFTER
        // the next species event, so we actually don't do the
        // DTL event and instead process a species-level event which will affect genes.
        if next_species_event_time <= next_dtl_time && species_event_idx < species_events.len() {
            // === Process species event ===
            let sp_event = &species_events[species_event_idx];
            current_time = sp_event.time;

            match sp_event.event_type {
                BDEvent::Speciation => {
                    let child1 = sp_event.child1.ok_or_else(|| {
                        RustreeError::Simulation(format!(
                            "Speciation event for node {} has no child1",
                            sp_event.node_id
                        ))
                    })?;
                    let child2 = sp_event.child2.ok_or_else(|| {
                        RustreeError::Simulation(format!(
                            "Speciation event for node {} has no child2",
                            sp_event.node_id
                        ))
                    })?;
                    if let Some(genes) = state.take_genes_for_species(sp_event.node_id) {
                        for gene_idx in genes {
                            state.handle_speciation(
                                gene_idx,
                                sp_event.node_id,
                                child1,
                                child2,
                                current_time,
                            );
                        }
                    }
                }
                BDEvent::Extinction => {
                    if let Some(genes) = state.take_genes_for_species(sp_event.node_id) {
                        for gene_idx in genes {
                            state.handle_loss(gene_idx, sp_event.node_id, current_time);
                        }
                    }
                }
                BDEvent::Leaf => {
                    if let Some(genes) = state.take_genes_for_species(sp_event.node_id) {
                        for gene_idx in genes {
                            state.handle_leaf(gene_idx, sp_event.node_id, current_time);
                        }
                    }
                }
            }

            species_event_idx += 1;

            // Nudge time past the event boundary so the next rate computation
            // uses post-event contemporaneity (children instead of parent after
            // speciations, excludes extinct/leaf species after those events).
            current_time = current_time.next_up();
        } else {
            // === Process DTL event ===
            current_time = next_dtl_time;

            let selection = select_affected_gene(
                mode,
                &state,
                depths,
                contemporaneity,
                current_time,
                runtime,
                rng,
            );

            let (affected_species, affected_gene) = match selection {
                Some(s) => s,
                None => continue, // Event failed, time still advances. This can happen in PerSpecies mode if we select a species with no genes, or if there are no alive species at this time.
            };

            // Determine event type
            let (lambda_d, lambda_t, lambda_l) = config.branch_event_rates(affected_species);
            let near_rate = config.near_rate();
            let branch_total_rate = lambda_d + lambda_t + lambda_l + near_rate;
            if branch_total_rate <= 0.0 {
                continue;
            }

            let event_draw = rng.gen::<f64>() * branch_total_rate;
            if event_draw < lambda_d {
                // Duplication
                state.handle_duplication(affected_gene, affected_species, current_time);
            } else if event_draw < lambda_d + lambda_t + near_rate {
                // Transfer: of the second kind from lambda_d + lambda_t on
                let (transfer_alpha, replacement_transfer) = match config.near_transfers {
                    Some(near) if event_draw >= lambda_d + lambda_t => {
                        (Some(near.alpha), Some(near.replacement))
                    }
                    _ => (config.transfer_alpha, config.replacement_transfer),
                };
                let recipient = match (transfer_alpha, lca_depths) {
                    (Some(alpha), Some(lca)) => select_transfer_recipient_assortative(
                        depths,
                        contemporaneity,
                        lca,
                        current_time,
                        affected_species,
                        alpha,
                        rng,
                    ),
                    _ => select_transfer_recipient(
                        depths,
                        contemporaneity,
                        current_time,
                        affected_species,
                        rng,
                    ),
                };

                if let Some(recipient_species) = recipient {
                    // Replacement transfer: find and remove victim BEFORE adding transfer
                    let is_replacement =
                        replacement_transfer.is_some_and(|p| p > 0.0 && rng.gen::<f64>() < p);
                    let vertical_recipient_parent = if is_replacement {
                        let victim = state.random_gene_in_species(recipient_species, rng);
                        if let Some(victim) = victim {
                            state.handle_loss(victim, recipient_species, current_time);
                        }
                        victim
                    } else {
                        None
                    };
                    state.handle_transfer(
                        affected_gene,
                        affected_species,
                        recipient_species,
                        current_time,
                        vertical_recipient_parent,
                    );
                }
            } else if lambda_l > 0.0 {
                // Loss
                state.handle_loss(affected_gene, affected_species, current_time);
            }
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
    Ok(Some((rec_tree, state.events)))
}
