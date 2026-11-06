#![allow(clippy::too_many_arguments)]
//! Per-gene DTL (Duplication-Transfer-Loss) simulation
//!
//! This module contains the per-gene-copy model where DTL event rates scale
//! with the number of gene copies. Uses the shared Gillespie loop with PerGene mode.

use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};
use rand::Rng;

use super::event::DTLEvent;
use super::gillespie::DTLMode;
use super::stream::DtlSimIter;
use super::{prepare_simulation, BranchDTLRates, DTLConfig};

/// Returns a lazy iterator that generates gene trees one at a time.
///
/// This is the core implementation for the per-gene-copy DTL model.
/// All other functions in this module are thin wrappers around this iterator.
///
/// # Examples
///
/// ```no_run
/// # use rustree::dtl::simulate_dtl_iter;
/// # use rand::SeedableRng;
/// # let species_tree = rustree::FlatTree { nodes: vec![], root: 0 };
/// # let mut rng = rand::rngs::StdRng::seed_from_u64(42);
/// // Save 10,000 trees as XML (streaming):
/// simulate_dtl_iter(&species_tree, 0, 0.2, 0.2, 0.1, None, None, 10_000, true, &mut rng)
///     .unwrap()
///     .save_xml("output/").unwrap();
///
/// // Single tree:
/// let (tree, events) = simulate_dtl_iter(&species_tree, 0, 0.2, 0.2, 0.1, None, None, 1, true, &mut rng)
///     .unwrap()
///     .single().unwrap();
///
/// // Collect into vectors:
/// let (trees, events) = simulate_dtl_iter(&species_tree, 0, 0.2, 0.2, 0.1, None, None, 100, true, &mut rng)
///     .unwrap()
///     .collect_all().unwrap();
/// ```
pub fn simulate_dtl_iter<'a, R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = DTLConfig::new(
        lambda_d,
        lambda_t,
        lambda_l,
        transfer_alpha,
        replacement_transfer,
    )?;
    simulate_dtl_iter_with_config(
        species_tree,
        origin_species,
        config,
        n_simulations,
        require_extant,
        rng,
    )
}

/// Core implementation for creating a per-gene DTL simulation iterator from a [`DTLConfig`].
pub fn simulate_dtl_iter_with_config<'a, R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let prepared = prepare_simulation(species_tree, origin_species, &config)?;

    Ok(DtlSimIter::new(
        DTLMode::PerGene,
        prepared.species_tree,
        prepared.species_events,
        prepared.depths,
        prepared.contemporaneity,
        prepared.lca_depths,
        prepared.runtime,
        origin_species,
        config,
        n_simulations,
        require_extant,
        rng,
    ))
}

/// Returns a lazy iterator using full per-branch DTL rates and origination probabilities.
pub fn simulate_dtl_iter_with_branch_rates<'a, R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = DTLConfig::with_branch_rates(branch_rates, transfer_alpha, replacement_transfer)?;
    simulate_dtl_iter_with_config(
        species_tree,
        species_tree.root,
        config,
        n_simulations,
        require_extant,
        rng,
    )
}

/// Simulates a gene tree along a species tree using the DTL model.
///
/// Backward-compatible wrapper around [`simulate_dtl_iter`].
pub fn simulate_dtl<R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    require_extant: bool,
    rng: &mut R,
) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
    simulate_dtl_iter(
        species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        transfer_alpha,
        replacement_transfer,
        1,
        require_extant,
        rng,
    )?
    .single()
}

/// Simulates a gene tree using full per-branch DTL rates and origination probabilities.
pub fn simulate_dtl_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    require_extant: bool,
    rng: &mut R,
) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
    simulate_dtl_iter_with_branch_rates(
        species_tree,
        branch_rates,
        transfer_alpha,
        replacement_transfer,
        1,
        require_extant,
        rng,
    )?
    .single()
}

/// Simulates multiple gene trees using the DTL model.
///
/// Backward-compatible wrapper around [`simulate_dtl_iter`].
pub fn simulate_dtl_batch<R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &mut R,
) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>), RustreeError> {
    simulate_dtl_iter(
        species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        transfer_alpha,
        replacement_transfer,
        n_simulations,
        require_extant,
        rng,
    )?
    .collect_all()
}

/// Simulates multiple gene trees, abandoning each history as soon as more than `max_alive_copies`
/// gene copies are alive at once; see [`DtlSimIter::collect_with_ceiling`](super::DtlSimIter::collect_with_ceiling).
/// Returns the finished trees, their events and the draw positions of the abandoned histories.
pub fn simulate_dtl_batch_with_ceiling<R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    lambda_d: f64,
    lambda_t: f64,
    lambda_l: f64,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    max_alive_copies: usize,
    rng: &mut R,
) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>, Vec<usize>), RustreeError> {
    simulate_dtl_iter(
        species_tree,
        origin_species,
        lambda_d,
        lambda_t,
        lambda_l,
        transfer_alpha,
        replacement_transfer,
        n_simulations,
        false,
        rng,
    )?
    .collect_with_ceiling(max_alive_copies)
}

/// Simulates multiple gene trees using full per-branch DTL rates and origination probabilities.
pub fn simulate_dtl_batch_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &mut R,
) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>), RustreeError> {
    simulate_dtl_iter_with_branch_rates(
        species_tree,
        branch_rates,
        transfer_alpha,
        replacement_transfer,
        n_simulations,
        require_extant,
        rng,
    )?
    .collect_all()
}
