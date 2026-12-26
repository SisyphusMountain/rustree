//! Batches of gene trees simulated on several threads.
//!
//! Gene tree `i` of a batch draws from its own random stream, seeded with `seeds[i]`, so a batch
//! is the same whatever the number of threads.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;

use super::copies::CopyBuffers;
use super::event::DTLEvent;
use super::gillespie::{simulate_dtl_gillespie_until, DTLMode};
use super::utils::{prepare_simulation, PreparedDtlSimulation};
use super::{DTLConfig, DtlHistory};
use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};

/// Trees and events of the finished histories, in draw order, and the draw positions of
/// the abandoned ones (for a parallel batch: their positions in `seeds`).
pub type BatchWithAbandoned = (Vec<RecTree>, Vec<Vec<DTLEvent>>, Vec<usize>);

/// Simulates one gene tree per seed under the per-gene-copy model, on `n_threads` threads.
///
/// A history is abandoned as soon as more than `max_alive_copies` copies are alive at once
/// (`None`: never). Tree `i` is the tree [`simulate_dtl`](super::simulate_dtl) gives with a
/// `StdRng` seeded with `seeds[i]`.
pub fn simulate_dtl_batch_parallel(
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    seeds: &[u64],
    max_alive_copies: Option<usize>,
    n_threads: usize,
) -> Result<BatchWithAbandoned, RustreeError> {
    run(
        DTLMode::PerGene,
        species_tree,
        origin_species,
        config,
        seeds,
        max_alive_copies,
        n_threads,
    )
}

/// As [`simulate_dtl_batch_parallel`], under the per-species (Zombi) model.
pub fn simulate_dtl_per_species_batch_parallel(
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    seeds: &[u64],
    max_alive_copies: Option<usize>,
    n_threads: usize,
) -> Result<BatchWithAbandoned, RustreeError> {
    run(
        DTLMode::PerSpecies,
        species_tree,
        origin_species,
        config,
        seeds,
        max_alive_copies,
        n_threads,
    )
}

fn run(
    mode: DTLMode,
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    seeds: &[u64],
    max_alive_copies: Option<usize>,
    n_threads: usize,
) -> Result<BatchWithAbandoned, RustreeError> {
    let prepared = prepare_simulation(mode, species_tree, origin_species, &config)?;
    let (completed, abandoned) = run_prepared(
        mode,
        &prepared,
        &config,
        seeds,
        max_alive_copies,
        n_threads,
        DtlHistory::into_parts,
    )?;
    let (trees, events) = completed.into_iter().unzip();
    Ok((trees, events, abandoned))
}

pub(crate) fn run_prepared<T: Send>(
    mode: DTLMode,
    prepared: &PreparedDtlSimulation,
    config: &DTLConfig,
    seeds: &[u64],
    max_alive_copies: Option<usize>,
    n_threads: usize,
    finish: impl Fn(DtlHistory) -> T + Sync,
) -> Result<(Vec<T>, Vec<usize>), RustreeError> {
    if n_threads == 0 {
        return Err(RustreeError::Validation(
            "n_threads must be at least 1".to_string(),
        ));
    }
    if config.uses_branch_rates() {
        return Err(RustreeError::Validation(
            "parallel batches are not implemented with per-branch rates".to_string(),
        ));
    }
    let draw = |buffers: &mut CopyBuffers, &seed: &u64| {
        let mut rng = StdRng::seed_from_u64(seed);
        simulate_dtl_gillespie_until(mode, prepared, config, max_alive_copies, buffers, &mut rng)
            .map(|result| result.map(&finish))
    };

    // No thread pool startup or cross-thread deallocation for serial draws.
    let results: Vec<_> = if n_threads == 1 || seeds.len() <= 1 {
        let mut buffers = CopyBuffers::default();
        seeds.iter().map(|seed| draw(&mut buffers, seed)).collect()
    } else {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads.min(seeds.len()))
            .build()
            .map_err(|e| {
                RustreeError::Simulation(format!("cannot start {n_threads} threads: {e}"))
            })?;
        pool.install(|| {
            seeds
                .par_iter()
                .map_init(CopyBuffers::default, draw)
                .collect()
        })
    };

    let mut trees = Vec::with_capacity(seeds.len());
    let mut abandoned = Vec::new();
    for (i, result) in results.into_iter().enumerate() {
        match result? {
            Some(tree) => trees.push(tree),
            None => abandoned.push(i),
        }
    }
    Ok((trees, abandoned))
}
