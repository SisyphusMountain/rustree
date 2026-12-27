//! Batches of gene trees simulated on several threads.
//!
//! Gene tree `i` of a batch draws from its own random stream, seeded with `seeds[i]`, so a batch
//! is the same whatever the number of threads.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;
use std::cell::Cell;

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

struct WorkerCache(Cell<Option<(u32, rayon::ThreadPool)>>);

impl WorkerCache {
    fn take(&self, pid: u32) -> Option<rayon::ThreadPool> {
        let (owner, pool) = self.0.take()?;
        if owner == pid {
            return Some(pool);
        }
        // After fork the parent workers no longer exist in this process.
        // Even shutting down their pool can touch locks held by vanished
        // threads. Discard only the child's inherited copy.
        std::mem::forget(pool);
        None
    }
}

impl Drop for WorkerCache {
    fn drop(&mut self) {
        // A forked child can exit without ever starting another batch.
        drop(self.take(std::process::id()));
    }
}

thread_local! {
    // Keep at most one idle pool per calling thread, independent of how
    // many species trees it has seen. Workers hold no family or RNG state.
    static LAST_POOL: WorkerCache = const { WorkerCache(Cell::new(None)) };
}

fn with_pool<T: Send>(threads: usize, work: impl FnOnce() -> T + Send) -> Result<T, RustreeError> {
    let pid = std::process::id();
    // Take the pool out of TLS while working, including during any nested
    // parallel calls. A call during TLS teardown can still run uncached.
    let previous = LAST_POOL
        .try_with(|slot| slot.take(pid))
        .ok()
        .flatten()
        .filter(|pool| pool.current_num_threads() == threads);
    let pool = match previous {
        Some(pool) => pool,
        None => rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| {
                RustreeError::Simulation(format!("cannot start {threads} threads: {e}"))
            })?,
    };
    let result = pool.install(work);
    let _ = LAST_POOL.try_with(|slot| slot.0.set(Some((pid, pool))));
    Ok(result)
}

/// Simulates one gene tree per seed under the per-gene-copy model, on `n_threads` threads.
///
/// A history is abandoned as soon as more than `max_alive_copies` copies are alive at once
/// (`None`: never). Tree `i` is the tree [`simulate_dtl`](super::simulate_dtl) gives with a
/// `StdRng` seeded with `seeds[i]`.
/// Repeated parallel calls on the same thread reuse the most recent pool
/// if its size matches. One-thread and single-seed calls run inline.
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
        with_pool(n_threads.min(seeds.len()), || {
            seeds
                .par_iter()
                .map_init(CopyBuffers::default, draw)
                .collect()
        })?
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

#[cfg(test)]
mod tests {
    use super::*;

    fn workers(n: usize) -> Vec<std::thread::ThreadId> {
        with_pool(n, || rayon::broadcast(|_| std::thread::current().id())).unwrap()
    }

    #[test]
    fn repeated_calls_reuse_exactly_the_requested_workers() {
        let first = workers(2);
        assert_eq!(first.len(), 2);
        assert_eq!(first, workers(2));
        let other = std::thread::spawn(|| workers(2)).join().unwrap();
        assert!(other.iter().all(|id| !first.contains(id)));
        let resized = workers(3);
        assert_eq!(resized.len(), 3);
        assert_eq!(resized, workers(3));
        assert!(resized.iter().all(|id| !first.contains(id)));
    }
}
