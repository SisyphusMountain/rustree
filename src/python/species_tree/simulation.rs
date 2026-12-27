//! Shared setup and conversion for the Python DTL entry points.

use super::PySpeciesTree;
use crate::dtl::{
    gillespie::DTLMode, prepare_shared, BranchDTLRates, DTLConfig, DtlSimIter, NearTransfers,
    PreparedDtlSimulation,
};
use crate::python::shared_tree::SharedTree;
use crate::python::{init_rng, PyDtlSimIter, PyGeneForest, PyGeneTree};
use crate::{FlatTree, RustreeError};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::{Arc, Mutex, MutexGuard, OnceLock};

/// Keep only the last branch calendar. The per-gene calendar depends on
/// the tree alone. Per-species interval sums also depend on branch totals.
/// The current configuration still supplies the origin and event draws.
#[derive(Clone, Default)]
pub(super) struct BranchCache(Arc<Mutex<Option<BranchCalendar>>>);

struct BranchCalendar {
    totals: Option<Vec<f64>>,
    prepared: Arc<PreparedDtlSimulation>,
}

impl BranchCache {
    fn entry(&self) -> MutexGuard<'_, Option<BranchCalendar>> {
        // The entry is always replaced in one step with an immutable calendar.
        self.0
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner)
    }
}

pub(super) fn make_branch_rates(
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
) -> PyResult<BranchDTLRates> {
    BranchDTLRates::new(lambda_d, lambda_t, lambda_l, origination_probability)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Configuration with a second kind of transfer when the three `near_transfer_*` values are given.
pub(super) fn make_config(
    rates: [f64; 3],
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    near: [Option<f64>; 3],
) -> PyResult<DTLConfig> {
    let [d, t, l] = rates;
    let config = DTLConfig::new(d, t, l, transfer_alpha, replacement_transfer);
    match near {
        [None, None, None] => config,
        [Some(rate), Some(alpha), Some(replacement)] => config.and_then(|config| {
            config.with_near_transfers(NearTransfers {
                rate,
                alpha,
                replacement,
            })
        }),
        _ => {
            return Err(PyValueError::new_err(
                "give all three of near_transfer_rate, near_transfer_alpha and \
                 near_transfer_replacement, or none",
            ))
        }
    }
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// A rate of a batch: one number for all gene trees, or one value per gene tree.
#[derive(FromPyObject)]
pub(super) enum BatchRate {
    Shared(f64),
    PerTree(Vec<f64>),
}

impl BatchRate {
    /// One value for each of the `n` gene trees.
    pub(super) fn per_tree(self, name: &str, n: usize) -> PyResult<Vec<f64>> {
        match self {
            BatchRate::Shared(rate) => Ok(vec![rate; n]),
            BatchRate::PerTree(rates) if rates.len() == n => Ok(rates),
            BatchRate::PerTree(rates) => Err(PyValueError::new_err(format!(
                "{name} has {} values for {n} gene trees",
                rates.len()
            ))),
        }
    }
}

impl PySpeciesTree {
    pub(crate) fn from_arc(tree: Arc<FlatTree>) -> Self {
        Self {
            tree,
            prepared: OnceLock::new(),
            branch_cache: OnceLock::new(),
        }
    }

    /// All scalar-rate simulations start at the root and use the same
    /// immutable calendar, including when switching between rate models.
    /// Branch-specific rates have their own origins and interval totals.
    pub(super) fn prepare(
        &self,
        mode: DTLMode,
        config: &DTLConfig,
    ) -> PyResult<Arc<PreparedDtlSimulation>> {
        let build = || {
            prepare_shared(mode, Arc::clone(&self.tree), self.tree.root, config)
                .map_err(|e| PyValueError::new_err(e.to_string()))
        };
        if let Some(rates) = &config.branch_rates {
            let totals = match mode {
                DTLMode::PerGene => None,
                DTLMode::PerSpecies => Some(rates.lambda_total.as_slice()),
            };
            let cache = self.branch_cache.get_or_init(BranchCache::default);
            let cached = cache
                .entry()
                .as_ref()
                .filter(|entry| entry.totals.as_deref() == totals)
                .map(|entry| Arc::clone(&entry.prepared));
            if let Some(prepared) = cached {
                // In particular, even a per-gene hit must check table size.
                config
                    .validate_for_tree(self.tree.nodes.len())
                    .map_err(|e| PyValueError::new_err(e.to_string()))?;
                return Ok(prepared);
            }
            // No lock during preparation. Concurrent callers can safely
            // replace the cache while an iterator owns the previous Arc.
            let prepared = build()?;
            *cache.entry() = Some(BranchCalendar {
                totals: totals.map(<[f64]>::to_vec),
                prepared: Arc::clone(&prepared),
            });
            return Ok(prepared);
        }
        if let Some(prepared) = self.prepared.get() {
            return Ok(Arc::clone(prepared));
        }
        let prepared = build()?;
        let _ = self.prepared.set(Arc::clone(&prepared));
        Ok(prepared)
    }

    pub(super) fn draw_one(
        &self,
        mode: DTLMode,
        config: DTLConfig,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneTree> {
        let prepared = self.prepare(mode, &config)?;
        let history = crate::dtl::stream::draw_history(
            mode,
            &prepared,
            &config,
            require_extant,
            &mut Default::default(),
            &mut init_rng(seed),
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(PyGeneTree {
            rec_tree: SharedTree::simulated(history),
        })
    }

    pub(super) fn draw_batch(
        &self,
        py: Python<'_>,
        mode: DTLMode,
        config: DTLConfig,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
        rates: Option<Vec<[f64; 3]>>,
        ceiling: Option<usize>,
    ) -> PyResult<PyGeneForest> {
        let prepared = self.prepare(mode, &config)?;
        let mut rng = init_rng(seed);
        // A fixed origin and zero rates leave only the species calendar.
        // No RNG draws are consumed, and immutable trees can share the result.
        let repeat = n > 1
            && rates.is_none()
            && !config.uses_branch_rates()
            && config.branch_total_rate(0) == 0.0;
        let draws = if repeat { 1 } else { n };
        let mut iter = DtlSimIter::new(mode, prepared, config, draws, require_extant, &mut rng);
        if let Some(rates) = rates {
            iter = iter
                .with_family_rates(rates)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        }
        py.detach(|| {
            let mut trees = Vec::new();
            let mut abandoned = iter.for_each_history(ceiling, |history| {
                trees.push(SharedTree::simulated(history))
            })?;
            if repeat {
                if let Some(tree) = trees.first().cloned() {
                    trees.resize(n, tree);
                } else {
                    abandoned.extend(1..n);
                }
            }
            Ok(PyGeneForest::from_trees(
                Arc::clone(&self.tree),
                trees,
                abandoned,
            ))
        })
        .map_err(|e: RustreeError| PyValueError::new_err(e.to_string()))
    }

    /// Build the lazy iterator from a prepared simulation.
    pub(super) fn wrap_sim_iter(
        &self,
        config: DTLConfig,
        n: usize,
        require_extant: bool,
        mode: DTLMode,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        Ok(PyDtlSimIter {
            prepared: self.prepare(mode, &config)?,
            config,
            n_simulations: n,
            require_extant,
            mode,
            buffers: Default::default(),
            rng: init_rng(seed),
            completed: 0,
        })
    }
}
