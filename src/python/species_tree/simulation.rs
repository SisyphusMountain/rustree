//! Shared setup and conversion for the Python DTL entry points.

use super::PySpeciesTree;
use crate::dtl::{
    gillespie::DTLMode, prepare_shared, BranchDTLRates, DTLConfig, DTLEvent, DtlSimIter,
    NearTransfers, PreparedDtlSimulation,
};
use crate::python::{init_rng, PyDtlSimIter, PyGeneForest, PyGeneTree};
use crate::{FlatTree, RecTree, RustreeError};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::sync::{Arc, OnceLock};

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
        if !config.uses_branch_rates() {
            if let Some(prepared) = self.prepared.get() {
                return Ok(Arc::clone(prepared));
            }
        }
        let prepared = prepare_shared(mode, Arc::clone(&self.tree), self.tree.root, config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        if !config.uses_branch_rates() {
            // Racing initializers compute the same calendar.
            let _ = self.prepared.set(Arc::clone(&prepared));
        }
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
        let (mut rec_tree, events) = crate::dtl::stream::draw_tree(
            mode,
            &prepared,
            &config,
            require_extant,
            &mut init_rng(seed),
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
        rec_tree.attach_simulation(events);
        Ok(PyGeneTree { rec_tree })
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
        let mut iter = DtlSimIter::new(mode, prepared, config, n, require_extant, &mut rng);
        if let Some(rates) = rates {
            iter = iter
                .with_family_rates(rates)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        }
        py.detach(|| {
            let (trees, events, abandoned) = match ceiling {
                Some(limit) => iter.collect_with_ceiling(limit)?,
                None => {
                    let (trees, events) = iter.collect_all()?;
                    (trees, events, Vec::new())
                }
            };
            Ok(self.wrap_gene_forest(trees, events, abandoned))
        })
        .map_err(|e: RustreeError| PyValueError::new_err(e.to_string()))
    }

    pub(super) fn wrap_gene_forest(
        &self,
        mut trees: Vec<RecTree>,
        all_events: Vec<Vec<DTLEvent>>,
        abandoned_draws: Vec<usize>,
    ) -> PyGeneForest {
        for (tree, events) in trees.iter_mut().zip(all_events) {
            tree.attach_simulation(events);
        }
        PyGeneForest {
            forest: crate::GeneForest::from_rec_trees(Arc::clone(&self.tree), trees),
            abandoned_draws,
        }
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
            rng: init_rng(seed),
            completed: 0,
        })
    }
}
