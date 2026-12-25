#![allow(clippy::too_many_arguments)]
//! Streaming DTL simulation iterator
//!
//! Provides DtlSimIter, a lazy iterator that generates one gene tree at a time
//! without accumulating all trees in memory. Supports chainable convenience
//! methods like .save_xml(), .save_newick(), and .collect_all().

use crate::bd::TreeEvent;
use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};
use crate::simulation::utils::digit_width;
use rand::Rng;
use std::sync::Arc;

use super::event::DTLEvent;
use super::gillespie::{simulate_dtl_gillespie, simulate_dtl_gillespie_until, DTLMode};
use super::utils::count_extant_genes;
pub(crate) use super::utils::{simulate_dtl_gillespie_prepared, PreparedDtlRuntime};
use super::{BatchWithAbandoned, DTLConfig};

pub(crate) const MAX_EXTANT_ATTEMPTS: usize = 10_000;

/// Lazy iterator that generates DTL-simulated gene trees one at a time.
///
/// Created by [`simulate_dtl_iter`](super::simulate_dtl_iter) or
/// [`simulate_dtl_per_species_iter`](super::simulate_dtl_per_species_iter).
///
/// Each call to `next()` runs one Gillespie simulation and yields the result.
/// Only one gene tree lives in memory at a time.
///
/// # Examples
///
/// ```no_run
/// use rustree::dtl::simulate_dtl_iter;
/// # use rustree::node::FlatTree;
/// # use rand::SeedableRng;
/// # let species_tree = FlatTree { nodes: vec![], root: 0 };
/// # let mut rng = rand::rngs::StdRng::seed_from_u64(42);
///
/// // Stream 10,000 trees directly to XML files:
/// simulate_dtl_iter(&species_tree, 0, 0.2, 0.2, 0.1, None, None, 10_000, true, &mut rng)
///     .unwrap()
///     .save_xml("output/")
///     .unwrap();
/// ```
pub struct DtlSimIter<'a, R: Rng> {
    // Pre-computed state (owned)
    species_arc: Arc<FlatTree>,
    species_events: Vec<TreeEvent>,
    depths: Vec<f64>,
    contemporaneity: Vec<Vec<usize>>,
    lca_depths: Option<Vec<Vec<f64>>>,
    runtime: PreparedDtlRuntime,
    // Simulation parameters
    origin_species: usize,
    config: DTLConfig,
    family_rates: Option<Vec<[f64; 3]>>,
    n_simulations: usize,
    require_extant: bool,
    mode: DTLMode,
    // Mutable state
    rng: &'a mut R,
    completed: usize,
}

impl<'a, R: Rng> DtlSimIter<'a, R> {
    /// Creates a new DtlSimIter with pre-computed state.
    pub(crate) fn new(
        mode: DTLMode,
        species_arc: Arc<FlatTree>,
        species_events: Vec<TreeEvent>,
        depths: Vec<f64>,
        contemporaneity: Vec<Vec<usize>>,
        lca_depths: Option<Vec<Vec<f64>>>,
        runtime: PreparedDtlRuntime,
        origin_species: usize,
        config: DTLConfig,
        n_simulations: usize,
        require_extant: bool,
        rng: &'a mut R,
    ) -> Self {
        DtlSimIter {
            species_arc,
            species_events,
            depths,
            contemporaneity,
            lca_depths,
            runtime,
            origin_species,
            config,
            family_rates: None,
            n_simulations,
            require_extant,
            mode,
            rng,
            completed: 0,
        }
    }

    /// Give each gene tree its own rates: gene tree `i` is simulated with `rates[i]`, its
    /// duplication, transfer and loss rates, instead of the rates the iterator was created with.
    ///
    /// Everything computed from the species tree is still computed once for the whole batch. When
    /// all rates are equal, the trees are those of the iterator without family rates. Needs one
    /// set of rates per gene tree; not available with per-branch rates.
    pub fn with_family_rates(mut self, rates: Vec<[f64; 3]>) -> Result<Self, RustreeError> {
        if self.config.uses_branch_rates() {
            return Err(RustreeError::Validation(
                "rates per gene tree cannot be combined with per-branch rates".to_string(),
            ));
        }
        if rates.len() != self.n_simulations {
            return Err(RustreeError::Validation(format!(
                "{} sets of rates given for {} gene trees",
                rates.len(),
                self.n_simulations
            )));
        }
        for &[lambda_d, lambda_t, lambda_l] in &rates {
            DTLConfig::new(lambda_d, lambda_t, lambda_l, None, None)?;
        }
        self.family_rates = Some(rates);
        Ok(self)
    }

    /// Put the rates of gene tree `i` in the configuration, if each gene tree has its own.
    fn set_rates_of(&mut self, i: usize) {
        if let Some(rates) = &self.family_rates {
            let [lambda_d, lambda_t, lambda_l] = rates[i];
            self.config.lambda_d = lambda_d;
            self.config.lambda_t = lambda_t;
            self.config.lambda_l = lambda_l;
        }
    }

    /// Save each tree as RecPhyloXML to the given directory.
    ///
    /// Files are named `gene_0000.xml`, `gene_0001.xml`, etc.
    /// Creates the directory if it doesn't exist.
    pub fn save_xml(self, dir: &str) -> Result<(), RustreeError> {
        std::fs::create_dir_all(dir)?;
        let width = digit_width(self.n_simulations);
        for (i, result) in self.enumerate() {
            let (rec_tree, _events) = result?;
            let xml = rec_tree.to_xml();
            let path = format!("{}/gene_{:0>width$}.xml", dir, i, width = width);
            std::fs::write(&path, &xml)?;
        }
        Ok(())
    }

    /// Save each gene tree as Newick to the given directory.
    ///
    /// Files are named `gene_0000.nwk`, `gene_0001.nwk`, etc.
    /// Creates the directory if it doesn't exist.
    ///
    /// Note: Newick format does not preserve reconciliation information
    /// (species mapping, events). Use `save_xml` for full reconciled trees.
    pub fn save_newick(self, dir: &str) -> Result<(), RustreeError> {
        std::fs::create_dir_all(dir)?;
        let width = digit_width(self.n_simulations);
        for (i, result) in self.enumerate() {
            let (rec_tree, _events) = result?;
            let newick = rec_tree.gene_tree.to_newick()?;
            let path = format!("{}/gene_{:0>width$}.nwk", dir, i, width = width);
            std::fs::write(&path, &newick)?;
        }
        Ok(())
    }

    /// Run a single simulation and return the result directly.
    ///
    /// Convenience for the common case of generating one tree.
    /// Equivalent to creating the iterator with `n_simulations=1`
    /// and calling `.next()`.
    pub fn single(mut self) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
        self.next()
            .ok_or_else(|| RustreeError::Validation("No simulations requested".to_string()))?
    }

    /// Collect all trees and events into vectors.
    ///
    /// Equivalent to the old `simulate_dtl_batch` behavior.
    /// Warning: this loads everything into memory.
    pub fn collect_all(self) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>), RustreeError> {
        let mut trees = Vec::with_capacity(self.n_simulations);
        let mut all_events = Vec::with_capacity(self.n_simulations);
        for result in self {
            let (rec_tree, events) = result?;
            trees.push(rec_tree);
            all_events.push(events);
        }
        Ok((trees, all_events))
    }

    /// Run all `n_simulations` histories, abandoning each one as soon as more than
    /// `max_alive_copies` gene copies are alive at once.
    ///
    /// Returns the finished trees and their events, in draw order, and the positions (0-based draw
    /// numbers) of the abandoned histories. Until a history passes the ceiling, the random stream
    /// is consumed exactly as by [`collect_all`](Self::collect_all), so a batch with no abandoned
    /// history gives the same trees as without a ceiling; after an abandoned history the following
    /// draws of the batch differ. Not available with `require_extant` (an abandoned history would
    /// have to be redrawn) or with per-branch rates.
    pub fn collect_with_ceiling(
        mut self,
        max_alive_copies: usize,
    ) -> Result<BatchWithAbandoned, RustreeError> {
        if self.require_extant {
            return Err(RustreeError::Validation(
                "a ceiling on alive copies cannot be combined with require_extant".to_string(),
            ));
        }
        if self.config.uses_branch_rates() {
            return Err(RustreeError::Validation(
                "a ceiling on alive copies is not implemented with per-branch rates".to_string(),
            ));
        }
        let mut trees = Vec::with_capacity(self.n_simulations);
        let mut all_events = Vec::with_capacity(self.n_simulations);
        let mut abandoned = Vec::new();
        for draw in 0..self.n_simulations {
            self.set_rates_of(draw);
            let result = simulate_dtl_gillespie_until(
                self.mode,
                &self.species_arc,
                &self.species_events,
                &self.depths,
                &self.contemporaneity,
                self.lca_depths.as_deref(),
                self.origin_species,
                &self.config,
                Some(max_alive_copies),
                &mut *self.rng,
            )?;
            match result {
                Some((rec_tree, events)) => {
                    trees.push(rec_tree);
                    all_events.push(events);
                }
                None => abandoned.push(draw),
            }
        }
        Ok((trees, all_events, abandoned))
    }
}

impl<'a, R: Rng> Iterator for DtlSimIter<'a, R> {
    type Item = Result<(RecTree, Vec<DTLEvent>), RustreeError>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.completed >= self.n_simulations {
            return None;
        }
        self.set_rates_of(self.completed);

        let mut attempts = 0;

        loop {
            let lca_ref = self.lca_depths.as_deref();
            let result = if self.config.uses_branch_rates() {
                simulate_dtl_gillespie_prepared(
                    self.mode,
                    &self.species_arc,
                    &self.species_events,
                    &self.depths,
                    &self.contemporaneity,
                    lca_ref,
                    self.origin_species,
                    &self.config,
                    &self.runtime,
                    &mut *self.rng,
                )
            } else {
                simulate_dtl_gillespie(
                    self.mode,
                    &self.species_arc,
                    &self.species_events,
                    &self.depths,
                    &self.contemporaneity,
                    lca_ref,
                    self.origin_species,
                    &self.config,
                    &mut *self.rng,
                )
            };

            match result {
                Ok((rec_tree, events)) => {
                    if !self.require_extant || count_extant_genes(&rec_tree) > 0 {
                        self.completed += 1;
                        return Some(Ok((rec_tree, events)));
                    }
                    // Retry: tree had no extant genes
                    attempts += 1;
                    if attempts >= MAX_EXTANT_ATTEMPTS {
                        let rate_hint = if self.config.uses_branch_rates() {
                            "The branch-specific DTL rates may make extant genes extremely unlikely.".to_string()
                        } else {
                            format!(
                                "The DTL rates (d={}, t={}, l={}) may make extant genes extremely unlikely.",
                                self.config.lambda_d, self.config.lambda_t, self.config.lambda_l
                            )
                        };
                        return Some(Err(RustreeError::Simulation(format!(
                            "Failed to generate a gene tree with extant genes after {} attempts. \
                             {}",
                            MAX_EXTANT_ATTEMPTS, rate_hint
                        ))));
                    }
                }
                Err(e) => return Some(Err(e)),
            }
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.n_simulations - self.completed;
        (remaining, Some(remaining))
    }
}
