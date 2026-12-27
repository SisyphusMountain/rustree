#![allow(clippy::too_many_arguments)]
//! Streaming DTL simulation iterator
//!
//! Provides DtlSimIter, a lazy iterator that generates one gene tree at a time
//! without accumulating all trees in memory. Supports chainable convenience
//! methods like .save_xml(), .save_newick(), and .collect_all().

use crate::error::RustreeError;
use crate::node::RecTree;
use crate::simulation::utils::digit_width;
use rand::Rng;
use std::sync::Arc;

pub(crate) use super::copies::CopyBuffers;
use super::event::DTLEvent;
use super::gillespie::{simulate_dtl_gillespie_until, DTLMode};
use super::utils::PreparedDtlSimulation;
use super::{BatchWithAbandoned, DTLConfig, DtlHistory};

const MAX_EXTANT_ATTEMPTS: usize = 10_000;

/// Run up to one accepted draw on the caller's random stream. The Python and
/// Rust iterators use the same retry policy and consume exactly the same draws.
pub(crate) fn draw_history<R: Rng>(
    mode: DTLMode,
    prepared: &PreparedDtlSimulation,
    config: &DTLConfig,
    require_extant: bool,
    buffers: &mut CopyBuffers,
    rng: &mut R,
) -> Result<DtlHistory, RustreeError> {
    for _ in 0..MAX_EXTANT_ATTEMPTS {
        let result = simulate_dtl_gillespie_until(mode, prepared, config, None, buffers, rng)?
            .ok_or_else(|| {
                RustreeError::Simulation(
                    "a history without a ceiling cannot be abandoned".to_string(),
                )
            })?;
        // Simulated Leaf events are produced only at surviving species tips.
        if !require_extant || result.num_extant() > 0 {
            return Ok(result);
        }
    }
    Err(no_survivors(config))
}

#[cfg(feature = "python")]
pub(crate) fn draw_summary<R: Rng + Clone>(
    mode: DTLMode,
    prepared: &PreparedDtlSimulation,
    config: &DTLConfig,
    require_extant: bool,
    buffers: &mut CopyBuffers,
    rng: &mut R,
) -> Result<Option<[usize; 5]>, RustreeError> {
    let before = rng.clone();
    for _ in 0..MAX_EXTANT_ATTEMPTS {
        let Some(counts) = super::gillespie::simulate_counts(mode, prepared, config, buffers, rng)?
        else {
            // Replay the whole draw, including retries, if a tied boundary
            // left unfinished copies whose annotations require the tree.
            *rng = before;
            return Ok(None);
        };
        if !require_extant || counts[4] > 0 {
            return Ok(Some(counts));
        }
    }
    Err(no_survivors(config))
}

fn no_survivors(config: &DTLConfig) -> RustreeError {
    let rate_hint = if config.uses_branch_rates() {
        "The branch-specific DTL rates may make extant genes extremely unlikely.".to_string()
    } else {
        format!(
            "The DTL rates (d={}, t={}, l={}) may make extant genes extremely unlikely.",
            config.lambda_d, config.lambda_t, config.lambda_l
        )
    };
    RustreeError::Simulation(format!(
        "Failed to generate a gene tree with extant genes after {MAX_EXTANT_ATTEMPTS} attempts. {rate_hint}"
    ))
}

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
    prepared: Arc<PreparedDtlSimulation>,
    config: DTLConfig,
    family_rates: Option<Vec<[f64; 3]>>,
    n_simulations: usize,
    require_extant: bool,
    mode: DTLMode,
    // Mutable state
    buffers: CopyBuffers,
    rng: &'a mut R,
    completed: usize,
}

impl<'a, R: Rng> DtlSimIter<'a, R> {
    /// Creates a new DtlSimIter with pre-computed state.
    pub(crate) fn new(
        mode: DTLMode,
        prepared: Arc<PreparedDtlSimulation>,
        config: DTLConfig,
        n_simulations: usize,
        require_extant: bool,
        rng: &'a mut R,
    ) -> Self {
        DtlSimIter {
            prepared,
            config,
            family_rates: None,
            n_simulations,
            require_extant,
            mode,
            rng,
            completed: 0,
            buffers: CopyBuffers::default(),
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
    pub fn save_xml(mut self, dir: &str) -> Result<(), RustreeError> {
        std::fs::create_dir_all(dir)?;
        let width = digit_width(self.n_simulations);
        for (i, result) in std::iter::from_fn(|| self.next_history()).enumerate() {
            let xml = result?.to_xml();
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
    pub fn save_newick(mut self, dir: &str) -> Result<(), RustreeError> {
        std::fs::create_dir_all(dir)?;
        let width = digit_width(self.n_simulations);
        for (i, result) in std::iter::from_fn(|| self.next_history()).enumerate() {
            let newick = result?.to_newick()?;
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
        let mut trees = Vec::with_capacity(self.n_simulations - self.completed);
        let mut all_events = Vec::with_capacity(self.n_simulations - self.completed);
        for result in self {
            let (rec_tree, events) = result?;
            trees.push(rec_tree);
            all_events.push(events);
        }
        Ok((trees, all_events))
    }

    /// Draw the next reconciled history without building a named tree.
    /// This advances the same iterator as [`Iterator::next`], including per-family
    /// rates and retries. Use [`DtlHistory::into_parts`] to obtain the usual pair.
    ///
    /// ```
    /// use rand::{rngs::StdRng, SeedableRng};
    /// use rustree::{bd::simulate_bd_tree, dtl::simulate_dtl_iter};
    /// let mut rng = StdRng::seed_from_u64(42);
    /// let sp = simulate_bd_tree(20, 1.0, 0.3, &mut rng).unwrap();
    /// let mut iter = simulate_dtl_iter(&sp, sp.root, 0.2, 0.2, 0.1, None, None, 2, true, &mut rng).unwrap();
    /// let history = iter.next_history().unwrap().unwrap();
    /// assert!(history.num_extant() > 0);
    /// assert_eq!(iter.count(), 1);
    /// ```
    pub fn next_history(&mut self) -> Option<Result<DtlHistory, RustreeError>> {
        if self.completed >= self.n_simulations {
            return None;
        }
        self.set_rates_of(self.completed);
        let result = draw_history(
            self.mode,
            &self.prepared,
            &self.config,
            self.require_extant,
            &mut self.buffers,
            self.rng,
        );
        if result.is_ok() {
            self.completed += 1;
        }
        Some(result)
    }

    /// Run all remaining histories, abandoning each one as soon as more than
    /// `max_alive_copies` gene copies are alive at once.
    ///
    /// Returns the finished trees and their events, in draw order, and the positions (0-based draw
    /// numbers) of the abandoned histories. Until a history passes the ceiling, the random stream
    /// is consumed exactly as by [`collect_all`](Self::collect_all), so a batch with no abandoned
    /// history gives the same trees as without a ceiling; after an abandoned history the following
    /// draws of the batch differ. Not available with `require_extant` (an abandoned history would
    /// have to be redrawn) or with per-branch rates.
    pub fn collect_with_ceiling(
        self,
        max_alive_copies: usize,
    ) -> Result<BatchWithAbandoned, RustreeError> {
        let mut trees = Vec::new();
        let mut events = Vec::new();
        let abandoned = self.for_each_history(Some(max_alive_copies), |history| {
            let (tree, log) = history.into_parts();
            trees.push(tree);
            events.push(log);
        })?;
        Ok((trees, events, abandoned))
    }

    /// Send each successful draw straight to the caller's output format.
    /// Only the skipped indices need an additional buffer.
    pub(crate) fn for_each_history(
        mut self,
        ceiling: Option<usize>,
        mut emit: impl FnMut(DtlHistory),
    ) -> Result<Vec<usize>, RustreeError> {
        let mut abandoned = Vec::new();
        if ceiling.is_none() {
            while let Some(history) = self.next_history() {
                emit(history?);
            }
            return Ok(abandoned);
        }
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
        for draw in self.completed..self.n_simulations {
            self.set_rates_of(draw);
            let result = simulate_dtl_gillespie_until(
                self.mode,
                &self.prepared,
                &self.config,
                ceiling,
                &mut self.buffers,
                &mut *self.rng,
            )?;
            match result {
                Some(history) => emit(history),
                None => abandoned.push(draw),
            }
        }
        Ok(abandoned)
    }
}

impl<'a, R: Rng> Iterator for DtlSimIter<'a, R> {
    type Item = Result<(RecTree, Vec<DTLEvent>), RustreeError>;

    fn next(&mut self) -> Option<Self::Item> {
        self.next_history()
            .map(|draw| draw.map(DtlHistory::into_parts))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.n_simulations - self.completed;
        (remaining, Some(remaining))
    }
}
