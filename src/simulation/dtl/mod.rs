//! DTL (Duplication-Transfer-Loss) simulation along a species tree
//!
//! This module simulates gene tree evolution within a species tree using the DTL model.
//! Events: Speciation (S), Duplication (D), Transfer (T), Loss (L)

mod copies;
mod event;
pub(crate) mod gillespie;
mod parallel;
mod per_gene;
mod per_species;
mod state;
pub(crate) mod stream;
mod timeline;
mod utils;
mod weights;

// Re-export main types and functions
use crate::error::RustreeError;

pub use event::DTLEvent;
#[cfg(feature = "python")]
pub(crate) use parallel::run_prepared;
pub use parallel::{
    simulate_dtl_batch_parallel, simulate_dtl_per_species_batch_parallel, BatchWithAbandoned,
};
pub use per_gene::{
    simulate_dtl, simulate_dtl_batch, simulate_dtl_batch_with_branch_rates,
    simulate_dtl_batch_with_ceiling, simulate_dtl_iter, simulate_dtl_iter_with_branch_rates,
    simulate_dtl_iter_with_config, simulate_dtl_with_branch_rates,
};
pub use per_species::{
    simulate_dtl_per_species, simulate_dtl_per_species_batch,
    simulate_dtl_per_species_batch_with_branch_rates, simulate_dtl_per_species_iter,
    simulate_dtl_per_species_iter_with_branch_rates, simulate_dtl_per_species_iter_with_config,
    simulate_dtl_per_species_with_branch_rates,
};
pub use state::DtlHistory;
pub use stream::DtlSimIter;
pub(crate) use utils::prepare_simulation;
pub use utils::{count_events, count_extant_genes};
#[cfg(feature = "python")]
pub(crate) use utils::{prepare_shared, PreparedDtlSimulation};

const ORIGINATION_SUM_TOLERANCE: f64 = 1e-8;

/// Full per-branch DTL rates and origination probabilities.
///
/// Branches are identified by species-tree node index. The value at index `i`
/// applies while a gene copy resides on species branch/node `i`; the root index
/// represents the root stem branch.
#[derive(Clone, Debug)]
pub struct BranchDTLRates {
    /// Duplication rate per species-tree branch/node index
    pub lambda_d: Vec<f64>,
    /// Transfer rate per species-tree branch/node index
    pub lambda_t: Vec<f64>,
    /// Loss rate per species-tree branch/node index
    pub lambda_l: Vec<f64>,
    /// Precomputed total DTL event rate per species-tree branch/node index
    pub lambda_total: Vec<f64>,
    /// Categorical origination probability per species-tree branch/node index
    pub origination_probability: Vec<f64>,
    /// Precomputed cumulative origination probability per species-tree branch/node index
    pub origination_cdf: Vec<f64>,
}

impl BranchDTLRates {
    /// Create a validated full branch-rate table.
    pub fn new(
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
    ) -> Result<Self, RustreeError> {
        let (lambda_total, origination_cdf) = Self::validate_and_precompute(
            &lambda_d,
            &lambda_t,
            &lambda_l,
            &origination_probability,
        )?;

        Ok(Self {
            lambda_d,
            lambda_t,
            lambda_l,
            lambda_total,
            origination_probability,
            origination_cdf,
        })
    }

    /// Validate vector shape and numeric values.
    pub fn validate(&self) -> Result<(), RustreeError> {
        let (lambda_total, origination_cdf) = Self::validate_and_precompute(
            &self.lambda_d,
            &self.lambda_t,
            &self.lambda_l,
            &self.origination_probability,
        )?;

        Self::validate_precomputed_vector("lambda_total", &self.lambda_total, &lambda_total)?;
        Self::validate_precomputed_vector(
            "origination_cdf",
            &self.origination_cdf,
            &origination_cdf,
        )?;

        Ok(())
    }

    fn validate_and_precompute(
        lambda_d: &[f64],
        lambda_t: &[f64],
        lambda_l: &[f64],
        origination_probability: &[f64],
    ) -> Result<(Vec<f64>, Vec<f64>), RustreeError> {
        let n = lambda_d.len();
        if n == 0 {
            return Err(RustreeError::Validation(
                "branch DTL rates cannot be empty".to_string(),
            ));
        }
        if lambda_t.len() != n || lambda_l.len() != n {
            return Err(RustreeError::Validation(format!(
                "branch DTL rate vectors must have the same length: lambda_d={}, lambda_t={}, lambda_l={}",
                lambda_d.len(),
                lambda_t.len(),
                lambda_l.len()
            )));
        }
        if origination_probability.len() != n {
            return Err(RustreeError::Validation(format!(
                "origination_probability length ({}) must match branch rate length ({n})",
                origination_probability.len()
            )));
        }

        for (name, rates) in [
            ("Duplication", lambda_d),
            ("Transfer", lambda_t),
            ("Loss", lambda_l),
        ] {
            for (idx, &value) in rates.iter().enumerate() {
                validate_rate(format_args!("{name} rate at branch {idx}"), value)?;
            }
        }

        let mut sum = 0.0;
        let mut origination_cdf = Vec::with_capacity(n);
        let mut last_positive = None;
        for (idx, &p) in origination_probability.iter().enumerate() {
            if p < 0.0 || !p.is_finite() {
                return Err(RustreeError::Validation(format!(
                    "origination_probability at branch {idx} must be non-negative and finite, got {p}"
                )));
            }
            sum += p;
            origination_cdf.push(sum);
            if p > 0.0 {
                last_positive = Some(idx);
            }
        }
        if (sum - 1.0).abs() > ORIGINATION_SUM_TOLERANCE {
            return Err(RustreeError::Validation(format!(
                "origination_probability must sum to 1.0 (within {ORIGINATION_SUM_TOLERANCE}), got {sum}"
            )));
        }
        if sum < 1.0 {
            if let Some(last_positive) = last_positive {
                for cdf in &mut origination_cdf[last_positive..] {
                    *cdf = 1.0;
                }
            }
        }

        let mut lambda_total = Vec::with_capacity(n);
        for idx in 0..n {
            let total = lambda_d[idx] + lambda_t[idx] + lambda_l[idx];
            if !total.is_finite() {
                return Err(RustreeError::Validation(format!(
                    "total DTL rate at branch {idx} must be finite, got {total}"
                )));
            }
            lambda_total.push(total);
        }

        Ok((lambda_total, origination_cdf))
    }

    fn validate_precomputed_vector(
        name: &str,
        actual: &[f64],
        expected: &[f64],
    ) -> Result<(), RustreeError> {
        if actual.len() != expected.len() {
            return Err(RustreeError::Validation(format!(
                "{name} length ({}) must match branch rate length ({})",
                actual.len(),
                expected.len()
            )));
        }

        for (idx, (&actual, &expected)) in actual.iter().zip(expected.iter()).enumerate() {
            let tolerance = f64::EPSILON * actual.abs().max(expected.abs()).max(1.0) * 8.0;
            if !actual.is_finite() || (actual - expected).abs() > tolerance {
                return Err(RustreeError::Validation(format!(
                    "precomputed {name} at branch {idx} is out of date: got {actual}, expected {expected}"
                )));
            }
        }

        Ok(())
    }

    /// Validate this table against a concrete species tree size.
    pub fn validate_for_tree(&self, node_count: usize) -> Result<(), RustreeError> {
        self.validate()?;
        self.check_size(node_count)
    }

    fn check_size(&self, node_count: usize) -> Result<(), RustreeError> {
        if self.lambda_d.len() != node_count {
            return Err(RustreeError::Validation(format!(
                "branch DTL tables must have one value per species-tree node/branch: got {}, expected {}",
                self.lambda_d.len(),
                node_count
            )));
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn total_rate(&self, species_idx: usize) -> f64 {
        self.lambda_total[species_idx]
    }

    #[inline]
    pub(crate) fn event_rates(&self, species_idx: usize) -> (f64, f64, f64) {
        debug_assert!(
            (self.lambda_total[species_idx]
                - (self.lambda_d[species_idx]
                    + self.lambda_t[species_idx]
                    + self.lambda_l[species_idx]))
                .abs()
                <= f64::EPSILON * self.lambda_total[species_idx].abs().max(1.0) * 8.0
        );
        (
            self.lambda_d[species_idx],
            self.lambda_t[species_idx],
            self.lambda_l[species_idx],
        )
    }

    pub(crate) fn sample_origin<R: rand::Rng>(&self, rng: &mut R) -> usize {
        let threshold = rng.gen::<f64>();
        let idx = self
            .origination_cdf
            .partition_point(|&cdf| threshold >= cdf);
        idx.min(self.origination_cdf.len().saturating_sub(1))
    }
}

/// A second kind of transfer, on top of the `lambda_t` ones, with its own rate per unit time,
/// distance decay (as `transfer_alpha`: recipient weight exp(-alpha * distance)) and replacement
/// probability. With a large alpha it models frequent exchange between close relatives only.
/// The two kinds are independent: a transfer is of this kind with probability
/// rate / (lambda_t + rate).
#[derive(Clone, Copy, Debug)]
pub struct NearTransfers {
    /// Rate per unit time, on top of `lambda_t`
    pub rate: f64,
    /// Distance decay of the recipient's weight
    pub alpha: f64,
    /// Probability that the transfer replaces a copy of the recipient
    pub replacement: f64,
}

/// Configuration for DTL (Duplication-Transfer-Loss) simulation.
#[derive(Clone, Debug)]
pub struct DTLConfig {
    /// Duplication rate
    pub lambda_d: f64,
    /// Transfer rate
    pub lambda_t: f64,
    /// Loss rate
    pub lambda_l: f64,
    /// Assortative transfer parameter (None = uniform transfer)
    pub transfer_alpha: Option<f64>,
    /// Replacement transfer probability (None = additive only)
    pub replacement_transfer: Option<f64>,
    /// Optional full per-branch DTL rates and origination probabilities
    pub branch_rates: Option<BranchDTLRates>,
    /// Optional second kind of transfer
    pub near_transfers: Option<NearTransfers>,
}

impl DTLConfig {
    /// Create a validated DTL simulation configuration.
    pub fn new(
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
    ) -> Result<Self, RustreeError> {
        let config = Self {
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
            branch_rates: None,
            near_transfers: None,
        };
        config.validate()?;
        Ok(config)
    }

    /// Create a validated DTL configuration backed by full per-branch rates.
    pub fn with_branch_rates(
        branch_rates: BranchDTLRates,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
    ) -> Result<Self, RustreeError> {
        let config = Self {
            lambda_d: 0.0,
            lambda_t: 0.0,
            lambda_l: 0.0,
            transfer_alpha,
            replacement_transfer,
            branch_rates: Some(branch_rates),
            near_transfers: None,
        };
        config.validate()?;
        Ok(config)
    }

    /// Add a second kind of transfer. Not available with per-branch rates.
    pub fn with_near_transfers(mut self, near: NearTransfers) -> Result<Self, RustreeError> {
        self.near_transfers = Some(near);
        self.validate()?;
        Ok(self)
    }

    /// Validate all numeric configuration values.
    pub fn validate(&self) -> Result<(), RustreeError> {
        validate_rate("Duplication", self.lambda_d)?;
        validate_rate("Transfer", self.lambda_t)?;
        validate_rate("Loss", self.lambda_l)?;

        if let Some(alpha) = self.transfer_alpha {
            if !alpha.is_finite() {
                return Err(RustreeError::Validation(format!(
                    "transfer_alpha must be finite, got {alpha}"
                )));
            }
        }

        if let Some(p) = self.replacement_transfer {
            if !(0.0..=1.0).contains(&p) {
                return Err(RustreeError::Validation(format!(
                    "replacement_transfer must be finite and between 0.0 and 1.0, got {p}"
                )));
            }
        }

        if let Some(branch_rates) = &self.branch_rates {
            branch_rates.validate()?;
        }

        if let Some(near) = &self.near_transfers {
            validate_rate("Near transfer", near.rate)?;
            if near.alpha < 0.0 || !near.alpha.is_finite() {
                return Err(RustreeError::Validation(format!(
                    "near transfer alpha must be non-negative and finite, got {}",
                    near.alpha
                )));
            }
            if !(0.0..=1.0).contains(&near.replacement) {
                return Err(RustreeError::Validation(format!(
                    "near transfer replacement must be between 0.0 and 1.0, got {}",
                    near.replacement
                )));
            }
            if self.uses_branch_rates() {
                return Err(RustreeError::Validation(
                    "near transfers are not implemented with per-branch rates".to_string(),
                ));
            }
        }

        Ok(())
    }

    /// Validate branch-table shape against a concrete species tree.
    pub fn validate_for_tree(&self, node_count: usize) -> Result<(), RustreeError> {
        self.validate()?;
        if let Some(branch_rates) = &self.branch_rates {
            // validate() above has already checked all rates and cached totals.
            branch_rates.check_size(node_count)?;
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn branch_total_rate(&self, species_idx: usize) -> f64 {
        self.branch_rates.as_ref().map_or(
            self.lambda_d + self.lambda_t + self.lambda_l + self.near_rate(),
            |rates| rates.total_rate(species_idx),
        )
    }

    #[inline]
    pub(crate) fn branch_event_rates(&self, species_idx: usize) -> (f64, f64, f64) {
        self.branch_rates
            .as_ref()
            .map_or((self.lambda_d, self.lambda_t, self.lambda_l), |rates| {
                rates.event_rates(species_idx)
            })
    }

    pub(crate) fn sample_origin<R: rand::Rng>(&self, default_origin: usize, rng: &mut R) -> usize {
        self.branch_rates
            .as_ref()
            .map_or(default_origin, |rates| rates.sample_origin(rng))
    }

    /// Rate of the second kind of transfer, 0 without it: every sum of rates and every random
    /// draw is then as if it did not exist.
    #[inline]
    pub(crate) fn near_rate(&self) -> f64 {
        self.near_transfers.map_or(0.0, |near| near.rate)
    }

    pub(crate) fn uses_branch_rates(&self) -> bool {
        self.branch_rates.is_some()
    }
}

#[inline]
fn validate_rate(name: impl std::fmt::Display, value: f64) -> Result<(), RustreeError> {
    if value < 0.0 || !value.is_finite() {
        return Err(RustreeError::Validation(format!(
            "{name} rate must be non-negative and finite, got {value}"
        )));
    }
    Ok(())
}

// Re-export from io module for backward compatibility
pub use crate::io::save_dtl_events_to_csv as save_events_to_csv;

#[cfg(test)]
mod tests {
    use super::*;

    // Only the rate-configuration types defined in this file are tested here.
    // The simulation behaviour tests live in tests/dtl_simulation.rs, because
    // they exercise per_gene.rs and per_species.rs rather than this module.
    #[test]
    fn test_branch_dtl_rates_validation() {
        assert!(BranchDTLRates::new(vec![0.0], vec![0.0], vec![0.0], vec![1.0]).is_ok());
        assert!(BranchDTLRates::new(vec![0.0], vec![0.0, 0.0], vec![0.0], vec![1.0]).is_err());
        assert!(BranchDTLRates::new(vec![0.0], vec![0.0], vec![-0.1], vec![1.0]).is_err());
        assert!(BranchDTLRates::new(
            vec![0.0, 0.0],
            vec![0.0, 0.0],
            vec![0.0, 0.0],
            vec![0.5, 0.25]
        )
        .is_err());
    }
}
