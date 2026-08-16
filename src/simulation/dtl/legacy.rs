// Deprecated DTL entry points, kept for source compatibility.
//
// These fourteen functions were the public API before the rate model, the
// origination species and the transfer options moved into `DTLConfig`. Each is
// a single forwarding call to `simulate_dtl_with_config`; none of them adds
// behaviour, and they will be removed in a future release.
//
// `clippy::too_many_arguments` is allowed per function rather than for the
// whole module: the long argument lists are exactly what these shims exist to
// preserve, so the allow disappears together with them.
//
// The `*_with_branch_rates` shims set no origin. Under per-branch rates the
// origin is drawn from the origination distribution, which is what the old
// functions did by passing `species_tree.root` and letting the sampler
// override it.

use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};
use rand::Rng;

use super::event::DTLEvent;
use super::gillespie::DTLMode;
use super::stream::DtlSimIter;
use super::{simulate_dtl_with_config, BranchDTLRates, DTLConfig};

// ============================================================================
// Per-gene-copy model
// ============================================================================

/// Simulates a gene tree along a species tree using the per-gene DTL model.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene(..).origin(..), then .single()"
)]
#[allow(clippy::too_many_arguments)]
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
    let config = DTLConfig::per_gene(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, 1, require_extant, rng)?.single()
}

/// Simulates multiple gene trees using the per-gene DTL model.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene(..).origin(..), then .collect_all()"
)]
#[allow(clippy::too_many_arguments)]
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
    let config = DTLConfig::per_gene(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)?
        .collect_all()
}

/// Returns a lazy per-gene DTL iterator that generates gene trees one at a time.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene(..).origin(..)"
)]
#[allow(clippy::too_many_arguments)]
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
    let config = DTLConfig::per_gene(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}

/// Creates a per-gene DTL simulation iterator from a [`DTLConfig`].
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with config.with_mode(DTLMode::PerGene).origin(..)"
)]
pub fn simulate_dtl_iter_with_config<'a, R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = config.with_mode(DTLMode::PerGene).origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}

/// Simulates a gene tree using full per-branch DTL rates and origination probabilities.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene_branch_rates(..), then .single()"
)]
pub fn simulate_dtl_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    require_extant: bool,
    rng: &mut R,
) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
    let config = DTLConfig::per_gene_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, 1, require_extant, rng)?.single()
}

/// Simulates multiple gene trees using full per-branch DTL rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene_branch_rates(..), then .collect_all()"
)]
pub fn simulate_dtl_batch_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &mut R,
) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>), RustreeError> {
    let config = DTLConfig::per_gene_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)?
        .collect_all()
}

/// Returns a lazy per-gene DTL iterator using full per-branch rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_gene_branch_rates(..)"
)]
pub fn simulate_dtl_iter_with_branch_rates<'a, R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = DTLConfig::per_gene_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}

// ============================================================================
// Per-species (Zombi-style) model
// ============================================================================

/// Simulates a gene tree using Zombi-style per-species rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species(..).origin(..), then .single()"
)]
#[allow(clippy::too_many_arguments)]
pub fn simulate_dtl_per_species<R: Rng>(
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
    let config = DTLConfig::per_species(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, 1, require_extant, rng)?.single()
}

/// Simulates multiple gene trees using the Zombi-style per-species DTL model.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species(..).origin(..), then .collect_all()"
)]
#[allow(clippy::too_many_arguments)]
pub fn simulate_dtl_per_species_batch<R: Rng>(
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
    let config = DTLConfig::per_species(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)?
        .collect_all()
}

/// Returns a lazy per-species DTL iterator that generates gene trees one at a time.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species(..).origin(..)"
)]
#[allow(clippy::too_many_arguments)]
pub fn simulate_dtl_per_species_iter<'a, R: Rng>(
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
    let config = DTLConfig::per_species(lambda_d, lambda_t, lambda_l)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer)
        .origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}

/// Creates a per-species DTL simulation iterator from a [`DTLConfig`].
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with config.with_mode(DTLMode::PerSpecies).origin(..)"
)]
pub fn simulate_dtl_per_species_iter_with_config<'a, R: Rng>(
    species_tree: &FlatTree,
    origin_species: usize,
    config: DTLConfig,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = config.with_mode(DTLMode::PerSpecies).origin(origin_species);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}

/// Simulates a gene tree using the per-species model with full per-branch rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species_branch_rates(..), then .single()"
)]
pub fn simulate_dtl_per_species_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    require_extant: bool,
    rng: &mut R,
) -> Result<(RecTree, Vec<DTLEvent>), RustreeError> {
    let config = DTLConfig::per_species_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, 1, require_extant, rng)?.single()
}

/// Simulates multiple gene trees using the per-species model with full per-branch rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species_branch_rates(..), then .collect_all()"
)]
pub fn simulate_dtl_per_species_batch_with_branch_rates<R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &mut R,
) -> Result<(Vec<RecTree>, Vec<Vec<DTLEvent>>), RustreeError> {
    let config = DTLConfig::per_species_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)?
        .collect_all()
}

/// Returns a lazy per-species DTL iterator using full per-branch rates.
#[deprecated(
    since = "0.2.0",
    note = "use simulate_dtl_with_config with DTLConfig::per_species_branch_rates(..)"
)]
pub fn simulate_dtl_per_species_iter_with_branch_rates<'a, R: Rng>(
    species_tree: &FlatTree,
    branch_rates: BranchDTLRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let config = DTLConfig::per_species_branch_rates(branch_rates)?
        .with_transfer_alpha(transfer_alpha)
        .with_replacement_transfer(replacement_transfer);
    simulate_dtl_with_config(species_tree, &config, n_simulations, require_extant, rng)
}
