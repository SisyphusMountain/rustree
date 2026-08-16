// The single DTL simulation entry point.
//
// Everything the simulation needs beyond the species tree lives in
// [`DTLConfig`]: the rate model (`mode`), the rates themselves (scalar or
// per-branch), the origination species, and the transfer options. This module
// therefore holds exactly one function; the legacy shims in `legacy.rs` all
// funnel through it.

use crate::error::RustreeError;
use crate::node::FlatTree;
use rand::Rng;

use super::stream::DtlSimIter;
use super::{prepare_simulation, DTLConfig};

/// Simulate gene trees along a species tree under the DTL model.
///
/// Returns a lazy [`DtlSimIter`] that runs one Gillespie simulation per
/// `next()` call, so a large `n_simulations` never holds every tree in memory.
/// The three usage shapes are methods on the iterator:
///
/// - one tree: [`single()`](DtlSimIter::single)
/// - all trees: [`collect_all()`](DtlSimIter::collect_all)
/// - streaming: `for result in iter { … }`, or
///   [`save_xml()`](DtlSimIter::save_xml) / [`save_newick()`](DtlSimIter::save_newick)
///
/// The rate model and the origination species come from `config`; see
/// [`DTLConfig::per_gene`], [`DTLConfig::per_species`],
/// [`DTLConfig::per_gene_branch_rates`], [`DTLConfig::per_species_branch_rates`]
/// and [`DTLConfig::origin`]. When `config` carries per-branch rates the origin
/// is drawn from its origination distribution and `config.origin_species` is
/// ignored.
///
/// # Examples
///
/// ```no_run
/// # use rustree::dtl::{simulate_dtl_with_config, DTLConfig};
/// # use rand::SeedableRng;
/// # let species_tree = rustree::FlatTree { nodes: vec![], root: 0 };
/// # let mut rng = rand::rngs::StdRng::seed_from_u64(42);
/// let config = DTLConfig::per_gene(0.2, 0.2, 0.1).unwrap();
///
/// // Single tree:
/// let (tree, events) = simulate_dtl_with_config(&species_tree, &config, 1, true, &mut rng)
///     .unwrap()
///     .single()
///     .unwrap();
///
/// // Collect 100 trees into vectors:
/// let (trees, events) = simulate_dtl_with_config(&species_tree, &config, 100, true, &mut rng)
///     .unwrap()
///     .collect_all()
///     .unwrap();
///
/// // Stream 10,000 trees straight to XML files:
/// simulate_dtl_with_config(&species_tree, &config, 10_000, true, &mut rng)
///     .unwrap()
///     .save_xml("output/")
///     .unwrap();
/// ```
pub fn simulate_dtl_with_config<'a, R: Rng>(
    species_tree: &FlatTree,
    config: &DTLConfig,
    n_simulations: usize,
    require_extant: bool,
    rng: &'a mut R,
) -> Result<DtlSimIter<'a, R>, RustreeError> {
    let origin_species = config.origin_species.unwrap_or(species_tree.root);
    let prepared = prepare_simulation(species_tree, origin_species, config)?;

    Ok(DtlSimIter::new(
        prepared,
        origin_species,
        config.clone(),
        n_simulations,
        require_extant,
        rng,
    ))
}
