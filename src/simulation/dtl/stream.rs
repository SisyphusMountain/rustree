// Streaming DTL simulation iterator
//
// Provides DtlSimIter, a lazy iterator that generates one gene tree at a time
// without accumulating all trees in memory. Supports chainable convenience
// methods like .save_xml(), .save_newick(), and .collect_all().

use crate::error::RustreeError;
use crate::node::RecTree;
use rand::Rng;

use super::event::DTLEvent;
use super::gillespie::simulate_dtl_gillespie;
use super::utils::count_extant_genes;
pub(crate) use super::utils::PreparedDtlSimulation;
use super::DTLConfig;

pub(crate) const MAX_EXTANT_ATTEMPTS: usize = 10_000;

/// Lazy iterator that generates DTL-simulated gene trees one at a time.
///
/// Created by [`simulate_dtl`](super::simulate_dtl).
///
/// Each call to `next()` runs one Gillespie simulation and yields the result.
/// Only one gene tree lives in memory at a time.
///
/// # Examples
///
/// ```no_run
/// use rustree::dtl::{simulate_dtl, DTLConfig};
/// # use rustree::parse_newick;
/// # use rand::SeedableRng;
/// # let species_tree = parse_newick("(A,B);").unwrap();
/// # let mut rng = rand::rngs::StdRng::seed_from_u64(42);
/// let config = DTLConfig::per_gene(0.2, 0.2, 0.1).unwrap();
///
/// // Stream 10,000 trees directly to XML files:
/// simulate_dtl(&species_tree, &config, 10_000, true, &mut rng)
///     .unwrap()
///     .save_xml("output/")
///     .unwrap();
/// ```
pub struct DtlSimIter<'a, R: Rng> {
    prepared: PreparedDtlSimulation,
    // Simulation parameters
    origin_species: usize,
    config: DTLConfig,
    n_simulations: usize,
    require_extant: bool,
    // Mutable state
    rng: &'a mut R,
    completed: usize,
}

impl<'a, R: Rng> DtlSimIter<'a, R> {
    /// Creates a new DtlSimIter with pre-computed state.
    pub(crate) fn new(
        prepared: PreparedDtlSimulation,
        origin_species: usize,
        config: DTLConfig,
        n_simulations: usize,
        require_extant: bool,
        rng: &'a mut R,
    ) -> Self {
        DtlSimIter {
            prepared,
            origin_species,
            config,
            n_simulations,
            require_extant,
            rng,
            completed: 0,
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
            let newick = rec_tree.gene_tree.to_newick_record()?;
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
}

impl<'a, R: Rng> Iterator for DtlSimIter<'a, R> {
    type Item = Result<(RecTree, Vec<DTLEvent>), RustreeError>;

    /// Runs one Gillespie simulation per call.
    ///
    /// The iterator is fused on error: an error is yielded once and every
    /// later call returns `None`. Without that, a consumer that logs the error
    /// and keeps iterating (rather than short-circuiting with `?`, as
    /// `collect_all` and `save_xml` do) would re-run the same failing
    /// simulation forever.
    fn next(&mut self) -> Option<Self::Item> {
        if self.completed >= self.n_simulations {
            return None;
        }

        let mut attempts = 0;

        loop {
            let result = simulate_dtl_gillespie(
                &self.prepared,
                self.origin_species,
                &self.config,
                &mut *self.rng,
            );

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
                        // Fuse: this error ends the stream.
                        self.completed = self.n_simulations;
                        return Some(Err(RustreeError::Simulation(format!(
                            "Failed to generate a gene tree with extant genes after {} attempts. \
                             {}",
                            MAX_EXTANT_ATTEMPTS, rate_hint
                        ))));
                    }
                }
                Err(e) => {
                    // Fuse: this error ends the stream.
                    self.completed = self.n_simulations;
                    return Some(Err(e));
                }
            }
        }
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        let remaining = self.n_simulations - self.completed;
        (remaining, Some(remaining))
    }
}

/// Width of the zero-padded index used in filenames for `n` simulations.
///
/// Indices run `0..n`, so the widest one is `n - 1`: `n = 10_000` yields width
/// 4 (`gene_0000.xml` .. `gene_9999.xml`), not 5.
pub(crate) fn digit_width(n: usize) -> usize {
    n.saturating_sub(1).checked_ilog10().unwrap_or(0) as usize + 1
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bd::BDEvent;
    use crate::node::{FlatNode, FlatTree};
    use crate::simulation::dtl::{simulate_dtl, DTLConfig};
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    #[test]
    fn digit_width_matches_the_widest_index() {
        // (n_simulations, expected width) -- width must fit the index `n - 1`.
        for (n, expected) in [
            (0usize, 1usize),
            (1, 1),
            (2, 1),
            (9, 1),
            (10, 1),
            (11, 2),
            (99, 2),
            (100, 2),
            (101, 3),
            (1_000, 3),
            (10_000, 4),
            (10_001, 5),
        ] {
            assert_eq!(digit_width(n), expected, "digit_width({n})");
        }
    }

    /// A one-species tree whose only species goes extinct, so no simulation on
    /// it can ever produce an extant gene.
    fn doomed_species_tree() -> FlatTree {
        FlatTree {
            nodes: vec![FlatNode {
                name: "A".to_string(),
                left_child: None,
                right_child: None,
                parent: None,
                depth: Some(1.0),
                length: 1.0,
                bd_event: Some(BDEvent::Extinction),
            }],
            root: 0,
        }
    }

    #[test]
    fn iterator_fuses_after_an_error() {
        let tree = doomed_species_tree();
        let mut rng = StdRng::seed_from_u64(42);
        let config = DTLConfig::per_gene(0.0, 0.0, 0.0).unwrap();

        // `require_extant = true` on a tree with no extant species always
        // exhausts MAX_EXTANT_ATTEMPTS.
        let iter = simulate_dtl(&tree, &config, 3, true, &mut rng).unwrap();

        // Consume with a plain `for` loop -- the shape that used to hang.
        let mut errors = 0;
        let mut items = 0;
        for result in iter {
            items += 1;
            assert!(result.is_err(), "expected the doomed tree to fail");
            errors += 1;
            // Bound the loop so a regression fails instead of hanging forever.
            assert!(items <= 8, "iterator did not terminate after an error");
        }

        assert_eq!(errors, 1, "the error should be yielded exactly once");
    }

    #[test]
    fn size_hint_is_zero_once_the_iterator_has_fused() {
        let tree = doomed_species_tree();
        let mut rng = StdRng::seed_from_u64(42);
        let config = DTLConfig::per_gene(0.0, 0.0, 0.0).unwrap();
        let mut iter = simulate_dtl(&tree, &config, 3, true, &mut rng).unwrap();

        assert_eq!(iter.size_hint(), (3, Some(3)));
        assert!(iter.next().unwrap().is_err());
        assert_eq!(iter.size_hint(), (0, Some(0)));
        assert!(iter.next().is_none());
    }

    #[test]
    fn collect_all_still_propagates_the_error() {
        let tree = doomed_species_tree();
        let mut rng = StdRng::seed_from_u64(42);
        let config = DTLConfig::per_gene(0.0, 0.0, 0.0).unwrap();
        let err = simulate_dtl(&tree, &config, 3, true, &mut rng)
            .unwrap()
            .collect_all()
            .unwrap_err();
        assert!(err.to_string().contains("extant"), "got {err}");
    }
}
