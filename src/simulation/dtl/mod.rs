//! DTL (Duplication-Transfer-Loss) simulation along a species tree.
//!
//! Simulates gene tree evolution inside a species tree. Node events are
//! Speciation (S), Duplication (D), Transfer (T) and Loss (L); the result is a
//! [`RecTree`](crate::node::RecTree) plus a log of [`DTLEvent`]s.
//!
//! # Entry point
//!
//! [`simulate_dtl`] is the only entry point. It takes a species
//! tree, a [`DTLConfig`] and a simulation count, and returns a lazy
//! [`DtlSimIter`]; `.single()`, `.collect_all()` and iteration cover the
//! one-shot, batch and streaming shapes respectively.
//!
//! # Models
//!
//! Two rate models share a single chronological Gillespie loop
//! (`gillespie.rs`), selected by the [`DTLMode`] stored in the config:
//!
//! - **Per-gene-copy** ([`DTLConfig::per_gene`]): the total event rate scales
//!   with the number of gene copies alive, so the rates are per gene copy per
//!   unit time.
//! - **Per-species** ([`DTLConfig::per_species`], Zombi-style): the total event
//!   rate scales with the number of alive species — a species is drawn first,
//!   then a gene copy inside it — so the rates are per species per unit time.
//!
//! Because the mode fixes what the rates *mean*, it is chosen by the
//! constructor rather than passed alongside them.
//!
//! # Rates
//!
//! [`DTLConfig`] carries either three scalar rates applied tree-wide or a
//! [`BranchDTLRates`] table giving per-species-branch duplication, transfer and
//! loss rates together with a categorical origination distribution over
//! branches. Both are validated on construction, and everything derivable from
//! the species tree and the rate table is precomputed once by the internal
//! `prepare_simulation` helper rather than inside the event loop.
//!
//! # Origination
//!
//! With scalar rates the gene originates on [`DTLConfig::origin`] (defaulting
//! to the species-tree root). With per-branch rates the origin is drawn from
//! the table's `origination_probability` instead and any configured origin is
//! ignored — the coupling is why the origin lives in the config next to the
//! rates that override it.

mod entry;
mod event;
pub(crate) mod gillespie;
mod state;
pub(crate) mod stream;
mod utils;

// Re-export main types and functions
use crate::error::RustreeError;

pub use entry::simulate_dtl;
pub use event::DTLEvent;
pub use gillespie::DTLMode;
pub use stream::DtlSimIter;

pub(crate) use utils::prepare_simulation;
pub use utils::{count_events, count_extant_genes};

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

        for (idx, &value) in lambda_d.iter().enumerate() {
            validate_rate(&format!("Duplication rate at branch {idx}"), value)?;
        }
        for (idx, &value) in lambda_t.iter().enumerate() {
            validate_rate(&format!("Transfer rate at branch {idx}"), value)?;
        }
        for (idx, &value) in lambda_l.iter().enumerate() {
            validate_rate(&format!("Loss rate at branch {idx}"), value)?;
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

/// Everything a DTL simulation needs besides the species tree: the rate model,
/// the rates, where the gene originates, and the transfer options.
///
/// Build one with a named constructor — [`per_gene`](Self::per_gene),
/// [`per_species`](Self::per_species),
/// [`per_gene_branch_rates`](Self::per_gene_branch_rates) or
/// [`per_species_branch_rates`](Self::per_species_branch_rates) — then refine
/// it with the `with_*` / [`origin`](Self::origin) builder methods:
///
/// ```
/// # use rustree::dtl::DTLConfig;
/// let config = DTLConfig::per_species(0.2, 0.2, 0.1)?
///     .with_transfer_alpha(Some(1.0))
///     .origin(3);
/// # Ok::<(), rustree::RustreeError>(())
/// ```
///
/// The constructor picks the [`DTLMode`], which fixes the units of
/// `lambda_d`/`lambda_t`/`lambda_l`: per gene copy per unit time under
/// [`DTLMode::PerGene`], per species per unit time under
/// [`DTLMode::PerSpecies`].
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
    /// Which rate model the rates are expressed in
    pub mode: DTLMode,
    /// Species-tree node the gene originates on; `None` means the species-tree
    /// root. Ignored when `branch_rates` is set, because the origin is then
    /// drawn from the table's origination distribution.
    pub origin_species: Option<usize>,
}

impl DTLConfig {
    /// Per-gene-copy rates: each rate is per gene copy per unit time.
    pub fn per_gene(lambda_d: f64, lambda_t: f64, lambda_l: f64) -> Result<Self, RustreeError> {
        Self::scalar(DTLMode::PerGene, lambda_d, lambda_t, lambda_l)
    }

    /// Per-species (Zombi-style) rates: each rate is per alive species per unit
    /// time, independent of how many gene copies that species holds.
    pub fn per_species(lambda_d: f64, lambda_t: f64, lambda_l: f64) -> Result<Self, RustreeError> {
        Self::scalar(DTLMode::PerSpecies, lambda_d, lambda_t, lambda_l)
    }

    /// Per-gene-copy rates given per species-tree branch, with an origination
    /// distribution the origin species is drawn from.
    pub fn per_gene_branch_rates(branch_rates: BranchDTLRates) -> Result<Self, RustreeError> {
        Self::branch(DTLMode::PerGene, branch_rates)
    }

    /// Per-species rates given per species-tree branch, with an origination
    /// distribution the origin species is drawn from.
    pub fn per_species_branch_rates(branch_rates: BranchDTLRates) -> Result<Self, RustreeError> {
        Self::branch(DTLMode::PerSpecies, branch_rates)
    }

    fn scalar(
        mode: DTLMode,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
    ) -> Result<Self, RustreeError> {
        let config = Self {
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha: None,
            replacement_transfer: None,
            branch_rates: None,
            mode,
            origin_species: None,
        };
        config.validate()?;
        Ok(config)
    }

    fn branch(mode: DTLMode, branch_rates: BranchDTLRates) -> Result<Self, RustreeError> {
        let config = Self {
            lambda_d: 0.0,
            lambda_t: 0.0,
            lambda_l: 0.0,
            transfer_alpha: None,
            replacement_transfer: None,
            branch_rates: Some(branch_rates),
            mode,
            origin_species: None,
        };
        config.validate()?;
        Ok(config)
    }

    /// Set the species-tree node the gene originates on.
    ///
    /// Ignored under per-branch rates, which draw the origin from the
    /// origination distribution.
    #[must_use]
    pub fn origin(mut self, species_idx: usize) -> Self {
        self.origin_species = Some(species_idx);
        self
    }

    /// Set the assortative transfer parameter (`None` = uniform transfer).
    #[must_use]
    pub fn with_transfer_alpha(mut self, transfer_alpha: Option<f64>) -> Self {
        self.transfer_alpha = transfer_alpha;
        self
    }

    /// Set the replacement transfer probability (`None` = additive only).
    #[must_use]
    pub fn with_replacement_transfer(mut self, replacement_transfer: Option<f64>) -> Self {
        self.replacement_transfer = replacement_transfer;
        self
    }

    /// Validate all numeric configuration values.
    pub fn validate(&self) -> Result<(), RustreeError> {
        validate_dtl_rates(self.lambda_d, self.lambda_t, self.lambda_l)?;

        if let Some(alpha) = self.transfer_alpha {
            if !alpha.is_finite() {
                return Err(RustreeError::Validation(format!(
                    "transfer_alpha must be finite, got {alpha}"
                )));
            }
        }

        validate_replacement_transfer(self.replacement_transfer)?;

        if let Some(branch_rates) = &self.branch_rates {
            branch_rates.validate()?;
        }

        Ok(())
    }

    /// Validate branch-table shape against a concrete species tree.
    pub fn validate_for_tree(&self, node_count: usize) -> Result<(), RustreeError> {
        self.validate()?;
        if let Some(branch_rates) = &self.branch_rates {
            branch_rates.validate_for_tree(node_count)?;
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn branch_total_rate(&self, species_idx: usize) -> f64 {
        self.branch_rates
            .as_ref()
            .map_or(self.lambda_d + self.lambda_t + self.lambda_l, |rates| {
                rates.total_rate(species_idx)
            })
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

    pub(crate) fn uses_branch_rates(&self) -> bool {
        self.branch_rates.is_some()
    }
}

fn validate_rate(name: &str, value: f64) -> Result<(), RustreeError> {
    if value < 0.0 || !value.is_finite() {
        return Err(RustreeError::Validation(format!(
            "{name} rate must be non-negative and finite, got {value}"
        )));
    }
    Ok(())
}

/// Validate the three scalar DTL rates without building a [`DTLConfig`].
pub fn validate_dtl_rates(lambda_d: f64, lambda_t: f64, lambda_l: f64) -> Result<(), RustreeError> {
    validate_rate("Duplication", lambda_d)?;
    validate_rate("Transfer", lambda_t)?;
    validate_rate("Loss", lambda_l)
}

/// Validate a replacement-transfer probability: `None`, or a value in `[0, 1]`.
pub fn validate_replacement_transfer(
    replacement_transfer: Option<f64>,
) -> Result<(), RustreeError> {
    if let Some(p) = replacement_transfer {
        if !(0.0..=1.0).contains(&p) {
            return Err(RustreeError::Validation(format!(
                "replacement_transfer must be finite and between 0.0 and 1.0, got {p}"
            )));
        }
    }
    Ok(())
}

// Re-export from io module for backward compatibility
pub use crate::io::save_dtl_events_to_csv as save_events_to_csv;

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse_newick;
    use rand::rngs::StdRng;
    use rand::SeedableRng;

    fn parse_tree(newick: &str) -> crate::node::FlatTree {
        parse_newick(newick).unwrap()
    }

    /// Run one simulation, the shape most of these tests want.
    fn simulate_one(
        species_tree: &crate::node::FlatTree,
        config: &DTLConfig,
        require_extant: bool,
        rng: &mut StdRng,
    ) -> Result<(crate::node::RecTree, Vec<DTLEvent>), RustreeError> {
        simulate_dtl(species_tree, config, 1, require_extant, rng)?.single()
    }

    /// Structural invariants every simulated gene tree must satisfy.
    ///
    /// * A childless gene node is terminal: the copy either reached the present
    ///   (`Leaf`) or died (`Loss`). Nothing else checks this -- `RecTree::try_new`
    ///   only validates vector lengths and index bounds.
    /// * An internal gene node has exactly two children and a non-terminal event.
    /// * Every internal event adds two nodes to the single root, so
    ///   `losses + leaves == speciations + duplications + transfers + 1`.
    fn assert_gene_tree_invariants(rec_tree: &crate::node::RecTree) {
        use crate::node::Event;

        for (idx, node) in rec_tree.gene_tree.nodes.iter().enumerate() {
            let event = &rec_tree.event_mapping[idx];
            if node.left_child.is_none() && node.right_child.is_none() {
                assert!(
                    matches!(event, Event::Leaf | Event::Loss),
                    "childless gene node {idx} has non-terminal event {event:?}"
                );
            } else {
                assert!(
                    node.left_child.is_some() && node.right_child.is_some(),
                    "internal gene node {idx} has only one child"
                );
                assert!(
                    !matches!(event, Event::Leaf | Event::Loss),
                    "internal gene node {idx} has terminal event {event:?}"
                );
            }
        }

        let (s, d, t, l, leaves) = count_events(rec_tree);
        assert_eq!(
            l + leaves,
            s + d + t + 1,
            "terminal nodes ({l} losses + {leaves} leaves) must equal \
             internal nodes ({s} S + {d} D + {t} T) + 1"
        );
        assert_eq!(rec_tree.gene_tree.nodes.len(), s + d + t + l + leaves);
    }

    /// A transfer always crosses species: a lineage cannot transfer to itself.
    fn assert_donor_and_recipient_differ(events: &[DTLEvent]) {
        for event in events {
            if let DTLEvent::Transfer {
                from_species,
                to_species,
                ..
            } = event
            {
                assert_ne!(
                    from_species, to_species,
                    "transfer donor and recipient must differ"
                );
            }
        }
    }

    /// Count transfers leaving A or B after the AB split, split by whether the
    /// recipient was the sibling (close, LCA depth 1) or C (distant, LCA depth 0).
    ///
    /// Only meaningful on `((A:1,B:1)AB:1,C:2)root:0;`.
    fn sibling_vs_distant_transfers(
        species_tree: &crate::node::FlatTree,
        transfer_alpha: Option<f64>,
        seed: u64,
    ) -> (usize, usize) {
        let index = |name: &str| {
            species_tree
                .nodes
                .iter()
                .position(|node| node.name == name)
                .unwrap()
        };
        let (a, b, c) = (index("A"), index("B"), index("C"));

        let config = DTLConfig::per_gene(0.0, 0.5, 0.0)
            .unwrap()
            .with_transfer_alpha(transfer_alpha);
        let mut rng = StdRng::seed_from_u64(seed);
        let (_, all_events) = simulate_dtl(species_tree, &config, 300, false, &mut rng)
            .unwrap()
            .collect_all()
            .unwrap();

        let mut sibling = 0;
        let mut distant = 0;
        for events in &all_events {
            for event in events {
                if let DTLEvent::Transfer {
                    from_species,
                    to_species,
                    ..
                } = event
                {
                    match (*from_species, *to_species) {
                        (from, to) if from == a && to == b => sibling += 1,
                        (from, to) if from == b && to == a => sibling += 1,
                        (from, to) if (from == a || from == b) && to == c => distant += 1,
                        _ => {}
                    }
                }
            }
        }
        (sibling, distant)
    }

    fn zero_branch_rates_with_origin(
        species_tree: &crate::node::FlatTree,
        origin_species: usize,
    ) -> BranchDTLRates {
        let n = species_tree.nodes.len();
        let mut origination_probability = vec![0.0; n];
        origination_probability[origin_species] = 1.0;
        BranchDTLRates::new(
            vec![0.0; n],
            vec![0.0; n],
            vec![0.0; n],
            origination_probability,
        )
        .unwrap()
    }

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

    #[test]
    fn test_branch_dtl_origin_can_be_non_root() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();
        let origin_species = species_tree
            .nodes
            .iter()
            .position(|node| node.name == "AB")
            .unwrap();

        let branch_rates = zero_branch_rates_with_origin(&species_tree, origin_species);
        let mut rng = StdRng::seed_from_u64(42);
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene_branch_rates(branch_rates).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let extant_leaf_species: std::collections::BTreeSet<_> = rec_tree
            .gene_tree
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(idx, node)| {
                if node.left_child.is_none()
                    && node.right_child.is_none()
                    && rec_tree.event_mapping[idx] == crate::node::Event::Leaf
                {
                    rec_tree.node_mapping[idx]
                        .map(|sp| rec_tree.species_tree.nodes[sp].name.clone())
                } else {
                    None
                }
            })
            .collect();

        assert_eq!(
            extant_leaf_species,
            ["A".to_string(), "B".to_string()].into_iter().collect()
        );
    }

    #[test]
    fn test_branch_dtl_rates_on_unoccupied_branches_do_not_fire() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();
        let origin_species = species_tree
            .nodes
            .iter()
            .position(|node| node.name == "AB")
            .unwrap();
        let c_species = species_tree
            .nodes
            .iter()
            .position(|node| node.name == "C")
            .unwrap();

        let n = species_tree.nodes.len();
        let mut lambda_l = vec![0.0; n];
        lambda_l[c_species] = 1_000.0;
        let mut origination_probability = vec![0.0; n];
        origination_probability[origin_species] = 1.0;
        let branch_rates = BranchDTLRates::new(
            vec![0.0; n],
            vec![0.0; n],
            lambda_l,
            origination_probability,
        )
        .unwrap();

        let mut rng = StdRng::seed_from_u64(42);
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene_branch_rates(branch_rates).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        assert_eq!(count_extant_genes(&rec_tree), 2);
    }

    #[test]
    fn test_dtl_pure_speciation() {
        // Simple species tree: ((A:1,B:1)AB:1,C:2)root:0;
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(42);

        // With zero D/T/L rates, should get pure speciation
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(0.0, 0.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Events: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );
        println!("Total event count: {}", events.len());

        // Should have 3 extant genes (one per species leaf)
        let extant = count_extant_genes(&rec_tree);
        assert_eq!(extant, 3, "Should have 3 extant genes with no D/T/L");
    }

    #[test]
    fn test_dtl_with_duplication() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(123);

        // High duplication rate
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(2.0, 0.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Events with duplication: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );

        // Should have duplications
        assert!(
            d > 0 || leaves >= 3,
            "Should have duplications or at least 3 leaves"
        );
    }

    #[test]
    fn test_dtl_with_loss() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(999);

        // High loss rate
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(0.0, 0.0, 5.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (_s, d, t, l, leaves) = count_events(&rec_tree);
        assert_gene_tree_invariants(&rec_tree);

        // Only the loss rate is non-zero, so no other DTL event can fire.
        assert_eq!(d, 0, "lambda_d = 0 must produce no duplications");
        assert_eq!(t, 0, "lambda_t = 0 must produce no transfers");
        assert!(l > 0, "lambda_l = 5.0 over depth 2 must produce losses");

        // Every species in this tree is extant, so gene leaves are extant genes.
        assert_eq!(count_extant_genes(&rec_tree), leaves);
        // Without duplication or transfer a species holds at most one copy.
        assert!(
            leaves <= 3,
            "expected at most one copy per species, got {leaves}"
        );
    }

    #[test]
    fn test_dtl_xml_export() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(42);

        // With mixed events
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(1.0, 0.5, 0.5).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        // Save events to CSV in a temp directory
        let tmp = tempfile::tempdir().unwrap();
        let csv_path = tmp.path().join("test_dtl_events.csv");
        save_events_to_csv(
            &events,
            &species_tree,
            &rec_tree.gene_tree,
            csv_path.to_str().unwrap(),
        )
        .expect("Failed to write events CSV");

        // Generate XML
        let xml = rec_tree.to_xml();

        // Verify XML has required sections
        assert!(xml.contains("<recPhylo"));
        assert!(xml.contains("<spTree>"));
        assert!(xml.contains("<recGeneTree>"));
        assert!(xml.contains("<branchLength>"));
    }

    #[test]
    fn test_dtl_with_transfer() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(456);

        // High transfer rate (uniform)
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(0.0, 2.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        assert_gene_tree_invariants(&rec_tree);

        assert_eq!(d, 0, "lambda_d = 0 must produce no duplications");
        assert_eq!(l, 0, "lambda_l = 0 must produce no losses");
        assert!(t > 0, "lambda_t = 2.0 must produce transfers");
        // Additive transfers only ever add copies, so nothing is ever lost.
        assert_eq!(count_extant_genes(&rec_tree), leaves);
        assert!(
            leaves > 3,
            "transfers should leave more copies than species"
        );

        // The event log and the reconciliation must agree.
        assert_eq!(events.len(), s + d + t + l + leaves);
        assert_donor_and_recipient_differ(&events);
    }

    #[test]
    fn test_dtl_assortative_transfer() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(456);

        // High transfer rate with assortative selection (alpha=1.0)
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(0.0, 2.0, 0.0)
                .unwrap()
                .with_transfer_alpha(Some(1.0)),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        assert_gene_tree_invariants(&rec_tree);
        assert_eq!(d, 0);
        assert_eq!(l, 0);
        assert!(t > 0, "lambda_t = 2.0 must produce transfers");
        assert_eq!(events.len(), s + d + t + l + leaves);
        assert_donor_and_recipient_differ(&events);

        // Verify LCA computation works
        let lca_depths = species_tree
            .precompute_lca_depths()
            .expect("Failed to precompute LCA depths");
        assert!(!lca_depths.is_empty(), "LCA depths should be computed");

        // A large alpha must actually bias recipients towards close relatives.
        // After the AB split, a donor in A can reach its sibling B (LCA depth 1)
        // or the distant C (LCA depth 0), so B should dominate.
        let (sibling, distant) = sibling_vs_distant_transfers(&species_tree, Some(5.0), 4242);
        assert!(
            sibling > 100 && sibling > 10 * distant,
            "alpha = 5.0 should strongly prefer the sibling: {sibling} sibling vs {distant} distant"
        );

        // Without alpha the same two candidates are equally likely.
        let (uniform_sibling, uniform_distant) =
            sibling_vs_distant_transfers(&species_tree, None, 4242);
        assert!(
            uniform_sibling * 2 > uniform_distant && uniform_distant * 2 > uniform_sibling,
            "uniform selection should be roughly balanced: \
             {uniform_sibling} sibling vs {uniform_distant} distant"
        );
        assert!(
            uniform_distant > 10 * distant.max(1),
            "the assortative run should show far fewer distant transfers than the \
             uniform run: {distant} vs {uniform_distant}"
        );
    }

    // Tests for per-species (Zombi-style) simulation

    #[test]
    fn test_per_species_pure_speciation() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(42);

        // With zero D/T/L rates, should get pure speciation
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(0.0, 0.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Per-species pure speciation: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );
        println!("Total event count: {}", events.len());

        // Should have 3 extant genes (one per species leaf)
        let extant = count_extant_genes(&rec_tree);
        assert_eq!(extant, 3, "Should have 3 extant genes with no D/T/L");
    }

    #[test]
    fn test_per_species_with_duplication() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(123);

        // High duplication rate
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(2.0, 0.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Per-species with duplication: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );

        // Should have duplications or at least the original 3 leaves
        assert!(
            d > 0 || leaves >= 3,
            "Should have duplications or at least 3 leaves"
        );
    }

    #[test]
    fn test_per_species_with_transfer() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(456);

        // High transfer rate (uniform)
        let (rec_tree, events) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(0.0, 2.0, 0.0).unwrap(),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        assert_gene_tree_invariants(&rec_tree);

        assert_eq!(d, 0, "lambda_d = 0 must produce no duplications");
        assert_eq!(l, 0, "lambda_l = 0 must produce no losses");
        assert!(t > 0, "lambda_t = 2.0 must produce transfers");
        assert_eq!(count_extant_genes(&rec_tree), leaves);
        assert_eq!(events.len(), s + d + t + l + leaves);
        assert_donor_and_recipient_differ(&events);
    }

    #[test]
    fn test_per_species_compare_event_counts() {
        // Compare per-gene-copy vs per-species models with same rates
        // Per-species should have fewer events on average when there are many gene copies
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut total_per_gene = 0;
        let mut total_per_species = 0;

        for seed in 0..10 {
            let mut rng1 = StdRng::seed_from_u64(seed);
            let mut rng2 = StdRng::seed_from_u64(seed);

            let (rec1, _) = simulate_one(
                &species_tree,
                &DTLConfig::per_gene(1.0, 0.5, 0.5).unwrap(),
                false,
                &mut rng1,
            )
            .unwrap();
            let (rec2, _) = simulate_one(
                &species_tree,
                &DTLConfig::per_species(1.0, 0.5, 0.5).unwrap(),
                false,
                &mut rng2,
            )
            .unwrap();

            let (_, d1, t1, l1, _) = count_events(&rec1);
            let (_, d2, t2, l2, _) = count_events(&rec2);

            total_per_gene += d1 + t1 + l1;
            total_per_species += d2 + t2 + l2;
        }

        // The two models differ in how the total rate scales: per-gene multiplies
        // the rate by the number of gene copies, per-species by the number of
        // alive species (3 leaves here). Once duplications and transfers push the
        // copy count above the species count -- which these rates do quickly --
        // the per-gene model fires strictly more DTL events. Aggregated over 10
        // seeds the gap is large and not seed-sensitive.
        assert!(total_per_gene > 0 && total_per_species > 0);
        assert!(
            total_per_species * 2 < total_per_gene,
            "per-species ({total_per_species}) should fire far fewer DTL events \
             than per-gene ({total_per_gene}) at identical rates"
        );
    }

    #[test]
    fn test_per_species_require_extant() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(999);

        // High loss rate, but require extant genes
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(0.0, 0.0, 5.0).unwrap(),
            true,
            &mut rng,
        )
        .unwrap();

        let extant = count_extant_genes(&rec_tree);
        assert!(
            extant > 0,
            "Should have at least one extant gene when require_extant=true"
        );
        println!(
            "Per-species with high loss (require_extant=true): {} extant genes",
            extant
        );
    }

    // Tests for replacement transfers

    #[test]
    fn test_replacement_transfer_per_species() {
        let newick = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(42);

        // High duplication + transfer rates with 100% replacement
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(1.0, 2.0, 0.0)
                .unwrap()
                .with_replacement_transfer(Some(1.0)),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Replacement per-species: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );

        // With replacement transfers, we should see loss events from replacements
        assert!(t > 0, "Should have transfers");
        assert!(l > 0, "Replacement transfers should cause loss events");
    }

    #[test]
    fn test_replacement_transfer_per_gene() {
        let newick = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        let mut rng = StdRng::seed_from_u64(42);

        // High duplication + transfer rates with 100% replacement
        let (rec_tree, _events) = simulate_one(
            &species_tree,
            &DTLConfig::per_gene(1.0, 2.0, 0.0)
                .unwrap()
                .with_replacement_transfer(Some(1.0)),
            false,
            &mut rng,
        )
        .unwrap();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        println!(
            "Replacement per-gene: S={}, D={}, T={}, L={}, Leaves={}",
            s, d, t, l, leaves
        );

        // With replacement transfers, we should see both transfer and loss events
        assert!(t > 0, "Should have transfers");
        assert!(l > 0, "Replacement transfers should cause loss events");
    }

    #[test]
    fn test_replacement_none_backward_compatible() {
        let newick = "((A:1,B:1)AB:1,C:2)root:0;";
        let mut species_tree = parse_tree(newick);
        species_tree.assign_depths();

        // None vs Some(0.0) should produce identical results
        let mut rng1 = StdRng::seed_from_u64(42);
        let mut rng2 = StdRng::seed_from_u64(42);

        let (rec1, _) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(1.0, 1.0, 0.5).unwrap(),
            false,
            &mut rng1,
        )
        .unwrap();
        let (rec2, _) = simulate_one(
            &species_tree,
            &DTLConfig::per_species(1.0, 1.0, 0.5)
                .unwrap()
                .with_replacement_transfer(Some(0.0)),
            false,
            &mut rng2,
        )
        .unwrap();

        let events1 = count_events(&rec1);
        let events2 = count_events(&rec2);
        assert_eq!(
            events1, events2,
            "None and Some(0.0) should produce identical results"
        );
    }
}
