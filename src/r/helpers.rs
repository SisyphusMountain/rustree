// Internal helper functions (not exported to R)

/// Helper: parse a Newick string into a FlatTree with depths assigned.
fn parse_newick_to_flattree(newick: &str) -> Result<FlatTree> {
    use crate::newick::parse_newick;

    let mut nodes = parse_newick(newick)
        .map_err(|e| format!("Failed to parse Newick: {}", e))?;
    let mut root = nodes.pop()
        .ok_or("No tree found in Newick string")?;
    root.zero_root_length();
    root.assign_depths(0.0);
    let mut tree = root.to_flat_tree();
    tree.assign_depths();
    Ok(tree)
}

/// Helper: create an StdRng from an optional R seed value.
fn make_rng(seed: &Robj) -> Result<StdRng> {
    if seed.is_null() || seed.is_na() {
        Ok(StdRng::from_entropy())
    } else {
        match seed.as_integer() {
            Some(s) => Ok(StdRng::seed_from_u64(s as u64)),
            None => Err("seed must be an integer".into()),
        }
    }
}

/// Helper: extract optional transfer_alpha from an Robj.
fn extract_alpha(transfer_alpha: &Robj) -> Result<Option<f64>> {
    if transfer_alpha.is_null() || transfer_alpha.is_na() {
        Ok(None)
    } else {
        Ok(Some(transfer_alpha.as_real().ok_or("transfer_alpha must be a number")?))
    }
}

/// Helper: extract optional replacement_transfer from an Robj.
fn extract_replacement(replacement_transfer: &Robj) -> Result<Option<f64>> {
    if replacement_transfer.is_null() || replacement_transfer.is_na() {
        Ok(None)
    } else {
        Ok(Some(replacement_transfer.as_real().ok_or("replacement_transfer must be a number")?))
    }
}

/// Helper: create branch-specific DTL rates from full numeric vectors.
fn make_branch_rates(
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
) -> Result<crate::dtl::BranchDTLRates> {
    crate::dtl::BranchDTLRates::new(
        lambda_d,
        lambda_t,
        lambda_l,
        origination_probability,
    )
    .map_err(|e| Error::Other(e.to_string()))
}

/// Which rate model a DTL call selected.
///
/// The choice is driven entirely by `origination_probability`: leaving it
/// `NULL` (the default) selects `Uniform`, supplying it selects `PerBranch`.
enum RDtlRates {
    /// One rate for the whole tree; each rate argument is a single number.
    Uniform {
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
    },
    /// One rate per species-tree node; each rate argument is a full vector.
    PerBranch(crate::dtl::BranchDTLRates),
}

/// The argument bundle shared by every R DTL entry point.
///
/// Building this performs all rate validation, so the entry points themselves
/// only have to pick an output format.
struct RDtlRequest {
    rates: RDtlRates,
    alpha: Option<f64>,
    repl: Option<f64>,
    require_extant: bool,
}

impl RDtlRequest {
    /// Validate and bundle the rate arguments common to every DTL entry point.
    ///
    /// `origination_probability` is the switch between the uniform-rate and the
    /// per-branch-rate model; see [`RDtlRates`].
    fn new(
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: &Robj,
        transfer_alpha: &Robj,
        replacement_transfer: &Robj,
        require_extant: bool,
    ) -> Result<Self> {
        let rates = if origination_probability.is_null() || origination_probability.is_na() {
            let lambda_d = single_rate("lambda_d", &lambda_d)?;
            let lambda_t = single_rate("lambda_t", &lambda_t)?;
            let lambda_l = single_rate("lambda_l", &lambda_l)?;
            crate::bindings_common::validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
            RDtlRates::Uniform {
                lambda_d,
                lambda_t,
                lambda_l,
            }
        } else {
            let origination = origination_probability
                .as_real_vector()
                .ok_or("origination_probability must be a numeric vector")?;
            RDtlRates::PerBranch(make_branch_rates(
                lambda_d,
                lambda_t,
                lambda_l,
                origination,
            )?)
        };

        Ok(Self {
            rates,
            alpha: extract_alpha(transfer_alpha)?,
            repl: extract_replacement(replacement_transfer)?,
            require_extant,
        })
    }

    /// Simulate a single gene tree.
    fn simulate_one(
        &self,
        species_tree: &FlatTree,
        per_species: bool,
        rng: &mut StdRng,
    ) -> Result<(RecTree, Vec<crate::dtl::DTLEvent>)> {
        let origin_species = species_tree.root;
        match (&self.rates, per_species) {
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                false,
            ) => simulate_dtl(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                self.require_extant,
                rng,
            ),
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                true,
            ) => simulate_dtl_per_species(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                self.require_extant,
                rng,
            ),
            (RDtlRates::PerBranch(branch_rates), false) => {
                crate::dtl::simulate_dtl_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    self.require_extant,
                    rng,
                )
            }
            (RDtlRates::PerBranch(branch_rates), true) => {
                crate::dtl::simulate_dtl_per_species_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    self.require_extant,
                    rng,
                )
            }
        }
        .map_err(|e| Error::Other(e.to_string()))
    }

    /// Simulate `n` gene trees, sharing pre-computed data across the batch.
    #[allow(clippy::type_complexity)]
    fn simulate_many(
        &self,
        species_tree: &FlatTree,
        per_species: bool,
        n: usize,
        rng: &mut StdRng,
    ) -> Result<(Vec<RecTree>, Vec<Vec<crate::dtl::DTLEvent>>)> {
        let origin_species = species_tree.root;
        match (&self.rates, per_species) {
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                false,
            ) => simulate_dtl_batch(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                n,
                self.require_extant,
                rng,
            ),
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                true,
            ) => simulate_dtl_per_species_batch(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                n,
                self.require_extant,
                rng,
            ),
            (RDtlRates::PerBranch(branch_rates), false) => {
                crate::dtl::simulate_dtl_batch_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    n,
                    self.require_extant,
                    rng,
                )
            }
            (RDtlRates::PerBranch(branch_rates), true) => {
                crate::dtl::simulate_dtl_per_species_batch_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    n,
                    self.require_extant,
                    rng,
                )
            }
        }
        .map_err(|e| Error::Other(e.to_string()))
    }

    /// Build a lazy iterator that yields `n` gene trees one at a time.
    fn stream<'a>(
        &self,
        species_tree: &FlatTree,
        per_species: bool,
        n: usize,
        rng: &'a mut StdRng,
    ) -> Result<crate::dtl::DtlSimIter<'a, StdRng>> {
        let origin_species = species_tree.root;
        match (&self.rates, per_species) {
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                false,
            ) => simulate_dtl_iter(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                n,
                self.require_extant,
                rng,
            ),
            (
                RDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                },
                true,
            ) => simulate_dtl_per_species_iter(
                species_tree,
                origin_species,
                *lambda_d,
                *lambda_t,
                *lambda_l,
                self.alpha,
                self.repl,
                n,
                self.require_extant,
                rng,
            ),
            (RDtlRates::PerBranch(branch_rates), false) => {
                crate::dtl::simulate_dtl_iter_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    n,
                    self.require_extant,
                    rng,
                )
            }
            (RDtlRates::PerBranch(branch_rates), true) => {
                crate::dtl::simulate_dtl_per_species_iter_with_branch_rates(
                    species_tree,
                    branch_rates.clone(),
                    self.alpha,
                    self.repl,
                    n,
                    self.require_extant,
                    rng,
                )
            }
        }
        .map_err(|e| Error::Other(e.to_string()))
    }
}

/// Helper: unwrap a length-1 numeric argument used as a whole-tree rate.
fn single_rate(name: &str, values: &[f64]) -> Result<f64> {
    match values {
        [value] => Ok(*value),
        _ => Err(format!(
            "{} must be a single number ({} values supplied); \
             pass origination_probability to use per-branch rate vectors",
            name,
            values.len()
        )
        .into()),
    }
}

/// Helper: render one simulated gene tree as the R list the bindings return.
fn gene_tree_to_rlist(
    species_tree: &FlatTree,
    rec_tree: &RecTree,
    events: &[crate::dtl::DTLEvent],
) -> Result<List> {
    let gt_list = rectree_to_rlist(
        species_tree,
        &rec_tree.gene_tree,
        &rec_tree.node_mapping,
        &rec_tree.event_mapping,
    )?;
    gt_list.set_attrib("dtl_events", dtl_events_to_rlist(events, species_tree))?;
    Ok(gt_list)
}

/// Helper: render a batch of simulated gene trees as a list of R lists.
fn gene_trees_to_rlist(
    species_tree: &FlatTree,
    rec_trees: &[RecTree],
    all_events: &[Vec<crate::dtl::DTLEvent>],
) -> Result<List> {
    let gene_tree_lists: Vec<List> = rec_trees
        .iter()
        .zip(all_events.iter())
        .map(|(rec_tree, events)| gene_tree_to_rlist(species_tree, rec_tree, events))
        .collect::<Result<Vec<List>>>()?;
    Ok(List::from_values(gene_tree_lists))
}
