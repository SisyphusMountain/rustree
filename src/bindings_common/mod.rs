//! Shared validation and utility logic for Python and R bindings.

use rand::rngs::StdRng;
use rand::SeedableRng;

use crate::error::RustreeError;
use crate::metric_functions::DistanceType;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use crate::sampling::extract_induced_subtree;

/// Validate the arguments of a birth-death species tree simulation.
///
/// Both bindings used to repeat these four checks with wording that did not
/// match, so the same mistake produced a different message in Python and in R.
/// They now share this one. `simulate_bd_tree_bwd` re-checks the rates itself;
/// this exists to reject bad input at the call boundary with a clearer message.
/// `n` is taken as a signed count so that a negative value coming from R (where
/// the argument is an i32) is rejected here rather than wrapping to a huge
/// usize on the way in.
pub fn validate_bd_params(n: i64, lambda: f64, mu: f64) -> Result<(), RustreeError> {
    if n <= 0 {
        return Err(RustreeError::Validation(format!(
            "Number of species must be positive, got {n}"
        )));
    }
    if lambda <= 0.0 {
        return Err(RustreeError::Validation(format!(
            "Speciation rate must be positive, got {lambda}"
        )));
    }
    if mu < 0.0 {
        return Err(RustreeError::Validation(format!(
            "Extinction rate must be non-negative, got {mu}"
        )));
    }
    if lambda <= mu {
        return Err(RustreeError::Validation(format!(
            "Speciation rate ({lambda}) must be strictly greater than extinction rate ({mu})"
        )));
    }
    Ok(())
}

/// Validate that DTL rates are all non-negative.
pub fn validate_dtl_rates(lambda_d: f64, lambda_t: f64, lambda_l: f64) -> Result<(), RustreeError> {
    crate::dtl::DTLConfig::new(lambda_d, lambda_t, lambda_l, None, None).map(|_| ())
}

/// Validate that replacement_transfer probability is in [0.0, 1.0].
pub fn validate_replacement_transfer(
    replacement_transfer: Option<f64>,
) -> Result<(), RustreeError> {
    crate::dtl::DTLConfig::new(0.0, 0.0, 0.0, None, replacement_transfer).map(|_| ())
}

/// Parse a distance type string into a DistanceType enum.
pub fn parse_distance_type(distance_type: &str) -> Result<DistanceType, RustreeError> {
    match distance_type.to_lowercase().as_str() {
        "topological" | "topo" => Ok(DistanceType::Topological),
        "metric" | "branch" | "patristic" => Ok(DistanceType::Metric),
        _ => Err(RustreeError::Validation(format!(
            "Invalid distance_type '{}'. Use 'topological' or 'metric'.",
            distance_type
        ))),
    }
}

/// Extract the gene tree with only extant (Event::Leaf) leaves, stripping loss nodes.
pub fn extract_extant_gene_tree(rec_tree: &RecTree) -> Result<FlatTree, RustreeError> {
    let extant_indices: std::collections::HashSet<usize> = rec_tree
        .gene_tree
        .nodes
        .iter()
        .enumerate()
        .filter(|(i, n)| {
            n.left_child.is_none()
                && n.right_child.is_none()
                && rec_tree.event_mapping[*i] == Event::Leaf
        })
        .map(|(i, _)| i)
        .collect();

    if extant_indices.is_empty() {
        return Err(RustreeError::Tree("No extant leaves".to_string()));
    }

    let (tree, _) = extract_induced_subtree(&rec_tree.gene_tree, &extant_indices)
        .ok_or_else(|| RustreeError::Tree("Failed to extract extant subtree".to_string()))?;
    Ok(tree)
}

/// Check if a node is a leaf (no children).
pub fn is_leaf(node: &FlatNode) -> bool {
    node.left_child.is_none() && node.right_child.is_none()
}

/// Initialize an RNG from an optional seed.
pub fn init_rng(seed: Option<u64>) -> StdRng {
    match seed {
        Some(s) => StdRng::seed_from_u64(s),
        None => StdRng::from_entropy(),
    }
}
