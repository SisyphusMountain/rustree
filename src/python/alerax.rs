//! ALERax reconciliation Python bindings.

use pyo3::exceptions::{PyUserWarning, PyValueError};
use pyo3::prelude::*;
use std::collections::HashMap;
use std::ffi::CString;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::forest::PyGeneForest;
use super::{
    parse_species_tree, PyEventCounts, PyGeneTree, PyReconciliationStatistics, PySpeciesTree,
};
use crate::alerax::{
    AleRaxFamilyResult, AleRaxForestResult, AleRaxReconciliationOptions, EventCounts, ModelType,
    ReconciliationStatistics,
};
use crate::node::gene_forest::GeneForest;
use crate::node::FlatTree;

/// Result of ALERax reconciliation for a gene family.
///
/// Contains all reconciliation samples, estimated evolutionary rates,
/// log-likelihood, and summary statistics.
#[pyclass]
#[derive(Clone)]
pub struct PyAleRaxResult {
    /// All reconciliation samples (typically 100)
    #[pyo3(get)]
    pub(crate) gene_trees: Vec<PyGeneTree>,

    /// Estimated duplication rate
    #[pyo3(get)]
    pub(crate) duplication_rate: f64,

    /// Estimated loss rate
    #[pyo3(get)]
    pub(crate) loss_rate: f64,

    /// Estimated transfer rate
    #[pyo3(get)]
    pub(crate) transfer_rate: f64,

    /// Log-likelihood of the reconciliation
    #[pyo3(get)]
    pub(crate) likelihood: f64,

    /// Summary statistics across all reconciliation samples
    #[pyo3(get)]
    pub(crate) statistics: PyReconciliationStatistics,
}

#[pymethods]
impl PyAleRaxResult {
    /// Get a summary string of the reconciliation result.
    fn __repr__(&self) -> String {
        format!(
            "PyAleRaxResult(samples={}, D={:.4}, L={:.4}, T={:.4}, logL={:.2})",
            self.gene_trees.len(),
            self.duplication_rate,
            self.loss_rate,
            self.transfer_rate,
            self.likelihood
        )
    }
}

impl PyAleRaxResult {
    pub(crate) fn from_rust(result: AleRaxFamilyResult) -> Self {
        PyAleRaxResult {
            gene_trees: result
                .reconciled_trees
                .into_iter()
                .map(|rec_tree| PyGeneTree { rec_tree })
                .collect(),
            duplication_rate: result.duplication_rate,
            loss_rate: result.loss_rate,
            transfer_rate: result.transfer_rate,
            likelihood: result.likelihood,
            statistics: result.statistics.into(),
        }
    }
}

impl From<EventCounts> for PyEventCounts {
    fn from(counts: EventCounts) -> Self {
        PyEventCounts {
            speciations: counts.speciations,
            speciation_losses: counts.speciation_losses,
            duplications: counts.duplications,
            duplication_losses: counts.duplication_losses,
            transfers: counts.transfers,
            transfer_losses: counts.transfer_losses,
            losses: counts.losses,
            leaves: counts.leaves,
        }
    }
}

impl From<ReconciliationStatistics> for PyReconciliationStatistics {
    fn from(statistics: ReconciliationStatistics) -> Self {
        PyReconciliationStatistics {
            mean_event_counts: statistics.mean_event_counts.into(),
            mean_transfers: statistics.mean_transfers,
            events_per_species: statistics
                .events_per_species
                .into_iter()
                .map(|(species, counts)| (species, counts.into()))
                .collect(),
        }
    }
}

pub(super) fn parse_model_type(model: &str) -> PyResult<ModelType> {
    match model.to_uppercase().as_str() {
        "PER-FAMILY" | "PER_FAMILY" => Ok(ModelType::PerFamily),
        "GLOBAL" => Ok(ModelType::Global),
        _ => Err(PyValueError::new_err(format!(
            "Invalid model type '{model}'. Must be 'PER-FAMILY' or 'GLOBAL'"
        ))),
    }
}

fn read_newick_or_path(value: String, description: &str) -> PyResult<String> {
    if !Path::new(&value).exists() {
        return Ok(value);
    }
    fs::read_to_string(&value).map_err(|e| {
        PyValueError::new_err(format!("Failed to read {description} file '{value}': {e}"))
    })
}

fn parse_species_tree_input(py: Python<'_>, value: &PyObject) -> PyResult<PySpeciesTree> {
    value.extract::<PySpeciesTree>(py).or_else(|_| {
        let source = value.extract::<String>(py)?;
        let newick = read_newick_or_path(source, "species tree")?;
        parse_species_tree(&newick)
    })
}

fn gene_tree_newick(tree: &PyGeneTree) -> PyResult<String> {
    tree.rec_tree
        .gene_tree
        .to_newick_record()
        .map_err(|e| PyValueError::new_err(format!("Failed to serialize gene tree: {e}")))
}

pub(super) fn forest_gene_tree_inputs(forest: &GeneForest) -> PyResult<Vec<(String, String)>> {
    forest
        .gene_trees
        .iter()
        .enumerate()
        .map(|(index, rec_tree)| {
            rec_tree
                .gene_tree
                .to_newick_record()
                .map(|newick| (format!("family_{index}"), newick))
                .map_err(|e| PyValueError::new_err(format!("Failed to serialize gene tree: {e}")))
        })
        .collect()
}

pub(super) fn execute_reconciliation(
    py: Python<'_>,
    species_tree: Arc<FlatTree>,
    gene_trees: Vec<(String, String)>,
    options: AleRaxReconciliationOptions,
) -> PyResult<AleRaxForestResult> {
    py.allow_threads(move || {
        crate::alerax::reconcile_gene_trees(&species_tree, gene_trees, options)
    })
    .map_err(|e| PyValueError::new_err(format!("ALERax reconciliation failed: {e}")))
}

fn parse_gene_tree_inputs(py: Python<'_>, value: &PyObject) -> PyResult<Vec<(String, String)>> {
    if let Ok(tree) = value.extract::<PyGeneTree>(py) {
        return Ok(vec![("family_0".to_string(), gene_tree_newick(&tree)?)]);
    }
    if let Ok(trees) = value.extract::<Vec<PyGeneTree>>(py) {
        return trees
            .iter()
            .enumerate()
            .map(|(index, tree)| Ok((format!("family_{index}"), gene_tree_newick(tree)?)))
            .collect();
    }
    if let Ok(forest) = value.extract::<PyGeneForest>(py) {
        return forest_gene_tree_inputs(&forest.forest);
    }
    if let Ok(named) = value.extract::<HashMap<String, String>>(py) {
        return named
            .into_iter()
            .map(|(name, source)| Ok((name, read_newick_or_path(source, "gene tree")?)))
            .collect();
    }
    if let Ok(sources) = value.extract::<Vec<String>>(py) {
        return sources
            .into_iter()
            .enumerate()
            .map(|(index, source)| {
                let path = PathBuf::from(&source);
                let name = if path.exists() {
                    path.file_stem()
                        .and_then(|stem| stem.to_str())
                        .map(str::to_owned)
                        .unwrap_or_else(|| format!("family_{index}"))
                } else {
                    format!("family_{index}")
                };
                Ok((name, read_newick_or_path(source, "gene tree")?))
            })
            .collect();
    }
    if let Ok(source) = value.extract::<String>(py) {
        let path = PathBuf::from(&source);
        let name = if path.exists() {
            path.file_stem()
                .and_then(|stem| stem.to_str())
                .unwrap_or("family_0")
                .to_string()
        } else {
            "family_0".to_string()
        };
        return Ok(vec![(name, read_newick_or_path(source, "gene tree")?)]);
    }

    Err(PyValueError::new_err(
        "gene_trees must be a PyGeneTree, PyGeneForest, list of PyGeneTree, \
         Newick string, file path, list of strings/paths, or dict mapping names to strings/paths",
    ))
}

fn warn_skipped_families(
    py: Python,
    skipped_families: &[crate::alerax::SkippedAleRaxFamily],
) -> PyResult<()> {
    if skipped_families.is_empty() {
        return Ok(());
    }

    let skipped = skipped_families
        .iter()
        .map(|family| {
            format!(
                "{} (leaves={}, species={})",
                family.family_name, family.leaf_count, family.species_count
            )
        })
        .collect::<Vec<_>>()
        .join(", ");
    let message = CString::new(format!(
        "Skipping {} gene families that do not meet ALERax minimum size requirements: {}",
        skipped_families.len(),
        skipped
    ))
    .map_err(|e| PyValueError::new_err(format!("Failed to create warning message: {}", e)))?;

    let warning = py.get_type::<PyUserWarning>();
    pyo3::PyErr::warn(py, &warning, &message, 1)
}

/// Reconcile gene trees with species tree using ALERax.
///
/// Calls the external ALERax tool to perform phylogenetic reconciliation,
/// inferring duplication, transfer, and loss events. Returns reconciliation
/// samples that can be analyzed, visualized, and exported.
///
/// # Arguments
/// * `species_tree` - Species tree as PySpeciesTree, Newick string, or file path
/// * `gene_trees` - Gene trees as:
///   - Single Newick string or file path (creates "family_0")
///   - List of Newick strings/paths (creates "family_0", "family_1", ...)
///   - Dict mapping family names to Newick strings/paths
/// * `output_dir` - Optional output directory (default: temporary directory)
/// * `num_samples` - Number of reconciliation samples per family (default: 100)
/// * `model` - Model parametrization: "PER-FAMILY" or "GLOBAL" (default: "PER-FAMILY")
/// * `seed` - Random seed for reproducibility (default: None)
/// * `keep_output` - Whether to preserve ALERax output files (default: False)
/// * `alerax_path` - Path to alerax executable (default: "alerax")
///
/// # Returns
/// Dictionary mapping successfully reconciled family names to PyAleRaxResult
/// objects. Families below ALERax's minimum size are skipped with a warning.
///
/// # Example
/// ```python
/// import rustree
///
/// species_tree = rustree.parse_species_tree("species.nwk")
/// results = rustree.reconcile_with_alerax(species_tree, "gene.nwk", seed=42)
///
/// result = results["family_0"]
/// print(f"D={result.duplication_rate}, T={result.transfer_rate}")
///
/// # Access reconciliation samples
/// best_tree = result.gene_trees[0]
/// best_tree.to_svg("reconciled.svg")
/// ```
#[pyfunction]
#[pyo3(signature = (species_tree, gene_trees, output_dir=None, num_samples=100, model="PER-FAMILY".to_string(), gene_tree_rooting=None, seed=None, keep_output=false, alerax_path="alerax".to_string()))]
#[allow(clippy::too_many_arguments)]
pub fn reconcile_with_alerax(
    py: Python,
    species_tree: PyObject,
    gene_trees: PyObject,
    output_dir: Option<String>,
    num_samples: usize,
    model: String,
    gene_tree_rooting: Option<String>,
    seed: Option<u64>,
    keep_output: bool,
    alerax_path: String,
) -> PyResult<HashMap<String, PyAleRaxResult>> {
    let model = parse_model_type(&model)?;
    let species_tree = parse_species_tree_input(py, &species_tree)?;
    let gene_trees = parse_gene_tree_inputs(py, &gene_trees)?;
    if gene_trees.is_empty() {
        return Err(PyValueError::new_err("No gene trees provided"));
    }
    let options = AleRaxReconciliationOptions {
        output_dir: output_dir.map(PathBuf::from),
        num_samples,
        model,
        gene_tree_rooting,
        seed,
        alerax_path,
        keep_output,
    };

    let result = execute_reconciliation(py, Arc::clone(&species_tree.tree), gene_trees, options)?;
    warn_skipped_families(py, &result.skipped_families)?;
    Ok(result
        .family_results
        .into_iter()
        .map(|(name, family)| (name, PyAleRaxResult::from_rust(family)))
        .collect())
}
