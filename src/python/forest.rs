//! GeneForest and ALERax forest result Python bindings.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::collections::HashMap;
use std::sync::Arc;

use super::arrays::{Format, Source};
use super::shared_tree::SharedTree;
use crate::node::{FlatTree, GeneForest};

use super::alerax::PyAleRaxResult;
use super::{PyEventCounts, PyGeneTree, PyReconciliationStatistics, PySpeciesTree};

// ============================================================================
// GeneForest
// ============================================================================

/// A collection of gene trees associated with a single species tree.
///
/// PyGeneForest wraps a GeneForest and provides methods for:
/// - Pruning by species tree or species leaf names
/// - Reconciliation with ALERax
/// - Batch access to gene trees
///
/// # Example
/// ```python
/// import rustree
///
/// st = rustree.simulate_species_tree(n=20, lambda_=1.0, mu=0.5, seed=42)
/// gts = st.simulate_dtl_batch(n=5, lambda_d=0.5, lambda_t=0.2, lambda_l=0.3, seed=123)
/// forest = rustree.GeneForest(st, gts)
/// print(forest)  # GeneForest(species_leaves=20, gene_trees=5)
/// ```
#[pyclass(name = "GeneForest", from_py_object)]
#[derive(Clone)]
pub struct PyGeneForest {
    pub(crate) forest: Arc<GeneForest<SharedTree>>,
    /// Draw positions of the histories abandoned by `simulate_dtl_batch`'s `max_alive_copies`
    /// ceiling (not in the forest); empty for every other forest.
    pub(crate) abandoned_draws: Vec<usize>,
}

impl PyGeneForest {
    pub(crate) fn from_trees(
        species_tree: Arc<FlatTree>,
        gene_trees: Vec<SharedTree>,
        abandoned_draws: Vec<usize>,
    ) -> Self {
        let family_names = crate::node::gene_forest::default_family_names(gene_trees.len());
        Self {
            forest: Arc::new(GeneForest {
                species_tree,
                gene_trees,
                family_names,
            }),
            abandoned_draws,
        }
    }
}

impl From<GeneForest> for PyGeneForest {
    fn from(forest: GeneForest) -> Self {
        Self {
            forest: Arc::new(GeneForest {
                species_tree: forest.species_tree,
                gene_trees: forest
                    .gene_trees
                    .into_iter()
                    .map(SharedTree::from)
                    .collect(),
                family_names: forest.family_names,
            }),
            abandoned_draws: Vec::new(),
        }
    }
}

#[pymethods]
impl PyGeneForest {
    /// Create a new GeneForest from a species tree and list of gene trees.
    #[new]
    fn new(species_tree: &PySpeciesTree, gene_trees: Vec<PyGeneTree>) -> PyResult<Self> {
        let species_arc = Arc::clone(&species_tree.tree);
        let trees = gene_trees
            .into_iter()
            .map(|gt| {
                if Arc::ptr_eq(gt.rec_tree.species(), &species_arc) {
                    gt.rec_tree
                } else {
                    let mut tree = (*gt.rec_tree).clone();
                    tree.species_tree = Arc::clone(&species_arc);
                    tree.into()
                }
            })
            .collect();
        Ok(Self::from_trees(species_arc, trees, Vec::new()))
    }

    /// Draw positions (0-based) of the histories that `simulate_dtl_batch` abandoned because more
    /// than `max_alive_copies` gene copies were alive at once. They are not in the forest: the
    /// forest holds the other draws, in draw order. Empty for a forest made any other way.
    #[getter]
    fn abandoned_draws(&self) -> Vec<usize> {
        self.abandoned_draws.clone()
    }

    /// Number of gene trees in the forest.
    fn __len__(&self) -> usize {
        self.forest.len()
    }

    /// Get a gene tree by index.
    fn __getitem__(&self, idx: usize) -> PyResult<PyGeneTree> {
        self.forest
            .gene_trees
            .get(idx)
            .map(|rt| PyGeneTree {
                rec_tree: rt.clone(),
            })
            .ok_or_else(|| {
                PyValueError::new_err(format!(
                    "Index {} out of range (len={})",
                    idx,
                    self.forest.len()
                ))
            })
    }

    /// Get the species tree.
    #[getter]
    fn species_tree(&self) -> PySpeciesTree {
        PySpeciesTree::from_arc(Arc::clone(&self.forest.species_tree))
    }

    /// Export all trees as a dict of NumPy arrays. Node IDs and links are
    /// local to each family. Select columns by name or omit for numeric defaults.
    /// Use level="family" for one row per retained family with offsets and counts.
    #[pyo3(signature = (columns=None, *, level="node"))]
    fn to_numpy(
        &self,
        py: Python<'_>,
        columns: Option<Vec<String>>,
        level: &str,
    ) -> PyResult<Py<PyAny>> {
        Source::forest(self, level)?.export(py, columns, Format::Numpy)
    }

    /// Export the same columns and levels as `to_numpy` as a PyArrow Table with native nulls.
    #[pyo3(signature = (columns=None, *, level="node"))]
    fn to_arrow(
        &self,
        py: Python<'_>,
        columns: Option<Vec<String>>,
        level: &str,
    ) -> PyResult<Py<PyAny>> {
        Source::forest(self, level)?.export(py, columns, Format::Arrow)
    }

    /// Get all gene trees.
    #[getter]
    fn gene_trees(&self) -> Vec<PyGeneTree> {
        self.forest
            .gene_trees
            .iter()
            .map(|rt| PyGeneTree {
                rec_tree: rt.clone(),
            })
            .collect()
    }

    /// Per-gene-tree family names (preserved across sampling/pruning).
    #[getter]
    fn family_names(&self) -> Vec<String> {
        self.forest.family_names().to_vec()
    }

    /// Return a new forest with each gene tree pruned to extant leaves only.
    ///
    /// Keeps only gene tree leaves whose event is Leaf (i.e., extant genes).
    /// Gene trees with zero extant leaves are dropped.
    fn sample_extant(&self, py: Python<'_>) -> PyGeneForest {
        py.detach(|| {
            self.forest
                .sample_extant_with(|tree, species| tree.sample_extant_on(species, None))
                .into()
        })
    }

    /// Prune the forest to match a target species tree.
    ///
    /// The target species tree's leaves must be a subset of this forest's
    /// species tree leaves. Returns a new GeneForest with pruned trees.
    fn prune_to_species_tree(&self, target: &PySpeciesTree) -> PyResult<PyGeneForest> {
        let pruned = self
            .forest
            .prune_to_species_tree(&target.tree)
            .map_err(|e| PyValueError::new_err(format!("Failed to prune: {}", e)))?;
        Ok(pruned.into())
    }

    /// Sample leaves and filter all trees accordingly.
    ///
    /// # Arguments
    /// * `names` - List of species leaf names to keep
    fn sample_leaves(&self, names: Vec<String>) -> PyResult<PyGeneForest> {
        let sampled = self
            .forest
            .sample_leaves(&names)
            .map_err(|e| PyValueError::new_err(format!("Failed to sample: {}", e)))?;
        Ok(sampled.into())
    }

    /// Reconcile the gene forest with ALERax.
    ///
    /// Runs ALERax on all gene trees, parses all results, and auto-renames
    /// species tree nodes back to their original names.
    ///
    /// # Arguments
    /// * `output_dir` - Optional output directory (default: temp directory)
    /// * `num_samples` - Number of reconciliation samples per family (default: 100)
    /// * `model` - Model parametrization: "PER-FAMILY" or "GLOBAL" (default: "PER-FAMILY")
    /// * `seed` - Random seed for reproducibility (optional)
    /// * `keep_output` - Whether to preserve ALERax output files (default: False)
    /// * `alerax_path` - Path to alerax executable (default: "alerax")
    ///
    /// # Returns
    /// An AleRaxForestResult containing reconciliation data for eligible
    /// families and skipped-family metadata for too-small families.
    #[pyo3(signature = (output_dir=None, num_samples=100, model="PER-FAMILY".to_string(), gene_tree_rooting=None, seed=None, keep_output=false, alerax_path="alerax".to_string()))]
    #[allow(clippy::too_many_arguments)]
    fn reconcile_with_alerax(
        &self,
        output_dir: Option<String>,
        num_samples: usize,
        model: String,
        gene_tree_rooting: Option<String>,
        seed: Option<u64>,
        keep_output: bool,
        alerax_path: String,
    ) -> PyResult<PyAleRaxForestResult> {
        use crate::alerax::{reconcile_forest, ModelType};
        use std::path::PathBuf;

        let model_type = match model.to_uppercase().as_str() {
            "PER-FAMILY" | "PER_FAMILY" => ModelType::PerFamily,
            "GLOBAL" => ModelType::Global,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "Invalid model type '{}'. Must be 'PER-FAMILY' or 'GLOBAL'",
                    model
                )))
            }
        };

        let output_path = output_dir.map(PathBuf::from);

        let result = reconcile_forest(
            &self.forest,
            output_path,
            num_samples,
            model_type,
            gene_tree_rooting,
            seed,
            &alerax_path,
            keep_output,
        )
        .map_err(|e| PyValueError::new_err(format!("ALERax reconciliation failed: {}", e)))?;

        Ok(PyAleRaxForestResult::from_rust(result))
    }

    fn __iter__(&self) -> PyGeneForestIter {
        PyGeneForestIter {
            forest: self.forest.clone(),
            pos: 0,
        }
    }

    fn __repr__(&self) -> String {
        let species_leaves = self
            .forest
            .species_tree()
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();
        format!(
            "GeneForest(species_leaves={}, gene_trees={})",
            species_leaves,
            self.forest.len()
        )
    }
}

/// Iterator over gene trees in a GeneForest.
#[pyclass(name = "GeneForestIter")]
struct PyGeneForestIter {
    forest: Arc<GeneForest<SharedTree>>,
    pos: usize,
}

#[pymethods]
impl PyGeneForestIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<PyGeneTree> {
        let gt = self.forest.gene_trees.get(self.pos)?;
        self.pos += 1;
        Some(PyGeneTree {
            rec_tree: gt.clone(),
        })
    }
}

// ============================================================================
// ALERax Forest Result
// ============================================================================

/// A gene family skipped before ALERax execution.
#[pyclass(name = "SkippedAleRaxFamily")]
#[derive(Clone)]
pub struct PySkippedAleRaxFamily {
    #[pyo3(get)]
    family_name: String,
    #[pyo3(get)]
    leaf_count: usize,
    #[pyo3(get)]
    species_count: usize,
    #[pyo3(get)]
    reason: String,
}

impl From<crate::alerax::SkippedAleRaxFamily> for PySkippedAleRaxFamily {
    fn from(value: crate::alerax::SkippedAleRaxFamily) -> Self {
        PySkippedAleRaxFamily {
            family_name: value.family_name,
            leaf_count: value.leaf_count,
            species_count: value.species_count,
            reason: value.reason,
        }
    }
}

#[pymethods]
impl PySkippedAleRaxFamily {
    fn __repr__(&self) -> String {
        format!(
            "SkippedAleRaxFamily(family_name='{}', leaf_count={}, species_count={}, reason='{}')",
            self.family_name, self.leaf_count, self.species_count, self.reason
        )
    }
}

/// Comprehensive result of reconciling a GeneForest with ALERax.
///
/// Contains per-family results (reconciled trees, rates, likelihoods)
/// plus aggregate statistics across all families, accessible as DataFrames.
#[pyclass(name = "AleRaxForestResult")]
pub struct PyAleRaxForestResult {
    #[pyo3(get)]
    family_results: HashMap<String, PyAleRaxResult>,
    mean_species_event_counts: HashMap<String, Vec<crate::alerax::SpeciesEventRow>>,
    total_species_event_counts_data: Vec<crate::alerax::SpeciesEventRow>,
    total_transfers_data: Vec<crate::alerax::TransferRow>,
    #[pyo3(get)]
    output_dir: Option<String>,
    #[pyo3(get)]
    skipped_families: Vec<PySkippedAleRaxFamily>,
}

impl PyAleRaxForestResult {
    fn from_rust(result: crate::alerax::AleRaxForestResult) -> Self {
        let mut py_family_results = HashMap::new();
        for (name, family_result) in result.family_results {
            let py_gene_trees: Vec<PyGeneTree> = family_result
                .reconciled_trees
                .into_iter()
                .map(|rt| PyGeneTree {
                    rec_tree: rt.into(),
                })
                .collect();

            let mean_event_counts = PyEventCounts {
                speciations: family_result.statistics.mean_event_counts.speciations,
                speciation_losses: family_result.statistics.mean_event_counts.speciation_losses,
                duplications: family_result.statistics.mean_event_counts.duplications,
                duplication_losses: family_result
                    .statistics
                    .mean_event_counts
                    .duplication_losses,
                transfers: family_result.statistics.mean_event_counts.transfers,
                transfer_losses: family_result.statistics.mean_event_counts.transfer_losses,
                losses: family_result.statistics.mean_event_counts.losses,
                leaves: family_result.statistics.mean_event_counts.leaves,
            };

            let events_per_species: HashMap<String, PyEventCounts> = family_result
                .statistics
                .events_per_species
                .into_iter()
                .map(|(species, counts)| {
                    (
                        species,
                        PyEventCounts {
                            speciations: counts.speciations,
                            speciation_losses: counts.speciation_losses,
                            duplications: counts.duplications,
                            duplication_losses: counts.duplication_losses,
                            transfers: counts.transfers,
                            transfer_losses: counts.transfer_losses,
                            losses: counts.losses,
                            leaves: counts.leaves,
                        },
                    )
                })
                .collect();

            let statistics = PyReconciliationStatistics {
                mean_event_counts,
                mean_transfers: family_result.statistics.mean_transfers,
                events_per_species,
            };

            py_family_results.insert(
                name,
                PyAleRaxResult {
                    gene_trees: py_gene_trees,
                    duplication_rate: family_result.duplication_rate,
                    loss_rate: family_result.loss_rate,
                    transfer_rate: family_result.transfer_rate,
                    likelihood: family_result.likelihood,
                    statistics,
                },
            );
        }

        PyAleRaxForestResult {
            family_results: py_family_results,
            mean_species_event_counts: result.mean_species_event_counts,
            total_species_event_counts_data: result.total_species_event_counts,
            total_transfers_data: result.total_transfers,
            output_dir: result.output_dir.map(|p| p.to_string_lossy().to_string()),
            skipped_families: result
                .skipped_families
                .into_iter()
                .map(PySkippedAleRaxFamily::from)
                .collect(),
        }
    }
}

/// Helper: convert SpeciesEventRow slice to a pandas DataFrame.
fn species_event_rows_to_df(
    py: Python,
    rows: &[crate::alerax::SpeciesEventRow],
) -> PyResult<Py<PyAny>> {
    let pandas = super::import_pymodule(py, "pandas")?;
    let dict = pyo3::types::PyDict::new(py);

    let labels: Vec<&str> = rows.iter().map(|r| r.species_label.as_str()).collect();
    let speciations: Vec<f64> = rows.iter().map(|r| r.speciations).collect();
    let duplications: Vec<f64> = rows.iter().map(|r| r.duplications).collect();
    let losses: Vec<f64> = rows.iter().map(|r| r.losses).collect();
    let transfers: Vec<f64> = rows.iter().map(|r| r.transfers).collect();
    let presence: Vec<f64> = rows.iter().map(|r| r.presence).collect();
    let origination: Vec<f64> = rows.iter().map(|r| r.origination).collect();
    let copies: Vec<f64> = rows.iter().map(|r| r.copies).collect();
    let singletons: Vec<f64> = rows.iter().map(|r| r.singletons).collect();
    let transfers_to: Vec<f64> = rows.iter().map(|r| r.transfers_to).collect();

    dict.set_item("species_label", labels)?;
    dict.set_item("speciations", speciations)?;
    dict.set_item("duplications", duplications)?;
    dict.set_item("losses", losses)?;
    dict.set_item("transfers", transfers)?;
    dict.set_item("presence", presence)?;
    dict.set_item("origination", origination)?;
    dict.set_item("copies", copies)?;
    dict.set_item("singletons", singletons)?;
    dict.set_item("transfers_to", transfers_to)?;

    let df = pandas.call_method1("DataFrame", (dict,))?;
    Ok(df.into())
}

#[pymethods]
impl PyAleRaxForestResult {
    /// Get mean species event counts for a specific family as a pandas DataFrame.
    ///
    /// Columns: species_label, speciations, duplications, losses, transfers,
    ///          presence, origination, copies, singletons, transfers_to
    fn mean_species_event_counts(&self, py: Python, family_name: &str) -> PyResult<Py<PyAny>> {
        let rows = self
            .mean_species_event_counts
            .get(family_name)
            .ok_or_else(|| {
                PyValueError::new_err(format!(
                    "No mean species event counts for family '{}'",
                    family_name
                ))
            })?;
        species_event_rows_to_df(py, rows)
    }

    /// Get total (aggregate) species event counts as a pandas DataFrame.
    ///
    /// Columns: species_label, speciations, duplications, losses, transfers,
    ///          presence, origination, copies, singletons, transfers_to
    #[getter]
    fn total_species_event_counts(&self, py: Python) -> PyResult<Py<PyAny>> {
        species_event_rows_to_df(py, &self.total_species_event_counts_data)
    }

    /// Get total (aggregate) transfers as a pandas DataFrame.
    ///
    /// Columns: source, destination, count
    #[getter]
    fn total_transfers(&self, py: Python) -> PyResult<Py<PyAny>> {
        let pandas = super::import_pymodule(py, "pandas")?;
        let dict = pyo3::types::PyDict::new(py);

        let sources: Vec<&str> = self
            .total_transfers_data
            .iter()
            .map(|r| r.source.as_str())
            .collect();
        let dests: Vec<&str> = self
            .total_transfers_data
            .iter()
            .map(|r| r.destination.as_str())
            .collect();
        let counts: Vec<f64> = self.total_transfers_data.iter().map(|r| r.count).collect();

        dict.set_item("source", sources)?;
        dict.set_item("destination", dests)?;
        dict.set_item("count", counts)?;

        let df = pandas.call_method1("DataFrame", (dict,))?;
        Ok(df.into())
    }

    /// List all family names.
    fn family_names(&self) -> Vec<String> {
        self.family_results.keys().cloned().collect()
    }

    fn __repr__(&self) -> String {
        format!(
            "AleRaxForestResult(families={}, skipped={}, total_species={})",
            self.family_results.len(),
            self.skipped_families.len(),
            self.total_species_event_counts_data.len()
        )
    }
}
