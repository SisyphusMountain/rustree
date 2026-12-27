//! Streaming DTL simulation iterator for Python.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rand::rngs::StdRng;
use std::fs;
use std::sync::Arc;

use super::arrays::{Format, Source};
use super::shared_tree::SharedTree;
use crate::dtl::{DTLConfig, PreparedDtlSimulation};
use crate::error::RustreeError;
use crate::simulation::dtl::gillespie::DTLMode;
use crate::simulation::dtl::stream::{draw_history, draw_summary};
use crate::simulation::utils::digit_width;

use super::forest::PyGeneForest;
use super::gene_tree::PyGeneTree;

/// Lazy iterator for DTL gene tree simulation.
///
/// Generates one gene tree per `next()` call using the Gillespie algorithm.
/// Owns all its state (species tree, pre-computed data, RNG) so it can be
/// used as a Python iterator without lifetime issues.
///
/// Created by `PySpeciesTree.simulate_dtl_iter()` or
/// `PySpeciesTree.simulate_dtl_per_species_iter()`.
///
/// # Example
/// ```python
/// import rustree
///
/// species_tree = rustree.simulate_species_tree(n=20, lambda_=1.0, mu=0.5, seed=42)
///
/// # Create a lazy iterator for 1000 gene trees
/// it = species_tree.simulate_dtl_iter(
///     lambda_d=0.5, lambda_t=0.2, lambda_l=0.3, n=1000, seed=123
/// )
///
/// # Iterate one at a time
/// for gene_tree in it:
///     print(gene_tree.num_extant())
///
/// # Or use convenience methods:
/// it = species_tree.simulate_dtl_iter(lambda_d=0.5, lambda_t=0.2, lambda_l=0.3, n=100, seed=42)
/// it.save_xml("output/")
///
/// it = species_tree.simulate_dtl_iter(lambda_d=0.5, lambda_t=0.2, lambda_l=0.3, n=1, seed=42)
/// gene_tree = it.single()
/// ```
#[pyclass(name = "DtlSimIter")]
pub struct PyDtlSimIter {
    pub(crate) prepared: Arc<PreparedDtlSimulation>,
    pub(crate) config: DTLConfig,
    pub(crate) n_simulations: usize,
    pub(crate) require_extant: bool,
    pub(crate) mode: DTLMode,
    // Mutable state
    pub(crate) buffers: crate::dtl::stream::CopyBuffers,
    pub(crate) rng: StdRng,
    pub(crate) completed: usize,
}

pub(super) struct FamilySummary {
    pub nodes: usize,
    pub extant: usize,
    pub events: [usize; 5],
}

impl PyDtlSimIter {
    /// Advance exactly one draw, including retries, on the same RNG as next().
    pub(super) fn next_summary(&mut self) -> Result<Option<FamilySummary>, RustreeError> {
        if self.completed >= self.n_simulations {
            return Ok(None);
        }
        if let Some(events) = draw_summary(
            self.mode,
            &self.prepared,
            &self.config,
            self.require_extant,
            &mut self.buffers,
            &mut self.rng,
        )? {
            self.completed += 1;
            return Ok(Some(FamilySummary {
                nodes: events.iter().sum(),
                extant: events[4],
                events,
            }));
        }

        // A tied boundary left unfinished nodes. draw_summary rewound the
        // RNG so the full path can resolve their actual annotations.
        Ok(self.next_simulation().transpose()?.map(|tree| {
            let (s, d, t, l, leaves) = tree.count_events();
            FamilySummary {
                nodes: tree.num_nodes(),
                extant: tree.num_extant(),
                events: [s, d, t, l, leaves],
            }
        }))
    }

    /// Run one Gillespie simulation and return the result.
    ///
    /// Retries if `require_extant` is true and the tree has no extant genes.
    /// Returns `None` when all requested simulations have been completed.
    pub(super) fn next_simulation(&mut self) -> Option<Result<SharedTree, RustreeError>> {
        if self.completed >= self.n_simulations {
            return None;
        }

        let result = draw_history(
            self.mode,
            &self.prepared,
            &self.config,
            self.require_extant,
            &mut self.buffers,
            &mut self.rng,
        );
        Some(result.map(|history| {
            self.completed += 1;
            SharedTree::simulated(history)
        }))
    }
}

#[pymethods]
impl PyDtlSimIter {
    /// Python iterator protocol: return self.
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    /// Python iterator protocol: generate the next gene tree.
    ///
    /// Each call runs one Gillespie simulation. Returns a PyGeneTree or
    /// raises StopIteration when all requested simulations are done.
    fn __next__(mut slf: PyRefMut<'_, Self>) -> PyResult<Option<PyGeneTree>> {
        match slf.next_simulation() {
            None => Ok(None), // StopIteration
            Some(Ok(rec_tree)) => Ok(Some(PyGeneTree { rec_tree })),
            Some(Err(e)) => Err(PyValueError::new_err(e.to_string())),
        }
    }

    /// Number of simulations remaining.
    #[getter]
    fn remaining(&self) -> usize {
        self.n_simulations.saturating_sub(self.completed)
    }

    /// Total number of simulations requested.
    #[getter]
    fn total(&self) -> usize {
        self.n_simulations
    }

    /// Number of simulations completed so far.
    #[getter]
    fn completed(&self) -> usize {
        self.completed
    }

    /// Run a single simulation and return the result directly.
    ///
    /// Convenience for the common case of generating one tree.
    /// Equivalent to calling `next()` once.
    ///
    /// # Raises
    /// ValueError if no simulations remain or the simulation fails.
    fn single(&mut self) -> PyResult<PyGeneTree> {
        match self.next_simulation() {
            None => Err(PyValueError::new_err("No simulations remaining")),
            Some(Ok(rec_tree)) => Ok(PyGeneTree { rec_tree }),
            Some(Err(e)) => Err(PyValueError::new_err(e.to_string())),
        }
    }

    /// Consume up to `limit` families (default all remaining) into NumPy columns.
    /// Use level="family" for counts. draw_id continues across successive calls.
    #[pyo3(name = "to_numpy", signature = (columns=None, *, level="node", limit=None))]
    fn collect_numpy(
        &mut self,
        py: Python<'_>,
        columns: Option<Vec<String>>,
        level: &str,
        limit: Option<usize>,
    ) -> PyResult<Py<PyAny>> {
        Source::stream(self, level, limit)?.export(py, columns, Format::Numpy)
    }

    /// Consume up to `limit` families into a PyArrow Table. Columns, levels
    /// and draw IDs are the same as for `to_numpy`.
    #[pyo3(name = "to_arrow", signature = (columns=None, *, level="node", limit=None))]
    fn collect_arrow(
        &mut self,
        py: Python<'_>,
        columns: Option<Vec<String>>,
        level: &str,
        limit: Option<usize>,
    ) -> PyResult<Py<PyAny>> {
        Source::stream(self, level, limit)?.export(py, columns, Format::Arrow)
    }

    /// Collect all remaining simulations into a GeneForest.
    ///
    /// Warning: this loads all trees into memory at once.
    ///
    /// # Returns
    /// A GeneForest containing all remaining gene trees.
    fn collect_all(&mut self) -> PyResult<PyGeneForest> {
        let mut trees = Vec::with_capacity(self.n_simulations.saturating_sub(self.completed));
        loop {
            match self.next_simulation() {
                None => break,
                Some(Ok(rec_tree)) => {
                    trees.push(rec_tree);
                }
                Some(Err(e)) => return Err(PyValueError::new_err(e.to_string())),
            }
        }
        Ok(PyGeneForest::from_trees(
            Arc::clone(&self.prepared.species_tree),
            trees,
            Vec::new(),
        ))
    }

    /// Save each remaining gene tree as RecPhyloXML to the given directory.
    ///
    /// Files are named `gene_0000.xml`, `gene_0001.xml`, etc.
    /// Creates the directory if it does not exist.
    ///
    /// # Arguments
    /// * `dir` - Directory path to save the XML files
    fn save_xml(&mut self, dir: &str) -> PyResult<()> {
        fs::create_dir_all(dir)
            .map_err(|e| PyValueError::new_err(format!("Failed to create directory: {}", e)))?;
        let width = digit_width(self.n_simulations);
        let mut idx = self.completed;
        loop {
            match self.next_simulation() {
                None => break,
                Some(Ok(rec_tree)) => {
                    let xml = rec_tree.to_xml();
                    let path = format!("{}/gene_{:0>width$}.xml", dir, idx, width = width);
                    fs::write(&path, &xml).map_err(|e| {
                        PyValueError::new_err(format!("Failed to write {}: {}", path, e))
                    })?;
                    idx += 1;
                }
                Some(Err(e)) => return Err(PyValueError::new_err(e.to_string())),
            }
        }
        Ok(())
    }

    /// Save each remaining gene tree as Newick to the given directory.
    ///
    /// Files are named `gene_0000.nwk`, `gene_0001.nwk`, etc.
    /// Creates the directory if it does not exist.
    ///
    /// Note: Newick format does not preserve reconciliation information
    /// (species mapping, events). Use `save_xml` for full reconciled trees.
    ///
    /// # Arguments
    /// * `dir` - Directory path to save the Newick files
    fn save_newick(&mut self, dir: &str) -> PyResult<()> {
        fs::create_dir_all(dir)
            .map_err(|e| PyValueError::new_err(format!("Failed to create directory: {}", e)))?;
        let width = digit_width(self.n_simulations);
        let mut idx = self.completed;
        loop {
            match self.next_simulation() {
                None => break,
                Some(Ok(rec_tree)) => {
                    let newick = rec_tree
                        .to_newick()
                        .map_err(|e| PyValueError::new_err(e.to_string()))?;
                    let path = format!("{}/gene_{:0>width$}.nwk", dir, idx, width = width);
                    fs::write(&path, newick + ";").map_err(|e| {
                        PyValueError::new_err(format!("Failed to write {}: {}", path, e))
                    })?;
                    idx += 1;
                }
                Some(Err(e)) => return Err(PyValueError::new_err(e.to_string())),
            }
        }
        Ok(())
    }

    fn __repr__(&self) -> String {
        let mode_str = match self.mode {
            DTLMode::PerGene => "per_gene",
            DTLMode::PerSpecies => "per_species",
        };
        format!(
            "PyDtlSimIter(mode={}, completed={}/{}, D={}, T={}, L={})",
            mode_str,
            self.completed,
            self.n_simulations,
            self.config.lambda_d,
            self.config.lambda_t,
            self.config.lambda_l
        )
    }

    fn __len__(&self) -> usize {
        self.n_simulations.saturating_sub(self.completed)
    }
}
