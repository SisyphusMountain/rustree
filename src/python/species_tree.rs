#![allow(clippy::too_many_arguments)]
//! PySpeciesTree, PySpeciesNode, and PySpeciesTreeIter for Python bindings.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::sync::Arc;

use crate::dtl::{prepare_simulation, simulate_dtl, BranchDTLRates, DTLConfig};
use crate::node::{FlatTree, RecTree};
use crate::sampling::{extract_extant_subtree, extract_induced_subtree_by_names};
use crate::simulation::dtl::gillespie::DTLMode;

use super::forest::PyGeneForest;
use super::gene_tree::PyGeneTree;
use super::sim_iter::PyDtlSimIter;
use super::{
    init_rng, is_leaf, parse_distance_type, validate_dtl_rates, validate_replacement_transfer,
};

fn make_branch_rates(
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    origination_probability: Vec<f64>,
) -> PyResult<BranchDTLRates> {
    BranchDTLRates::new(lambda_d, lambda_t, lambda_l, origination_probability)
        .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// Which rate model a DTL call selected.
///
/// `origination_probability` is the switch: leaving it `None` (the default)
/// selects `Uniform` and each rate argument must be a single number; supplying
/// it selects `PerBranch` and each rate argument must be a sequence with one
/// value per species-tree node.
enum PyDtlRates {
    Uniform {
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
    },
    PerBranch(BranchDTLRates),
}

/// The argument bundle shared by every `simulate_dtl*` method.
///
/// Building one performs all rate validation, so the methods themselves only
/// have to choose a simulation mode and an output shape.
struct PyDtlRequest {
    rates: PyDtlRates,
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    require_extant: bool,
}

impl PyDtlRequest {
    fn new(
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        origination_probability: Option<Vec<f64>>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
    ) -> PyResult<Self> {
        let rates = match origination_probability {
            None => {
                let lambda_d = scalar_rate("lambda_d", lambda_d)?;
                let lambda_t = scalar_rate("lambda_t", lambda_t)?;
                let lambda_l = scalar_rate("lambda_l", lambda_l)?;
                validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
                PyDtlRates::Uniform {
                    lambda_d,
                    lambda_t,
                    lambda_l,
                }
            }
            Some(origination_probability) => PyDtlRates::PerBranch(make_branch_rates(
                vector_rate("lambda_d", lambda_d)?,
                vector_rate("lambda_t", lambda_t)?,
                vector_rate("lambda_l", lambda_l)?,
                origination_probability,
            )?),
        };
        validate_replacement_transfer(replacement_transfer)?;

        Ok(Self {
            rates,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        })
    }

    /// Build the equivalent `DTLConfig` for the requested rate model.
    fn to_config(&self, mode: DTLMode) -> PyResult<DTLConfig> {
        match &self.rates {
            PyDtlRates::Uniform {
                lambda_d,
                lambda_t,
                lambda_l,
            } => match mode {
                DTLMode::PerGene => DTLConfig::per_gene(*lambda_d, *lambda_t, *lambda_l),
                DTLMode::PerSpecies => DTLConfig::per_species(*lambda_d, *lambda_t, *lambda_l),
            },
            PyDtlRates::PerBranch(branch_rates) => match mode {
                DTLMode::PerGene => DTLConfig::per_gene_branch_rates(branch_rates.clone()),
                DTLMode::PerSpecies => DTLConfig::per_species_branch_rates(branch_rates.clone()),
            },
        }
        .map(|config| {
            config
                .with_transfer_alpha(self.transfer_alpha)
                .with_replacement_transfer(self.replacement_transfer)
        })
        .map_err(|e| PyValueError::new_err(e.to_string()))
    }
}

/// A rate argument used as a single whole-tree value.
fn scalar_rate(name: &str, value: &Bound<'_, PyAny>) -> PyResult<f64> {
    value.extract::<f64>().map_err(|_| {
        PyValueError::new_err(format!(
            "{} must be a number; pass origination_probability to use \
             per-branch rate sequences",
            name
        ))
    })
}

/// A rate argument used as one value per species-tree node.
fn vector_rate(name: &str, value: &Bound<'_, PyAny>) -> PyResult<Vec<f64>> {
    value.extract::<Vec<f64>>().map_err(|_| {
        PyValueError::new_err(format!(
            "{} must be a sequence with one value per species-tree node when \
             origination_probability is supplied",
            name
        ))
    })
}

/// A species tree simulated under the birth-death process.
#[pyclass]
#[derive(Clone)]
pub struct PySpeciesTree {
    pub(crate) tree: Arc<FlatTree>,
}

/// Shared DTL simulation bodies (not exposed to Python).
///
/// The {uniform, per-branch} rates × {per-gene, per-species} mode dispatch
/// happens once, in `PyDtlRequest::to_config`; these three only pick an output
/// shape off the returned iterator.
impl PySpeciesTree {
    /// Simulation can retry up to `MAX_EXTANT_ATTEMPTS` times, so the GIL is
    /// released for the duration: other Python threads keep running and
    /// Ctrl-C is delivered as soon as the call returns.
    fn run_single(
        &self,
        py: Python<'_>,
        request: &PyDtlRequest,
        mode: DTLMode,
        seed: Option<u64>,
    ) -> PyResult<PyGeneTree> {
        let mut rng = init_rng(seed);
        let config = request.to_config(mode)?;
        let tree = Arc::clone(&self.tree);
        let require_extant = request.require_extant;

        // Nothing inside the closure touches a Python object.
        let (mut rec_tree, events) = py
            .allow_threads(|| {
                simulate_dtl(&tree, &config, 1, require_extant, &mut rng).and_then(|it| it.single())
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        rec_tree.species_tree = Arc::clone(&self.tree);
        rec_tree.dtl_events = Some(events);
        Ok(PyGeneTree { rec_tree })
    }

    /// `n` is caller-controlled and unbounded, so the GIL is released for the
    /// whole batch; nothing inside the closure touches a Python object.
    fn run_batch(
        &self,
        py: Python<'_>,
        request: &PyDtlRequest,
        mode: DTLMode,
        n: usize,
        seed: Option<u64>,
    ) -> PyResult<PyGeneForest> {
        let mut rng = init_rng(seed);
        let config = request.to_config(mode)?;
        let tree = Arc::clone(&self.tree);
        let require_extant = request.require_extant;

        let (rec_trees, all_events) = py
            .allow_threads(|| {
                simulate_dtl(&tree, &config, n, require_extant, &mut rng)
                    .and_then(|it| it.collect_all())
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        let gene_trees: Vec<RecTree> = rec_trees
            .into_iter()
            .zip(all_events)
            .map(|(mut rec_tree, events)| {
                rec_tree.species_tree = Arc::clone(&self.tree);
                rec_tree.dtl_events = Some(events);
                rec_tree
            })
            .collect();

        Ok(PyGeneForest {
            forest: crate::node::gene_forest::GeneForest::from_rec_trees(
                Arc::clone(&self.tree),
                gene_trees,
            ),
        })
    }

    fn run_iter(
        &self,
        request: &PyDtlRequest,
        mode: DTLMode,
        n: usize,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        let config = request.to_config(mode)?;
        let origin_species = config.origin_species.unwrap_or(self.tree.root);
        let prepared = prepare_simulation(&self.tree, origin_species, &config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let rng = init_rng(seed);

        Ok(PyDtlSimIter {
            prepared,
            origin_species,
            config,
            n_simulations: n,
            require_extant: request.require_extant,
            rng,
            completed: 0,
            failed: false,
        })
    }
}

#[pymethods]
impl PySpeciesTree {
    fn __repr__(&self) -> String {
        let n_leaves = self
            .tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();
        let height = self
            .tree
            .nodes
            .iter()
            .filter_map(|n| n.depth)
            .fold(0.0_f64, f64::max);
        format!(
            "SpeciesTree(leaves={}, nodes={}, height={:.4})",
            n_leaves,
            self.tree.nodes.len(),
            height
        )
    }

    /// Convert the species tree to Newick format.
    #[pyo3(signature = (precision=None))]
    fn to_newick(&self, precision: Option<usize>) -> PyResult<String> {
        self.tree
            .to_newick_record_with_precision(
                precision.unwrap_or(crate::newick::DEFAULT_NEWICK_PRECISION),
            )
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Get the number of nodes in the tree.
    fn num_nodes(&self) -> usize {
        self.tree.nodes.len()
    }

    /// Get the number of extant species (leaves).
    fn num_leaves(&self) -> usize {
        self.tree.nodes.iter().filter(|n| is_leaf(n)).count()
    }

    /// Get the total tree height (depth of deepest leaf).
    fn tree_height(&self) -> f64 {
        self.tree
            .nodes
            .iter()
            .filter_map(|n| n.depth)
            .fold(0.0, f64::max)
    }

    /// Get the root node index.
    fn root_index(&self) -> usize {
        self.tree.root
    }

    /// Get leaf names.
    fn leaf_names(&self) -> Vec<String> {
        self.tree
            .nodes
            .iter()
            .filter(|n| is_leaf(n))
            .map(|n| n.name.clone())
            .collect()
    }

    /// Get a node by its index.
    fn get_node(&self, index: usize) -> PyResult<PySpeciesNode> {
        if index >= self.tree.nodes.len() {
            return Err(PyValueError::new_err(format!(
                "Node index {} out of range (tree has {} nodes)",
                index,
                self.tree.nodes.len()
            )));
        }
        let node = &self.tree.nodes[index];
        Ok(PySpeciesNode {
            name: node.name.clone(),
            index,
            depth: node.depth,
            length: node.length,
            left_child: node.left_child,
            right_child: node.right_child,
            parent: node.parent,
            bd_event: node.bd_event,
        })
    }

    /// Iterate over nodes in a given traversal order.
    #[pyo3(signature = (order="preorder"))]
    fn iter(&self, order: &str) -> PyResult<PySpeciesTreeIter> {
        use crate::node::TraversalOrder;
        let traversal = match order.to_lowercase().as_str() {
            "preorder" | "pre" => TraversalOrder::PreOrder,
            "inorder" | "in" => TraversalOrder::InOrder,
            "postorder" | "post" => TraversalOrder::PostOrder,
            _ => {
                return Err(PyValueError::new_err(
                    "order must be 'preorder', 'inorder', or 'postorder'",
                ))
            }
        };
        let indices: Vec<usize> = self.tree.iter_indices(traversal).collect();
        Ok(PySpeciesTreeIter {
            tree: Arc::clone(&self.tree),
            indices,
            pos: 0,
        })
    }

    /// Default iteration (preorder traversal).
    fn __iter__(&self) -> PySpeciesTreeIter {
        use crate::node::TraversalOrder;
        let indices: Vec<usize> = self.tree.iter_indices(TraversalOrder::PreOrder).collect();
        PySpeciesTreeIter {
            tree: Arc::clone(&self.tree),
            indices,
            pos: 0,
        }
    }

    /// Uniformly sample leaf names from extant species in the tree.
    ///
    /// Samples from the extant (`BDEvent::Leaf`) leaves; trees without
    /// `bd_event` annotations have none, so those fall back to all structural
    /// leaves. Both cases then share one selection path.
    #[pyo3(signature = (n=None, fraction=None, seed=None))]
    fn sample_leaf_names(
        &self,
        n: Option<usize>,
        fraction: Option<f64>,
        seed: Option<u64>,
    ) -> PyResult<Vec<String>> {
        use rand::seq::SliceRandom;

        // Pick the leaf slice first, then run a single copy of the selection.
        let extant_leaves = self.tree.get_extant_leaves();
        let (leaves, extant) = if extant_leaves.is_empty() {
            (self.tree.get_leaves(), false)
        } else {
            (extant_leaves, true)
        };

        if leaves.is_empty() {
            return Err(PyValueError::new_err("Tree has no leaves"));
        }

        let count = match (n, fraction) {
            (Some(n), None) => n,
            (None, Some(f)) => {
                if !(0.0..=1.0).contains(&f) {
                    return Err(PyValueError::new_err(
                        "fraction must be between 0.0 and 1.0",
                    ));
                }
                (leaves.len() as f64 * f).round() as usize
            }
            _ => {
                return Err(PyValueError::new_err(
                    "Exactly one of 'n' or 'fraction' must be provided",
                ))
            }
        };

        if count == 0 || count > leaves.len() {
            return Err(PyValueError::new_err(format!(
                "Cannot sample {} leaves from {} {}",
                count,
                leaves.len(),
                if extant { "extant leaves" } else { "available" }
            )));
        }

        let mut rng = init_rng(seed);
        Ok(leaves
            .choose_multiple(&mut rng, count)
            .map(|n| n.name.clone())
            .collect())
    }

    /// Extract an induced subtree keeping only the specified leaf names.
    fn extract_induced_subtree_by_names(&self, names: Vec<String>) -> PyResult<PySpeciesTree> {
        if names.is_empty() {
            return Err(PyValueError::new_err("Leaf names list cannot be empty"));
        }

        let (induced_tree, _) = extract_induced_subtree_by_names(&self.tree, &names)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .ok_or_else(|| PyValueError::new_err(
                "Failed to extract induced subtree (no matching leaves found or subtree extraction failed)"
            ))?;

        Ok(PySpeciesTree {
            tree: Arc::new(induced_tree),
        })
    }

    /// Extract only extant species from the tree (remove extinct lineages).
    fn sample_extant(&self) -> PyResult<PySpeciesTree> {
        let (extant_tree, _) = extract_extant_subtree(&self.tree)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .ok_or_else(|| {
                PyValueError::new_err(
                    "No extant species found in tree. Either all lineages went extinct, \
                     or the tree lacks bd_event annotations (trees from parse_species_tree \
                     cannot be filtered by extinction status).",
                )
            })?;

        Ok(PySpeciesTree {
            tree: Arc::new(extant_tree),
        })
    }

    /// Save the species tree to a Newick file.
    fn save_newick(&self, filepath: &str) -> PyResult<()> {
        let file = File::create(filepath)
            .map_err(|e| PyValueError::new_err(format!("Failed to write Newick file: {}", e)))?;
        let mut writer = BufWriter::new(file);
        self.tree
            .write_newick_record(&mut writer)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        writer
            .flush()
            .map_err(|e| PyValueError::new_err(format!("Failed to write Newick file: {}", e)))?;
        Ok(())
    }

    /// Generate an SVG visualization of the species tree using thirdkind.
    #[pyo3(signature = (
        filepath=None, open_browser=false, internal_names=true,
        color=None, fontsize=None, thickness=None,
        symbol_size=None, background=None, landscape=false,
        sampled_species_names=None,
        keep_color="green", has_descendant_color="orange", discard_color="grey"
    ))]
    #[allow(clippy::too_many_arguments)]
    fn to_svg(
        &self,
        py: Python<'_>,
        filepath: Option<&str>,
        open_browser: bool,
        internal_names: bool,
        color: Option<&str>,
        fontsize: Option<f64>,
        thickness: Option<f64>,
        symbol_size: Option<f64>,
        background: Option<&str>,
        landscape: bool,
        sampled_species_names: Option<Vec<String>>,
        keep_color: &str,
        has_descendant_color: &str,
        discard_color: &str,
    ) -> PyResult<String> {
        use crate::bindings_common::{
            color_svg_text, sampled_node_marks, NodeMarkPalette, SvgTextClass, ThirdkindJob,
            ThirdkindOptions,
        };

        let marks = sampled_species_names
            .as_deref()
            .map(|names| sampled_node_marks(&self.tree, names));
        let palette = NodeMarkPalette {
            keep: keep_color,
            has_descendant: has_descendant_color,
            discard: discard_color,
        };
        let newick = self.to_newick(None)?;

        let mut options = ThirdkindOptions::default();
        if let Some(c) = color {
            options.config("single_gene_color", c);
        }
        if let Some(s) = fontsize {
            options.config("gene_police_size", s);
        }
        options.flag(internal_names || marks.is_some(), "-i");
        options.flag(open_browser, "-b");
        options.flag(landscape, "-L");
        if let Some(c) = color {
            options.argument("-C", c);
        }
        if let Some(t) = thickness {
            options.argument("-z", t);
        }
        if let Some(s) = symbol_size {
            options.argument("-k", s);
        }
        if let Some(c) = background {
            options.argument("-Q", c);
        }

        let (config, args) = options.into_parts();
        let mut svg = py
            .allow_threads(|| {
                crate::bindings_common::run_thirdkind(
                    &ThirdkindJob::newick(&newick)
                        .with_config(&config)
                        .with_args(args),
                )
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        if let Some(marks) = marks {
            for (idx, node) in self.tree.nodes.iter().enumerate() {
                color_svg_text(
                    &mut svg,
                    &node.name,
                    SvgTextClass::Exact("gene"),
                    palette.color(marks[idx]),
                );
            }
        }

        if let Some(path) = filepath {
            fs::write(path, &svg)
                .map_err(|e| PyValueError::new_err(format!("Failed to write SVG file: {}", e)))?;
        }

        Ok(svg)
    }

    /// Display the species tree visualization in a Jupyter notebook.
    #[pyo3(signature = (
        internal_names=true,
        color=None, fontsize=None, thickness=None,
        symbol_size=None, background=None, landscape=false,
        sampled_species_names=None,
        keep_color="green", has_descendant_color="orange", discard_color="grey"
    ))]
    #[allow(clippy::too_many_arguments)]
    fn display(
        &self,
        py: Python,
        internal_names: bool,
        color: Option<&str>,
        fontsize: Option<f64>,
        thickness: Option<f64>,
        symbol_size: Option<f64>,
        background: Option<&str>,
        landscape: bool,
        sampled_species_names: Option<Vec<String>>,
        keep_color: &str,
        has_descendant_color: &str,
        discard_color: &str,
    ) -> PyResult<PyObject> {
        let svg = self.to_svg(
            py,
            None,
            false,
            internal_names,
            color,
            fontsize,
            thickness,
            symbol_size,
            background,
            landscape,
            sampled_species_names,
            keep_color,
            has_descendant_color,
            discard_color,
        )?;

        let ipython_display = super::import_pymodule(py, "IPython.display")?;
        let svg_class = ipython_display.getattr("SVG")?;
        let display_obj = svg_class.call1((svg,))?;

        Ok(display_obj.into())
    }

    /// Save birth-death events to a CSV file.
    #[pyo3(signature = (filepath, eps=None))]
    fn save_bd_events_csv(&self, filepath: &str, eps: Option<f64>) -> PyResult<()> {
        use crate::bd::{generate_events_from_tree, generate_events_with_extinction};
        use crate::io::save_bd_events_to_csv;

        let events = match eps {
            Some(eps) => generate_events_with_extinction(&self.tree, eps),
            None => generate_events_from_tree(&self.tree),
        }
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        save_bd_events_to_csv(&events, &self.tree, filepath)
            .map_err(|e| PyValueError::new_err(format!("Failed to write CSV file: {}", e)))?;

        Ok(())
    }

    /// Get birth-death events as a dictionary.
    #[pyo3(signature = (eps=None))]
    fn get_bd_events(&self, py: Python, eps: Option<f64>) -> PyResult<PyObject> {
        use crate::bd::{generate_events_from_tree, generate_events_with_extinction};
        use pyo3::types::PyDict;

        let events = match eps {
            Some(eps) => generate_events_with_extinction(&self.tree, eps),
            None => generate_events_from_tree(&self.tree),
        }
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        let dict = PyDict::new(py);

        let times: Vec<f64> = events.iter().map(|e| e.time).collect();
        let node_names: Vec<String> = events
            .iter()
            .map(|e| self.tree.nodes[e.node_id].name.clone())
            .collect();
        let event_types: Vec<&str> = events.iter().map(|e| e.event_type.as_str()).collect();
        let child1_names: Vec<String> = events
            .iter()
            .map(|e| {
                e.child1
                    .map_or(String::new(), |c| self.tree.nodes[c].name.clone())
            })
            .collect();
        let child2_names: Vec<String> = events
            .iter()
            .map(|e| {
                e.child2
                    .map_or(String::new(), |c| self.tree.nodes[c].name.clone())
            })
            .collect();

        dict.set_item("time", times)?;
        dict.set_item("node_name", node_names)?;
        dict.set_item("event_type", event_types)?;
        dict.set_item("child1_name", child1_names)?;
        dict.set_item("child2_name", child2_names)?;

        Ok(dict.into())
    }

    /// Get Lineages Through Time (LTT) data for plotting.
    #[pyo3(signature = (eps=None))]
    fn get_ltt_data(&self, py: Python, eps: Option<f64>) -> PyResult<PyObject> {
        use crate::bd::{generate_events_from_tree, generate_events_with_extinction};
        use pyo3::types::PyDict;

        let events = match eps {
            Some(eps) => generate_events_with_extinction(&self.tree, eps),
            None => generate_events_from_tree(&self.tree),
        }
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        // `ltt_series` owns the axis and counting contract: times run from the
        // present at 0 backwards, and the series starts at the *extant*
        // lineage count (extinct tips are re-added as the walk passes their
        // extinction, so counting them up front would end the series at
        // `1 + extinctions` instead of at the root's single lineage).
        let (times, lineages) = crate::bindings_common::ltt_series(&events)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        let dict = PyDict::new(py);
        dict.set_item("times", times)?;
        dict.set_item("lineages", lineages)?;

        Ok(dict.into())
    }

    /// Plot Lineages Through Time (LTT) using matplotlib.
    #[pyo3(signature = (filepath=None, title=None, xlabel=None, ylabel=None))]
    fn plot_ltt(
        &self,
        py: Python,
        filepath: Option<&str>,
        title: Option<&str>,
        xlabel: Option<&str>,
        ylabel: Option<&str>,
    ) -> PyResult<()> {
        let ltt_data = self.get_ltt_data(py, None)?;

        let plt = super::import_pymodule(py, "matplotlib.pyplot")?;

        let dict = ltt_data.downcast_bound::<pyo3::types::PyDict>(py)?;
        let times = dict
            .get_item("times")?
            .ok_or_else(|| PyValueError::new_err("Missing 'times' in LTT data"))?;
        let lineages = dict
            .get_item("lineages")?
            .ok_or_else(|| PyValueError::new_err("Missing 'lineages' in LTT data"))?;

        plt.call_method1("plot", (times, lineages))?;
        plt.call_method1("xlabel", (xlabel.unwrap_or("Time (past to present)"),))?;
        plt.call_method1("ylabel", (ylabel.unwrap_or("Number of lineages)"),))?;
        plt.call_method1("title", (title.unwrap_or("Lineages Through Time"),))?;
        plt.call_method0("grid")?;

        if let Some(path) = filepath {
            plt.call_method1("savefig", (path,))?;
        } else {
            plt.call_method0("show")?;
        }

        Ok(())
    }

    /// Simulate a gene tree along this species tree using the DTL model.
    ///
    /// Rates are single numbers by default. Pass ``origination_probability`` to
    /// switch to full branch-specific rates, in which case every rate argument
    /// must be a sequence with one value per species-tree node.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl(
        &self,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyGeneTree> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_single(lambda_d.py(), &request, DTLMode::PerGene, seed)
    }

    /// Simulate multiple gene trees efficiently with shared pre-computed data.
    ///
    /// See ``simulate_dtl`` for the rate argument conventions.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl_batch(
        &self,
        n: usize,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyGeneForest> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_batch(lambda_d.py(), &request, DTLMode::PerGene, n, seed)
    }

    /// Simulate a gene tree using the Zombi-style per-species DTL model.
    ///
    /// See ``simulate_dtl`` for the rate argument conventions.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl_per_species(
        &self,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyGeneTree> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_single(lambda_d.py(), &request, DTLMode::PerSpecies, seed)
    }

    /// Simulate multiple gene trees using the Zombi-style per-species DTL model.
    ///
    /// See ``simulate_dtl`` for the rate argument conventions.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl_per_species_batch(
        &self,
        n: usize,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyGeneForest> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_batch(lambda_d.py(), &request, DTLMode::PerSpecies, n, seed)
    }

    /// Create a lazy iterator that generates gene trees one at a time (per-gene-copy model).
    ///
    /// See ``simulate_dtl`` for the rate argument conventions.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl_iter(
        &self,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyDtlSimIter> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_iter(&request, DTLMode::PerGene, n, seed)
    }

    /// Create a lazy iterator that generates gene trees one at a time (per-species model).
    ///
    /// See ``simulate_dtl`` for the rate argument conventions.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None, origination_probability=None))]
    fn simulate_dtl_per_species_iter(
        &self,
        lambda_d: &Bound<'_, PyAny>,
        lambda_t: &Bound<'_, PyAny>,
        lambda_l: &Bound<'_, PyAny>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
        origination_probability: Option<Vec<f64>>,
    ) -> PyResult<PyDtlSimIter> {
        let request = PyDtlRequest::new(
            lambda_d,
            lambda_t,
            lambda_l,
            origination_probability,
            transfer_alpha,
            replacement_transfer,
            require_extant,
        )?;
        self.run_iter(&request, DTLMode::PerSpecies, n, seed)
    }

    /// Compute all pairwise distances between nodes in the species tree.
    #[pyo3(signature = (distance_type, leaves_only=true))]
    fn pairwise_distances(
        &self,
        py: Python,
        distance_type: &str,
        leaves_only: bool,
    ) -> PyResult<PyObject> {
        let dist_type = parse_distance_type(distance_type)?;

        let distances = self
            .tree
            .pairwise_distances(dist_type, leaves_only)
            .map_err(|e| {
                PyValueError::new_err(format!("Failed to compute pairwise distances: {}", e))
            })?;

        let node1: Vec<&str> = distances.iter().map(|d| d.node1).collect();
        let node2: Vec<&str> = distances.iter().map(|d| d.node2).collect();
        let dist: Vec<f64> = distances.iter().map(|d| d.distance).collect();

        let pandas = super::import_pymodule(py, "pandas")?;
        let dict = pyo3::types::PyDict::new(py);

        dict.set_item("node1", node1)?;
        dict.set_item("node2", node2)?;
        dict.set_item("distance", dist)?;

        let df = pandas.call_method1("DataFrame", (dict,))?;
        Ok(df.into())
    }

    /// Save pairwise distances between nodes to a CSV file.
    #[pyo3(signature = (filepath, distance_type, leaves_only=true))]
    fn save_pairwise_distances_csv(
        &self,
        filepath: &str,
        distance_type: &str,
        leaves_only: bool,
    ) -> PyResult<()> {
        use crate::metric_functions::{DistanceType, PairwiseDistance};

        let dist_type = match distance_type.to_lowercase().as_str() {
            "topological" | "topo" => DistanceType::Topological,
            "metric" | "branch" | "patristic" => DistanceType::Metric,
            _ => {
                return Err(PyValueError::new_err(format!(
                    "Invalid distance_type '{}'. Use 'topological' or 'metric'.",
                    distance_type
                )))
            }
        };

        let distances = self
            .tree
            .pairwise_distances(dist_type, leaves_only)
            .map_err(|e| {
                PyValueError::new_err(format!("Failed to compute pairwise distances: {}", e))
            })?;

        let mut csv = String::from(PairwiseDistance::csv_header());
        csv.push('\n');
        for d in &distances {
            csv.push_str(&d.to_csv_row());
            csv.push('\n');
        }

        fs::write(filepath, csv)
            .map_err(|e| PyValueError::new_err(format!("Failed to write CSV file: {}", e)))?;

        Ok(())
    }

    /// Compute ghost branch lengths for a sampled species tree.
    fn compute_ghost_lengths(
        &self,
        py: Python,
        sampled_leaf_names: Vec<String>,
    ) -> PyResult<PyObject> {
        use crate::induced_transfers::ghost_lengths;
        let (sampled_tree, ghosts) = ghost_lengths(&self.tree, &sampled_leaf_names)
            .map_err(|e| pyo3::exceptions::PyValueError::new_err(e.to_string()))?;

        let node_index: Vec<usize> = (0..sampled_tree.nodes.len()).collect();
        let node_name: Vec<&str> = sampled_tree.nodes.iter().map(|n| n.name.as_str()).collect();

        let pandas = super::import_pymodule(py, "pandas")?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("node_index", node_index)?;
        dict.set_item("node_name", node_name)?;
        dict.set_item("ghost_length", ghosts)?;

        let df = pandas.call_method1("DataFrame", (dict,))?;
        Ok(df.into())
    }

    /// Compute induced transfers from an externally-supplied list of transfer events.
    ///
    /// Mirrors `PyGeneTree.compute_induced_transfers`, but takes the transfer
    /// events as input instead of pulling them from a simulated gene tree.
    /// Use this when the events come from a file or another simulator.
    ///
    /// Args:
    ///     sampled_leaf_names: Names of species leaves to keep.
    ///     transfers: List of `(time, gene_id, donor_species_name, recipient_species_name)`.
    ///     mode: "projection" or "damien". "induced_tr" requires a complete
    ///         gene history and is only supported by `PyGeneTree`.
    ///     remove_undetectable: Whether to filter undetectable transfers.
    ///
    /// Returns:
    ///     A pandas DataFrame with the same columns as
    ///     `PyGeneTree.compute_induced_transfers`: `time`, `gene_id`,
    ///     `from_species_complete`, `to_species_complete`,
    ///     `from_species_sampled`, `to_species_sampled`.
    #[pyo3(signature = (sampled_leaf_names, transfers, mode="projection", remove_undetectable=false))]
    fn compute_induced_transfers(
        &self,
        py: Python,
        sampled_leaf_names: Vec<String>,
        transfers: Vec<(f64, usize, String, String)>,
        mode: &str,
        remove_undetectable: bool,
    ) -> PyResult<PyObject> {
        use crate::dtl::DTLEvent;
        use crate::induced_transfers::{
            induced_transfers_with_algorithm, InducedTransferAlgorithm,
        };

        // Resolve species names → indices in self.tree (single pass).
        let mut name_to_idx: std::collections::HashMap<&str, usize> =
            std::collections::HashMap::with_capacity(self.tree.nodes.len());
        for (idx, node) in self.tree.nodes.iter().enumerate() {
            name_to_idx.insert(node.name.as_str(), idx);
        }

        let mut events: Vec<DTLEvent> = Vec::with_capacity(transfers.len());
        for (time, gene_id, from_name, to_name) in &transfers {
            let from_species = *name_to_idx.get(from_name.as_str()).ok_or_else(|| {
                PyValueError::new_err(format!("Unknown donor species '{}'", from_name))
            })?;
            let to_species = *name_to_idx.get(to_name.as_str()).ok_or_else(|| {
                PyValueError::new_err(format!("Unknown recipient species '{}'", to_name))
            })?;
            events.push(DTLEvent::Transfer {
                time: *time,
                gene_id: *gene_id,
                species_id: from_species,
                from_species,
                to_species,
                // donor_child / recipient_child are unused by `induced_transfers`,
                // so we leave them as harmless placeholders.
                donor_child: 0,
                recipient_child: 0,
                vertical_recipient_parent: None,
            });
        }

        let algorithm =
            InducedTransferAlgorithm::parse_mode(mode).map_err(PyValueError::new_err)?;

        let induced = induced_transfers_with_algorithm(
            &self.tree,
            &sampled_leaf_names,
            &events,
            algorithm,
            remove_undetectable,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        // Build the sampled tree once so we can resolve sampled-side indices to names.
        let (sampled_tree, _) = extract_induced_subtree_by_names(&self.tree, &sampled_leaf_names)
            .map_err(|error| PyValueError::new_err(error.to_string()))?
            .ok_or_else(|| {
                PyValueError::new_err(
                    "Failed to extract induced subtree from sampled_leaf_names".to_string(),
                )
            })?;

        let time: Vec<f64> = induced.iter().map(|t| t.time).collect();
        let gene_id: Vec<usize> = induced.iter().map(|t| t.gene_id).collect();
        let from_complete: Vec<&str> = induced
            .iter()
            .map(|t| self.tree.nodes[t.from_species_complete].name.as_str())
            .collect();
        let to_complete: Vec<&str> = induced
            .iter()
            .map(|t| self.tree.nodes[t.to_species_complete].name.as_str())
            .collect();
        let from_sampled: Vec<Option<&str>> = induced
            .iter()
            .map(|t| {
                t.from_species_sampled
                    .map(|i| sampled_tree.nodes[i].name.as_str())
            })
            .collect();
        let to_sampled: Vec<Option<&str>> = induced
            .iter()
            .map(|t| {
                t.to_species_sampled
                    .map(|i| sampled_tree.nodes[i].name.as_str())
            })
            .collect();

        let pandas = super::import_pymodule(py, "pandas")?;
        let dict = pyo3::types::PyDict::new(py);
        dict.set_item("time", time)?;
        dict.set_item("gene_id", gene_id)?;
        dict.set_item("from_species_complete", from_complete)?;
        dict.set_item("to_species_complete", to_complete)?;
        dict.set_item("from_species_sampled", from_sampled)?;
        dict.set_item("to_species_sampled", to_sampled)?;

        let df = pandas.call_method1("DataFrame", (dict,))?;
        Ok(df.into())
    }

    /// Compute the Robinson-Foulds distance to another species tree.
    fn robinson_foulds(&self, other: &PySpeciesTree) -> PyResult<usize> {
        crate::robinson_foulds::robinson_foulds(&self.tree, &other.tree)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Compute the true unrooted Robinson-Foulds distance to another species tree.
    fn unrooted_robinson_foulds(&self, other: &PySpeciesTree) -> PyResult<usize> {
        crate::robinson_foulds::unrooted_robinson_foulds(&self.tree, &other.tree)
            .map_err(|e| PyValueError::new_err(e.to_string()))
    }

    /// Compute a stable hash for the unrooted species-tree topology.
    ///
    /// When `unlabeled` is true, leaf names are ignored and only the
    /// unrooted tree shape is hashed.
    #[pyo3(signature = (unlabeled=false))]
    fn unrooted_topology_hash(&self, unlabeled: bool) -> PyResult<u64> {
        if unlabeled {
            self.tree
                .unrooted_shape_hash()
                .map_err(|e| PyValueError::new_err(e.to_string()))
        } else {
            self.tree
                .unrooted_topology_hash()
                .map_err(|e| PyValueError::new_err(e.to_string()))
        }
    }

    /// Find the index of a node by its name.
    fn find_node_index(&self, name: &str) -> PyResult<usize> {
        self.tree
            .nodes
            .iter()
            .position(|n| n.name == name)
            .ok_or_else(|| PyValueError::new_err(format!("Node '{}' not found", name)))
    }
}

// ============================================================================
// Species Tree Node and Iterator
// ============================================================================

/// A single node from a species tree, exposed to Python.
#[pyclass]
#[derive(Clone)]
pub struct PySpeciesNode {
    name: String,
    index: usize,
    depth: Option<f64>,
    length: f64,
    left_child: Option<usize>,
    right_child: Option<usize>,
    parent: Option<usize>,
    bd_event: Option<crate::bd::BDEvent>,
}

#[pymethods]
impl PySpeciesNode {
    #[getter]
    fn name(&self) -> &str {
        &self.name
    }
    #[getter]
    fn index(&self) -> usize {
        self.index
    }
    #[getter]
    fn depth(&self) -> Option<f64> {
        self.depth
    }
    #[getter]
    fn length(&self) -> f64 {
        self.length
    }
    #[getter]
    fn left_child(&self) -> Option<usize> {
        self.left_child
    }
    #[getter]
    fn right_child(&self) -> Option<usize> {
        self.right_child
    }
    #[getter]
    fn parent(&self) -> Option<usize> {
        self.parent
    }
    #[getter]
    fn bd_event(&self) -> Option<String> {
        self.bd_event.map(|e| format!("{:?}", e))
    }

    fn __repr__(&self) -> String {
        format!(
            "SpeciesNode(name='{}', index={}, depth={:?}, length={:.6})",
            self.name, self.index, self.depth, self.length
        )
    }
}

/// Iterator over species tree nodes in a given traversal order.
#[pyclass]
pub struct PySpeciesTreeIter {
    tree: Arc<FlatTree>,
    indices: Vec<usize>,
    pos: usize,
}

#[pymethods]
impl PySpeciesTreeIter {
    fn __iter__(slf: PyRef<'_, Self>) -> PyRef<'_, Self> {
        slf
    }

    fn __next__(&mut self) -> Option<PySpeciesNode> {
        if self.pos >= self.indices.len() {
            return None;
        }
        let idx = self.indices[self.pos];
        self.pos += 1;
        let node = &self.tree.nodes[idx];
        Some(PySpeciesNode {
            name: node.name.clone(),
            index: idx,
            depth: node.depth,
            length: node.length,
            left_child: node.left_child,
            right_child: node.right_child,
            parent: node.parent,
            bd_event: node.bd_event,
        })
    }
}
