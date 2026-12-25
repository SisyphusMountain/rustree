#![allow(clippy::too_many_arguments)]
//! PySpeciesTree, PySpeciesNode, and PySpeciesTreeIter for Python bindings.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::process::Command;
use std::sync::Arc;

use crate::dtl::{
    prepare_simulation, simulate_dtl_iter_with_config, simulate_dtl_per_species,
    simulate_dtl_per_species_batch, BranchDTLRates, DTLConfig, DTLEvent, NearTransfers,
    PreparedDtlSimulation,
};
use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};
use crate::sampling::{
    extract_extant_subtree, extract_induced_subtree_by_names, find_leaf_indices_by_names,
    mark_nodes_postorder, NodeMark,
};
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

/// Configuration with a second kind of transfer when the three `near_transfer_*` values are given.
fn make_config(
    rates: [f64; 3],
    transfer_alpha: Option<f64>,
    replacement_transfer: Option<f64>,
    near: [Option<f64>; 3],
) -> PyResult<DTLConfig> {
    let [d, t, l] = rates;
    let config = DTLConfig::new(d, t, l, transfer_alpha, replacement_transfer);
    match near {
        [None, None, None] => config,
        [Some(rate), Some(alpha), Some(replacement)] => config.and_then(|config| {
            config.with_near_transfers(NearTransfers {
                rate,
                alpha,
                replacement,
            })
        }),
        _ => {
            return Err(PyValueError::new_err(
                "give all three of near_transfer_rate, near_transfer_alpha and \
                 near_transfer_replacement, or none",
            ))
        }
    }
    .map_err(|e| PyValueError::new_err(e.to_string()))
}

/// A rate of a batch: one number for all gene trees, or one value per gene tree.
#[derive(FromPyObject)]
enum BatchRate {
    Shared(f64),
    PerTree(Vec<f64>),
}

impl BatchRate {
    /// One value for each of the `n` gene trees.
    fn per_tree(self, name: &str, n: usize) -> PyResult<Vec<f64>> {
        match self {
            BatchRate::Shared(rate) => Ok(vec![rate; n]),
            BatchRate::PerTree(rates) if rates.len() == n => Ok(rates),
            BatchRate::PerTree(rates) => Err(PyValueError::new_err(format!(
                "{name} has {} values for {n} gene trees",
                rates.len()
            ))),
        }
    }
}

/// A species tree simulated under the birth-death process.
#[pyclass(name = "SpeciesTree", from_py_object)]
#[derive(Clone)]
pub struct PySpeciesTree {
    pub(crate) tree: Arc<FlatTree>,
}

/// Plumbing shared by the twelve `simulate_dtl*` methods below.
///
/// Those twelve are all genuinely distinct entry points -- one rate set or one
/// per branch, per-gene-copy or per-species, one tree or a batch or a lazy
/// iterator -- so they stay separate in the Python API. What they should not
/// each repeat is the bookkeeping that follows the simulation, which is
/// identical every time: re-attach the shared species tree and hand back the
/// right wrapper type.
impl PySpeciesTree {
    /// Attach this species tree and its events to one simulated gene tree.
    fn wrap_gene_tree(&self, mut rec_tree: RecTree, events: Vec<DTLEvent>) -> PyGeneTree {
        rec_tree.species_tree = Arc::clone(&self.tree);
        rec_tree.set_dtl_events(events);
        PyGeneTree { rec_tree }
    }

    /// Attach this species tree and their events to a batch of simulated gene trees.
    fn wrap_gene_forest(
        &self,
        rec_trees: Vec<RecTree>,
        all_events: Vec<Vec<DTLEvent>>,
        abandoned_draws: Vec<usize>,
    ) -> PyGeneForest {
        let gene_trees: Vec<RecTree> = rec_trees
            .into_iter()
            .zip(all_events)
            .map(|(mut rec_tree, events)| {
                rec_tree.species_tree = Arc::clone(&self.tree);
                rec_tree.set_dtl_events(events);
                rec_tree
            })
            .collect();

        PyGeneForest {
            forest: crate::node::gene_forest::GeneForest::from_rec_trees(
                Arc::clone(&self.tree),
                gene_trees,
            ),
            abandoned_draws,
        }
    }

    /// Build the lazy iterator from a prepared simulation.
    fn wrap_sim_iter(
        &self,
        prepared: PreparedDtlSimulation,
        origin_species: usize,
        config: DTLConfig,
        n: usize,
        require_extant: bool,
        mode: DTLMode,
        seed: Option<u64>,
    ) -> PyDtlSimIter {
        PyDtlSimIter {
            species_arc: prepared.species_tree,
            species_events: prepared.species_events,
            depths: prepared.depths,
            contemporaneity: prepared.contemporaneity,
            lca_depths: prepared.lca_depths,
            runtime: prepared.runtime,
            origin_species,
            config,
            n_simulations: n,
            require_extant,
            mode,
            rng: init_rng(seed),
            completed: 0,
        }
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
    fn to_newick(&self) -> PyResult<String> {
        let nwk = self
            .tree
            .to_newick()
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(nwk + ";")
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

    /// Per-node clades as ``{node_name: frozenset(descendant_leaf_names)}``.
    ///
    /// A clade is a naming-invariant branch identifier: branches of two
    /// differently-labelled trees over the same leaf set correspond iff their
    /// clades are equal. Useful for matching species branches across trees
    /// (e.g. a tree and its pruned/relabelled counterpart) without relying on
    /// internal node names.
    fn clades(&self, py: Python) -> PyResult<Py<PyAny>> {
        let clades = self.tree.node_clades();
        let dict = pyo3::types::PyDict::new(py);
        for (i, node) in self.tree.nodes.iter().enumerate() {
            let fs = pyo3::types::PyFrozenSet::new(py, clades[i].iter())?;
            dict.set_item(&node.name, fs)?;
        }
        Ok(dict.into())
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
    #[pyo3(signature = (n=None, fraction=None, seed=None))]
    fn sample_leaf_names(
        &self,
        n: Option<usize>,
        fraction: Option<f64>,
        seed: Option<u64>,
    ) -> PyResult<Vec<String>> {
        use rand::seq::SliceRandom;

        let extant_leaves = self.tree.get_extant_leaves();
        if extant_leaves.is_empty() {
            // Fall back to structural leaves for trees without bd_event annotations
            let all_leaves = self.tree.get_leaves();
            if all_leaves.is_empty() {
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
                    (all_leaves.len() as f64 * f).round() as usize
                }
                _ => {
                    return Err(PyValueError::new_err(
                        "Exactly one of 'n' or 'fraction' must be provided",
                    ))
                }
            };
            if count == 0 || count > all_leaves.len() {
                return Err(PyValueError::new_err(format!(
                    "Cannot sample {} leaves from {} available",
                    count,
                    all_leaves.len()
                )));
            }
            let mut rng = init_rng(seed);
            let names: Vec<String> = all_leaves
                .choose_multiple(&mut rng, count)
                .map(|n| n.name.clone())
                .collect();
            return Ok(names);
        }

        let count = match (n, fraction) {
            (Some(n), None) => n,
            (None, Some(f)) => {
                if !(0.0..=1.0).contains(&f) {
                    return Err(PyValueError::new_err(
                        "fraction must be between 0.0 and 1.0",
                    ));
                }
                (extant_leaves.len() as f64 * f).round() as usize
            }
            _ => {
                return Err(PyValueError::new_err(
                    "Exactly one of 'n' or 'fraction' must be provided",
                ))
            }
        };
        if count == 0 || count > extant_leaves.len() {
            return Err(PyValueError::new_err(format!(
                "Cannot sample {} leaves from {} extant leaves",
                count,
                extant_leaves.len()
            )));
        }

        let mut rng = init_rng(seed);
        let names: Vec<String> = extant_leaves
            .choose_multiple(&mut rng, count)
            .map(|n| n.name.clone())
            .collect();
        Ok(names)
    }

    /// Extract an induced subtree keeping only the specified leaf names.
    fn extract_induced_subtree_by_names(&self, names: Vec<String>) -> PyResult<PySpeciesTree> {
        if names.is_empty() {
            return Err(PyValueError::new_err("Leaf names list cannot be empty"));
        }

        let (induced_tree, _) = extract_induced_subtree_by_names(&self.tree, &names)
            .ok_or_else(|| PyValueError::new_err(
                "Failed to extract induced subtree (no matching leaves found or subtree extraction failed)"
            ))?;

        Ok(PySpeciesTree {
            tree: Arc::new(induced_tree),
        })
    }

    /// Extract only extant species from the tree (remove extinct lineages).
    fn sample_extant(&self) -> PyResult<PySpeciesTree> {
        let (extant_tree, _) = extract_extant_subtree(&self.tree).ok_or_else(|| {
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
            .write_newick(&mut writer)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        writer
            .write_all(b";")
            .map_err(|e| PyValueError::new_err(format!("Failed to write Newick file: {}", e)))?;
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
        let marking_nodes = sampled_species_names.is_some();

        let temp_dir = std::env::temp_dir();
        let nwk_path = temp_dir.join("rustree_species_temp.nwk");
        let svg_path = temp_dir.join("rustree_species_temp.svg");
        let conf_path = temp_dir.join("rustree_species_thirdkind.conf");

        // Write Newick to temp file
        let newick = self.to_newick()?;
        fs::write(&nwk_path, &newick)
            .map_err(|e| PyValueError::new_err(format!("Failed to write temp Newick: {}", e)))?;

        // Build thirdkind config file
        let mut conf_lines = Vec::new();
        if let Some(c) = color {
            conf_lines.push(format!("single_gene_color:{}", c));
        }
        if let Some(s) = fontsize {
            conf_lines.push(format!("gene_police_size:{}", s));
        }
        fs::write(&conf_path, conf_lines.join("\n"))
            .map_err(|e| PyValueError::new_err(format!("Failed to write config file: {}", e)))?;

        // Call thirdkind
        let mut cmd = Command::new("thirdkind");
        cmd.arg("--input-file")
            .arg(&nwk_path)
            .arg("-o")
            .arg(&svg_path)
            .arg("-c")
            .arg(&conf_path);

        if internal_names || marking_nodes {
            cmd.arg("-i");
        }
        if open_browser {
            cmd.arg("-b");
        }
        if landscape {
            cmd.arg("-L");
        }
        if let Some(c) = color {
            cmd.arg("-C").arg(c);
        }
        if let Some(t) = thickness {
            cmd.arg("-z").arg(t.to_string());
        }
        if let Some(s) = symbol_size {
            cmd.arg("-k").arg(s.to_string());
        }
        if let Some(c) = background {
            cmd.arg("-Q").arg(c);
        }

        let mut svg = crate::external::thirdkind::run(&mut cmd, svg_path.as_ref())?;

        // Post-process SVG to color node labels by NodeMark
        if let Some(ref names) = sampled_species_names {
            let keep_indices = find_leaf_indices_by_names(&self.tree, names);
            let mut marks = vec![NodeMark::Discard; self.tree.nodes.len()];
            mark_nodes_postorder(&self.tree, self.tree.root, &keep_indices, &mut marks);

            for (idx, node) in self.tree.nodes.iter().enumerate() {
                let node_color = match marks[idx] {
                    NodeMark::Keep => keep_color,
                    NodeMark::HasDescendant => has_descendant_color,
                    NodeMark::Discard => discard_color,
                };
                let new_attr = format!("class=\"gene\" style=\"fill: {}\"", node_color);
                let search = "class=\"gene\"";
                let name_pattern = format!("\n{}\n</text>", node.name);
                if let Some(pos) = svg.find(&name_pattern) {
                    if let Some(class_start) = svg[..pos].rfind(search) {
                        let class_end = class_start + search.len();
                        svg = format!("{}{}{}", &svg[..class_start], &new_attr, &svg[class_end..]);
                    }
                }
            }
        }

        if let Some(path) = filepath {
            fs::write(path, &svg)
                .map_err(|e| PyValueError::new_err(format!("Failed to write SVG file: {}", e)))?;
        }

        let _ = fs::remove_file(&nwk_path);
        let _ = fs::remove_file(&svg_path);
        let _ = fs::remove_file(&conf_path);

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
    ) -> PyResult<Py<PyAny>> {
        let svg = self.to_svg(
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
    fn get_bd_events(&self, py: Python, eps: Option<f64>) -> PyResult<Py<PyAny>> {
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
    fn get_ltt_data(&self, py: Python, eps: Option<f64>) -> PyResult<Py<PyAny>> {
        use crate::bd::{generate_events_from_tree, generate_events_with_extinction};
        use pyo3::types::PyDict;

        let mut events = match eps {
            Some(eps) => generate_events_with_extinction(&self.tree, eps),
            None => generate_events_from_tree(&self.tree),
        }
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        events.sort_by(|a, b| a.time.total_cmp(&b.time));

        let mut times = Vec::new();
        let mut lineages = Vec::new();

        let n_extant = self
            .tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();

        let mut current_lineages = n_extant;
        times.push(0.0);
        lineages.push(current_lineages);

        for event in events.iter() {
            match event.event_type.as_str() {
                "Leaf" => {
                    continue;
                }
                "Extinction" => {
                    current_lineages += 1;
                }
                "Speciation" => {
                    current_lineages -= 1;
                }
                _ => continue,
            }
            times.push(event.time);
            lineages.push(current_lineages);
        }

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

        let dict = ltt_data.cast_bound::<pyo3::types::PyDict>(py)?;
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
    /// `near_transfer_rate`, `near_transfer_alpha`, `near_transfer_replacement` (all three or
    /// none): a second kind of transfer with its own rate, distance decay and replacement
    /// probability.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, near_transfer_rate=None, near_transfer_alpha=None, near_transfer_replacement=None))]
    fn simulate_dtl(
        &self,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        near_transfer_rate: Option<f64>,
        near_transfer_alpha: Option<f64>,
        near_transfer_replacement: Option<f64>,
    ) -> PyResult<PyGeneTree> {
        let config = make_config(
            [lambda_d, lambda_t, lambda_l],
            transfer_alpha,
            replacement_transfer,
            [
                near_transfer_rate,
                near_transfer_alpha,
                near_transfer_replacement,
            ],
        )?;
        let mut rng = init_rng(seed);
        let (rec_tree, events) = simulate_dtl_iter_with_config(
            &self.tree,
            self.tree.root,
            config,
            1,
            require_extant,
            &mut rng,
        )
        .and_then(|trees| trees.single())
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_tree(rec_tree, events))
    }

    /// Simulate multiple gene trees efficiently with shared pre-computed data.
    ///
    /// Each rate is one number for all gene trees, or a list with one value per gene tree.
    /// The `near_transfer_*` values are those of `simulate_dtl`, the same for all gene trees.
    ///
    /// `max_alive_copies` (required, no default; `None` for no ceiling): abandon a history as soon
    /// as more than this many gene copies are alive at once. Abandoned histories are left out of
    /// the returned forest and their draw positions listed in its `abandoned_draws`. Until a
    /// history passes the ceiling the random stream is consumed as without one, so a batch with no
    /// abandoned history is identical to the batch without a ceiling. Not with `require_extant`.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, max_alive_copies, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None, near_transfer_rate=None, near_transfer_alpha=None, near_transfer_replacement=None))]
    fn simulate_dtl_batch(
        &self,
        n: usize,
        lambda_d: BatchRate,
        lambda_t: BatchRate,
        lambda_l: BatchRate,
        max_alive_copies: Option<usize>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
        near_transfer_rate: Option<f64>,
        near_transfer_alpha: Option<f64>,
        near_transfer_replacement: Option<f64>,
    ) -> PyResult<PyGeneForest> {
        if max_alive_copies.is_some() && require_extant {
            return Err(PyValueError::new_err(
                "max_alive_copies cannot be combined with require_extant=True",
            ));
        }
        let to_py = |e: RustreeError| PyValueError::new_err(e.to_string());
        let d = lambda_d.per_tree("lambda_d", n)?;
        let t = lambda_t.per_tree("lambda_t", n)?;
        let l = lambda_l.per_tree("lambda_l", n)?;
        let rates = (0..n).map(|i| [d[i], t[i], l[i]]).collect();
        let config = make_config(
            [0.0; 3],
            transfer_alpha,
            replacement_transfer,
            [
                near_transfer_rate,
                near_transfer_alpha,
                near_transfer_replacement,
            ],
        )?;
        let mut rng = init_rng(seed);
        let trees = simulate_dtl_iter_with_config(
            &self.tree,
            self.tree.root,
            config,
            n,
            require_extant,
            &mut rng,
        )
        .and_then(|trees| trees.with_family_rates(rates))
        .map_err(to_py)?;
        let (rec_trees, all_events, abandoned) = match max_alive_copies {
            Some(ceiling) => trees.collect_with_ceiling(ceiling).map_err(to_py)?,
            None => {
                let (rec_trees, all_events) = trees.collect_all().map_err(to_py)?;
                (rec_trees, all_events, Vec::new())
            }
        };
        Ok(self.wrap_gene_forest(rec_trees, all_events, abandoned))
    }

    /// Simulate one gene tree per seed on `n_threads` threads, under the per-gene-copy model
    /// (`per_species=False`) or the per-species model (`per_species=True`).
    ///
    /// Gene tree `i` draws from its own random stream seeded with `seeds[i]`, so the batch is the
    /// same for any `n_threads`. A history with more than `max_alive_copies` copies alive at once
    /// is abandoned (`None`: never); `abandoned_draws` lists the positions of abandoned seeds.
    #[pyo3(signature = (seeds, lambda_d, lambda_t, lambda_l, transfer_alpha, replacement_transfer, max_alive_copies, per_species, n_threads))]
    fn simulate_dtl_batch_parallel(
        &self,
        py: Python<'_>,
        seeds: Vec<u64>,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        max_alive_copies: Option<usize>,
        per_species: bool,
        n_threads: usize,
    ) -> PyResult<PyGeneForest> {
        validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
        validate_replacement_transfer(replacement_transfer)?;
        let config = DTLConfig::new(
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let tree = Arc::clone(&self.tree);
        let origin_species = tree.root;
        let simulate = if per_species {
            crate::dtl::simulate_dtl_per_species_batch_parallel
        } else {
            crate::dtl::simulate_dtl_batch_parallel
        };
        let (rec_trees, all_events, abandoned) = py
            .detach(|| {
                simulate(
                    &tree,
                    origin_species,
                    config,
                    &seeds,
                    max_alive_copies,
                    n_threads,
                )
            })
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        Ok(self.wrap_gene_forest(rec_trees, all_events, abandoned))
    }

    /// Simulate a gene tree using full branch-specific DTL rates and origination probabilities.
    ///
    /// Each vector must contain exactly one value per species-tree node. Node indices identify
    /// branches; the root node index represents the root stem branch.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_with_branch_rates(
        &self,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneTree> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let mut rng = init_rng(seed);

        let (rec_tree, events) = crate::dtl::simulate_dtl_with_branch_rates(
            &self.tree,
            branch_rates,
            transfer_alpha,
            replacement_transfer,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_tree(rec_tree, events))
    }

    /// Simulate multiple gene trees using full branch-specific DTL rates.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_batch_with_branch_rates(
        &self,
        n: usize,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneForest> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let mut rng = init_rng(seed);

        let (rec_trees, all_events) = crate::dtl::simulate_dtl_batch_with_branch_rates(
            &self.tree,
            branch_rates,
            transfer_alpha,
            replacement_transfer,
            n,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_forest(rec_trees, all_events, Vec::new()))
    }

    /// Simulate a gene tree using the Zombi-style per-species DTL model.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_per_species(
        &self,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneTree> {
        validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
        validate_replacement_transfer(replacement_transfer)?;
        let mut rng = init_rng(seed);
        let origin_species = self.tree.root;
        let (rec_tree, events) = simulate_dtl_per_species(
            &self.tree,
            origin_species,
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_tree(rec_tree, events))
    }

    /// Simulate multiple gene trees using the Zombi-style per-species DTL model.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_per_species_batch(
        &self,
        n: usize,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneForest> {
        validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
        validate_replacement_transfer(replacement_transfer)?;
        let mut rng = init_rng(seed);
        let origin_species = self.tree.root;
        let (rec_trees, all_events) = simulate_dtl_per_species_batch(
            &self.tree,
            origin_species,
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
            n,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_forest(rec_trees, all_events, Vec::new()))
    }

    /// Simulate a gene tree using the per-species model with full branch-specific rates.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_per_species_with_branch_rates(
        &self,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneTree> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let mut rng = init_rng(seed);

        let (rec_tree, events) = crate::dtl::simulate_dtl_per_species_with_branch_rates(
            &self.tree,
            branch_rates,
            transfer_alpha,
            replacement_transfer,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_tree(rec_tree, events))
    }

    /// Simulate multiple gene trees using the per-species model with full branch-specific rates.
    #[pyo3(signature = (n, lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, require_extant=false, seed=None))]
    fn simulate_dtl_per_species_batch_with_branch_rates(
        &self,
        n: usize,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyGeneForest> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let mut rng = init_rng(seed);

        let (rec_trees, all_events) = crate::dtl::simulate_dtl_per_species_batch_with_branch_rates(
            &self.tree,
            branch_rates,
            transfer_alpha,
            replacement_transfer,
            n,
            require_extant,
            &mut rng,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_gene_forest(rec_trees, all_events, Vec::new()))
    }

    /// Create a lazy iterator that generates gene trees one at a time (per-gene-copy model).
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None))]
    fn simulate_dtl_iter(
        &self,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
        validate_replacement_transfer(replacement_transfer)?;

        let origin_species = self.tree.root;
        let config = DTLConfig::new(
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let prepared = prepare_simulation(&self.tree, origin_species, &config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_sim_iter(
            prepared,
            origin_species,
            config,
            n,
            require_extant,
            DTLMode::PerGene,
            seed,
        ))
    }

    /// Create a lazy per-gene-copy DTL iterator using full branch-specific rates.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None))]
    fn simulate_dtl_iter_with_branch_rates(
        &self,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let origin_species = self.tree.root;
        let config =
            DTLConfig::with_branch_rates(branch_rates, transfer_alpha, replacement_transfer)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let prepared = prepare_simulation(&self.tree, origin_species, &config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_sim_iter(
            prepared,
            origin_species,
            config,
            n,
            require_extant,
            DTLMode::PerGene,
            seed,
        ))
    }

    /// Create a lazy iterator that generates gene trees one at a time (per-species model).
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None))]
    fn simulate_dtl_per_species_iter(
        &self,
        lambda_d: f64,
        lambda_t: f64,
        lambda_l: f64,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        validate_dtl_rates(lambda_d, lambda_t, lambda_l)?;
        validate_replacement_transfer(replacement_transfer)?;

        let origin_species = self.tree.root;
        let config = DTLConfig::new(
            lambda_d,
            lambda_t,
            lambda_l,
            transfer_alpha,
            replacement_transfer,
        )
        .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let prepared = prepare_simulation(&self.tree, origin_species, &config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_sim_iter(
            prepared,
            origin_species,
            config,
            n,
            require_extant,
            DTLMode::PerSpecies,
            seed,
        ))
    }

    /// Create a lazy per-species DTL iterator using full branch-specific rates.
    #[pyo3(signature = (lambda_d, lambda_t, lambda_l, origination_probability, transfer_alpha=None, replacement_transfer=None, n=1, require_extant=false, seed=None))]
    fn simulate_dtl_per_species_iter_with_branch_rates(
        &self,
        lambda_d: Vec<f64>,
        lambda_t: Vec<f64>,
        lambda_l: Vec<f64>,
        origination_probability: Vec<f64>,
        transfer_alpha: Option<f64>,
        replacement_transfer: Option<f64>,
        n: usize,
        require_extant: bool,
        seed: Option<u64>,
    ) -> PyResult<PyDtlSimIter> {
        validate_replacement_transfer(replacement_transfer)?;
        let branch_rates =
            make_branch_rates(lambda_d, lambda_t, lambda_l, origination_probability)?;
        let origin_species = self.tree.root;
        let config =
            DTLConfig::with_branch_rates(branch_rates, transfer_alpha, replacement_transfer)
                .map_err(|e| PyValueError::new_err(e.to_string()))?;
        let prepared = prepare_simulation(&self.tree, origin_species, &config)
            .map_err(|e| PyValueError::new_err(e.to_string()))?;

        Ok(self.wrap_sim_iter(
            prepared,
            origin_species,
            config,
            n,
            require_extant,
            DTLMode::PerSpecies,
            seed,
        ))
    }

    /// Compute all pairwise distances between nodes in the species tree.
    #[pyo3(signature = (distance_type, leaves_only=true))]
    fn pairwise_distances(
        &self,
        py: Python,
        distance_type: &str,
        leaves_only: bool,
    ) -> PyResult<Py<PyAny>> {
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
    ) -> PyResult<Py<PyAny>> {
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
    ) -> PyResult<Py<PyAny>> {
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
#[pyclass(name = "SpeciesNode")]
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
#[pyclass(name = "SpeciesTreeIter")]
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
