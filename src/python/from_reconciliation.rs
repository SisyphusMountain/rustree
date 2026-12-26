//! Reconciled gene trees built from a species tree, a gene tree and per-node annotations.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

use crate::python::{PyGeneTree, PySpeciesTree};

/// Build a PyGeneTree from a species tree, gene tree, and per-node reconciliation annotations.
///
/// This allows constructing a fully annotated reconciled gene tree without going through
/// RecPhyloXML, e.g. from model predictions.
///
/// # Arguments
/// * `sp_newick` - Species tree in Newick format (string, not file path)
/// * `g_newick` - Gene tree in Newick format (string, not file path)
/// * `node_species` - Dict mapping gene node name -> species node name
/// * `node_events` - Dict mapping gene node name -> event code (0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss)
///
/// # Returns
/// A PyGeneTree with the given reconciliation annotations.
#[pyfunction]
#[pyo3(signature = (sp_newick, g_newick, node_species, node_events))]
pub fn from_reconciliation(
    sp_newick: &str,
    g_newick: &str,
    node_species: &Bound<'_, pyo3::types::PyDict>,
    node_events: &Bound<'_, pyo3::types::PyDict>,
) -> PyResult<PyGeneTree> {
    use crate::newick::parse_newick;
    use crate::node::rectree::{Event, RecTree};

    // Parse species tree
    let mut sp_nodes = parse_newick(sp_newick)
        .map_err(|e| PyValueError::new_err(format!("Failed to parse species Newick: {}", e)))?;
    let sp_root = sp_nodes
        .pop()
        .ok_or_else(|| PyValueError::new_err("No tree found in species Newick"))?;
    let mut sp_tree = sp_root.to_flat_tree();
    sp_tree.assign_depths();

    // Build species name -> index map
    let sp_name_to_idx: std::collections::HashMap<String, usize> = sp_tree
        .nodes
        .iter()
        .enumerate()
        .map(|(idx, node)| (node.name.clone(), idx))
        .collect();

    // Parse gene tree
    let mut g_nodes = parse_newick(g_newick)
        .map_err(|e| PyValueError::new_err(format!("Failed to parse gene Newick: {}", e)))?;
    let g_root = g_nodes
        .pop()
        .ok_or_else(|| PyValueError::new_err("No tree found in gene Newick"))?;
    let mut g_tree = g_root.to_flat_tree();
    g_tree.assign_depths();

    let n_gene_nodes = g_tree.nodes.len();

    // Build node_mapping and event_mapping
    let mut node_mapping: Vec<Option<usize>> = vec![None; n_gene_nodes];
    let mut event_mapping: Vec<Event> = vec![Event::Speciation; n_gene_nodes];

    for (idx, node) in g_tree.nodes.iter().enumerate() {
        let name = &node.name;

        // Species mapping
        if node_species.contains(name.as_str())? {
            let sp_name_obj = node_species.get_item(name.as_str())?.ok_or_else(|| {
                PyValueError::new_err(format!("Key '{}' disappeared from node_species", name))
            })?;
            let sp_name: String = sp_name_obj.extract()?;
            if let Some(&sp_idx) = sp_name_to_idx.get(&sp_name) {
                node_mapping[idx] = Some(sp_idx);
            } else {
                return Err(PyValueError::new_err(format!(
                    "Species '{}' (mapped from gene node '{}') not found in species tree",
                    sp_name, name
                )));
            }
        }
        // If not in dict, mapping stays None (unknown)

        // Event mapping
        if node_events.contains(name.as_str())? {
            let evt_obj = node_events.get_item(name.as_str())?.ok_or_else(|| {
                PyValueError::new_err(format!("Key '{}' disappeared from node_events", name))
            })?;
            let evt_code: i32 = evt_obj.extract()?;
            event_mapping[idx] = match evt_code {
                0 => Event::Speciation,
                1 => Event::Duplication,
                2 => Event::Transfer,
                3 => Event::Leaf,
                4 => Event::Loss,
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "Invalid event code {} for gene node '{}'. Expected one of 0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss",
                        evt_code, name
                    )));
                }
            };
        } else {
            // Default: leaf if no children, speciation otherwise
            event_mapping[idx] = if node.left_child.is_none() && node.right_child.is_none() {
                Event::Leaf
            } else {
                Event::Speciation
            };
        }
    }

    let rec_tree = RecTree::new_owned(sp_tree, g_tree, node_mapping, event_mapping);
    Ok(PyGeneTree {
        rec_tree: rec_tree.into(),
    })
}

/// Build a PyGeneTree from an ALREADY-PARSED species tree, a gene tree, and
/// per-node reconciliation annotations.
///
/// This is the parse-once variant of [`from_reconciliation`]: it takes a
/// `PySpeciesTree` (as returned by `parse_species_tree`) and reuses its shared
/// `Arc<FlatTree>` instead of re-parsing a species Newick string on every call.
/// The species name -> node-index map (and therefore the resulting
/// `node_mapping`), the gene-tree parsing, and the `event_mapping` are computed
/// exactly as in `from_reconciliation`, so results are identical while the
/// per-call species-tree parse is eliminated. This is the hot path when
/// building a `GeneForest` from ~1000 bootstrap gene trees that all share one
/// species tree.
///
/// # Arguments
/// * `sp_tree` - Parsed species tree (e.g. from `parse_species_tree`); its
///   `Arc<FlatTree>` is shared, not cloned.
/// * `g_newick` - Gene tree in Newick format (string, not file path)
/// * `node_species` - Dict mapping gene node name -> species node name
/// * `node_events` - Dict mapping gene node name -> event code (0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss)
///
/// # Returns
/// A PyGeneTree with the given reconciliation annotations, sharing `sp_tree`'s
/// species tree.
#[pyfunction]
#[pyo3(signature = (sp_tree, g_newick, node_species, node_events))]
pub fn from_reconciliation_with_tree(
    sp_tree: &PySpeciesTree,
    g_newick: &str,
    node_species: &Bound<'_, pyo3::types::PyDict>,
    node_events: &Bound<'_, pyo3::types::PyDict>,
) -> PyResult<PyGeneTree> {
    use crate::newick::parse_newick;
    use crate::node::rectree::{Event, RecTree};
    use std::sync::Arc;

    // Reuse the already-parsed species tree (shared Arc<FlatTree>), no re-parse.
    let sp_tree_arc = Arc::clone(&sp_tree.tree);

    // Build species name -> index map (identical to from_reconciliation).
    let sp_name_to_idx: std::collections::HashMap<String, usize> = sp_tree_arc
        .nodes
        .iter()
        .enumerate()
        .map(|(idx, node)| (node.name.clone(), idx))
        .collect();

    // Parse gene tree
    let mut g_nodes = parse_newick(g_newick)
        .map_err(|e| PyValueError::new_err(format!("Failed to parse gene Newick: {}", e)))?;
    let g_root = g_nodes
        .pop()
        .ok_or_else(|| PyValueError::new_err("No tree found in gene Newick"))?;
    let mut g_tree = g_root.to_flat_tree();
    g_tree.assign_depths();

    let n_gene_nodes = g_tree.nodes.len();

    // Build node_mapping and event_mapping
    let mut node_mapping: Vec<Option<usize>> = vec![None; n_gene_nodes];
    let mut event_mapping: Vec<Event> = vec![Event::Speciation; n_gene_nodes];

    for (idx, node) in g_tree.nodes.iter().enumerate() {
        let name = &node.name;

        // Species mapping
        if node_species.contains(name.as_str())? {
            let sp_name_obj = node_species.get_item(name.as_str())?.ok_or_else(|| {
                PyValueError::new_err(format!("Key '{}' disappeared from node_species", name))
            })?;
            let sp_name: String = sp_name_obj.extract()?;
            if let Some(&sp_idx) = sp_name_to_idx.get(&sp_name) {
                node_mapping[idx] = Some(sp_idx);
            } else {
                return Err(PyValueError::new_err(format!(
                    "Species '{}' (mapped from gene node '{}') not found in species tree",
                    sp_name, name
                )));
            }
        }
        // If not in dict, mapping stays None (unknown)

        // Event mapping
        if node_events.contains(name.as_str())? {
            let evt_obj = node_events.get_item(name.as_str())?.ok_or_else(|| {
                PyValueError::new_err(format!("Key '{}' disappeared from node_events", name))
            })?;
            let evt_code: i32 = evt_obj.extract()?;
            event_mapping[idx] = match evt_code {
                0 => Event::Speciation,
                1 => Event::Duplication,
                2 => Event::Transfer,
                3 => Event::Leaf,
                4 => Event::Loss,
                _ => {
                    return Err(PyValueError::new_err(format!(
                        "Invalid event code {} for gene node '{}'. Expected one of 0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss",
                        evt_code, name
                    )));
                }
            };
        } else {
            // Default: leaf if no children, speciation otherwise
            event_mapping[idx] = if node.left_child.is_none() && node.right_child.is_none() {
                Event::Leaf
            } else {
                Event::Speciation
            };
        }
    }

    let rec_tree = RecTree::new(sp_tree_arc, g_tree, node_mapping, event_mapping);
    Ok(PyGeneTree {
        rec_tree: rec_tree.into(),
    })
}
