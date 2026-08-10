//! Memory-compact gene forest for pruning large bootstrap families.
//!
//! `CompactGeneForest` is an **additive** companion to [`crate::python::forest::PyGeneForest`]
//! (`GeneForest`) specialised for the ghost-lineages workflow, where one family is
//! built from ~1000 bootstrap gene trees that all share the SAME leaf set and are
//! then pruned to many species-clades.
//!
//! The full `GeneForest` stores each bootstrap tree as a `RecTree` with a per-node
//! `String` name plus `node_mapping`/`event_mapping` vectors — ~20 MB resident for a
//! ~170-node/1000-tree family. Pruning + `to_newick`, however, only needs:
//!   * the gene-tree topology (index-based children),
//!   * the leaf gene names (identical across the 1000 trees -> interned ONCE), and
//!   * each leaf's species (to decide which leaves survive a clade prune).
//!
//! So this type keeps, per family: an interned leaf-name table, a parallel
//! leaf -> species-node-index table, and per tree a flat array of
//! `(left_child, right_child, name_ref)` — no per-node `String`, no annotations.
//! At prune time it reconstructs the exact `FlatTree` that
//! `from_reconciliation_with_tree` produced (same parse, same node order, `length`
//! is always `0.0` for these branch-length-free bootstrap trees) and reuses the
//! EXACT existing [`extract_induced_subtree`] + [`FlatTree::to_newick`] code, so the
//! pruned Newick output is bit-identical to the `GeneForest` path.
//!
//! Bootstrap ufboot gene trees carry no branch lengths and no internal labels, so
//! the reconstructed tree only needs correct `name`/`left_child`/`right_child`/`root`
//! (`length = 0.0`, `depth = None`, `parent` derived, `bd_event = None`); none of the
//! dropped fields are read by `extract_induced_subtree` or `to_newick`.

use std::collections::{HashMap, HashSet};
use std::sync::Arc;

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use pyo3::types::PyDict;

use crate::node::{FlatNode, FlatTree};
use crate::parse_newick;
use crate::python::PySpeciesTree;
use crate::sampling::extract_induced_subtree;

/// Sentinel for "no child" / "not a leaf" in the compact `u32` arrays.
const NONE_U32: u32 = u32::MAX;

/// One compact tree node: index-based children + interned leaf-name reference.
///
/// * Leaf: `left == right == NONE_U32`, `name_ref` = index into the family leaf table.
/// * Internal: `left`/`right` are child indices, `name_ref == NONE_U32` (name is `""`).
#[derive(Clone)]
struct CompactNode {
    left: u32,
    right: u32,
    name_ref: u32,
}

/// One bootstrap gene tree stored as a flat node array in the SAME node order that
/// `Node::to_flat_tree` produces (so reconstruction reproduces the original indices).
struct CompactTree {
    nodes: Vec<CompactNode>,
    root: u32,
}

/// Memory-compact, prune-only gene forest for one family.
#[pyclass]
pub struct CompactGeneForest {
    /// Shared full species tree (the forest's original species tree), NOT cloned.
    species_tree: Arc<FlatTree>,
    /// Interned gene leaf names, shared across all trees of the family.
    leaf_names: Vec<String>,
    /// Per interned leaf: its species-tree node index, or `None` if the leaf's
    /// species is not present in `node_species` (mirrors `node_mapping == None`).
    leaf_species: Vec<Option<usize>>,
    /// The compact bootstrap trees.
    trees: Vec<CompactTree>,
}

#[pymethods]
impl CompactGeneForest {
    /// Build a compact forest from an already-parsed species tree, the family's
    /// gene Newick strings, and a `gene-leaf-name -> species-name` map.
    ///
    /// This replicates the parse of `from_reconciliation_with_tree`
    /// (`parse_newick` -> `to_flat_tree`) and the species-mapping rule
    /// (`node_species.contains(name)` -> species index), then discards everything
    /// pruning does not need.
    ///
    /// # Arguments
    /// * `sp_tree` - Parsed species tree (its `Arc<FlatTree>` is shared, not cloned).
    /// * `gene_newicks` - Gene trees in Newick format (strings), one per bootstrap.
    /// * `node_species` - Dict mapping gene leaf name -> species node name. A single
    ///   dict is passed for the whole family; because every bootstrap tree has the
    ///   same leaf set this is identical to the per-tree dicts used by
    ///   `from_reconciliation_with_tree`.
    #[new]
    #[pyo3(signature = (sp_tree, gene_newicks, node_species))]
    fn new(
        sp_tree: &PySpeciesTree,
        gene_newicks: Vec<String>,
        node_species: &Bound<'_, PyDict>,
    ) -> PyResult<Self> {
        // Share the species tree's Arc (parse-once, like from_reconciliation_with_tree).
        let species_tree = Arc::clone(&sp_tree.tree);

        // Species name -> index over ALL species nodes (identical to
        // from_reconciliation_with_tree). Owned keys so the map does not borrow
        // `species_tree` (which is moved into `self`).
        let sp_name_to_idx: HashMap<String, usize> = species_tree
            .nodes
            .iter()
            .enumerate()
            .map(|(idx, node)| (node.name.clone(), idx))
            .collect();

        let mut interner: HashMap<String, u32> = HashMap::new();
        let mut leaf_names: Vec<String> = Vec::new();
        let mut leaf_species: Vec<Option<usize>> = Vec::new();
        let mut trees: Vec<CompactTree> = Vec::with_capacity(gene_newicks.len());

        for g_newick in &gene_newicks {
            // Parse EXACTLY as from_reconciliation_with_tree does.
            let mut g_nodes = parse_newick(g_newick).map_err(|e| {
                PyValueError::new_err(format!("Failed to parse gene Newick: {}", e))
            })?;
            let g_root = g_nodes
                .pop()
                .ok_or_else(|| PyValueError::new_err("No tree found in gene Newick"))?;
            let g_tree = g_root.to_flat_tree();
            // NOTE: assign_depths() is intentionally skipped — `depth` is never read by
            // extract_induced_subtree or to_newick, and prune recomputes it on its output.

            let mut cnodes = Vec::with_capacity(g_tree.nodes.len());
            for node in &g_tree.nodes {
                let is_leaf = node.left_child.is_none() && node.right_child.is_none();
                let name_ref = if is_leaf {
                    match interner.get(node.name.as_str()) {
                        Some(&idx) => idx,
                        None => {
                            let idx = leaf_names.len() as u32;
                            // Species index via the same dict lookup as
                            // from_reconciliation_with_tree; missing key -> None.
                            let sp_idx = if node_species.contains(node.name.as_str())? {
                                let sp_name_obj = node_species
                                    .get_item(node.name.as_str())?
                                    .ok_or_else(|| {
                                        PyValueError::new_err(format!(
                                            "Key '{}' disappeared from node_species",
                                            node.name
                                        ))
                                    })?;
                                let sp_name: String = sp_name_obj.extract()?;
                                match sp_name_to_idx.get(&sp_name) {
                                    Some(&i) => Some(i),
                                    None => {
                                        return Err(PyValueError::new_err(format!(
                                            "Species '{}' (mapped from gene node '{}') not \
                                             found in species tree",
                                            sp_name, node.name
                                        )));
                                    }
                                }
                            } else {
                                None
                            };
                            interner.insert(node.name.clone(), idx);
                            leaf_names.push(node.name.clone());
                            leaf_species.push(sp_idx);
                            idx
                        }
                    }
                } else {
                    NONE_U32
                };
                cnodes.push(CompactNode {
                    left: node.left_child.map(|c| c as u32).unwrap_or(NONE_U32),
                    right: node.right_child.map(|c| c as u32).unwrap_or(NONE_U32),
                    name_ref,
                });
            }
            trees.push(CompactTree {
                nodes: cnodes,
                root: g_tree.root as u32,
            });
        }

        Ok(CompactGeneForest {
            species_tree,
            leaf_names,
            leaf_species,
            trees,
        })
    }

    /// Number of bootstrap gene trees in the forest.
    fn __len__(&self) -> usize {
        self.trees.len()
    }

    /// Number of bootstrap gene trees in the forest.
    fn num_trees(&self) -> usize {
        self.trees.len()
    }

    /// Number of distinct interned leaf names for the family.
    fn num_leaves(&self) -> usize {
        self.leaf_names.len()
    }

    /// Prune every bootstrap tree to the target species tree's leaf set and return
    /// the pruned gene trees as Newick strings (each terminated with `;`), in the
    /// original tree order.
    ///
    /// Semantics match `GeneForest::prune_to_species_tree` + `PyGeneTree::to_newick`:
    /// a gene leaf survives iff its mapped species name is one of `target`'s leaf
    /// names; surviving degree-2 internal nodes are collapsed (branch lengths folded
    /// additively — all `0.0` here); a tree with no surviving leaf is dropped from
    /// the result (so the list may be shorter than `num_trees`).
    fn prune_to_species_tree(&self, target: &PySpeciesTree) -> PyResult<Vec<String>> {
        // Kept species = target's leaf names (a subset of self.species_tree's leaves).
        let target_leaf_names: HashSet<&str> = target
            .tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .map(|n| n.name.as_str())
            .collect();

        // keep_by_species[sp_idx] == true iff that full-species-tree node's name is a
        // kept target leaf. Mirrors find_gene_leaves_for_species' name-membership test.
        let keep_by_species: Vec<bool> = self
            .species_tree
            .nodes
            .iter()
            .map(|n| target_leaf_names.contains(n.name.as_str()))
            .collect();

        let mut out = Vec::with_capacity(self.trees.len());
        for ct in &self.trees {
            // Which gene leaves survive (by mapped species membership).
            let mut keep_leaves: HashSet<usize> = HashSet::new();
            for (i, cn) in ct.nodes.iter().enumerate() {
                let is_leaf = cn.left == NONE_U32 && cn.right == NONE_U32;
                if is_leaf && cn.name_ref != NONE_U32 {
                    if let Some(sp_idx) = self.leaf_species[cn.name_ref as usize] {
                        if keep_by_species[sp_idx] {
                            keep_leaves.insert(i);
                        }
                    }
                }
            }
            if keep_leaves.is_empty() {
                // Family dropped: no gene leaf maps to a kept species (matches
                // GeneForest::sample_leaves_with_survivors dropping the tree).
                continue;
            }

            // Reconstruct the exact FlatTree and reuse the existing prune + serialize.
            let gene_tree = self.reconstruct(ct);
            if let Some((pruned, _)) = extract_induced_subtree(&gene_tree, &keep_leaves) {
                let nwk = pruned
                    .to_newick()
                    .map_err(|e| PyValueError::new_err(e.to_string()))?;
                out.push(nwk + ";");
            }
            // extract_induced_subtree only returns None for an empty keep-set, which
            // we already handled; any other None is simply dropped (never expected).
        }
        Ok(out)
    }
}

impl CompactGeneForest {
    /// Rebuild the `FlatTree` that `from_reconciliation_with_tree` produced for this
    /// compact tree, in the same node order. `length = 0.0` (branch-length-free
    /// bootstrap trees), `depth = None`, `parent` derived, `bd_event = None` — none of
    /// which are read by `extract_induced_subtree` or `to_newick`.
    fn reconstruct(&self, ct: &CompactTree) -> FlatTree {
        let n = ct.nodes.len();
        let mut nodes: Vec<FlatNode> = Vec::with_capacity(n);
        for cn in &ct.nodes {
            let name = if cn.name_ref == NONE_U32 {
                String::new()
            } else {
                self.leaf_names[cn.name_ref as usize].clone()
            };
            nodes.push(FlatNode {
                name,
                left_child: if cn.left == NONE_U32 {
                    None
                } else {
                    Some(cn.left as usize)
                },
                right_child: if cn.right == NONE_U32 {
                    None
                } else {
                    Some(cn.right as usize)
                },
                parent: None,
                depth: None,
                length: 0.0,
                bd_event: None,
            });
        }
        // Derive parent pointers (structurally valid tree; parent is not read by the
        // prune/serialize path but we set it so the FlatTree is well-formed).
        for i in 0..n {
            let (l, r) = (nodes[i].left_child, nodes[i].right_child);
            if let Some(c) = l {
                nodes[c].parent = Some(i);
            }
            if let Some(c) = r {
                nodes[c].parent = Some(i);
            }
        }
        FlatTree {
            nodes,
            root: ct.root as usize,
        }
    }
}
