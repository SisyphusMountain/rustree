//! Core tree data structures for phylogenetic trees.
//!
//! Trees are represented as `FlatTree`/`FlatNode`: an arena of nodes in a
//! `Vec`, with children referenced by index. Traversal (pre-order, in-order,
//! post-order) is supported and is iterative throughout, so tree depth never
//! consumes call stack.

use crate::error::RustreeError;

pub mod gene_forest;
mod iter;
mod lookup;
mod naming;
pub mod rectree;
mod traits;

// Re-export iterator types
pub use iter::{advance_flat_tree, FlatTreeIndexIter, FlatTreeIter, FlatTreeState};

// Re-export traits
pub use traits::HasName;

// Re-export node matching and name-transfer helpers.
pub use naming::{copy_gene_tree_node_names, map_node_indices_by_topology};

// Re-export reconciliation types
pub use crate::io::rectree_csv::RecTreeColumns;
pub use gene_forest::{remap_gene_tree_indices, GeneForest};
pub use rectree::{Event, RecTree};

// Re-export XML parsing functions (now in io module)
pub use crate::io::recphyloxml::{
    parse_gene_tree_only, parse_gene_tree_only_file, parse_recphyloxml, parse_recphyloxml_file,
};

// ============================================================================
// Core Data Structures
// ============================================================================

/// A node in a flat (vector-based) tree representation.
#[derive(Clone, Debug)]
pub struct FlatNode {
    pub name: String,
    pub left_child: Option<usize>,
    pub right_child: Option<usize>,
    pub parent: Option<usize>,
    /// Distance from the root of the tree.
    /// `None` when depths have not been computed yet.
    /// `Some(f64)` after `assign_depths()` has been called.
    /// Operations like sampling and induced subtree extraction may
    /// invalidate depths (reset to `None`).
    pub depth: Option<f64>,
    pub length: f64,
    /// Birth-death event type for this node (only set for species trees from BD simulation)
    pub bd_event: Option<crate::bd::BDEvent>,
}

/// A flat tree representation using a vector of nodes.
#[derive(Clone, Debug)]
pub struct FlatTree {
    pub(crate) nodes: Vec<FlatNode>,
    pub(crate) root: usize,
}

impl FlatTree {
    /// Build a non-empty rooted tree from an arena and its root index.
    ///
    /// A one-node tree is valid only when that node is a named leaf. This
    /// rejects empty serializations such as the Newick record `;` while still
    /// allowing genuine singleton trees such as `A;`.
    pub fn try_new(nodes: Vec<FlatNode>, root: usize) -> Result<Self, RustreeError> {
        if nodes.is_empty() {
            return Err(RustreeError::Tree(
                "A tree must contain at least one node".to_string(),
            ));
        }

        if root >= nodes.len() {
            return Err(RustreeError::Tree(format!(
                "Root index {root} is out of bounds for {} nodes",
                nodes.len()
            )));
        }

        if nodes.len() == 1 {
            let node = &nodes[root];
            if node.left_child.is_some() || node.right_child.is_some() {
                return Err(RustreeError::Tree(
                    "A single-node tree must be a leaf".to_string(),
                ));
            }
            if node.name.is_empty() {
                return Err(RustreeError::Tree(
                    "A single-node tree must have a leaf name".to_string(),
                ));
            }
        }

        Ok(Self { nodes, root })
    }

    /// Return all nodes in arena order.
    pub fn nodes(&self) -> &[FlatNode] {
        &self.nodes
    }

    /// Return the root node index.
    pub fn root(&self) -> usize {
        self.root
    }

    /// Return a node by arena index.
    pub fn node(&self, index: usize) -> Option<&FlatNode> {
        self.nodes.get(index)
    }

    /// Rename a node while preserving the named-singleton invariant.
    pub fn rename_node(
        &mut self,
        index: usize,
        name: impl Into<String>,
    ) -> Result<(), RustreeError> {
        let name = name.into();
        if self.nodes.len() == 1 && name.is_empty() {
            return Err(RustreeError::Tree(
                "A single-node tree must have a leaf name".to_string(),
            ));
        }

        let len = self.nodes.len();
        let node = self.nodes.get_mut(index).ok_or_else(|| {
            RustreeError::Index(format!(
                "Node index {index} is out of bounds for {len} nodes"
            ))
        })?;
        node.name = name;
        Ok(())
    }

    /// Set one node's branch length without exposing mutable topology fields.
    pub fn set_branch_length(&mut self, index: usize, length: f64) -> Result<(), RustreeError> {
        let len = self.nodes.len();
        let node = self.nodes.get_mut(index).ok_or_else(|| {
            RustreeError::Index(format!(
                "Node index {index} is out of bounds for {len} nodes"
            ))
        })?;
        node.length = length;
        Ok(())
    }
}

/// Traversal order for tree iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraversalOrder {
    PreOrder,
    InOrder,
    PostOrder,
}
