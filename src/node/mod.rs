//! Core tree data structures for phylogenetic trees.
//!
//! This module provides two tree representations:
//! - `Node`: Recursive tree with Box-based children (heap-allocated)
//! - `FlatTree`/`FlatNode`: Vector-based tree with index references
//!
//! Both representations support traversal (pre-order, in-order, post-order)
//! and can be converted between each other.

mod conversion;
pub mod gene_forest;
mod iter;
pub mod rectree;
mod traits;
pub(crate) mod view;

// Re-export iterator types
pub use iter::{advance_flat_tree, FlatTreeIndexIter, FlatTreeIter, FlatTreeState, NodeIter};

// Re-export traits
pub use traits::HasName;

// Re-export conversion functions
pub use conversion::{map_by_topology, rename_gene_tree};

// Re-export reconciliation types
pub use crate::io::rectree_csv::RecTreeColumns;
pub use gene_forest::{remap_gene_tree_indices, remap_transfer_recipients, GeneForest};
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
    /// Distance from the root of the tree, once [`FlatTree::assign_depths`] has
    /// been called. `None` when depths have not been computed yet, and reset to
    /// `None` by operations such as sampling and induced subtree extraction.
    ///
    /// One exception, and the reason to read this carefully: the birth-death
    /// simulator runs backwards from the present, so while it is building a tree
    /// it stores the opposite quantity in this field -- age before present, with
    /// every present-day leaf at 0.0 and the root at the largest value. That is
    /// why `simulate_bd_tree_bwd` is always followed by `assign_depths()`, which
    /// overwrites the field with the root-relative meaning documented above.
    /// Anything reading `depth` on a freshly simulated tree, before that call,
    /// gets ages, not depths.
    pub depth: Option<f64>,
    pub length: f64,
    /// Birth-death event type for this node (only set for species trees from BD simulation)
    pub bd_event: Option<crate::bd::BDEvent>,
}

/// A flat tree representation using a vector of nodes.
#[derive(Clone, Debug)]
pub struct FlatTree {
    pub nodes: Vec<FlatNode>,
    pub root: usize,
}

/// A node in a recursive (Box-based) tree representation.
#[derive(Clone, Debug)]
pub struct Node {
    pub name: String,
    pub left_child: Option<Box<Node>>,
    pub right_child: Option<Box<Node>>,
    pub depth: Option<f64>,
    pub length: f64,
}

/// Traversal order for tree iteration.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TraversalOrder {
    PreOrder,
    InOrder,
    PostOrder,
}
