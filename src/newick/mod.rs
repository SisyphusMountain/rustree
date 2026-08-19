//! Newick format parsing and serialization.
//!
//! [`parse_newick`] turns Newick text into a [`FlatTree`](crate::node::FlatTree).
//! Serialization is the inherent `to_newick` / `to_newick_record` methods on
//! [`FlatTree`](crate::node::FlatTree).
//!
//! Both directions are **iterative**. The reader tracks open internal nodes on
//! an explicit stack and the writer walks the arena the same way, so neither
//! consumes call stack proportional to tree depth. Trees nested hundreds of
//! thousands of levels deep are handled without difficulty; the only limit is
//! available heap.
//!
//! # Supported subset
//!
//! Named and unnamed leaves, optional branch lengths (including negative and
//! exponent forms), internal-node labels, and single-quoted labels with `''`
//! escapes, round-tripped with quoting on output.
//!
//! Whitespace outside labels is insignificant, as in the informal Newick
//! spec — trees may span lines and a file's trailing newline is fine. A
//! **quoted** label may contain whitespace and it is preserved verbatim; the
//! writer quotes any label that needs it, so such names round-trip. An
//! unquoted label may not contain whitespace.
//!
//! Note one deliberate divergence from the 1986 convention: an underscore in an
//! unquoted label is kept as an underscore, **not** converted to a space. Gene
//! and species identifiers in this crate routinely carry underscores
//! (`n5_20`), and silently rewriting them would corrupt every such name.
//!
//! A singleton leaf must be named, so `;` is rejected as an empty tree while
//! `A;` is valid.
//!
//! # Known limitations
//!
//! - **No polytomies.** An internal node with more than two children is
//!   rejected. This is not merely a parser restriction:
//!   [`FlatNode`](crate::node::FlatNode) hard-codes `left_child` /
//!   `right_child`, so polytomy support requires changing that struct.
//! - **No `[...]` comments**, which are part of the extended Newick format.

mod scanner;
mod writer;

pub use scanner::parse_newick;
pub use writer::{DEFAULT_NEWICK_PRECISION, MAX_NEWICK_PRECISION};

use crate::error::RustreeError;
use crate::node::FlatTree;

/// Parses Newick and normalises depths — the single definition of what a
/// parsed tree's depths mean in this crate.
///
/// The **root stem length is zeroed before depths are assigned**. A rooted
/// tree's root stem is a branch leading into the tree from nothing, so it is
/// not part of any leaf's distance from the root: for `"(A:1,B:1):5;"` the root
/// has depth `0.0` and both leaves `1.0`, so `tree_height()` is `1.0`.
///
/// This matters beyond reporting — DTL simulation is driven by node depths, so
/// a caller that kept the root stem would simulate on a shifted timeline.
/// Every path that turns Newick text into a tree with depths should come
/// through here rather than re-implementing the sequence.
pub fn parse_newick_normalized(newick: &str) -> Result<FlatTree, RustreeError> {
    let mut tree = parse_newick(newick)?;
    tree.zero_root_length();
    tree.assign_depths();
    Ok(tree)
}
