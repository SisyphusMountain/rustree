//! Newick format parsing and serialization.
//!
//! [`parse_newick`] turns Newick text into [`Node`](crate::node::Node) values
//! using the PEG grammar in `newick.pest`. Serialization is the inherent
//! `to_newick` method on both [`Node`](crate::node::Node) and
//! [`FlatTree`](crate::node::FlatTree).
//!
//! # Supported subset
//!
//! The grammar accepts named and unnamed leaves, optional branch lengths,
//! internal-node labels, arbitrary whitespace, and single-quoted labels
//! (round-tripped with quoting on output).
//!
//! # Known limitations
//!
//! - **No polytomies.** The grammar accepts an internal node with any number of
//!   children, but the parser rejects more than two with an explicit
//!   `Non-binary node detected` error. This is not just a grammar restriction:
//!   [`Node`](crate::node::Node) and [`FlatNode`](crate::node::FlatNode)
//!   hard-code `left_child` / `right_child`, so polytomy support requires
//!   changing those structs.
//! - **No `[...]` comments**, which are part of the extended Newick format.
//! - Broader real-world format coverage is the main outstanding improvement for
//!   this module.

mod parser;

pub use parser::parse_newick;
