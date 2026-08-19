//! I/O utilities for tree serialization and file operations.
//!
//! Five independent concerns live here:
//!
//! - [`csv`] writes flat event logs: birth-death events
//!   ([`save_bd_events_to_csv`]) and DTL events ([`save_dtl_events_to_csv`]).
//! - [`recphyloxml`] *reads* RecPhyloXML into the components of a
//!   [`RecTree`](crate::node::RecTree) — species tree, gene tree, node mapping,
//!   event mapping — returned as a tuple so the caller assembles the `RecTree`
//!   through a checked constructor. It carries its own
//!   [`ParseError`](recphyloxml::ParseError), convertible into
//!   [`RustreeError`](crate::RustreeError).
//! - [`rectree_xml`] *writes* RecPhyloXML, including the multi-gene-tree form
//!   where several gene trees share one species tree. It also hosts
//!   [`RecTree::from_xml_file`](crate::node::RecTree::from_xml_file).
//! - [`rectree_newick`] *reads* the same reconciled structure from a pair of
//!   Newick strings plus name-keyed annotation maps
//!   ([`RecTree::from_newick_annotations`](crate::node::RecTree::from_newick_annotations)),
//!   for callers holding an event trace rather than an XML document. It carries
//!   its own [`ReconciliationError`](rectree_newick::ReconciliationError).
//! - [`rectree_csv`] exports a reconciled tree as a column table
//!   ([`RecTreeColumns`]), which is also what the Python and R bindings hand to
//!   pandas and `data.frame`.
//!
//! Newick *serialization* does not live here: it sits with the reader as the
//! inherent `to_newick` / `to_newick_record` methods in [`crate::newick`].
//! `rectree_newick` is about assembling a reconciliation, not about the Newick
//! grammar itself.

pub mod csv;
pub mod recphyloxml;
pub mod rectree_csv;
pub mod rectree_newick;
pub mod rectree_xml;

pub use csv::{save_bd_events_to_csv, save_dtl_events_to_csv};
pub use recphyloxml::{
    parse_gene_tree_only, parse_gene_tree_only_file, parse_recphyloxml, parse_recphyloxml_file,
};
pub use rectree_csv::RecTreeColumns;
pub use rectree_newick::ReconciliationError;
