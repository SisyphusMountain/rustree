//! I/O utilities for tree serialization and file operations.
//!
//! Four independent concerns live here:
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
//!   where several gene trees share one species tree.
//! - [`rectree_csv`] exports a reconciled tree as a column table
//!   ([`RecTreeColumns`]), which is also what the Python and R bindings hand to
//!   pandas and `data.frame`.
//!
//! Newick serialization does *not* live here: it sits with the parser as
//! inherent `to_newick` methods in [`crate::newick`].

pub mod csv;
pub mod recphyloxml;
pub mod rectree_csv;
pub mod rectree_xml;

pub use csv::{save_bd_events_to_csv, save_dtl_events_to_csv};
pub use recphyloxml::{
    parse_gene_tree_only, parse_gene_tree_only_file, parse_recphyloxml, parse_recphyloxml_file,
};
pub use rectree_csv::RecTreeColumns;
