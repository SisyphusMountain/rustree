//! rustree/src/newick/mod.rs

mod parser;

pub(crate) use parser::newick_bytes;
pub use parser::parse_newick;
