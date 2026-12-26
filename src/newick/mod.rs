//! rustree/src/newick/mod.rs

mod parser;

pub use parser::parse_newick;
pub(crate) use parser::push_length_fixed6;
