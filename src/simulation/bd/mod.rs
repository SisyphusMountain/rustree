//! Birth-death process simulation for phylogenetic trees.
//!
//! [`simulate_bd_tree_bwd`] generates a species tree conditioned on a target
//! number of extant leaves, [`generate_events_from_tree`] and
//! [`generate_events_with_extinction`] recover the speciation/extinction event
//! sequence from an existing tree (useful for trees read from Newick, which
//! carry no event annotations), and the re-exported `save_events_to_csv` writes
//! that sequence out.
//!
//! # Known limitations
//!
//! Trees can only be generated with **constant** birth and death rates, using
//! the backward-time algorithm published by Tanja Stadler. There is no
//! forward-time simulator, and no time-varying, rate-shift, or trait-dependent
//! model. Adding further algorithms in the style of TreeSim or Tapestree.jl —
//! and, in neighbouring modules, species-tree analysis tools such as
//! maximum-likelihood birth-death parameter estimation and lineage-through-time
//! plots — is the intended direction for this module.

mod events;
mod simulation;
mod types;

// Re-export public API
pub use events::{generate_events_from_tree, generate_events_with_extinction};
pub use simulation::simulate_bd_tree_bwd;
pub use types::{BDEvent, TreeEvent};

// Re-export from io module for backward compatibility
pub use crate::io::save_bd_events_to_csv as save_events_to_csv;
