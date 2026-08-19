// Compute induced transfers: project transfer donors/recipients from a complete
// species tree onto a sampled subtree.
//
// Given a complete species tree, a subset of sampled leaf names, and a list of
// DTL events, we compute for each transfer the "induced donor" and "induced
// recipient" — the branches of the sampled tree that the original donor and
// recipient project onto.
//
// The three algorithms below share only the record type, the raw event list and
// the complete->sampled projection; each lives in its own module:
//
//   * `projection`  — project donor and recipient independently onto the
//                     nearest surviving node (also backs `ghost_lengths`).
//   * `induced_tr`  — resolve the transfer against the copy-resolved gene
//                     history and take species LCAs of the witnessing leaves.
//   * `damien`      — splice transfer nodes into the species tree and walk up
//                     from each sampled tip.

mod damien;
mod event;
mod induced_tr;
mod projection;

#[cfg(test)]
mod tests;

use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::node::{FlatTree, RecTree};

use damien::induced_transfers_damien_style;
use induced_tr::induced_transfers_induced_tr;
use projection::induced_transfers;

pub use projection::ghost_lengths;

/// An induced transfer: a transfer event with both complete-tree and
/// sampled-tree donor/recipient species.
#[derive(Clone, Debug)]
pub struct InducedTransfer {
    pub time: f64,
    pub gene_id: usize,
    /// Donor species index in the complete tree.
    pub from_species_complete: usize,
    /// Recipient species index in the complete tree.
    pub to_species_complete: usize,
    /// Induced donor: index in the sampled tree (None if projection fails).
    pub from_species_sampled: Option<usize>,
    /// Induced recipient: index in the sampled tree (None if projection fails).
    pub to_species_sampled: Option<usize>,
}

/// Algorithm mode for induced transfers.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum InducedTransferAlgorithm {
    /// Current rustree behavior: project every transfer event independently.
    Projection,
    /// Damien-style induced transfer inference on sampled lineages.
    DamienStyle,
    /// Copy-resolved induced transfer inference from `simulations/induced_tr.md`.
    InducedTr,
}

impl InducedTransferAlgorithm {
    pub fn parse_mode(mode: &str) -> Result<Self, RustreeError> {
        match mode.to_ascii_lowercase().as_str() {
            "projection" => Ok(Self::Projection),
            "damien" | "damien_style" | "damien-style" => Ok(Self::DamienStyle),
            "induced_tr" | "induced-tr" | "inducedtr" => Ok(Self::InducedTr),
            other => Err(RustreeError::Validation(format!(
                "Unknown mode '{}'. Expected 'projection', 'damien', or 'induced_tr'",
                other
            ))),
        }
    }
}

/// Computes induced transfers with explicit algorithm selection.
///
/// `remove_undetectable` only affects `DamienStyle` here: `Projection` ignores
/// it, and `InducedTr` is rejected by this entry point because it needs a
/// complete gene history — use
/// [`induced_transfers_with_algorithm_from_rec_tree`] for that mode.
pub fn induced_transfers_with_algorithm(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
    events: &[DTLEvent],
    algorithm: InducedTransferAlgorithm,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    match algorithm {
        InducedTransferAlgorithm::Projection => {
            induced_transfers(complete_tree, sampled_leaf_names, events)
        }
        InducedTransferAlgorithm::DamienStyle => induced_transfers_damien_style(
            complete_tree,
            sampled_leaf_names,
            events,
            remove_undetectable,
        ),
        InducedTransferAlgorithm::InducedTr => Err(RustreeError::Validation(
            "mode 'induced_tr' requires a gene history: run it on a gene tree (which carries its simulated DTL events) instead of on a species tree plus an event list".to_string(),
        )),
    }
}

/// Computes induced transfers with explicit algorithm selection when the
/// complete copy-resolved gene history is available.
pub fn induced_transfers_with_algorithm_from_rec_tree(
    rec_tree: &RecTree,
    sampled_leaf_names: &[String],
    algorithm: InducedTransferAlgorithm,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    match algorithm {
        InducedTransferAlgorithm::Projection | InducedTransferAlgorithm::DamienStyle => {
            let events = rec_tree.dtl_events.as_ref().ok_or_else(|| {
                RustreeError::Validation(
                    "DTL events not available for induced transfer computation".to_string(),
                )
            })?;
            induced_transfers_with_algorithm(
                &rec_tree.species_tree,
                sampled_leaf_names,
                events,
                algorithm,
                remove_undetectable,
            )
        }
        InducedTransferAlgorithm::InducedTr => {
            induced_transfers_induced_tr(rec_tree, sampled_leaf_names, remove_undetectable)
        }
    }
}
