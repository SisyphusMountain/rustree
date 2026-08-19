//! Node identifiers for the extended graph the Damien-style walk runs on.
//!
//! Each transfer splices two extra nodes into the species tree: a donor-side
//! node just above the donor branch and a recipient-side node just above the
//! recipient branch. [`ExtendedNodeId`] names those alongside the original
//! species-tree nodes.

use crate::error::RustreeError;

#[derive(Clone, Copy, Debug)]
pub(super) struct RawInducedTransfer {
    pub(super) time: f64,
    pub(super) gene_id: usize,
    pub(super) donor: ExtendedNodeId,
    pub(super) recipient: ExtendedNodeId,
}

/// A node of the extended graph: either a node of the complete species tree, or
/// one of the two nodes transfer `k` splices into it.
///
/// The two transfer variants carry the *transfer ordinal* — transfer `k` is the
/// `k`-th entry of the time-sorted event list — not a node index, so they can
/// never collide with an [`ExtendedNodeId::Original`].
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub(super) enum ExtendedNodeId {
    /// A node of the complete species tree, by its arena index.
    Original(usize),
    /// The node spliced above the donor branch of transfer `k`.
    Donor(usize),
    /// The node spliced above the recipient branch of transfer `k`.
    Recipient(usize),
}

impl ExtendedNodeId {
    pub(super) fn is_recipient_side(self) -> bool {
        matches!(self, Self::Recipient(_))
    }

    /// The other half of the same transfer. Original nodes have no counterpart
    /// and map to themselves; the walk only ever calls this on a `Recipient`.
    pub(super) fn counterpart(self) -> Self {
        match self {
            Self::Original(idx) => Self::Original(idx),
            Self::Donor(k) => Self::Recipient(k),
            Self::Recipient(k) => Self::Donor(k),
        }
    }

    pub(super) fn is_transfer(self) -> bool {
        !matches!(self, Self::Original(_))
    }

    pub(super) fn as_original_index(self) -> Result<usize, RustreeError> {
        match self {
            Self::Original(idx) => Ok(idx),
            other => Err(RustreeError::Tree(format!(
                "Unexpected transfer node {} where a species-tree node was required",
                other
            ))),
        }
    }
}

impl std::fmt::Display for ExtendedNodeId {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Original(idx) => write!(f, "{}", idx),
            Self::Donor(k) => write!(f, "donor#{}", k),
            Self::Recipient(k) => write!(f, "recipient#{}", k),
        }
    }
}
