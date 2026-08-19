//! The raw transfer events every algorithm starts from, and their validation.

use super::InducedTransfer;
use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::node::RecTree;

#[derive(Clone, Copy, Debug)]
pub(super) struct RawTransferEvent {
    pub(super) time: f64,
    pub(super) gene_id: usize,
    pub(super) from_species: usize,
    pub(super) to_species: usize,
    pub(super) donor_child: usize,
    pub(super) recipient_child: usize,
    pub(super) vertical_recipient_parent: Option<usize>,
}

pub(super) fn transfer_events_from_dtl(
    events: &[DTLEvent],
    node_count: usize,
) -> Result<Vec<RawTransferEvent>, RustreeError> {
    let mut transfers = Vec::new();
    for event in events {
        if let DTLEvent::Transfer {
            time,
            gene_id,
            from_species,
            to_species,
            donor_child,
            recipient_child,
            vertical_recipient_parent,
            ..
        } = event
        {
            validate_species_index(*from_species, node_count, "donor species")?;
            validate_species_index(*to_species, node_count, "recipient species")?;
            transfers.push(RawTransferEvent {
                time: *time,
                gene_id: *gene_id,
                from_species: *from_species,
                to_species: *to_species,
                donor_child: *donor_child,
                recipient_child: *recipient_child,
                vertical_recipient_parent: *vertical_recipient_parent,
            });
        }
    }
    Ok(transfers)
}

pub(super) fn validate_species_index(
    idx: usize,
    node_count: usize,
    label: &str,
) -> Result<(), RustreeError> {
    if idx >= node_count {
        return Err(RustreeError::Index(format!(
            "{} index {} is out of bounds for complete tree with {} nodes",
            label, idx, node_count
        )));
    }
    Ok(())
}

pub(super) fn validate_gene_transfer_event(
    rec_tree: &RecTree,
    transfer: &RawTransferEvent,
) -> Result<(), RustreeError> {
    let gene_count = rec_tree.gene_tree.nodes.len();
    for (idx, label) in [
        (transfer.gene_id, "transfer gene_id"),
        (transfer.donor_child, "transfer donor_child"),
        (transfer.recipient_child, "transfer recipient_child"),
    ] {
        if idx >= gene_count {
            return Err(RustreeError::Index(format!(
                "{} index {} is out of bounds for gene tree with {} nodes",
                label, idx, gene_count
            )));
        }
    }
    if let Some(idx) = transfer.vertical_recipient_parent {
        if idx >= gene_count {
            return Err(RustreeError::Index(format!(
                "transfer vertical_recipient_parent index {} is out of bounds for gene tree with {} nodes",
                idx, gene_count
            )));
        }
    }

    if rec_tree.gene_tree.nodes[transfer.donor_child].parent != Some(transfer.gene_id) {
        return Err(RustreeError::Tree(format!(
            "transfer donor_child {} is not a child of gene_id {}",
            transfer.donor_child, transfer.gene_id
        )));
    }
    if rec_tree.gene_tree.nodes[transfer.recipient_child].parent != Some(transfer.gene_id) {
        return Err(RustreeError::Tree(format!(
            "transfer recipient_child {} is not a child of gene_id {}",
            transfer.recipient_child, transfer.gene_id
        )));
    }

    Ok(())
}

pub(super) fn undefined_induced_transfer(transfer: &RawTransferEvent) -> InducedTransfer {
    InducedTransfer {
        time: transfer.time,
        gene_id: transfer.gene_id,
        from_species_complete: transfer.from_species,
        to_species_complete: transfer.to_species,
        from_species_sampled: None,
        to_species_sampled: None,
    }
}
