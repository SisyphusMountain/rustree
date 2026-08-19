//! The tip-to-root walk that turns the extended graph into transfer rows.
//!
//! One walk per sampled tip, sharing `already_dealt` and `the_path` so each
//! branch of the tree is charged exactly once.

use super::graph::ExtendedTransferGraph;
use super::node_id::{ExtendedNodeId, RawInducedTransfer};
use crate::error::RustreeError;
use std::collections::{HashMap, HashSet};

pub(super) fn collect_damien_rows(
    root: usize,
    non_ghost_leaf_indices: &[usize],
    graph: &ExtendedTransferGraph,
    extinct_nodes: &HashSet<ExtendedNodeId>,
    remove_undetectable: bool,
) -> Result<Vec<Vec<RawInducedTransfer>>, RustreeError> {
    let root = ExtendedNodeId::Original(root);
    let mut already_dealt: HashSet<ExtendedNodeId> = HashSet::new();
    already_dealt.insert(root);
    let mut the_path: HashMap<ExtendedNodeId, ExtendedNodeId> = HashMap::new();
    the_path.insert(root, root);
    let mut tr_lists = Vec::new();

    for &tip in non_ghost_leaf_indices {
        let mut local_rows = collect_damien_rows_for_tip(
            ExtendedNodeId::Original(tip),
            graph,
            extinct_nodes,
            &mut already_dealt,
            &mut the_path,
        )?;

        if remove_undetectable {
            simplify_cross_back_transfers(&mut local_rows);
        }
        if !local_rows.is_empty() {
            tr_lists.push(local_rows);
        }
    }

    Ok(tr_lists)
}

/// Walks up from one sampled tip, emitting one row per transfer the lineage
/// crossed and collapsing runs of extinct nodes into `the_path`.
///
/// The walk carries two pieces of state, each of which is closed out by the
/// first surviving node above it: `pending_recipient` (the recipient-side node
/// of a transfer whose donor we have not reached yet) and `extinct_run` (the
/// extinct nodes seen since the last surviving one).
///
/// `the_path` maps an extended node to the node its path was redirected to — the
/// first non-extinct node reached above it, or whatever that node was itself
/// redirected to. Its keys are raw `ExtendedNodeId`s, exactly like
/// `already_dealt`: the donor-side and recipient-side nodes of transfer `k` are
/// two different places in the extended graph and must not share an entry.
fn collect_damien_rows_for_tip(
    tip: ExtendedNodeId,
    graph: &ExtendedTransferGraph,
    extinct_nodes: &HashSet<ExtendedNodeId>,
    already_dealt: &mut HashSet<ExtendedNodeId>,
    the_path: &mut HashMap<ExtendedNodeId, ExtendedNodeId>,
) -> Result<Vec<RawInducedTransfer>, RustreeError> {
    let mut s = tip;
    let mut pending_recipient: Option<ExtendedNodeId> = None;
    let mut extinct_run: Vec<ExtendedNodeId> = Vec::new();
    let mut local_rows = Vec::new();

    loop {
        let up = if s.is_recipient_side() {
            // Crossing a transfer: jump to its donor side. Only the first
            // recipient of a run is recorded; nested ones resolve to the same
            // donor.
            pending_recipient.get_or_insert(s);
            s.counterpart()
        } else if let Some(u) = graph.child_to_parent.get(&s).copied() {
            u
        } else {
            break;
        };

        if extinct_nodes.contains(&up) {
            extinct_run.push(up);
        } else {
            // `up` survives sampling, so it is the induced donor of any transfer
            // we were carrying and the destination of any extinct run below it.
            if let Some(recipient) = pending_recipient.take() {
                local_rows.push(transfer_row(graph, up, recipient)?);
            }
            if !extinct_run.is_empty() {
                extinct_run.push(up);
                for &node in &extinct_run {
                    the_path.insert(node, up);
                }
                extinct_run.clear();
            }
        }

        if already_dealt.contains(&up) {
            // An earlier tip already charged everything above `up`. Resolve
            // through wherever `up` itself was redirected to, and stop.
            let resolved = the_path.get(&up).copied().unwrap_or(up);
            if let Some(recipient) = pending_recipient.take() {
                local_rows.push(transfer_row(graph, resolved, recipient)?);
            }
            for &node in &extinct_run {
                the_path.insert(node, resolved);
            }
            break;
        }

        already_dealt.insert(up);
        s = up;
    }

    Ok(local_rows)
}

fn transfer_row(
    graph: &ExtendedTransferGraph,
    donor: ExtendedNodeId,
    recipient: ExtendedNodeId,
) -> Result<RawInducedTransfer, RustreeError> {
    let (time, gene_id) = graph.transfer_metadata(recipient)?;
    Ok(RawInducedTransfer {
        time,
        gene_id,
        donor,
        recipient,
    })
}

/// Drops every row that the next row immediately undoes: a transfer from X to Y
/// followed by one straight back from Y to X leaves no trace in the sampled
/// tree.
fn simplify_cross_back_transfers(rows: &mut Vec<RawInducedTransfer>) {
    let undone_by_next: Vec<bool> = rows
        .windows(2)
        .map(|pair| pair[0].donor == pair[1].recipient && pair[0].recipient == pair[1].donor)
        .collect();

    // The last row has no successor, so `get` returning `None` keeps it.
    let mut idx = 0;
    rows.retain(|_| {
        let keep = undone_by_next.get(idx) != Some(&true);
        idx += 1;
        keep
    });
}
