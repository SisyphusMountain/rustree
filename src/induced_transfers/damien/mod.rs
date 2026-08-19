//! The Damien-style algorithm.
//!
//! Splice a donor-side and a recipient-side node into the species tree for every
//! transfer, mark the branches that leave no sampled descendant as extinct, then
//! walk up from each sampled tip: every transfer node the lineage crosses on the
//! way to the root becomes one induced-transfer row.

mod graph;
mod node_id;
mod walk;

use self::graph::{compute_extinct_nodes, ExtendedTransferGraph, LeafPartition};
use self::node_id::{ExtendedNodeId, RawInducedTransfer};
use self::walk::collect_damien_rows;
use super::event::transfer_events_from_dtl;
use super::projection::SampleProjection;
use super::InducedTransfer;
use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::node::FlatTree;
use std::collections::{HashMap, HashSet};

#[cfg(test)]
pub(super) use self::graph::collect_leaf_order;

pub(super) fn induced_transfers_damien_style(
    complete_tree: &FlatTree,
    sampled_leaf_names: &[String],
    events: &[DTLEvent],
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let mut transfer_events = transfer_events_from_dtl(events, complete_tree.nodes.len())?;
    transfer_events.sort_by(|a, b| a.time.total_cmp(&b.time));

    if transfer_events.is_empty() {
        return Ok(Vec::new());
    }

    let projection = SampleProjection::new(complete_tree, sampled_leaf_names)?;
    let leaf_partition = LeafPartition::new(complete_tree, sampled_leaf_names);
    let graph = ExtendedTransferGraph::new(complete_tree, &transfer_events)?;
    let extinct_nodes = compute_extinct_nodes(complete_tree, &graph, &leaf_partition);
    let tr_lists = collect_damien_rows(
        complete_tree.root,
        &leaf_partition.non_ghost_leaf_indices,
        &graph,
        &extinct_nodes,
        remove_undetectable,
    )?;

    if tr_lists.is_empty() {
        return Ok(Vec::new());
    }

    let mut all_rows: Vec<RawInducedTransfer> = tr_lists.into_iter().flatten().collect();
    induced_transfers_from_damien_rows(&mut all_rows, &graph, &projection, remove_undetectable)
}

fn induced_transfers_from_damien_rows(
    all_rows: &mut [RawInducedTransfer],
    graph: &ExtendedTransferGraph,
    projection: &SampleProjection,
    remove_undetectable: bool,
) -> Result<Vec<InducedTransfer>, RustreeError> {
    let transfer_desc_map = closest_existing_desc_map(&graph.edges);
    all_rows.sort_by(|a, b| a.time.total_cmp(&b.time));
    let mut out = Vec::with_capacity(all_rows.len());

    for row in all_rows.iter().copied() {
        let from_complete = map_damien_node_to_complete_keep(
            row.donor,
            &transfer_desc_map,
            &projection.projection,
        )?;
        let to_complete = map_damien_node_to_complete_keep(
            row.recipient,
            &transfer_desc_map,
            &projection.projection,
        )?;

        let from_sampled = projection.sampled_index(from_complete)?;
        let to_sampled = projection.sampled_index(to_complete)?;

        if remove_undetectable {
            let (Some(fs), Some(ts)) = (from_sampled, to_sampled) else {
                continue;
            };
            if fs == ts {
                continue;
            }
            if are_sister_in_sampled_tree(&projection.sampled_tree, fs, ts)
                || are_direct_edge_in_sampled_tree(&projection.sampled_tree, fs, ts)
            {
                continue;
            }
        }

        out.push(InducedTransfer {
            time: row.time,
            gene_id: row.gene_id,
            from_species_complete: from_complete,
            to_species_complete: to_complete,
            from_species_sampled: from_sampled,
            to_species_sampled: to_sampled,
        });
    }

    Ok(out)
}

fn closest_existing_desc_map(
    edges: &[(ExtendedNodeId, ExtendedNodeId)],
) -> HashMap<ExtendedNodeId, ExtendedNodeId> {
    let sub: Vec<(ExtendedNodeId, ExtendedNodeId)> = edges
        .iter()
        .copied()
        .filter(|(p, _)| p.is_transfer())
        .collect();
    let next: HashMap<ExtendedNodeId, ExtendedNodeId> = sub.iter().map(|(p, c)| (*p, *c)).collect();

    let mut map = HashMap::new();
    for (start, first_child) in sub {
        let mut end = first_child;
        while let Some(n) = next.get(&end).copied() {
            end = n;
        }
        map.insert(start, end);
    }
    map
}

fn map_damien_node_to_complete_keep(
    node: ExtendedNodeId,
    transfer_desc_map: &HashMap<ExtendedNodeId, ExtendedNodeId>,
    projection: &[Option<usize>],
) -> Result<usize, RustreeError> {
    let mut cur = node;
    let mut seen = HashSet::new();

    loop {
        if !seen.insert(cur) {
            return Err(RustreeError::Tree(format!(
                "Cycle while remapping transfer node {}",
                cur
            )));
        }

        if cur.is_transfer() {
            if let Some(next) = transfer_desc_map.get(&cur).copied() {
                cur = next;
                continue;
            }
            return Err(RustreeError::Tree(format!(
                "No descendant mapping for transfer node {}",
                cur
            )));
        }
        let idx = cur.as_original_index()?;
        if idx >= projection.len() {
            return Err(RustreeError::Index(format!(
                "mapped complete-tree node {} is out of bounds for projection with {} nodes",
                idx,
                projection.len()
            )));
        }
        return projection[idx].ok_or_else(|| {
            RustreeError::Tree(format!("Node {} did not project onto sampled tree", idx))
        });
    }
}

fn are_sister_in_sampled_tree(tree: &FlatTree, from_idx: usize, to_idx: usize) -> bool {
    tree.nodes[from_idx].parent.is_some()
        && tree.nodes[from_idx].parent == tree.nodes[to_idx].parent
}

fn are_direct_edge_in_sampled_tree(tree: &FlatTree, from_idx: usize, to_idx: usize) -> bool {
    tree.nodes[from_idx].parent == Some(to_idx) || tree.nodes[to_idx].parent == Some(from_idx)
}
