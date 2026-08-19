//! Building the extended graph: splitting the leaf set, splicing transfer nodes
//! into the species-tree edges, and marking the extinct part of the result.

use super::super::event::RawTransferEvent;
use super::node_id::ExtendedNodeId;
use crate::error::RustreeError;
use crate::node::{FlatTree, TraversalOrder};
use std::collections::{HashMap, HashSet};

pub(super) struct LeafPartition {
    pub(super) ghost_leaf_indices: HashSet<usize>,
    pub(super) non_ghost_leaf_indices: Vec<usize>,
}

impl LeafPartition {
    pub(super) fn new(tree: &FlatTree, sampled_leaf_names: &[String]) -> Self {
        let sampled_name_set: HashSet<&str> =
            sampled_leaf_names.iter().map(|s| s.as_str()).collect();
        let mut ghost_leaf_indices = HashSet::new();
        let mut non_ghost_leaf_indices = Vec::new();

        for idx in collect_leaf_order(tree) {
            if sampled_name_set.contains(tree.nodes[idx].name.as_str()) {
                non_ghost_leaf_indices.push(idx);
            } else {
                ghost_leaf_indices.insert(idx);
            }
        }

        Self {
            ghost_leaf_indices,
            non_ghost_leaf_indices,
        }
    }
}

pub(super) struct ExtendedTransferGraph {
    pub(super) edges: Vec<(ExtendedNodeId, ExtendedNodeId)>,
    pub(super) child_to_parent: HashMap<ExtendedNodeId, ExtendedNodeId>,
    pub(super) transfer_node_info: HashMap<ExtendedNodeId, (f64, usize)>,
}

impl ExtendedTransferGraph {
    pub(super) fn new(
        tree: &FlatTree,
        transfer_events: &[RawTransferEvent],
    ) -> Result<Self, RustreeError> {
        let mut edges: Vec<(ExtendedNodeId, ExtendedNodeId)> = tree
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(child, n)| {
                n.parent
                    .map(|p| (ExtendedNodeId::Original(p), ExtendedNodeId::Original(child)))
            })
            .collect();

        let mut transfer_node_info = HashMap::new();
        for (k, tr) in transfer_events.iter().enumerate() {
            split_edge_with_transfer_nodes(&mut edges, tr.from_species, tr.to_species, k)?;
            transfer_node_info.insert(ExtendedNodeId::Recipient(k), (tr.time, tr.gene_id));
        }

        let child_to_parent = edges.iter().map(|&(p, c)| (c, p)).collect();

        Ok(Self {
            edges,
            child_to_parent,
            transfer_node_info,
        })
    }

    pub(super) fn all_nodes(&self, root: usize) -> HashSet<ExtendedNodeId> {
        let mut nodes = HashSet::new();
        for &(parent, child) in &self.edges {
            nodes.insert(parent);
            nodes.insert(child);
        }
        nodes.insert(ExtendedNodeId::Original(root));
        nodes
    }

    pub(super) fn transfer_metadata(
        &self,
        recipient: ExtendedNodeId,
    ) -> Result<(f64, usize), RustreeError> {
        self.transfer_node_info
            .get(&recipient)
            .copied()
            .ok_or_else(|| {
                RustreeError::Tree(format!(
                    "Missing transfer metadata for recipient-side transfer node {}",
                    recipient
                ))
            })
    }
}

pub(super) fn compute_extinct_nodes(
    complete_tree: &FlatTree,
    graph: &ExtendedTransferGraph,
    leaf_partition: &LeafPartition,
) -> HashSet<ExtendedNodeId> {
    let all_extended_nodes = graph.all_nodes(complete_tree.root);
    let non_ghost_tips: HashSet<ExtendedNodeId> = leaf_partition
        .non_ghost_leaf_indices
        .iter()
        .copied()
        .map(ExtendedNodeId::Original)
        .collect();
    let mut extinct_nodes: HashSet<ExtendedNodeId> = leaf_partition
        .ghost_leaf_indices
        .iter()
        .copied()
        .map(ExtendedNodeId::Original)
        .collect();

    // Damien-style extinction mask on the extended graph:
    // nodes that are not ancestors of any non-ghost tip are extinct.
    let mut non_extinct_extended: HashSet<ExtendedNodeId> = HashSet::new();
    for &tip in &leaf_partition.non_ghost_leaf_indices {
        let mut cur = ExtendedNodeId::Original(tip);
        while let Some(parent) = graph.child_to_parent.get(&cur).copied() {
            non_extinct_extended.insert(parent);
            cur = parent;
        }
    }

    for &node in &all_extended_nodes {
        if !non_extinct_extended.contains(&node) && !non_ghost_tips.contains(&node) {
            extinct_nodes.insert(node);
        }
    }

    extinct_nodes
}

/// Leaf indices in left-to-right order.
///
/// `TraversalOrder::PostOrder` pushes the right child before the left, so
/// leaves come out in exactly the left-to-right order the previous recursive
/// walk produced (locked down by
/// `test_leaf_order_matches_recursive_left_to_right_walk`). The order matters:
/// it is the order in which tips are visited in `collect_damien_rows`, which
/// drives `already_dealt`.
pub(in crate::induced_transfers) fn collect_leaf_order(tree: &FlatTree) -> Vec<usize> {
    tree.iter_indices(TraversalOrder::PostOrder)
        .filter(|&idx| {
            tree.nodes[idx].left_child.is_none() && tree.nodes[idx].right_child.is_none()
        })
        .collect()
}

fn split_edge_with_transfer_nodes(
    edges: &mut Vec<(ExtendedNodeId, ExtendedNodeId)>,
    from: usize,
    to: usize,
    transfer_ordinal: usize,
) -> Result<(), RustreeError> {
    let from = ExtendedNodeId::Original(from);
    let to = ExtendedNodeId::Original(to);
    let recipient_node = ExtendedNodeId::Recipient(transfer_ordinal);
    let donor_node = ExtendedNodeId::Donor(transfer_ordinal);

    // Recipient split: p->to => p->recipient_k, recipient_k->to
    let rec_pos = edges
        .iter()
        .position(|&(_, c)| c == to)
        .ok_or_else(|| RustreeError::Tree(format!("Cannot find recipient edge for node {}", to)))?;
    let (rec_parent, _) = edges[rec_pos];
    edges.swap_remove(rec_pos);
    edges.push((rec_parent, recipient_node));
    edges.push((recipient_node, to));

    // Donor split: p->from => p->donor_k, donor_k->from
    let don_pos = edges
        .iter()
        .position(|&(_, c)| c == from)
        .ok_or_else(|| RustreeError::Tree(format!("Cannot find donor edge for node {}", from)))?;
    let (don_parent, _) = edges[don_pos];
    edges.swap_remove(don_pos);
    edges.push((don_parent, donor_node));
    edges.push((donor_node, from));

    Ok(())
}
