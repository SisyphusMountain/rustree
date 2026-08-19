//! Helpers shared by more than one algorithm test module: tree construction,
//! canonical topology strings, and a deterministic, self-contained random
//! corpus.
//!
//! The corpus depends only on this module and the `FlatTree` arena layout,
//! never on the BD/DTL simulators, so the fingerprint it feeds
//! (`damien::test_damien_style_corpus_fingerprint`) is a stable regression lock
//! on the induced-transfer algorithms themselves.

use crate::dtl::DTLEvent;
use crate::newick::parse_newick;
use crate::node::{FlatNode, FlatTree};
use crate::sampling::extract_induced_subtree;
use std::collections::HashSet;

pub(super) fn make_tree(newick: &str) -> FlatTree {
    let mut tree = parse_newick(newick).unwrap();
    tree.assign_depths();
    tree
}

pub(super) fn canonical_topology(tree: &FlatTree, idx: usize) -> String {
    let mut parts = Vec::new();
    if let Some(left) = tree.nodes[idx].left_child {
        parts.push(canonical_topology(tree, left));
    }
    if let Some(right) = tree.nodes[idx].right_child {
        parts.push(canonical_topology(tree, right));
    }

    match parts.len() {
        0 => tree.nodes[idx].name.clone(),
        1 => parts.pop().unwrap(),
        _ => {
            parts.sort();
            format!("({})", parts.join(","))
        }
    }
}

pub(super) fn canonical_topology_for_induced_leaves(
    tree: &FlatTree,
    leaves: &HashSet<usize>,
) -> Option<String> {
    let (induced, _) = extract_induced_subtree(tree, leaves).ok()??;
    Some(canonical_topology(&induced, induced.root))
}

pub(super) fn canonical_topology_with_graft(
    tree: &FlatTree,
    idx: usize,
    graft_at: usize,
    graft_subtree: &str,
) -> String {
    if idx == graft_at {
        let base = canonical_topology(tree, idx);
        let mut parts = [base, graft_subtree.to_string()];
        parts.sort();
        return format!("({})", parts.join(","));
    }

    let mut parts = Vec::new();
    if let Some(left) = tree.nodes[idx].left_child {
        parts.push(canonical_topology_with_graft(
            tree,
            left,
            graft_at,
            graft_subtree,
        ));
    }
    if let Some(right) = tree.nodes[idx].right_child {
        parts.push(canonical_topology_with_graft(
            tree,
            right,
            graft_at,
            graft_subtree,
        ));
    }

    match parts.len() {
        0 => tree.nodes[idx].name.clone(),
        1 => parts.pop().unwrap(),
        _ => {
            parts.sort();
            format!("({})", parts.join(","))
        }
    }
}

pub(super) struct Lcg(u64);

impl Lcg {
    pub(super) fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(6364136223846793005).wrapping_add(1))
    }

    pub(super) fn next_u64(&mut self) -> u64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        self.0 >> 11
    }

    pub(super) fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }
}

/// Builds a random rooted binary tree with `n_leaves` leaves by repeatedly
/// splitting a random leaf.
pub(super) fn random_tree(rng: &mut Lcg, n_leaves: usize) -> FlatTree {
    let mut nodes = vec![FlatNode {
        name: "n0".into(),
        left_child: None,
        right_child: None,
        parent: None,
        depth: None,
        length: 0.0,
        bd_event: None,
    }];
    let mut leaves = vec![0usize];

    while leaves.len() < n_leaves {
        let pos = rng.below(leaves.len());
        let parent = leaves.swap_remove(pos);
        let left = nodes.len();
        let right = left + 1;
        for child in [left, right] {
            nodes.push(FlatNode {
                name: format!("n{child}"),
                left_child: None,
                right_child: None,
                parent: Some(parent),
                depth: None,
                length: 1.0 + (rng.below(9) as f64) / 10.0,
                bd_event: None,
            });
        }
        nodes[parent].left_child = Some(left);
        nodes[parent].right_child = Some(right);
        leaves.push(left);
        leaves.push(right);
    }

    let mut tree = FlatTree::try_new(nodes, 0).unwrap();
    tree.assign_depths();
    tree
}

pub(super) fn leaf_names(tree: &FlatTree) -> Vec<String> {
    tree.nodes
        .iter()
        .filter(|n| n.left_child.is_none() && n.right_child.is_none())
        .map(|n| n.name.clone())
        .collect()
}

/// Random transfer events between distinct non-root species.
pub(super) fn random_transfer_events(
    rng: &mut Lcg,
    tree: &FlatTree,
    count: usize,
) -> Vec<DTLEvent> {
    let n = tree.nodes.len();
    let mut events = Vec::new();
    for i in 0..count {
        let from = 1 + rng.below(n - 1);
        let mut to = 1 + rng.below(n - 1);
        if to == from {
            to = 1 + ((from) % (n - 1));
        }
        events.push(DTLEvent::Transfer {
            time: i as f64 + (rng.below(10) as f64) / 10.0,
            gene_id: i,
            species_id: from,
            from_species: from,
            to_species: to,
            donor_child: 0,
            recipient_child: 0,
            vertical_recipient_parent: None,
        });
    }
    events
}

pub(super) fn fnv1a(text: &str) -> u64 {
    let mut hash = 0xcbf29ce484222325u64;
    for byte in text.as_bytes() {
        hash ^= *byte as u64;
        hash = hash.wrapping_mul(0x100000001b3);
    }
    hash
}
