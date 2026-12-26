//! Tree sampling utilities - extract induced subtrees from a subset of leaves.

use crate::error::RustreeError;
use crate::node::view::{GeneView, TreeView};
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use std::collections::{HashMap, HashSet};
use std::sync::Arc;

/// Status of a node during induced subtree extraction.
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum NodeMark {
    /// Node will be kept in the induced tree (sampled leaf or MRCA of sampled leaves)
    Keep,
    /// Node has descendants to keep but will be collapsed (not an MRCA)
    HasDescendant,
    /// Node and all its descendants will be discarded
    Discard,
}

/// Extracts the induced subtree containing only the specified leaves.
///
/// The induced subtree contains:
/// - All leaves in `keep_leaves`
/// - All internal nodes that are MRCAs of kept leaves (nodes where both subtrees have kept descendants)
///
/// Internal nodes with only one subtree containing kept leaves are collapsed
/// (their branch length is added to the descendant).
///
/// # Arguments
/// * `tree` - The original tree
/// * `keep_leaf_indices` - Set of leaf node indices to keep
///
/// # Returns
/// A new `FlatTree` containing only the induced subtree, or `None` if no leaves are kept.
/// The returned `Vec<Option<usize>>` maps original node indices to new node indices
/// (`old_to_new[old_idx] = Some(new_idx)` for kept nodes, `None` for discarded/collapsed nodes).
#[must_use]
pub fn extract_induced_subtree(
    tree: &FlatTree,
    keep_leaf_indices: &HashSet<usize>,
) -> Option<(FlatTree, Vec<Option<usize>>)> {
    if keep_leaf_indices.is_empty() {
        return None;
    }

    MarkedTree::new(tree, |i| keep_leaf_indices.contains(&i)).map(MarkedTree::with_mapping)
}

/// Keep the selection separate from construction. A caller that needs a
/// mapping can fill it in preorder. Reconciliations can instead append the
/// annotations directly, without first building and then inverting a map.
pub(crate) struct MarkedTree<'a, T = FlatTree> {
    tree: &'a T,
    marks: Vec<NodeMark>,
    kept: usize,
}

impl<'a, T: TreeView> MarkedTree<'a, T> {
    pub fn new(tree: &'a T, keep_leaf: impl Fn(usize) -> bool) -> Option<Self> {
        if tree.len() == 0 {
            return None;
        }
        let mut marks = vec![NodeMark::Discard; tree.len()];
        let kept = mark_where(tree, tree.root(), &keep_leaf, &mut marks);
        (kept != 0).then_some(Self { tree, marks, kept })
    }

    pub fn extant_genes(tree: &'a T, events: &[Event]) -> Option<Self> {
        Self::new(tree, |i| events[i] == Event::Leaf)
    }

    pub fn build(self, mut record: impl FnMut(usize, usize)) -> FlatTree {
        let mut nodes = Vec::with_capacity(self.kept);
        build_induced_tree(
            self.tree,
            self.tree.root(),
            None,
            0.0,
            &self.marks,
            &mut nodes,
            &mut record,
        );
        debug_assert_eq!(nodes.len(), self.kept);
        FlatTree { nodes, root: 0 }
    }

    fn with_mapping(self) -> (FlatTree, Vec<Option<usize>>) {
        let mut mapping = vec![None; self.tree.len()];
        let tree = self.build(|old, new| mapping[old] = Some(new));
        (tree, mapping)
    }

    /// The original event log no longer describes the pruned tree. Keep
    /// transfer destinations even when a recipient child was collapsed.
    pub fn reconcile(
        self,
        original: &impl GeneView<Tree = T>,
        species_tree: Arc<FlatTree>,
        species_map: Option<&[Option<usize>]>,
    ) -> RecTree {
        let mut node_mapping = Vec::with_capacity(self.kept);
        let mut event_mapping = Vec::with_capacity(self.kept);
        let mut transfer_recipient = Vec::with_capacity(self.kept);
        let remap = |index: Option<usize>| match species_map {
            Some(mapping) => index.and_then(|i| mapping[i]),
            None => index,
        };
        let gene_tree = self.build(|old, _| {
            node_mapping.push(remap(original.location(old)));
            event_mapping.push(original.event(old).clone());
            transfer_recipient.push(remap(original.recipient(old)));
        });
        RecTree {
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
            dtl_events: None,
            transfer_recipient,
        }
    }
}

/// Marks nodes using postorder traversal (children before parents).
pub(crate) fn mark_nodes_postorder(
    tree: &FlatTree,
    node_idx: usize,
    keep_leaves: &HashSet<usize>,
    marks: &mut [NodeMark],
) {
    mark_where(tree, node_idx, &|i| keep_leaves.contains(&i), marks);
}

/// Return the exact number of nodes in the induced subtree at this node.
fn mark_where(
    tree: &impl TreeView,
    idx: usize,
    keep_leaf: &impl Fn(usize) -> bool,
    marks: &mut [NodeMark],
) -> usize {
    let (left_child, right_child) = tree.children(idx);
    let (mark, kept) = if left_child.is_none() && right_child.is_none() {
        if keep_leaf(idx) {
            (NodeMark::Keep, 1)
        } else {
            (NodeMark::Discard, 0)
        }
    } else {
        let left = left_child.map_or(0, |i| mark_where(tree, i, keep_leaf, marks));
        let right = right_child.map_or(0, |i| mark_where(tree, i, keep_leaf, marks));
        match (left, right) {
            (0, 0) => (NodeMark::Discard, 0),
            (n, 0) | (0, n) => (NodeMark::HasDescendant, n),
            (l, r) => (NodeMark::Keep, 1 + l + r),
        }
    };
    marks[idx] = mark;
    kept
}

/// Builds the induced tree using preorder traversal.
/// Skips HasDescendant nodes and accumulates their branch lengths.
fn build_induced_tree(
    tree: &impl TreeView,
    node_idx: usize,
    new_parent: Option<usize>,
    accumulated_length: f64,
    marks: &[NodeMark],
    new_nodes: &mut Vec<FlatNode>,
    record: &mut impl FnMut(usize, usize),
) {
    let (left_child, right_child) = tree.children(node_idx);
    let mark = marks[node_idx];

    match mark {
        NodeMark::Discard => {
            // Skip entirely
        }
        NodeMark::HasDescendant => {
            // Skip this node, but continue to children with accumulated length
            let new_length = accumulated_length + tree.length(node_idx);
            if let Some(left) = left_child {
                build_induced_tree(tree, left, new_parent, new_length, marks, new_nodes, record);
            }
            if let Some(right) = right_child {
                build_induced_tree(
                    tree, right, new_parent, new_length, marks, new_nodes, record,
                );
            }
        }
        NodeMark::Keep => {
            // Create new node
            let new_idx = new_nodes.len();
            record(node_idx, new_idx);
            let length = accumulated_length + tree.length(node_idx);
            let depth = new_parent.map_or(length, |p| {
                new_nodes[p].depth.expect("parent inserted before child") + length
            });

            new_nodes.push(FlatNode {
                name: tree.label(node_idx).into_string(),
                left_child: None, // Will be set when processing children
                right_child: None,
                parent: new_parent,
                depth: Some(depth),
                length,
                bd_event: tree.bd_event(node_idx), // Preserve event type from original node
            });

            // Update parent's child pointer
            if let Some(parent_idx) = new_parent {
                if new_nodes[parent_idx].left_child.is_none() {
                    new_nodes[parent_idx].left_child = Some(new_idx);
                } else {
                    new_nodes[parent_idx].right_child = Some(new_idx);
                }
            }

            // Process children
            if let Some(left) = left_child {
                build_induced_tree(tree, left, Some(new_idx), 0.0, marks, new_nodes, record);
            }
            if let Some(right) = right_child {
                build_induced_tree(tree, right, Some(new_idx), 0.0, marks, new_nodes, record);
            }
        }
    }
}

/// Finds leaf indices by their names.
///
/// # Arguments
/// * `tree` - The tree to search
/// * `names` - Names of leaves to find
///
/// # Returns
/// A HashSet of leaf indices matching the given names.
#[must_use]
pub fn find_leaf_indices_by_names(tree: &FlatTree, names: &[String]) -> HashSet<usize> {
    let name_set: HashSet<&str> = names.iter().map(|s| s.as_str()).collect();

    tree.nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| {
            node.left_child.is_none()
                && node.right_child.is_none()
                && name_set.contains(node.name.as_str())
        })
        .map(|(i, _)| i)
        .collect()
}

/// Finds all leaf indices in the tree.
#[must_use]
pub fn find_all_leaf_indices(tree: &FlatTree) -> Vec<usize> {
    tree.nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| node.left_child.is_none() && node.right_child.is_none())
        .map(|(i, _)| i)
        .collect()
}

/// Extracts the induced subtree keeping only leaves with the given names.
///
/// This is a convenience wrapper around `extract_induced_subtree`.
///
/// # Arguments
/// * `tree` - The original tree
/// * `leaf_names` - Names of leaves to keep
///
/// # Returns
/// A new `FlatTree` containing only the induced subtree, or `None` if no matching leaves found.
#[must_use]
pub fn extract_induced_subtree_by_names(
    tree: &FlatTree,
    leaf_names: &[String],
) -> Option<(FlatTree, Vec<Option<usize>>)> {
    let names: HashSet<&str> = leaf_names.iter().map(String::as_str).collect();
    MarkedTree::new(tree, |i| names.contains(tree.nodes[i].name.as_str()))
        .map(MarkedTree::with_mapping)
}

/// Finds indices of extant leaves in a tree from birth-death simulation.
///
/// Extant leaves are those with `bd_event == Some(BDEvent::Leaf)`.
/// This only works on trees from birth-death simulations - trees parsed
/// from Newick files will have `bd_event == None` for all nodes.
///
/// # Arguments
/// * `tree` - The tree to search
///
/// # Returns
/// A HashSet of indices of extant leaves.
#[must_use]
pub fn find_extant_leaf_indices(tree: &FlatTree) -> HashSet<usize> {
    use crate::bd::BDEvent;

    tree.nodes
        .iter()
        .enumerate()
        .filter(|(_, node)| {
            // Must be a leaf node
            node.left_child.is_none()
                && node.right_child.is_none()
                // AND marked as extant (not extinct)
                && node.bd_event == Some(BDEvent::Leaf)
        })
        .map(|(i, _)| i)
        .collect()
}

/// Extracts the induced subtree keeping only extant species.
///
/// Returns a new tree containing only leaves marked as extant
/// (`bd_event == Some(BDEvent::Leaf)`). Extinct lineages
/// (`bd_event == Some(BDEvent::Extinction)`) are removed.
///
/// This is a convenience wrapper around `extract_induced_subtree`
/// for birth-death simulated trees.
///
/// **Note:** This only works on trees from birth-death simulations.
/// Trees parsed from Newick files have `bd_event == None` and will
/// return `None` (no extant leaves found).
///
/// # Arguments
/// * `tree` - The tree (typically from birth-death simulation)
///
/// # Returns
/// A new `FlatTree` containing only extant species, or `None` if no extant leaves found.
/// Also returns mapping `Vec<Option<usize>>` from old to new node indices.
///
/// # Example
/// ```rust
/// use rustree::sampling::extract_extant_subtree;
/// use rustree::bd::simulate_bd_tree_bwd;
/// use rand::rngs::StdRng;
/// use rand::SeedableRng;
///
/// // Simulate tree with 20 extant species
/// let mut rng = StdRng::seed_from_u64(42);
/// let (tree, _) = simulate_bd_tree_bwd(20, 1.0, 0.5, &mut rng).unwrap();
///
/// // Extract only extant species (removes extinct lineages)
/// let (extant_tree, mapping) = extract_extant_subtree(&tree)
///     .expect("Should have extant species");
///
/// // extant_tree has exactly 20 leaves (all extant)
/// assert_eq!(extant_tree.nodes.iter()
///     .filter(|n| n.left_child.is_none() && n.right_child.is_none())
///     .count(), 20);
/// ```
#[must_use]
pub fn extract_extant_subtree(tree: &FlatTree) -> Option<(FlatTree, Vec<Option<usize>>)> {
    MarkedTree::new(tree, |i| {
        tree.nodes[i].bd_event == Some(crate::bd::BDEvent::Leaf)
    })
    .map(MarkedTree::with_mapping)
}

/// Computes the Lowest Common Ancestor (LCA) of two nodes in a tree.
///
/// # Arguments
/// * `tree` - The tree to search
/// * `node1_idx` - Index of first node
/// * `node2_idx` - Index of second node
///
/// # Returns
/// The index of the LCA node (the deepest node that is an ancestor of both input nodes).
pub fn compute_lca(
    tree: &FlatTree,
    node1_idx: usize,
    node2_idx: usize,
) -> Result<usize, RustreeError> {
    let n = tree.nodes.len();
    if node1_idx >= n {
        return Err(RustreeError::Index(format!(
            "node1_idx {} is out of bounds (tree has {} nodes)",
            node1_idx, n
        )));
    }
    if node2_idx >= n {
        return Err(RustreeError::Index(format!(
            "node2_idx {} is out of bounds (tree has {} nodes)",
            node2_idx, n
        )));
    }

    // Build path from node1 to root
    let mut path1 = HashSet::new();
    let mut current = node1_idx;
    path1.insert(current);

    while let Some(parent) = tree.nodes[current].parent {
        path1.insert(parent);
        current = parent;
    }

    // Walk from node2 to root until we find a node in path1
    let mut current = node2_idx;
    if path1.contains(&current) {
        return Ok(current);
    }

    while let Some(parent) = tree.nodes[current].parent {
        if path1.contains(&parent) {
            return Ok(parent);
        }
        current = parent;
    }

    // If we get here, return the root (should always be in path1)
    Ok(tree.root)
}

/// Gets all leaf names descended from a given node.
///
/// # Arguments
/// * `tree` - The tree to search
/// * `node_idx` - Index of the node
///
/// # Returns
/// A vector of leaf names descended from this node.
pub fn get_descendant_leaf_names(
    tree: &FlatTree,
    node_idx: usize,
) -> Result<Vec<String>, RustreeError> {
    if node_idx >= tree.nodes.len() {
        return Err(RustreeError::Index(format!(
            "node_idx {} is out of bounds (tree has {} nodes)",
            node_idx,
            tree.nodes.len()
        )));
    }

    let mut leaves = Vec::new();
    let mut stack = vec![node_idx];

    while let Some(idx) = stack.pop() {
        let node = &tree.nodes[idx];

        if node.left_child.is_none() && node.right_child.is_none() {
            // Leaf node
            leaves.push(node.name.clone());
        } else {
            // Internal node - add children to stack
            if let Some(left) = node.left_child {
                stack.push(left);
            }
            if let Some(right) = node.right_child {
                stack.push(right);
            }
        }
    }

    Ok(leaves)
}

/// Builds a mapping from all pairs of leaf names to their LCA node index.
///
/// This creates a bidirectional mapping where (leaf1, leaf2) and (leaf2, leaf1)
/// both map to the same LCA.
///
/// # Arguments
/// * `tree` - The tree to analyze
///
/// # Returns
/// A HashMap mapping (leaf_name1, leaf_name2) pairs to LCA node indices.
#[must_use]
pub fn build_leaf_pair_lca_map(tree: &FlatTree) -> HashMap<(String, String), usize> {
    let leaf_indices = find_all_leaf_indices(tree);
    let mut lca_map = HashMap::new();

    for i in 0..leaf_indices.len() {
        for j in (i + 1)..leaf_indices.len() {
            let name1 = &tree.nodes[leaf_indices[i]].name;
            let name2 = &tree.nodes[leaf_indices[j]].name;
            // Safety: leaf_indices come from find_all_leaf_indices, so they are valid
            let lca_idx = compute_lca(tree, leaf_indices[i], leaf_indices[j])
                .expect("internal error: leaf indices from find_all_leaf_indices should be valid");

            // Store canonical ordering (smaller name first) to halve memory
            let key = if name1 <= name2 {
                (name1.clone(), name2.clone())
            } else {
                (name2.clone(), name1.clone())
            };
            lca_map.insert(key, lca_idx);
        }
    }

    lca_map
}

/// Look up the LCA for a pair of leaf names in a canonical-ordered LCA map.
#[must_use]
pub fn lca_map_get(lca_map: &HashMap<(String, String), usize>, a: &str, b: &str) -> Option<usize> {
    let key = if a <= b {
        (a.to_string(), b.to_string())
    } else {
        (b.to_string(), a.to_string())
    };
    lca_map.get(&key).copied()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse_newick;

    fn make_tree(newick: &str) -> FlatTree {
        let mut nodes = parse_newick(newick).unwrap();
        nodes.pop().unwrap().to_flat_tree()
    }

    #[test]
    fn test_extract_all_leaves() {
        // Keep all leaves - should get same topology
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let leaves: HashSet<usize> = find_all_leaf_indices(&tree).into_iter().collect();

        let (induced, _) = extract_induced_subtree(&tree, &leaves).unwrap();
        assert_eq!(induced.nodes.len(), 5); // 3 leaves + 2 internal
    }

    #[test]
    fn test_extract_two_siblings() {
        // Keep A and B (siblings) - should collapse to just (A,B)
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let keep = find_leaf_indices_by_names(&tree, &["A".to_string(), "B".to_string()]);

        let (induced, _) = extract_induced_subtree(&tree, &keep).unwrap();
        assert_eq!(induced.nodes.len(), 3); // A, B, and their parent
    }

    #[test]
    fn test_extract_distant_leaves() {
        // Keep A and C - should collapse intermediate node
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let keep = find_leaf_indices_by_names(&tree, &["A".to_string(), "C".to_string()]);

        let (induced, _) = extract_induced_subtree(&tree, &keep).unwrap();
        assert_eq!(induced.nodes.len(), 3); // A, C, and root

        // A should have length 2 (1 + 1 from collapsed node)
        let a_idx = induced.nodes.iter().position(|n| n.name == "A").unwrap();
        assert_eq!(induced.nodes[a_idx].length, 2.0);
    }

    #[test]
    fn test_extract_single_leaf() {
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let keep = find_leaf_indices_by_names(&tree, &["A".to_string()]);

        let (induced, _) = extract_induced_subtree(&tree, &keep).unwrap();
        assert_eq!(induced.nodes.len(), 1); // Just A
        assert_eq!(induced.nodes[0].name, "A");
        assert_eq!(induced.nodes[0].length, 2.0); // 1 + 1
    }

    #[test]
    fn test_extract_empty() {
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let keep: HashSet<usize> = HashSet::new();

        assert!(extract_induced_subtree(&tree, &keep).is_none());
    }

    #[test]
    fn test_find_extant_leaf_indices() {
        use crate::bd::{simulate_bd_tree_bwd, BDEvent};
        use rand::rngs::StdRng;
        use rand::SeedableRng;

        // Simulate with high extinction rate
        let mut rng = StdRng::seed_from_u64(42);
        let (tree, _) = simulate_bd_tree_bwd(20, 1.0, 0.7, &mut rng).unwrap();

        let extant_indices = find_extant_leaf_indices(&tree);

        // Should find exactly 20 extant species
        assert_eq!(extant_indices.len(), 20);

        // All found indices should be leaves with BDEvent::Leaf
        for idx in &extant_indices {
            let node = &tree.nodes[*idx];
            assert!(node.left_child.is_none());
            assert!(node.right_child.is_none());
            assert_eq!(node.bd_event, Some(BDEvent::Leaf));
        }
    }

    #[test]
    fn test_extract_extant_subtree() {
        use crate::bd::{simulate_bd_tree_bwd, BDEvent};
        use rand::rngs::StdRng;
        use rand::SeedableRng;

        let mut rng = StdRng::seed_from_u64(42);
        let (tree, _) = simulate_bd_tree_bwd(20, 1.0, 0.5, &mut rng).unwrap();

        // Extract extant subtree
        let (extant_tree, mapping) =
            extract_extant_subtree(&tree).expect("Should have extant species");

        // Count leaves in extant tree
        let extant_leaf_count = extant_tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();

        // Should have exactly 20 leaves (all extant)
        assert_eq!(extant_leaf_count, 20);

        // All leaves should be marked as extant
        for node in &extant_tree.nodes {
            if node.left_child.is_none() && node.right_child.is_none() {
                assert_eq!(node.bd_event, Some(BDEvent::Leaf));
            }
        }

        // Mapping should preserve indices
        assert_eq!(mapping.len(), tree.nodes.len());
    }

    #[test]
    fn test_extract_extant_no_extinctions() {
        use crate::bd::simulate_bd_tree_bwd;
        use rand::rngs::StdRng;
        use rand::SeedableRng;

        // Simulate with NO extinction (mu = 0)
        let mut rng = StdRng::seed_from_u64(123);
        let (tree, _) = simulate_bd_tree_bwd(15, 1.0, 0.0, &mut rng).unwrap();

        let (extant_tree, _) = extract_extant_subtree(&tree).expect("Should have extant species");

        // With mu=0, no extinctions → all leaves are extant
        let original_leaves = tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();
        let extant_leaves = extant_tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();

        assert_eq!(original_leaves, 15);
        assert_eq!(extant_leaves, 15);
    }
}
