use crate::error::RustreeError;
use crate::node::FlatTree;
use crate::topology::{bit_word_count, normalized_split, or_assign, set_bit};
use std::collections::HashSet;

/// Canonical leaf ordering shared by both trees of a comparison.
///
/// `names` holds the sorted leaf labels; `ids[node_index]` is the bit position
/// of that node's label, or `None` for internal nodes.
struct LeafOrder {
    names: Vec<String>,
    ids: Vec<Option<usize>>,
}

impl LeafOrder {
    fn len(&self) -> usize {
        self.names.len()
    }
}

/// Computes the canonical leaf ordering of a `FlatTree`.
///
/// A leaf is defined as a node with no left or right child. Duplicate leaf
/// labels are rejected: they would silently collapse into a single clade and
/// yield a meaningless distance.
fn collect_leaves(tree: &FlatTree) -> Result<LeafOrder, RustreeError> {
    let mut leaves: Vec<(String, usize)> = Vec::new();
    for (index, node) in tree.nodes.iter().enumerate() {
        if node.left_child.is_none() && node.right_child.is_none() {
            leaves.push((node.name.clone(), index));
        }
    }

    leaves.sort_by(|left, right| left.0.cmp(&right.0));

    for pair in leaves.windows(2) {
        if pair[0].0 == pair[1].0 {
            return Err(RustreeError::Validation(format!(
                "Duplicate leaf label '{}' is not supported for Robinson-Foulds distances",
                pair[0].0
            )));
        }
    }

    let mut names = Vec::with_capacity(leaves.len());
    let mut ids = vec![None; tree.nodes.len()];
    for (leaf_id, (name, node_index)) in leaves.into_iter().enumerate() {
        names.push(name);
        ids[node_index] = Some(leaf_id);
    }

    Ok(LeafOrder { names, ids })
}

fn validate_matching_leaves(
    tree1: &FlatTree,
    tree2: &FlatTree,
) -> Result<(LeafOrder, LeafOrder), RustreeError> {
    let leaves1 = collect_leaves(tree1)?;
    let leaves2 = collect_leaves(tree2)?;
    if leaves1.names != leaves2.names {
        return Err(RustreeError::Validation(
            "The trees do not have identical leaf labels.".to_string(),
        ));
    }
    Ok((leaves1, leaves2))
}

/// Computes the leaf set (as a bitset over the canonical leaf order) of every
/// non-root internal node, in a single iterative post-order pass.
///
/// The bitsets are built bottom-up, so each leaf contributes one bit set per
/// ancestor instead of one cloned `String` per ancestor.
fn internal_clades(tree: &FlatTree, leaves: &LeafOrder) -> Result<Vec<Vec<u64>>, RustreeError> {
    // This walk descends from `tree.root`, where the previous implementation
    // scanned the whole arena and found the root by `parent.is_none()`. Reject
    // the arenas that difference would otherwise turn into a panic or, worse,
    // a plausible-looking wrong distance.
    if tree.root >= tree.nodes.len() {
        return Err(RustreeError::Index(format!(
            "Root index {} is out of bounds for a tree with {} nodes",
            tree.root,
            tree.nodes.len()
        )));
    }
    if tree.nodes[tree.root].parent.is_some() {
        return Err(RustreeError::Validation(format!(
            "Node {} is recorded as the root but has a parent; \
             Robinson-Foulds distances require a well-formed rooted tree",
            tree.root
        )));
    }

    let word_count = bit_word_count(leaves.len());
    let mut sets: Vec<Vec<u64>> = vec![Vec::new(); tree.nodes.len()];
    let mut clades = Vec::new();

    for index in tree.postorder_indices() {
        let node = &tree.nodes[index];
        let mut bits = vec![0_u64; word_count];

        if let Some(leaf_id) = leaves.ids[index] {
            set_bit(&mut bits, leaf_id);
        }
        for child in [node.left_child, node.right_child].into_iter().flatten() {
            or_assign(&mut bits, &sets[child]);
            // The child's bitset is no longer needed; release it early so peak
            // memory stays proportional to the live frontier.
            sets[child] = Vec::new();
        }

        let is_leaf = node.left_child.is_none() && node.right_child.is_none();
        if !is_leaf && node.parent.is_some() {
            clades.push(bits.clone());
        }
        sets[index] = bits;
    }

    Ok(clades)
}

/// Extracts rooted clades from a tree.
///
/// Each non-root internal node defines a clade in rooted RF distance.
fn get_rooted_clades(
    tree: &FlatTree,
    leaves: &LeafOrder,
) -> Result<HashSet<Vec<u64>>, RustreeError> {
    Ok(internal_clades(tree, leaves)?.into_iter().collect())
}

/// Extracts unrooted bipartitions from a rooted tree.
///
/// Each internal edge defines a bipartition of the leaf set. We represent each
/// bipartition by the smaller side (by cardinality, then lexicographically).
/// This makes the result independent of root placement.
fn get_unrooted_bipartitions(
    tree: &FlatTree,
    leaves: &LeafOrder,
) -> Result<HashSet<Vec<u64>>, RustreeError> {
    let leaf_count = leaves.len();
    Ok(internal_clades(tree, leaves)?
        .into_iter()
        // Normalize to the smaller side of the bipartition, dropping the
        // trivial splits (a side of size 0 or 1).
        .filter_map(|clade| normalized_split(&clade, leaf_count))
        .collect())
}

fn symmetric_difference_size(left: &HashSet<Vec<u64>>, right: &HashSet<Vec<u64>>) -> usize {
    let common = left.intersection(right).count();
    (left.len() - common) + (right.len() - common)
}

/// Computes the rooted Robinson-Foulds distance between two trees.
///
/// Returns an error if the trees do not have identical leaf labels, if either
/// tree contains duplicate leaf labels, or if either arena is malformed (a
/// `root` index out of bounds, or a `root` that has a parent).
pub fn robinson_foulds(tree1: &FlatTree, tree2: &FlatTree) -> Result<usize, RustreeError> {
    let (leaves1, leaves2) = validate_matching_leaves(tree1, tree2)?;
    let clades1 = get_rooted_clades(tree1, &leaves1)?;
    let clades2 = get_rooted_clades(tree2, &leaves2)?;
    Ok(symmetric_difference_size(&clades1, &clades2))
}

/// Computes the unrooted Robinson-Foulds distance between two trees.
///
/// Compares bipartitions rather than rooted clades, so two trees that differ
/// only in root placement have RF distance 0.
///
/// Returns an error if the trees do not have identical leaf labels, if either
/// tree contains duplicate leaf labels, or if either arena is malformed (a
/// `root` index out of bounds, or a `root` that has a parent).
pub fn unrooted_robinson_foulds(tree1: &FlatTree, tree2: &FlatTree) -> Result<usize, RustreeError> {
    let (leaves1, leaves2) = validate_matching_leaves(tree1, tree2)?;
    let bip1 = get_unrooted_bipartitions(tree1, &leaves1)?;
    let bip2 = get_unrooted_bipartitions(tree2, &leaves2)?;
    Ok(symmetric_difference_size(&bip1, &bip2))
}

#[cfg(test)]
mod tests {
    use super::{robinson_foulds, unrooted_robinson_foulds};
    use crate::newick::parse_newick;

    fn flat_tree(newick: &str) -> crate::node::FlatTree {
        parse_newick(newick).expect("failed to parse test tree")
    }

    /// A `root` that is in range but has a parent is accepted by
    /// `FlatTree::try_new`, so this is reachable through the public API. The
    /// walk descends from `root`, so without the guard it silently scores a
    /// partial tree: two different trees compared as `Ok(1)` instead of erroring.
    #[test]
    fn test_rf_rejects_a_root_that_has_a_parent() {
        use crate::node::{FlatNode, FlatTree};

        fn node(
            name: &str,
            left: Option<usize>,
            right: Option<usize>,
            parent: Option<usize>,
        ) -> FlatNode {
            FlatNode {
                name: name.to_string(),
                left_child: left,
                right_child: right,
                parent,
                depth: None,
                length: 1.0,
                bd_event: None,
            }
        }

        // A well-formed arena, but `root` names an internal node that has a parent.
        let nodes = vec![
            node("r", Some(1), Some(4), None),
            node("i", Some(2), Some(3), Some(0)),
            node("A", None, None, Some(1)),
            node("B", None, None, Some(1)),
            node("C", None, None, Some(0)),
        ];
        let mis_rooted = FlatTree::try_new(nodes, 1).expect("try_new does not check this");
        let proper = flat_tree("((A:1,B:1):1,C:1):0;");

        let err = robinson_foulds(&proper, &mis_rooted)
            .expect_err("a root with a parent must be rejected, not scored");
        assert!(
            err.to_string().contains("recorded as the root"),
            "unexpected error: {err}"
        );
        assert!(unrooted_robinson_foulds(&proper, &mis_rooted).is_err());
    }

    #[test]
    fn test_unrooted_rf_is_root_invariant() {
        let tree1 = flat_tree("((A:1,B:1):1,(C:1,D:1):1):0;");
        let tree2 = flat_tree("(A:1,(B:1,(C:1,D:1):1):1):0;");

        assert_eq!(robinson_foulds(&tree1, &tree2).unwrap(), 2);
        assert_eq!(unrooted_robinson_foulds(&tree1, &tree2).unwrap(), 0);
    }

    #[test]
    fn test_rf_rejects_mismatched_leaf_sets() {
        let tree1 = flat_tree("((A:1,B:1):1,C:2):0;");
        let tree2 = flat_tree("((A:1,B:1):1,D:2):0;");

        let err = unrooted_robinson_foulds(&tree1, &tree2).unwrap_err();
        assert!(err.to_string().contains("identical leaf labels"));
    }

    #[test]
    fn test_rf_rejects_duplicate_leaf_labels() {
        // Duplicate labels used to collapse into a single leaf, so validation
        // passed and the distance was computed against the wrong leaf count.
        let tree1 = flat_tree("((A:1,A:1):1,(C:1,D:1):1):0;");
        let tree2 = flat_tree("((A:1,C:1):1,(A:1,D:1):1):0;");

        let err = robinson_foulds(&tree1, &tree2).unwrap_err();
        assert!(
            err.to_string().contains("Duplicate leaf label"),
            "unexpected error: {err}"
        );

        let err = unrooted_robinson_foulds(&tree1, &tree2).unwrap_err();
        assert!(
            err.to_string().contains("Duplicate leaf label"),
            "unexpected error: {err}"
        );

        // A duplicate in only one of the two trees is rejected as well.
        let clean = flat_tree("((A:1,B:1):1,(C:1,D:1):1):0;");
        let dup = flat_tree("((A:1,A:1):1,(C:1,D:1):1):0;");
        assert!(robinson_foulds(&clean, &dup)
            .unwrap_err()
            .to_string()
            .contains("Duplicate leaf label"));
        assert!(robinson_foulds(&dup, &clean)
            .unwrap_err()
            .to_string()
            .contains("Duplicate leaf label"));
    }

    #[test]
    fn test_rf_identical_trees_are_zero() {
        let tree = flat_tree("(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):0;");
        let same = flat_tree("(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):0;");

        assert_eq!(robinson_foulds(&tree, &same).unwrap(), 0);
        assert_eq!(unrooted_robinson_foulds(&tree, &same).unwrap(), 0);
    }

    #[test]
    fn test_rf_known_distances() {
        // Rooted clades: {AB},{CD},{ABCD},{EF} vs {AC},{BD},{ABCD},{EF}
        //   -> two clades differ on each side.
        // Unrooted splits (n = 6): {AB},{CD},{EF} vs {AC},{BD},{EF}.
        let tree1 = flat_tree("(((A:1,B:1):1,(C:1,D:1):1):1,(E:1,F:1):1):0;");
        let tree2 = flat_tree("(((A:1,C:1):1,(B:1,D:1):1):1,(E:1,F:1):1):0;");

        assert_eq!(robinson_foulds(&tree1, &tree2).unwrap(), 4);
        assert_eq!(unrooted_robinson_foulds(&tree1, &tree2).unwrap(), 4);
    }

    #[test]
    fn test_rf_ignores_internal_node_labels() {
        let tree1 = flat_tree("((A:1,B:1)x:1,(C:1,D:1)y:1):0;");
        let tree2 = flat_tree("((A:1,B:1):1,(C:1,D:1):1):0;");

        assert_eq!(robinson_foulds(&tree1, &tree2).unwrap(), 0);
        assert_eq!(unrooted_robinson_foulds(&tree1, &tree2).unwrap(), 0);
    }

    #[test]
    fn test_rf_on_deep_caterpillar() {
        // `subtree_leaves` used to recurse once per level and clone every leaf
        // name at every level.
        const DEPTH: usize = 4_000;
        let mut newick = String::with_capacity(DEPTH * 16);
        for _ in 0..=DEPTH {
            newick.push('(');
        }
        newick.push_str("L0:1,R0:1)");
        for level in 1..=DEPTH {
            newick.push_str(":1,R");
            newick.push_str(&level.to_string());
            newick.push_str(":1)");
        }
        newick.push(';');

        let tree1 = flat_tree(&newick);
        let tree2 = flat_tree(&newick);
        assert_eq!(robinson_foulds(&tree1, &tree2).unwrap(), 0);
        assert_eq!(unrooted_robinson_foulds(&tree1, &tree2).unwrap(), 0);
    }
}
