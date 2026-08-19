// Edge case tests for various tree operations (#78)

use rustree::node::{FlatNode, FlatTree, TraversalOrder};
use rustree::parse_newick;
use rustree::sampling::{extract_induced_subtree, extract_induced_subtree_by_names};
use std::collections::HashSet;

// ============================================================================
// Single-node trees
// ============================================================================

fn leaf(name: &str) -> FlatNode {
    FlatNode {
        name: name.to_string(),
        left_child: None,
        right_child: None,
        parent: None,
        depth: None,
        length: 0.0,
        bd_event: None,
    }
}

#[test]
fn test_rejects_zero_node_tree() {
    let error = FlatTree::try_new(Vec::new(), 0).unwrap_err();
    assert!(error.to_string().contains("at least one node"));
}

#[test]
fn test_rejects_unnamed_singleton_tree() {
    let error = FlatTree::try_new(vec![leaf("")], 0).unwrap_err();
    assert!(error.to_string().contains("must have a leaf name"));
}

#[test]
fn test_rejects_invalid_root() {
    let error = FlatTree::try_new(vec![leaf("A")], 1).unwrap_err();
    assert!(error.to_string().contains("out of bounds"));
}

#[test]
fn test_singleton_cannot_be_renamed_to_empty() {
    let mut tree = FlatTree::try_new(vec![leaf("A")], 0).unwrap();
    assert!(tree.rename_node(0, "").is_err());
    assert_eq!(tree.nodes()[0].name, "A");
}

#[test]
fn test_single_node_tree() {
    let tree = FlatTree::try_new(
        vec![FlatNode {
            name: "root".to_string(),
            left_child: None,
            right_child: None,
            parent: None,
            depth: None,
            length: 0.0,
            bd_event: None,
        }],
        0,
    )
    .unwrap();
    assert_eq!(tree.len(), 1);
    assert_eq!(tree.get_leaves().len(), 1);
}

#[test]
fn test_single_node_to_newick() {
    let tree = FlatTree::try_new(
        vec![FlatNode {
            name: "A".to_string(),
            left_child: None,
            right_child: None,
            parent: None,
            depth: None,
            length: 0.0,
            bd_event: None,
        }],
        0,
    )
    .unwrap();
    let newick = tree
        .to_newick()
        .expect("Single node should produce valid Newick");
    assert_eq!(newick, "A:0.000000");
}

#[test]
fn test_single_node_traversal() {
    let tree = FlatTree::try_new(
        vec![FlatNode {
            name: "only".to_string(),
            left_child: None,
            right_child: None,
            parent: None,
            depth: None,
            length: 0.0,
            bd_event: None,
        }],
        0,
    )
    .unwrap();
    let count = tree.iter(TraversalOrder::PreOrder).count();
    assert_eq!(count, 1);
}

#[test]
fn test_single_node_assign_depths() {
    let mut tree = FlatTree::try_new(
        vec![FlatNode {
            name: "root".to_string(),
            left_child: None,
            right_child: None,
            parent: None,
            depth: None,
            length: 1.5,
            bd_event: None,
        }],
        0,
    )
    .unwrap();
    tree.assign_depths();
    assert_eq!(tree.nodes()[0].depth, Some(1.5));
}

// ============================================================================
// Sampling edge cases
// ============================================================================

#[test]
fn test_extract_empty_keep_set() {
    let tree = parse_newick("(A:1.0,B:1.0):0.0;").unwrap();
    let empty: HashSet<usize> = HashSet::new();
    let result = extract_induced_subtree(&tree, &empty);
    assert!(
        result.unwrap().is_none(),
        "Empty keep set should return None"
    );
}

#[test]
fn test_extract_single_leaf_from_pair() {
    let tree = parse_newick("(A:1.0,B:1.0):0.0;").unwrap();

    // Find leaf "A"
    let a_idx = tree.nodes().iter().position(|n| n.name == "A").unwrap();
    let mut keep = HashSet::new();
    keep.insert(a_idx);

    let result = extract_induced_subtree(&tree, &keep).unwrap();
    assert!(result.is_some(), "Should extract a single-leaf subtree");
    let (subtree, _) = result.unwrap();
    assert_eq!(subtree.nodes().len(), 1);
    assert_eq!(subtree.nodes()[0].name, "A");
}

#[test]
fn test_extract_by_nonexistent_name() {
    let tree = parse_newick("(A:1.0,B:1.0):0.0;").unwrap();
    let names = vec!["NonExistent".to_string()];
    let result = extract_induced_subtree_by_names(&tree, &names);
    assert!(
        result.unwrap().is_none(),
        "Non-existent name should return None"
    );
}

// ============================================================================
// Newick parsing edge cases
// ============================================================================

#[test]
fn test_parse_single_leaf_newick() {
    let tree = parse_newick("A:1.0;").expect("a bare leaf is a valid tree");
    assert_eq!(tree.nodes().len(), 1, "a single leaf is a one-node tree");
    assert_eq!(tree.root(), 0);
    assert_eq!(tree.nodes()[0].name, "A");
    assert_eq!(tree.nodes()[0].length, 1.0);
    assert!(tree.nodes()[0].left_child.is_none());
    assert!(tree.nodes()[0].right_child.is_none());
}

#[test]
fn test_parse_deeply_nested_newick() {
    // 10-level deep caterpillar tree
    let newick =
        "((((((((((A:1,B:1):1,C:2):1,D:3):1,E:4):1,F:5):1,G:6):1,H:7):1,I:8):1,J:9):1,K:10):0;";
    let tree = parse_newick(newick).expect("deeply nested Newick should parse");
    // 11 leaves plus 10 internal nodes.
    assert_eq!(tree.nodes().len(), 21);
    assert_eq!(tree.get_leaves().len(), 11);
}

#[test]
fn test_parse_malformed_newick_missing_semicolon() {
    let result = parse_newick("(A:1.0,B:2.0):0.0");
    assert!(result.is_err(), "Missing semicolon should fail");
}

#[test]
fn test_parse_malformed_newick_unmatched_paren() {
    let result = parse_newick("(A:1.0,B:2.0:0.0;");
    assert!(result.is_err(), "Unmatched paren should fail");
}

#[test]
fn test_parse_ternary_tree_rejected() {
    let result = parse_newick("(A:1,B:1,C:1):0;");
    assert!(result.is_err(), "Ternary node should be rejected");
    let err = result.unwrap_err().to_string();
    assert!(
        err.contains("Non-binary") || err.contains("3 children"),
        "Error should mention non-binary: {}",
        err
    );
}

// ============================================================================
// Depth assignment edge cases
// ============================================================================

#[test]
fn test_assign_depths_twice_idempotent() {
    let mut tree = parse_newick("(A:1.0,B:2.0):0.0;").unwrap();

    tree.assign_depths();
    let depths_first: Vec<_> = tree.nodes().iter().map(|n| n.depth).collect();

    tree.assign_depths();
    let depths_second: Vec<_> = tree.nodes().iter().map(|n| n.depth).collect();

    assert_eq!(
        depths_first, depths_second,
        "assign_depths should be idempotent"
    );
}
