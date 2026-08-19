//! Regression tests for very deep (caterpillar) trees.
//!
//! Recursive traversals used to abort the process with
//! `fatal runtime error: stack overflow` on trees a few tens of thousands of
//! nodes deep - a SIGABRT, not a catchable panic, so a single Python call could
//! kill the interpreter with no traceback. Every traversal exercised here must
//! be iterative.
//!
//! `tests/edge_cases.rs` has a 10-level guard; these tests are four orders of
//! magnitude deeper.

use rustree::parse_newick;
use rustree::robinson_foulds::{robinson_foulds, unrooted_robinson_foulds};
use rustree::sampling::{
    extract_induced_subtree, extract_induced_subtree_by_names, find_all_leaf_indices,
};
use std::collections::HashSet;

/// Depth used by the sampling and shape-hash regressions.
const DEEP: usize = 100_000;

/// Builds a caterpillar Newick string in LINEAR time.
///
/// `((((L0:1,R0:1):1,R1:1):1,R2:1)...);` - `depth` internal nodes above the
/// innermost cherry, so `depth + 2` leaves, all uniquely named.
fn caterpillar_newick(depth: usize) -> String {
    let mut newick = String::with_capacity(depth * 16 + 32);
    for _ in 0..=depth {
        newick.push('(');
    }
    newick.push_str("L0:1,R0:1)");
    for level in 1..=depth {
        newick.push_str(":1,R");
        newick.push_str(&level.to_string());
        newick.push_str(":1)");
    }
    newick.push(';');
    newick
}

fn leaf_count(tree: &rustree::node::FlatTree) -> usize {
    tree.nodes()
        .iter()
        .filter(|node| node.left_child.is_none() && node.right_child.is_none())
        .count()
}

#[test]
fn caterpillar_newick_is_well_formed() {
    let tree = parse_newick(&caterpillar_newick(2)).expect("shallow caterpillar should parse");
    assert_eq!(tree.to_newick().unwrap().matches('(').count(), 3);
    assert_eq!(leaf_count(&tree), 4);
}

#[test]
fn deep_caterpillar_extract_induced_subtree_keeps_all_leaves() {
    let tree = parse_newick(&caterpillar_newick(DEEP)).expect("deep caterpillar should parse");
    assert_eq!(leaf_count(&tree), DEEP + 2);

    let keep: HashSet<usize> = find_all_leaf_indices(&tree).into_iter().collect();
    let (induced, mapping) = extract_induced_subtree(&tree, &keep)
        .expect("induced subtree should be valid")
        .expect("induced subtree should exist");

    assert_eq!(leaf_count(&induced), DEEP + 2);
    assert_eq!(induced.nodes().len(), tree.nodes().len());
    assert_eq!(mapping.len(), tree.nodes().len());
}

#[test]
fn deep_caterpillar_extract_induced_subtree_collapses_nodes() {
    let tree = parse_newick(&caterpillar_newick(DEEP)).expect("deep caterpillar should parse");

    // Keep the two innermost leaves plus the outermost one: every intermediate
    // node has to be collapsed, exercising the accumulated-length path.
    let names = vec!["L0".to_string(), "R0".to_string(), format!("R{}", DEEP)];
    let (induced, _) = extract_induced_subtree_by_names(&tree, &names)
        .expect("induced subtree should be valid")
        .expect("induced subtree should exist");

    assert_eq!(leaf_count(&induced), 3);
    assert_eq!(induced.nodes().len(), 5);

    // L0 sits directly under the (kept) cherry, so it keeps its own length.
    let l0 = induced.nodes().iter().find(|n| n.name == "L0").unwrap();
    assert_eq!(l0.length, 1.0);
    // The cherry is DEEP collapsed nodes below the new root, each of length 1.
    let cherry = induced
        .nodes()
        .iter()
        .find(|n| n.left_child.is_some() && n.parent.is_some())
        .unwrap();
    assert_eq!(cherry.length, DEEP as f64);
}

/// A caterpillar *subtree* with `depth` internal nodes above the innermost
/// cherry (so `depth + 2` leaves), all labels prefixed with `prefix`.
fn caterpillar_clade(depth: usize, prefix: &str) -> String {
    let mut newick = String::with_capacity(depth * 16 + 32);
    for _ in 0..=depth {
        newick.push('(');
    }
    newick.push_str(&format!("{prefix}L0:1,{prefix}R0:1)"));
    for level in 1..=depth {
        newick.push_str(":1,");
        newick.push_str(prefix);
        newick.push('R');
        newick.push_str(&level.to_string());
        newick.push_str(":1)");
    }
    newick
}

/// A caterpillar rooted in the middle of its spine: two caterpillar clades
/// joined at the root. Unrooted, this is the same topology as
/// `caterpillar_newick(left + right + 2)`.
fn mid_rooted_caterpillar_newick(left: usize, right: usize) -> String {
    format!(
        "({}:1,{}:1);",
        caterpillar_clade(left, "x"),
        caterpillar_clade(right, "y")
    )
}

#[test]
fn mid_rooted_caterpillar_matches_end_rooted_shape() {
    // Small sanity check of the construction used by the deep test below.
    let end = parse_newick(&caterpillar_newick(6)).unwrap();
    let mid = parse_newick(&mid_rooted_caterpillar_newick(2, 2)).unwrap();
    assert_eq!(leaf_count(&end), leaf_count(&mid));
    assert_eq!(
        end.unrooted_shape_key().unwrap(),
        mid.unrooted_shape_key().unwrap()
    );
}

#[test]
fn deep_caterpillar_unrooted_shape_hash() {
    // `rooted_shape` no longer recurses, but `UnlabeledShape` is a recursive
    // enum exported from the crate root, so its *derived* `Hash`, `Ord` and
    // `Drop` still recurse once per level (measured: ~20 MiB of stack for
    // 100_000 levels in a debug build). Changing that representation would be a
    // breaking API change and is out of scope, so this test runs the shape work
    // on an explicitly sized stack.
    let handle = std::thread::Builder::new()
        .stack_size(128 * 1024 * 1024)
        .spawn(|| {
            let end = parse_newick(&caterpillar_newick(DEEP)).expect("deep caterpillar parses");
            let end_hash = end
                .unrooted_shape_hash()
                .expect("shape hash of a deep caterpillar should succeed");
            drop(end);

            // Same unrooted topology, rooted halfway along the spine: the
            // canonical shape must be identical.
            let half = (DEEP - 2) / 2;
            let mid = parse_newick(&mid_rooted_caterpillar_newick(half, DEEP - 2 - half))
                .expect("deep caterpillar parses");
            assert_eq!(leaf_count(&mid), DEEP + 2);
            let mid_hash = mid
                .unrooted_shape_hash()
                .expect("shape hash should succeed");

            assert_eq!(end_hash, mid_hash);
        })
        .expect("failed to spawn test thread");
    handle.join().expect("deep shape hashing must not abort");
}

#[test]
fn deep_caterpillar_robinson_foulds() {
    // Robinson-Foulds keeps one bitset per internal node, so it is quadratic in
    // memory by construction; use a shallower (but still recursion-fatal) tree.
    const RF_DEEP: usize = 20_000;

    let tree = parse_newick(&caterpillar_newick(RF_DEEP)).expect("deep caterpillar should parse");
    let other = parse_newick(&caterpillar_newick(RF_DEEP)).unwrap();

    assert_eq!(robinson_foulds(&tree, &other).unwrap(), 0);
    assert_eq!(unrooted_robinson_foulds(&tree, &other).unwrap(), 0);
}
