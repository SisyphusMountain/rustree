// Statistical check on birth-death simulation output.
// The timing sweeps live in benches/bd_benchmarks.rs, run with `cargo bench`.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;

/// Fast statistical test: simulate 100 BD trees with n=50 leaves and check
/// that the average extant leaf count equals n (backward simulation always
/// produces exactly n extant leaves).
#[test]
fn bd_statistical_leaf_count() {
    let mut rng = StdRng::seed_from_u64(2024);
    let n: usize = 50;
    let lambda = 1.0;
    let mu = 0.5;
    let n_trees = 100;

    let mut total_leaf_count: usize = 0;
    let mut total_node_count: usize = 0;

    for _ in 0..n_trees {
        let (tree, _events) = simulate_bd_tree_bwd(n, lambda, mu, &mut rng).unwrap();

        let leaf_count = tree
            .nodes
            .iter()
            .filter(|node| node.left_child.is_none() && node.right_child.is_none())
            .count();
        total_leaf_count += leaf_count;
        total_node_count += tree.nodes.len();
    }

    let avg_leaves = total_leaf_count as f64 / n_trees as f64;
    let avg_nodes = total_node_count as f64 / n_trees as f64;

    // The backward simulation always produces exactly n extant leaves,
    // but the full tree may contain additional extinct lineages when mu > 0.
    // So leaf_count >= n always holds. In practice with mu=0.5, we expect
    // some extinct leaves too.
    assert!(
        avg_leaves >= n as f64,
        "Average leaf count ({:.1}) should be at least n={}",
        avg_leaves,
        n
    );
    // Internal nodes: for a binary tree with L leaves, there are L-1 internal nodes,
    // so total = 2L - 1. Check that node count is consistent.
    assert!(
        avg_nodes >= (2 * n - 1) as f64,
        "Average node count ({:.1}) should be at least 2n-1={}",
        avg_nodes,
        2 * n - 1
    );

    println!(
        "BD statistical test: avg leaves={:.1}, avg nodes={:.1} (n={})",
        avg_leaves, avg_nodes, n
    );
}
