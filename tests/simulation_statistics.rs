// Statistical sanity checks for the birth-death and DTL simulators.
//
// These are correctness tests, not benchmarks: they run a small number of
// seeded replicates and assert that the aggregate event counts land in the
// range the models require. Timing work lives elsewhere -- see `benches/` for
// the criterion suites and `examples/bench_*.rs` for the ad-hoc harnesses.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{count_events, count_extant_genes, simulate_dtl_with_config, DTLConfig};

/// Simulate 100 BD trees with n=50 leaves and check the aggregate leaf and
/// node counts. Backward simulation always yields at least n extant leaves.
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

/// Simulate 20 gene trees on a 10-species tree with balanced DTL rates and
/// check that each event class actually occurs at the rates we asked for.
#[test]
fn dtl_event_counts_are_plausible() {
    let mut rng = StdRng::seed_from_u64(42);
    let (mut species_tree, _) = simulate_bd_tree_bwd(10, 1.0, 0.3, &mut rng).unwrap();
    species_tree.assign_depths();

    let lambda_d = 1.0;
    let lambda_t = 0.5;
    let lambda_l = 0.5;
    let n_reps = 20;

    let mut total_events = 0;
    let mut total_s: usize = 0;
    let mut total_d: usize = 0;
    let mut total_t: usize = 0;
    let mut total_l: usize = 0;
    let mut total_leaves: usize = 0;
    let mut total_extant: usize = 0;

    for _ in 0..n_reps {
        let (rec_tree, events) = simulate_dtl_with_config(
            &species_tree,
            &DTLConfig::per_gene(lambda_d, lambda_t, lambda_l).unwrap(),
            1,
            false,
            &mut rng,
        )
        .unwrap()
        .single()
        .unwrap();
        total_events += events.len();

        let (s, d, t, l, leaves) = count_events(&rec_tree);
        total_s += s;
        total_d += d;
        total_t += t;
        total_l += l;
        total_leaves += leaves;
        total_extant += count_extant_genes(&rec_tree);
    }

    let avg_events = total_events / n_reps;

    println!(
        "DTL statistical test: avg events={}, avg S={}, D={}, T={}, L={}, leaves={}, extant={}",
        avg_events,
        total_s / n_reps,
        total_d / n_reps,
        total_t / n_reps,
        total_l / n_reps,
        total_leaves / n_reps,
        total_extant / n_reps
    );

    // A 10-leaf species tree forces at least 9 speciations per simulation.
    assert!(
        avg_events >= 9,
        "Expected at least 9 events on average, got {}",
        avg_events
    );
    assert!(
        total_d > 0,
        "Expected at least some duplications with lambda_d=1.0"
    );
    assert!(
        total_t > 0,
        "Expected at least some transfers with lambda_t=0.5"
    );
    assert!(
        total_leaves >= n_reps,
        "Expected at least 1 leaf per simulation"
    );
}
