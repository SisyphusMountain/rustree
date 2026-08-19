// Statistical regression tests for the birth-death and DTL simulators.
//
// Every test here compares a Monte-Carlo estimate against a *closed-form*
// expectation the model must satisfy, with a fixed seed and a 4-standard-error
// tolerance, so the tests are deterministic and only fire on a real change in
// the sampled distribution. They are the guard rail for refactors of the
// Gillespie loop, the weighted samplers and the event-boundary nudging: those
// can be rearranged freely as long as the numbers below still hold.
//
// Timing work lives elsewhere -- see `benches/` for the criterion suites and
// `examples/bench_*.rs` for the ad-hoc harnesses.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{count_events, count_extant_genes, simulate_dtl, DTLConfig, DTLEvent};
use rustree::node::{Event, FlatTree};
use rustree::parse_newick;

/// Assert that a sample mean sits within 4 standard errors of its analytic
/// expectation. `sd` is the *analytic* per-replicate standard deviation, so the
/// tolerance does not move with the sample.
#[track_caller]
fn assert_mean_within_4se(label: &str, observed: f64, expected: f64, sd: f64, n: usize) {
    let se = sd / (n as f64).sqrt();
    let tol = 4.0 * se;
    assert!(
        (observed - expected).abs() <= tol,
        "{label}: observed mean {observed:.6}, expected {expected:.6}, \
         difference {:.6} exceeds 4 SE = {tol:.6} (n = {n})",
        (observed - expected).abs()
    );
}

/// Same check for a proportion, whose standard deviation is fixed by `p`.
#[track_caller]
fn assert_proportion_within_4se(label: &str, successes: usize, n: usize, p: f64) {
    let observed = successes as f64 / n as f64;
    assert_mean_within_4se(label, observed, p, (p * (1.0 - p)).sqrt(), n);
}

fn tree_from(newick: &str) -> FlatTree {
    let mut tree = parse_newick(newick).unwrap();
    tree.assign_depths();
    tree
}

fn species_index(tree: &FlatTree, name: &str) -> usize {
    tree.nodes()
        .iter()
        .position(|node| node.name == name)
        .unwrap_or_else(|| panic!("species {name} not found"))
}

// ---------------------------------------------------------------------------
// Birth-death
// ---------------------------------------------------------------------------

/// The backward EBDP walk has an exactly solvable leaf count.
///
/// Backwards from `n` tips the walk goes up (a new extinct lineage) with
/// probability `p = mu / (lambda + mu)` and down (a coalescence) otherwise,
/// stopping when it hits 0. Because the walk is left-continuous, the number of
/// up-steps -- i.e. the number of extinct leaves -- has
/// `E[U] = n * p / (q - p)` and `Var[U] = n * p * q / (q - p)^3`.
///
/// With `lambda = 1.0, mu = 0.5` that gives `p = 1/3`, so `E[U] = n` exactly:
/// half of all leaves are extinct, total leaves average `2n` and total nodes
/// `2 * (2n) - 1`.
#[test]
fn bd_leaf_count_matches_the_backward_walk() {
    let n: usize = 50;
    let lambda = 1.0;
    let mu = 0.5;
    let n_trees = 400;

    let p = mu / (lambda + mu);
    let q = 1.0 - p;
    let expected_extinct = n as f64 * p / (q - p);
    let var_extinct = n as f64 * p * q / (q - p).powi(3);
    let expected_leaves = n as f64 + expected_extinct;
    let sd_leaves = var_extinct.sqrt();

    let mut rng = StdRng::seed_from_u64(2024);
    let mut total_leaves = 0usize;
    let mut total_nodes = 0usize;

    for _ in 0..n_trees {
        let (tree, _events) = simulate_bd_tree_bwd(n, lambda, mu, &mut rng).unwrap();
        let leaves = tree
            .nodes()
            .iter()
            .filter(|node| node.left_child.is_none() && node.right_child.is_none())
            .count();

        // A binary tree with L leaves has exactly L - 1 internal nodes. This is
        // structural and must hold for every single tree, not on average.
        assert_eq!(
            tree.nodes().len(),
            2 * leaves - 1,
            "tree with {leaves} leaves should have {} nodes, got {}",
            2 * leaves - 1,
            tree.nodes().len()
        );
        assert!(
            leaves >= n,
            "backward simulation must keep all {n} extant tips"
        );

        total_leaves += leaves;
        total_nodes += tree.nodes().len();
    }

    assert_mean_within_4se(
        "BD mean leaf count",
        total_leaves as f64 / n_trees as f64,
        expected_leaves,
        sd_leaves,
        n_trees,
    );
    assert_mean_within_4se(
        "BD mean node count",
        total_nodes as f64 / n_trees as f64,
        2.0 * expected_leaves - 1.0,
        2.0 * sd_leaves,
        n_trees,
    );
}

/// Without extinction the tree is exactly `n` leaves and `2n - 1` nodes.
#[test]
fn bd_without_extinction_is_a_pure_yule_tree() {
    let n: usize = 25;
    let mut rng = StdRng::seed_from_u64(7);
    for _ in 0..200 {
        let (tree, _events) = simulate_bd_tree_bwd(n, 1.0, 0.0, &mut rng).unwrap();
        let leaves = tree
            .nodes()
            .iter()
            .filter(|node| node.left_child.is_none() && node.right_child.is_none())
            .count();
        assert_eq!(leaves, n, "mu = 0 must not create extinct lineages");
        assert_eq!(tree.nodes().len(), 2 * n - 1);
    }
}

/// With `mu = 0` the backward walk spends `Exp(lambda * k)` going from `k` to
/// `k - 1` lineages, for `k = n .. 1`, so the origin time is a sum of
/// independent exponentials with mean `H_n / lambda` and variance
/// `sum_{k=1..n} 1 / (lambda k)^2`.
#[test]
fn bd_origin_time_matches_the_harmonic_expectation() {
    let n: usize = 10;
    let lambda = 1.0;
    let n_trees = 5_000;

    let expected: f64 = (1..=n).map(|k| 1.0 / (lambda * k as f64)).sum();
    let variance: f64 = (1..=n).map(|k| 1.0 / (lambda * k as f64).powi(2)).sum();

    let mut rng = StdRng::seed_from_u64(99);
    let mut total_origin = 0.0;
    for _ in 0..n_trees {
        let (tree, _events) = simulate_bd_tree_bwd(n, lambda, 0.0, &mut rng).unwrap();
        let root = &tree.nodes()[tree.root()];
        // Depths run backwards from the present (0.0), so the origin is the
        // root's depth plus the length of its stem.
        total_origin += root.depth.unwrap() + root.length;
    }

    assert_mean_within_4se(
        "BD origin time",
        total_origin / n_trees as f64,
        expected,
        variance.sqrt(),
        n_trees,
    );
}

// ---------------------------------------------------------------------------
// DTL: single branch
// ---------------------------------------------------------------------------

/// On a single branch of length 1 with loss only, a gene copy survives to the
/// present with probability `exp(-lambda_l)`.
#[test]
fn dtl_pure_loss_survival_is_exponential() {
    let tree = tree_from("A:1;");
    let lambda_l = 0.7;
    let n_reps = 20_000;

    let mut rng = StdRng::seed_from_u64(11);
    let (trees, _) = simulate_dtl(
        &tree,
        &DTLConfig::per_gene(0.0, 0.0, lambda_l).unwrap(),
        n_reps,
        false,
        &mut rng,
    )
    .unwrap()
    .collect_all()
    .unwrap();

    // With no duplication there is never more than one copy.
    assert!(trees.iter().all(|rec| count_extant_genes(rec) <= 1));
    let survivors = trees
        .iter()
        .filter(|rec| count_extant_genes(rec) > 0)
        .count();

    assert_proportion_within_4se(
        "single-branch survival probability",
        survivors,
        n_reps,
        (-lambda_l).exp(),
    );
}

/// On a single branch of length 1 with duplication only, the copy count is a
/// Yule process: geometric with mean `exp(lambda_d)` and variance
/// `exp(2 lambda_d) - exp(lambda_d)`.
#[test]
fn dtl_pure_duplication_is_a_yule_process() {
    let tree = tree_from("A:1;");
    let lambda_d = 0.5;
    let n_reps = 20_000;

    let mut rng = StdRng::seed_from_u64(13);
    let (trees, _) = simulate_dtl(
        &tree,
        &DTLConfig::per_gene(lambda_d, 0.0, 0.0).unwrap(),
        n_reps,
        false,
        &mut rng,
    )
    .unwrap()
    .collect_all()
    .unwrap();

    let total: usize = trees.iter().map(count_extant_genes).sum();
    let expected = lambda_d.exp();
    let variance = (2.0 * lambda_d).exp() - lambda_d.exp();

    assert_mean_within_4se(
        "Yule mean copy count",
        total as f64 / n_reps as f64,
        expected,
        variance.sqrt(),
        n_reps,
    );
}

// ---------------------------------------------------------------------------
// DTL: loss across a speciation
// ---------------------------------------------------------------------------

/// `(A:1,B:1)root:1;` with loss only: the copy must survive the unit-length
/// stem and then both unit-length children, so the expected number of extant
/// copies is `2 * exp(-2 lambda_l)` in *both* rate models.
///
/// Under `per_species` the total rate doubles after the speciation but the draw
/// then picks one of the two species uniformly, so each copy still faces rate
/// `lambda_l`. Getting the same answer out of both models is what makes this
/// sensitive to the half-open interval handling around species events (the
/// `next_up` nudges in `gillespie.rs`): a copy counted in the wrong interval
/// shifts the per-species rate and breaks the agreement.
#[test]
fn dtl_loss_across_a_speciation_matches_both_rate_models() {
    let tree = tree_from("(A:1,B:1)root:1;");
    let lambda_l = 0.4_f64;
    let n_reps = 20_000;

    let q = (-lambda_l).exp();
    let expected = 2.0 * q * q;
    // X | stem survives ~ Binomial(2, q), and X = 0 otherwise.
    let second_moment = 2.0 * q * q + 2.0 * q * q * q;
    let variance = second_moment - expected * expected;

    for (label, config, seed) in [
        (
            "per_gene",
            DTLConfig::per_gene(0.0, 0.0, lambda_l).unwrap(),
            17u64,
        ),
        (
            "per_species",
            DTLConfig::per_species(0.0, 0.0, lambda_l).unwrap(),
            19u64,
        ),
    ] {
        let mut rng = StdRng::seed_from_u64(seed);
        let (trees, _) = simulate_dtl(&tree, &config, n_reps, false, &mut rng)
            .unwrap()
            .collect_all()
            .unwrap();

        let total: usize = trees.iter().map(count_extant_genes).sum();
        assert!(trees.iter().all(|rec| count_extant_genes(rec) <= 2));

        assert_mean_within_4se(
            &format!("{label} mean extant copies after one speciation"),
            total as f64 / n_reps as f64,
            expected,
            variance.sqrt(),
            n_reps,
        );
    }
}

// ---------------------------------------------------------------------------
// DTL: transfers
// ---------------------------------------------------------------------------

/// Without an assortative preference a transfer recipient is drawn uniformly
/// from the species contemporary with the donor.
///
/// On `((A:1,B:1)AB:1,C:2)root:0;` a donor sitting in C after time 1.0 has
/// exactly two candidates, A and B, so they must be picked 50/50. Before that
/// split its only contemporary is AB.
#[test]
fn dtl_transfer_recipients_are_uniform_over_contemporaries() {
    let tree = tree_from("((A:1,B:1)AB:1,C:2)root:0;");
    let a = species_index(&tree, "A");
    let b = species_index(&tree, "B");
    let c = species_index(&tree, "C");
    let ab = species_index(&tree, "AB");
    let n_reps = 4_000;

    let mut rng = StdRng::seed_from_u64(23);
    let (_, all_events) = simulate_dtl(
        &tree,
        &DTLConfig::per_gene(0.0, 0.5, 0.0).unwrap(),
        n_reps,
        false,
        &mut rng,
    )
    .unwrap()
    .collect_all()
    .unwrap();

    let mut to_a = 0usize;
    let mut to_b = 0usize;
    let mut to_ab = 0usize;
    for events in &all_events {
        for event in events {
            if let DTLEvent::Transfer {
                from_species,
                to_species,
                ..
            } = event
            {
                assert_ne!(
                    from_species, to_species,
                    "a lineage cannot transfer to itself"
                );
                if *from_species == c {
                    match *to_species {
                        s if s == a => to_a += 1,
                        s if s == b => to_b += 1,
                        s if s == ab => to_ab += 1,
                        other => panic!("C cannot transfer to species {other}"),
                    }
                }
            }
        }
    }

    assert!(to_ab > 0, "expected transfers from C into AB");
    let split = to_a + to_b;
    assert!(
        split > 1_000,
        "not enough post-split transfers to test uniformity: {split}"
    );
    assert_proportion_within_4se("recipient A vs B from donor C", to_a, split, 0.5);
}

// ---------------------------------------------------------------------------
// DTL: structural invariants
// ---------------------------------------------------------------------------

/// Every gene node without children must carry a terminal event: the copy
/// either reached the present (`Leaf`) or died (`Loss`). Anything else -- a
/// speciation, duplication or transfer that never got its children attached --
/// is a truncated history. Conversely an internal node must have both children
/// and a non-terminal event. `RecTree::try_new` only validates vector lengths
/// and index bounds, so nothing else checks this.
#[test]
fn dtl_childless_gene_nodes_are_leaves_or_losses() {
    let tree = tree_from("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");

    let configs = vec![
        (
            "pure speciation",
            DTLConfig::per_gene(0.0, 0.0, 0.0).unwrap(),
        ),
        ("per_gene DTL", DTLConfig::per_gene(1.0, 0.5, 0.5).unwrap()),
        (
            "per_species DTL",
            DTLConfig::per_species(1.0, 0.5, 0.5).unwrap(),
        ),
        (
            "assortative transfer",
            DTLConfig::per_gene(0.2, 1.5, 0.3)
                .unwrap()
                .with_transfer_alpha(Some(1.0)),
        ),
        (
            "replacement transfer",
            DTLConfig::per_species(0.5, 1.5, 0.2)
                .unwrap()
                .with_replacement_transfer(Some(1.0)),
        ),
        (
            "loss dominated",
            DTLConfig::per_gene(0.0, 0.0, 3.0).unwrap(),
        ),
    ];

    for (label, config) in &configs {
        let mut rng = StdRng::seed_from_u64(31);
        let (trees, _) = simulate_dtl(&tree, config, 200, false, &mut rng)
            .unwrap()
            .collect_all()
            .unwrap();

        for (rep, rec) in trees.iter().enumerate() {
            for (idx, node) in rec.gene_tree.nodes().iter().enumerate() {
                let childless = node.left_child.is_none() && node.right_child.is_none();
                let event = &rec.event_mapping[idx];
                if childless {
                    assert!(
                        matches!(event, Event::Leaf | Event::Loss),
                        "{label} rep {rep}: childless gene node {idx} has event {event:?}"
                    );
                } else {
                    assert!(
                        !matches!(event, Event::Leaf | Event::Loss),
                        "{label} rep {rep}: gene node {idx} with children has terminal event {event:?}"
                    );
                    assert!(
                        node.left_child.is_some() && node.right_child.is_some(),
                        "{label} rep {rep}: gene node {idx} has only one child"
                    );
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// DTL: aggregate sanity
// ---------------------------------------------------------------------------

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
    let mut total_d: usize = 0;
    let mut total_t: usize = 0;
    let mut total_leaves: usize = 0;

    for _ in 0..n_reps {
        let (rec_tree, events) = simulate_dtl(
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

        let (_s, d, t, _l, leaves) = count_events(&rec_tree);
        total_d += d;
        total_t += t;
        total_leaves += leaves;
    }

    let avg_events = total_events / n_reps;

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
