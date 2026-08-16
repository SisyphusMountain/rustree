// How DTL rates shape the event composition of simulated gene trees.
//
// This is a model-characterisation harness, not a speed benchmark: it reports
// the *mix* of speciations / duplications / transfers / losses (and the gene
// family extinction rate) produced by different rate settings. Criterion
// measures wall time only, so these sweeps live here rather than in `benches/`.
// For timing, see `benches/dtl_benchmarks.rs`.
//
// Run with:  cargo run --release --example dtl_event_composition

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{count_events, count_extant_genes, simulate_dtl_with_config, DTLConfig};
use rustree::FlatTree;

fn make_species_tree(n: usize, seed: u64) -> FlatTree {
    let mut rng = StdRng::seed_from_u64(seed);
    let (mut tree, _) = simulate_bd_tree_bwd(n, 1.0, 0.3, &mut rng).unwrap();
    tree.assign_depths();
    tree
}

/// Event mix across a range of (lambda_d, lambda_t, lambda_l) settings.
fn varying_rates() {
    println!("\n=== DTL Simulation: Varying Event Rates ===");
    println!("Species tree: 10 species (generated via birth-death)");
    println!("Simulations per configuration: 100\n");

    let mut rng = StdRng::seed_from_u64(42);
    let species_tree = make_species_tree(10, 42);

    // (lambda_d, lambda_t, lambda_l, label)
    let configs = vec![
        (0.0, 0.0, 0.0, "Pure speciation"),
        (1.0, 0.0, 0.0, "High duplication"),
        (0.0, 1.0, 0.0, "High transfer"),
        (0.0, 0.0, 1.0, "High loss"),
        (1.0, 1.0, 0.0, "Dup+Trans"),
        (1.0, 0.0, 1.0, "Dup+Loss"),
        (0.0, 1.0, 1.0, "Trans+Loss"),
        (1.0, 1.0, 1.0, "All events"),
        (0.5, 0.5, 0.5, "Balanced"),
        (2.0, 2.0, 0.5, "High D+T, low L"),
    ];

    println!(
        "{:<20} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
        "Configuration", "S", "D", "T", "L", "Leaves", "Extant"
    );
    println!("{}", "-".repeat(90));

    for (lambda_d, lambda_t, lambda_l, label) in configs {
        let n_reps = 100;
        let mut total_s = 0;
        let mut total_d = 0;
        let mut total_t = 0;
        let mut total_l = 0;
        let mut total_leaves = 0;
        let mut total_extant = 0;

        for _ in 0..n_reps {
            let (rec_tree, _events) = simulate_dtl_with_config(
                &species_tree,
                &DTLConfig::per_gene(lambda_d, lambda_t, lambda_l).unwrap(),
                1,
                false,
                &mut rng,
            )
            .unwrap()
            .single()
            .unwrap();

            let (s, d, t, l, leaves) = count_events(&rec_tree);
            total_s += s;
            total_d += d;
            total_t += t;
            total_l += l;
            total_leaves += leaves;
            total_extant += count_extant_genes(&rec_tree);
        }

        println!(
            "{:<20} {:>10} {:>10} {:>10} {:>10} {:>10} {:>10}",
            label,
            total_s / n_reps,
            total_d / n_reps,
            total_t / n_reps,
            total_l / n_reps,
            total_leaves / n_reps,
            total_extant / n_reps
        );
    }
}

/// How the transfer rate drives the share of HGT events.
///
/// The sweep deliberately stops at lambda_t = 2.0. Under the per-gene-copy
/// model every surviving copy transfers at lambda_t, so family size grows
/// super-exponentially in the transfer rate: on this 15-species tree lambda_t=2
/// already averages ~20k gene nodes per simulation, and lambda_t=5 does not
/// finish in any practical time. Raise the ceiling only alongside a much
/// smaller species tree or a compensating loss rate.
fn transfer_intensity() {
    println!("\n=== DTL Simulation: Transfer Event Analysis ===");
    println!("Varying transfer rates to study HGT patterns");
    println!("Species tree: 15 species, lambda_d=1.0, lambda_l=0.3, 50 reps\n");

    let mut rng = StdRng::seed_from_u64(54321);
    let species_tree = make_species_tree(15, 54321);

    let lambda_d = 1.0;
    let lambda_l = 0.3;
    let transfer_rates = vec![0.0, 0.1, 0.2, 0.5, 1.0, 1.5, 2.0];

    println!(
        "{:<12} {:>12} {:>12} {:>12} {:>12}",
        "lambda_t", "Transfers", "T/(S+D+T)", "Leaves", "T/Leaf"
    );
    println!("{}", "-".repeat(64));

    for &lambda_t in &transfer_rates {
        let n_reps = 50;
        let mut total_transfers = 0;
        let mut total_events = 0;
        let mut total_leaves = 0;

        for _ in 0..n_reps {
            let (rec_tree, _events) = simulate_dtl_with_config(
                &species_tree,
                &DTLConfig::per_gene(lambda_d, lambda_t, lambda_l).unwrap(),
                1,
                false,
                &mut rng,
            )
            .unwrap()
            .single()
            .unwrap();

            let (s, d, t, _l, leaves) = count_events(&rec_tree);
            total_transfers += t;
            total_events += s + d + t;
            total_leaves += leaves;
        }

        let avg_transfers = total_transfers / n_reps;
        let avg_leaves = total_leaves / n_reps;
        let transfer_ratio = if total_events > 0 {
            total_transfers as f64 / total_events as f64
        } else {
            0.0
        };
        let transfers_per_leaf = if avg_leaves > 0 {
            avg_transfers as f64 / avg_leaves as f64
        } else {
            0.0
        };

        println!(
            "{:<12.1} {:>12} {:>12.3} {:>12} {:>12.3}",
            lambda_t, avg_transfers, transfer_ratio, avg_leaves, transfers_per_leaf
        );
    }
}

/// How the loss rate drives gene family extinction.
fn loss_impact() {
    println!("\n=== DTL Simulation: Gene Loss Impact Analysis ===");
    println!("Varying loss rates to study gene family extinction");
    println!("Species tree: 10 species, lambda_d=1.0, lambda_t=0.5, 100 reps\n");

    let mut rng = StdRng::seed_from_u64(77777);
    let species_tree = make_species_tree(10, 77777);

    let lambda_d = 1.0;
    let lambda_t = 0.5;
    let loss_rates = vec![0.0, 0.1, 0.3, 0.5, 1.0, 2.0, 5.0];

    println!(
        "{:<12} {:>12} {:>12} {:>12} {:>12}",
        "lambda_l", "Losses", "Extant", "Extinct(%)", "L/(D+T+L)"
    );
    println!("{}", "-".repeat(64));

    for &lambda_l in &loss_rates {
        let n_reps = 100;
        let mut total_losses = 0;
        let mut total_extant = 0;
        let mut extinctions = 0;
        let mut total_dtl = 0;

        for _ in 0..n_reps {
            let (rec_tree, _events) = simulate_dtl_with_config(
                &species_tree,
                &DTLConfig::per_gene(lambda_d, lambda_t, lambda_l).unwrap(),
                1,
                false,
                &mut rng,
            )
            .unwrap()
            .single()
            .unwrap();

            let (_s, d, t, l, _leaves) = count_events(&rec_tree);
            let extant = count_extant_genes(&rec_tree);

            total_losses += l;
            total_extant += extant;
            if extant == 0 {
                extinctions += 1;
            }
            total_dtl += d + t + l;
        }

        let extinction_rate = (extinctions as f64 / n_reps as f64) * 100.0;
        let loss_ratio = if total_dtl > 0 {
            total_losses as f64 / total_dtl as f64
        } else {
            0.0
        };

        println!(
            "{:<12.1} {:>12} {:>12} {:>12.1} {:>12.3}",
            lambda_l,
            total_losses / n_reps,
            total_extant / n_reps,
            extinction_rate,
            loss_ratio
        );
    }
}

fn main() {
    varying_rates();
    transfer_intensity();
    loss_impact();
}
