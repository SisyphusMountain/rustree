use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::time::Instant;

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{
    simulate_dtl, simulate_dtl_batch, simulate_dtl_per_species, simulate_dtl_per_species_batch,
};
use rustree::FlatTree;

const OUT_DIR: &str = "paper/benchmarks/results";
const TARGET_SECONDS: f64 = 0.20;
const N_SAMPLES: usize = 9;

#[derive(Debug)]
struct Row {
    suite: &'static str,
    tool: &'static str,
    task: &'static str,
    variant: &'static str,
    param_n: usize,
    batch_size: usize,
    samples: usize,
    mean_seconds: f64,
    sd_seconds: f64,
    items_per_second: f64,
    notes: &'static str,
}

fn mean_sd(values: &[f64]) -> (f64, f64) {
    let n = values.len() as f64;
    let mean = values.iter().sum::<f64>() / n;
    let var = if values.len() > 1 {
        values.iter().map(|x| (x - mean).powi(2)).sum::<f64>() / (n - 1.0)
    } else {
        0.0
    };
    (mean, var.sqrt())
}

fn calibrate<F>(mut work: F) -> usize
where
    F: FnMut(),
{
    let start = Instant::now();
    work();
    let elapsed = start.elapsed().as_secs_f64().max(1e-12);
    ((TARGET_SECONDS / elapsed).ceil() as usize).max(1)
}

fn measure<F>(mut work: F, items_per_call: usize) -> (f64, f64, f64)
where
    F: FnMut(),
{
    for _ in 0..3 {
        work();
    }

    let mut seconds = Vec::with_capacity(N_SAMPLES);
    for _ in 0..N_SAMPLES {
        let start = Instant::now();
        work();
        seconds.push(start.elapsed().as_secs_f64());
    }
    let (mean, sd) = mean_sd(&seconds);
    let throughput = items_per_call as f64 / mean;
    (mean, sd, throughput)
}

fn make_species_tree(n: usize, seed: u64) -> FlatTree {
    let mut rng = StdRng::seed_from_u64(seed);
    let (mut tree, _) = simulate_bd_tree_bwd(n, 1.0, 0.3, &mut rng).unwrap();
    tree.assign_depths();
    tree
}

fn push_bd_rows(rows: &mut Vec<Row>) {
    for &n in &[100usize, 1_000, 5_000, 10_000] {
        let batch = calibrate(|| {
            let mut rng = StdRng::seed_from_u64(1);
            std::hint::black_box(simulate_bd_tree_bwd(n, 1.0, 0.3, &mut rng).unwrap());
        });

        let (mean, sd, throughput) = measure(
            || {
                let mut rng = StdRng::seed_from_u64(1);
                for _ in 0..batch {
                    std::hint::black_box(simulate_bd_tree_bwd(n, 1.0, 0.3, &mut rng).unwrap());
                }
            },
            batch,
        );

        rows.push(Row {
            suite: "native",
            tool: "rustree",
            task: "birth_death_species_tree",
            variant: "complete_tree_fixed_extant",
            param_n: n,
            batch_size: batch,
            samples: N_SAMPLES,
            mean_seconds: mean,
            sd_seconds: sd,
            items_per_second: throughput,
            notes: "Stadler backward process; returns complete tree with extinct lineages retained",
        });
    }
}

fn push_dtl_rows(rows: &mut Vec<Row>) {
    let (d, t, l) = (0.2, 0.2, 0.1);

    for &n in &[50usize, 100, 200] {
        let species_tree = make_species_tree(n, 99);
        let root = species_tree.root;

        let batch = calibrate(|| {
            let mut rng = StdRng::seed_from_u64(7);
            std::hint::black_box(
                simulate_dtl(&species_tree, root, d, t, l, None, None, false, &mut rng).unwrap(),
            );
        });
        let (mean, sd, throughput) = measure(
            || {
                let mut rng = StdRng::seed_from_u64(7);
                for _ in 0..batch {
                    std::hint::black_box(
                        simulate_dtl(&species_tree, root, d, t, l, None, None, false, &mut rng)
                            .unwrap(),
                    );
                }
            },
            batch,
        );
        rows.push(Row {
            suite: "native",
            tool: "rustree",
            task: "dtl_gene_tree",
            variant: "per_gene_copy_scalar_rates",
            param_n: n,
            batch_size: batch,
            samples: N_SAMPLES,
            mean_seconds: mean,
            sd_seconds: sd,
            items_per_second: throughput,
            notes: "One origin at species-tree root; D=0.2,T=0.2,L=0.1",
        });

        let batch = calibrate(|| {
            let mut rng = StdRng::seed_from_u64(7);
            std::hint::black_box(
                simulate_dtl_per_species(&species_tree, root, d, t, l, None, None, false, &mut rng)
                    .unwrap(),
            );
        });
        let (mean, sd, throughput) = measure(
            || {
                let mut rng = StdRng::seed_from_u64(7);
                for _ in 0..batch {
                    std::hint::black_box(
                        simulate_dtl_per_species(
                            &species_tree,
                            root,
                            d,
                            t,
                            l,
                            None,
                            None,
                            false,
                            &mut rng,
                        )
                        .unwrap(),
                    );
                }
            },
            batch,
        );
        rows.push(Row {
            suite: "native",
            tool: "rustree",
            task: "dtl_gene_tree",
            variant: "per_species_scalar_rates",
            param_n: n,
            batch_size: batch,
            samples: N_SAMPLES,
            mean_seconds: mean,
            sd_seconds: sd,
            items_per_second: throughput,
            notes: "Zombi-style rate scaling by occupied species; D=0.2,T=0.2,L=0.1",
        });
    }

    let species_tree = make_species_tree(100, 123);
    let root = species_tree.root;
    for &batch in &[10usize, 100, 1_000] {
        let (mean, sd, throughput) = measure(
            || {
                let mut rng = StdRng::seed_from_u64(11);
                std::hint::black_box(
                    simulate_dtl_batch(
                        &species_tree,
                        root,
                        d,
                        t,
                        l,
                        None,
                        None,
                        batch,
                        false,
                        &mut rng,
                    )
                    .unwrap(),
                );
            },
            batch,
        );
        rows.push(Row {
            suite: "native",
            tool: "rustree",
            task: "dtl_gene_tree_batch",
            variant: "per_gene_copy_batch_api",
            param_n: 100,
            batch_size: batch,
            samples: N_SAMPLES,
            mean_seconds: mean,
            sd_seconds: sd,
            items_per_second: throughput,
            notes: "Batch API reuses prepared species-tree data",
        });

        let (mean, sd, throughput) = measure(
            || {
                let mut rng = StdRng::seed_from_u64(11);
                std::hint::black_box(
                    simulate_dtl_per_species_batch(
                        &species_tree,
                        root,
                        d,
                        t,
                        l,
                        None,
                        None,
                        batch,
                        false,
                        &mut rng,
                    )
                    .unwrap(),
                );
            },
            batch,
        );
        rows.push(Row {
            suite: "native",
            tool: "rustree",
            task: "dtl_gene_tree_batch",
            variant: "per_species_batch_api",
            param_n: 100,
            batch_size: batch,
            samples: N_SAMPLES,
            mean_seconds: mean,
            sd_seconds: sd,
            items_per_second: throughput,
            notes: "Batch API reuses prepared species-tree data",
        });
    }
}

fn write_rows(rows: &[Row]) -> std::io::Result<()> {
    fs::create_dir_all(OUT_DIR)?;
    let file = File::create(format!("{OUT_DIR}/rustree_native.csv"))?;
    let mut writer = BufWriter::new(file);
    writeln!(
        writer,
        "suite,tool,task,variant,param_n,batch_size,samples,mean_seconds,sd_seconds,items_per_second,notes"
    )?;
    for row in rows {
        writeln!(
            writer,
            "{},{},{},{},{},{},{},{:.9},{:.9},{:.6},\"{}\"",
            row.suite,
            row.tool,
            row.task,
            row.variant,
            row.param_n,
            row.batch_size,
            row.samples,
            row.mean_seconds,
            row.sd_seconds,
            row.items_per_second,
            row.notes.replace('"', "'")
        )?;
    }
    Ok(())
}

fn main() -> std::io::Result<()> {
    let mut rows = Vec::new();
    push_bd_rows(&mut rows);
    push_dtl_rows(&mut rows);
    write_rows(&rows)?;
    eprintln!("Wrote {OUT_DIR}/rustree_native.csv");
    Ok(())
}
