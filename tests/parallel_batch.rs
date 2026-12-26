use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{
    simulate_dtl, simulate_dtl_batch_parallel, simulate_dtl_per_species,
    simulate_dtl_per_species_batch_parallel, DTLConfig,
};
use rustree::FlatTree;

fn species_tree() -> FlatTree {
    let mut rng = StdRng::seed_from_u64(3);
    let (mut tree, _) = simulate_bd_tree_bwd(30, 1.0, 0.3, &mut rng).unwrap();
    tree.assign_depths();
    tree
}

fn config() -> DTLConfig {
    DTLConfig::new(0.3, 0.3, 0.2, None, None).unwrap()
}

#[test]
fn parallel_batch_tree_i_is_the_single_simulation_with_seed_i() {
    let sp = species_tree();
    let seeds: Vec<u64> = (100..140).collect();
    let (trees, events, abandoned) =
        simulate_dtl_batch_parallel(&sp, sp.root, config(), &seeds, None, 4).unwrap();
    assert!(abandoned.is_empty());
    for (i, &seed) in seeds.iter().enumerate() {
        let mut rng = StdRng::seed_from_u64(seed);
        let (single, single_events) =
            simulate_dtl(&sp, sp.root, 0.3, 0.3, 0.2, None, None, false, &mut rng).unwrap();
        assert_eq!(
            trees[i].gene_tree.to_newick().unwrap(),
            single.gene_tree.to_newick().unwrap()
        );
        assert_eq!(events[i].len(), single_events.len());
    }
}

#[test]
fn per_species_parallel_batch_tree_i_is_the_single_simulation_with_seed_i() {
    let sp = species_tree();
    let seeds: Vec<u64> = (0..40).collect();
    let (trees, _, _) =
        simulate_dtl_per_species_batch_parallel(&sp, sp.root, config(), &seeds, None, 3).unwrap();
    for (i, &seed) in seeds.iter().enumerate() {
        let mut rng = StdRng::seed_from_u64(seed);
        let (single, _) =
            simulate_dtl_per_species(&sp, sp.root, 0.3, 0.3, 0.2, None, None, false, &mut rng)
                .unwrap();
        assert_eq!(
            trees[i].gene_tree.to_newick().unwrap(),
            single.gene_tree.to_newick().unwrap()
        );
    }
}

#[test]
fn parallel_batch_does_not_depend_on_the_thread_count() {
    let sp = species_tree();
    let seeds: Vec<u64> = (0..200).collect();
    let newicks = |n_threads| {
        let (trees, _, abandoned) =
            simulate_dtl_batch_parallel(&sp, sp.root, config(), &seeds, Some(40), n_threads)
                .unwrap();
        let nwk: Vec<String> = trees
            .iter()
            .map(|t| t.gene_tree.to_newick().unwrap())
            .collect();
        (nwk, abandoned)
    };
    assert_eq!(newicks(1), newicks(7));
}

#[test]
fn aborted_draws_do_not_leak_copies_into_later_histories() {
    let sp = species_tree();
    let seeds: Vec<u64> = (0..100).collect();
    for simulate in [
        simulate_dtl_batch_parallel,
        simulate_dtl_per_species_batch_parallel,
    ] {
        // A single worker exercises reuse in a fixed order. Each reference
        // draw starts with a fresh population and its own random stream.
        let run = |seeds: &[u64]| simulate(&sp, sp.root, config(), seeds, Some(40), 1).unwrap();
        let (trees, events, abandoned) = run(&seeds);
        assert!(!trees.is_empty() && !abandoned.is_empty());
        let mut completed = trees.iter().zip(&events);
        let mut skipped = Vec::new();
        for (i, seed) in seeds.iter().enumerate() {
            let (single, single_events, _) = run(std::slice::from_ref(seed));
            if single.is_empty() {
                skipped.push(i);
            } else {
                let (tree, log) = completed.next().unwrap();
                assert_eq!(
                    tree.gene_tree.to_newick().unwrap(),
                    single[0].gene_tree.to_newick().unwrap()
                );
                assert_eq!(format!("{log:?}"), format!("{:?}", single_events[0]));
            }
        }
        assert_eq!(abandoned, skipped);
        assert!(completed.next().is_none());
    }
}

#[test]
fn parallel_batch_refuses_zero_threads() {
    let sp = species_tree();
    assert!(simulate_dtl_batch_parallel(&sp, sp.root, config(), &[1, 2], None, 0).is_err());
}
