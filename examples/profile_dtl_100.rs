// One thread simulating gene trees on a 100-species tree, for valgrind --tool=callgrind.
use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{simulate_dtl_batch_parallel, DTLConfig};

fn main() {
    let n_trees: u64 = std::env::args()
        .nth(1)
        .expect("number of trees")
        .parse()
        .unwrap();
    let mut rng = StdRng::seed_from_u64(123);
    let (mut species_tree, _) = simulate_bd_tree_bwd(100, 1.0, 0.3, &mut rng).unwrap();
    species_tree.assign_depths();
    let config = DTLConfig::new(0.2, 0.2, 0.1, None, None).unwrap();
    let seeds: Vec<u64> = (0..n_trees).collect();
    let (trees, _, _) =
        simulate_dtl_batch_parallel(&species_tree, species_tree.root, config, &seeds, None, 1)
            .unwrap();
    let nodes: usize = trees.iter().map(|t| t.gene_tree.nodes.len()).sum();
    println!("{} trees, {} gene nodes", trees.len(), nodes);
}
