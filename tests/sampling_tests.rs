use rustree::comparison::compare_nodes;
use rustree::newick::parse_newick;
use rustree::sampling::{extract_induced_subtree, find_leaf_indices_by_names};
use std::fs;
use std::path::PathBuf;

#[test]
fn pruned_forest_preserves_depths_events_and_transfer_targets() {
    use rand::{rngs::StdRng, SeedableRng};
    use rustree::bd::simulate_bd_tree;
    use rustree::dtl::simulate_dtl_iter;
    use rustree::node::{remap_gene_tree_indices, remap_transfer_recipients};
    use rustree::{Event, GeneForest};
    use std::sync::Arc;

    let mut rng = StdRng::seed_from_u64(517);
    let species = Arc::new(simulate_bd_tree(25, 1., 0.4, &mut rng).unwrap());
    let identity: Vec<_> = (0..species.nodes.len()).map(Some).collect();
    let mut iter = simulate_dtl_iter(
        &species,
        species.root,
        0.15,
        0.5,
        0.25,
        None,
        Some(0.7),
        12,
        true,
        &mut rng,
    )
    .unwrap();
    let mut trees = Vec::new();
    while let Some(history) = iter.next_history() {
        trees.push(history.unwrap().into_tree());
    }
    let forest = GeneForest::from_rec_trees(species, trees);
    let sampled = forest.sample_extant().unwrap();
    assert_eq!(sampled.family_names, forest.family_names);
    let mut transfers = 0;
    for (original, actual) in forest.iter().zip(sampled.iter()) {
        let keep = original
            .event_mapping
            .iter()
            .enumerate()
            .filter_map(|(i, event)| (*event == Event::Leaf).then_some(i))
            .collect();
        let (mut expected, mapping) = extract_induced_subtree(&original.gene_tree, &keep).unwrap();
        expected.assign_depths();
        let (species, events) = remap_gene_tree_indices(
            &expected,
            &mapping,
            &original.node_mapping,
            &original.event_mapping,
            &identity,
        )
        .unwrap();
        let recipients = remap_transfer_recipients(
            &mapping,
            &original.transfer_recipient,
            &identity,
            expected.nodes.len(),
        );
        transfers += recipients.iter().flatten().count();
        assert_eq!(
            expected.to_newick().unwrap(),
            actual.gene_tree.to_newick().unwrap()
        );
        for (a, b) in expected.nodes.iter().zip(&actual.gene_tree.nodes) {
            assert_eq!(a.depth, b.depth);
        }
        assert_eq!(species, actual.node_mapping);
        assert_eq!(events, actual.event_mapping);
        assert_eq!(recipients, actual.transfer_recipient);
        assert!(actual.dtl_events.is_none());
    }
    assert!(transfers > 0);
}

#[test]
fn test_extract_induced_subtree_keep_cd() {
    // Original tree: ((A:0.1,B:0.2)F:1.0,(C:0.3,D:0.4)E:0.5)G:0.0;
    // Keep only C and D -> should get (C:0.3,D:0.4)E:0.5; (same as test_tree_F.nwk)

    // Read the Newick string from the test file
    let newick_path = PathBuf::from("tests/test_tree.nwk");
    let newick_str = fs::read_to_string(newick_path).expect("Failed to read Newick file");

    // Parse the Newick string into a Node tree
    let mut node_tree = parse_newick(&newick_str).expect("Failed to parse Newick string");
    let mut root_node = node_tree.pop().unwrap();

    // Convert the Node tree to a FlatTree
    root_node.zero_root_length();
    root_node.assign_depths(0.0);
    let flat_tree = root_node.to_flat_tree();

    // Keep only leaves C and D
    let leaves_to_keep =
        find_leaf_indices_by_names(&flat_tree, &["C".to_string(), "D".to_string()]);

    // Extract induced subtree
    let (induced, _) = extract_induced_subtree(&flat_tree, &leaves_to_keep)
        .expect("Failed to extract induced subtree");

    // Reconstruct the tree
    let mut reconstructed_tree = induced.to_node();
    reconstructed_tree.assign_depths(0.0);
    let newick_result = reconstructed_tree
        .to_newick()
        .expect("Failed to convert to Newick")
        + ";";
    println!("Resulting Newick string: {}", newick_result);

    // Read expected tree from test_tree_F.nwk
    let expected_path = PathBuf::from("tests/test_tree_F.nwk");
    let expected_newick =
        fs::read_to_string(expected_path).expect("Failed to read expected Newick file");
    let mut expected_tree = parse_newick(&expected_newick)
        .expect("Failed to parse expected Newick string")
        .pop()
        .unwrap();
    expected_tree.assign_depths(0.0);

    // Display both trees
    let recon_newick = reconstructed_tree
        .to_newick()
        .expect("Failed to convert to Newick")
        + ";";
    let expected_recon_newick = expected_tree
        .to_newick()
        .expect("Failed to convert to Newick")
        + ";";
    println!("Reconstructed Newick string: {}", recon_newick);
    println!("Expected Newick string: {}", expected_recon_newick);

    // Compare the reconstructed tree and the expected tree
    match compare_nodes(&reconstructed_tree, &expected_tree, false, 0.0) {
        Ok(true) => println!("Reconstructed tree matches the expected tree."),
        Ok(false) => {
            println!("Reconstructed Node: {:?}", reconstructed_tree);
            println!("Expected Node: {:?}", expected_tree);
            panic!("Reconstructed tree does not match the expected tree.");
        }
        Err(e) => panic!("Error comparing trees: {}", e),
    }
}
