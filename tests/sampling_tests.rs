use rustree::comparison::compare_trees;
use rustree::newick::parse_newick;
use rustree::sampling::{extract_induced_subtree, find_leaf_indices_by_names};
use std::fs;
use std::path::PathBuf;

#[test]
fn test_extract_induced_subtree_keep_cd() {
    // Original tree: ((A:0.1,B:0.2)F:1.0,(C:0.3,D:0.4)E:0.5)G:0.0;
    // Keep only C and D -> should get (C:0.3,D:0.4)E:0.5; (same as test_tree_F.nwk)

    // Read the Newick string from the test file
    let newick_path = PathBuf::from("tests/test_tree.nwk");
    let newick_str = fs::read_to_string(newick_path).expect("Failed to read Newick file");

    // Parse the Newick string into a tree
    let mut flat_tree = parse_newick(&newick_str).expect("Failed to parse Newick string");

    flat_tree.zero_root_length();
    flat_tree.assign_depths();

    // Keep only leaves C and D
    let leaves_to_keep =
        find_leaf_indices_by_names(&flat_tree, &["C".to_string(), "D".to_string()]);

    // Extract induced subtree
    let (induced, _) = extract_induced_subtree(&flat_tree, &leaves_to_keep)
        .expect("Subtree extraction should be valid")
        .expect("Failed to extract induced subtree");

    // Reconstruct the tree
    let mut reconstructed_tree = induced;
    reconstructed_tree.assign_depths();
    let newick_result = reconstructed_tree
        .to_newick_record()
        .expect("Failed to convert to Newick");
    println!("Resulting Newick string: {}", newick_result);

    // Read expected tree from test_tree_F.nwk
    let expected_path = PathBuf::from("tests/test_tree_F.nwk");
    let expected_newick =
        fs::read_to_string(expected_path).expect("Failed to read expected Newick file");
    let mut expected_tree =
        parse_newick(&expected_newick).expect("Failed to parse expected Newick string");
    expected_tree.assign_depths();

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
    match compare_trees(&reconstructed_tree, &expected_tree, false, 0.0) {
        Ok(true) => println!("Reconstructed tree matches the expected tree."),
        Ok(false) => {
            println!("Reconstructed tree: {:?}", reconstructed_tree);
            println!("Expected Node: {:?}", expected_tree);
            panic!("Reconstructed tree does not match the expected tree.");
        }
        Err(e) => panic!("Error comparing trees: {}", e),
    }
}
