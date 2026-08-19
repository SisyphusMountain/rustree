use rustree::comparison::compare_trees_topology;
use rustree::newick::parse_newick;
use rustree::node::FlatTree;
use rustree::surgery::spr_topology;
use std::fs;
use std::path::Path;

fn read_tree(path: impl AsRef<Path>) -> FlatTree {
    let path = path.as_ref();
    let newick = fs::read_to_string(path)
        .unwrap_or_else(|error| panic!("Failed to read {}: {error}", path.display()));
    parse_newick(newick.trim())
        .unwrap_or_else(|error| panic!("Failed to parse {}: {error}", path.display()))
}

fn run_spr_test(moved_node_name: &str, receiver_name: &str, expected_filename: &str) {
    let mut flat_tree = read_tree("tests/hgt_trees/original_tree.nwk");
    let donor_index = flat_tree
        .find_node_index(moved_node_name)
        .unwrap_or_else(|| panic!("Donor node '{}' not found", moved_node_name));
    let receiver_index = flat_tree
        .find_node_index(receiver_name)
        .unwrap_or_else(|| panic!("Receiver node '{}' not found", receiver_name));

    spr_topology(&mut flat_tree, donor_index, receiver_index).unwrap_or_else(|err| {
        panic!(
            "SPR operation failed for {} -> {}: {}",
            moved_node_name, receiver_name, err
        )
    });

    let expected_tree = read_tree(format!("tests/hgt_trees/{expected_filename}"));
    assert!(
        compare_trees_topology(&flat_tree, &expected_tree).unwrap(),
        "SPR topology for {moved_node_name} -> {receiver_name} did not match {expected_filename}"
    );
}

#[test]
fn test_spr_2_to_3() {
    run_spr_test("2", "3", "3_to_2.nwk");
}

#[test]
fn test_spr_2_to_1() {
    run_spr_test("2", "1", "1_to_2.nwk");
}

#[test]
fn test_spr_t10_to_4() {
    run_spr_test("T10", "4", "4_to_T10.nwk");
}

#[test]
fn test_spr_5_to_4() {
    run_spr_test("5", "4", "4_to_5.nwk");
}

#[test]
fn test_spr_t7_to_0() {
    run_spr_test("T7", "0", "0_to_T7.nwk");
}
