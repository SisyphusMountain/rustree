// End-to-end tests for DTL gene tree simulation.
//
// These exercise simulate_dtl and simulate_dtl_per_species, which live in
// per_gene.rs and per_species.rs. They used to sit in a #[cfg(test)] module
// inside simulation/dtl/mod.rs, which made that file 63% test code while only
// one of its tests actually covered the rate-configuration types it defines.

use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::dtl::{
    count_events, count_extant_genes, save_events_to_csv, simulate_dtl, simulate_dtl_per_species,
    simulate_dtl_with_branch_rates, BranchDTLRates, DTLEvent,
};
use rustree::newick::parse_newick;
use rustree::node::FlatTree;

fn parse_tree(newick: &str) -> FlatTree {
    let mut nodes = parse_newick(newick).unwrap();
    let root = nodes.pop().expect("No tree found");
    root.to_flat_tree()
}

fn zero_branch_rates_with_origin(species_tree: &FlatTree, origin_species: usize) -> BranchDTLRates {
    let n = species_tree.nodes.len();
    let mut origination_probability = vec![0.0; n];
    origination_probability[origin_species] = 1.0;
    BranchDTLRates::new(
        vec![0.0; n],
        vec![0.0; n],
        vec![0.0; n],
        origination_probability,
    )
    .unwrap()
}

#[test]
fn test_branch_dtl_origin_can_be_non_root() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();
    let origin_species = species_tree
        .nodes
        .iter()
        .position(|node| node.name == "AB")
        .unwrap();

    let branch_rates = zero_branch_rates_with_origin(&species_tree, origin_species);
    let mut rng = StdRng::seed_from_u64(42);
    let (rec_tree, _events) =
        simulate_dtl_with_branch_rates(&species_tree, branch_rates, None, None, false, &mut rng)
            .unwrap();

    let extant_leaf_species: std::collections::BTreeSet<_> = rec_tree
        .gene_tree
        .nodes
        .iter()
        .enumerate()
        .filter_map(|(idx, node)| {
            if node.left_child.is_none()
                && node.right_child.is_none()
                && rec_tree.event_mapping[idx] == rustree::node::Event::Leaf
            {
                rec_tree.node_mapping[idx].map(|sp| rec_tree.species_tree.nodes[sp].name.clone())
            } else {
                None
            }
        })
        .collect();

    assert_eq!(
        extant_leaf_species,
        ["A".to_string(), "B".to_string()].into_iter().collect()
    );
}

#[test]
fn test_branch_dtl_rates_on_unoccupied_branches_do_not_fire() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();
    let origin_species = species_tree
        .nodes
        .iter()
        .position(|node| node.name == "AB")
        .unwrap();
    let c_species = species_tree
        .nodes
        .iter()
        .position(|node| node.name == "C")
        .unwrap();

    let n = species_tree.nodes.len();
    let mut lambda_l = vec![0.0; n];
    lambda_l[c_species] = 1_000.0;
    let mut origination_probability = vec![0.0; n];
    origination_probability[origin_species] = 1.0;
    let branch_rates = BranchDTLRates::new(
        vec![0.0; n],
        vec![0.0; n],
        lambda_l,
        origination_probability,
    )
    .unwrap();

    let mut rng = StdRng::seed_from_u64(42);
    let (rec_tree, _events) =
        simulate_dtl_with_branch_rates(&species_tree, branch_rates, None, None, false, &mut rng)
            .unwrap();

    assert_eq!(count_extant_genes(&rec_tree), 2);
}

#[test]
fn test_dtl_pure_speciation() {
    // Simple species tree: ((A:1,B:1)AB:1,C:2)root:0;
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(42);

    // With zero D/T/L rates, should get pure speciation
    let (rec_tree, events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        0.0,
        0.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Events: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );
    println!("Total event count: {}", events.len());

    // Should have 3 extant genes (one per species leaf)
    let extant = count_extant_genes(&rec_tree);
    assert_eq!(extant, 3, "Should have 3 extant genes with no D/T/L");
}

#[test]
fn test_dtl_with_duplication() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(123);

    // High duplication rate
    let (rec_tree, _events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        2.0,
        0.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Events with duplication: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );

    // Should have duplications
    assert!(
        d > 0 || leaves >= 3,
        "Should have duplications or at least 3 leaves"
    );
}

#[test]
fn test_dtl_with_loss() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(999);

    // High loss rate
    let (rec_tree, _events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        0.0,
        0.0,
        5.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Events with loss: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );

    // May have losses
    let extant = count_extant_genes(&rec_tree);
    println!("Extant genes: {}", extant);
}

#[test]
fn test_dtl_xml_export() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(42);

    // With mixed events
    let (rec_tree, events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        1.0,
        0.5,
        0.5,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    // Save events to CSV in a temp directory
    let tmp = tempfile::tempdir().unwrap();
    let csv_path = tmp.path().join("test_dtl_events.csv");
    save_events_to_csv(
        &events,
        &species_tree,
        &rec_tree.gene_tree,
        csv_path.to_str().unwrap(),
    )
    .expect("Failed to write events CSV");

    // Generate XML
    let xml = rec_tree.to_xml();

    // Verify XML has required sections
    assert!(xml.contains("<recPhylo"));
    assert!(xml.contains("<spTree>"));
    assert!(xml.contains("<recGeneTree>"));
    assert!(xml.contains("<branchLength>"));
}

#[test]
fn test_dtl_with_transfer() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(456);

    // High transfer rate (uniform)
    let (rec_tree, events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        0.0,
        2.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Events with transfer: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );
    println!("Total event count: {}", events.len());
}

#[test]
fn test_dtl_assortative_transfer() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(456);

    // High transfer rate with assortative selection (alpha=1.0)
    let (rec_tree, events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        0.0,
        2.0,
        0.0,
        Some(1.0),
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Events with assortative transfer: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );
    println!("Total event count: {}", events.len());

    // Verify LCA computation works
    let lca_depths = species_tree
        .precompute_lca_depths()
        .expect("Failed to precompute LCA depths");
    assert!(!lca_depths.is_empty(), "LCA depths should be computed");
}

#[test]
fn test_per_species_pure_speciation() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(42);

    // With zero D/T/L rates, should get pure speciation
    let (rec_tree, events) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        0.0,
        0.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Per-species pure speciation: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );
    println!("Total event count: {}", events.len());

    // Should have 3 extant genes (one per species leaf)
    let extant = count_extant_genes(&rec_tree);
    assert_eq!(extant, 3, "Should have 3 extant genes with no D/T/L");
}

#[test]
fn test_per_species_with_duplication() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(123);

    // High duplication rate
    let (rec_tree, _events) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        2.0,
        0.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Per-species with duplication: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );

    // Should have duplications or at least the original 3 leaves
    assert!(
        d > 0 || leaves >= 3,
        "Should have duplications or at least 3 leaves"
    );
}

#[test]
fn test_per_species_with_transfer() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(456);

    // High transfer rate (uniform)
    let (rec_tree, events) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        0.0,
        2.0,
        0.0,
        None,
        None,
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Per-species with transfer: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );
    println!("Total event count: {}", events.len());
}

#[test]
fn test_per_species_compare_event_counts() {
    // Compare per-gene-copy vs per-species models with same rates
    // Per-species should have fewer events on average when there are many gene copies
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut total_per_gene = 0;
    let mut total_per_species = 0;

    for seed in 0..10 {
        let mut rng1 = StdRng::seed_from_u64(seed);
        let mut rng2 = StdRng::seed_from_u64(seed);

        let (rec1, _) = simulate_dtl(
            &species_tree,
            species_tree.root,
            1.0,
            0.5,
            0.5,
            None,
            None,
            false,
            &mut rng1,
        )
        .unwrap();
        let (rec2, _) = simulate_dtl_per_species(
            &species_tree,
            species_tree.root,
            1.0,
            0.5,
            0.5,
            None,
            None,
            false,
            &mut rng2,
        )
        .unwrap();

        let (_, d1, t1, l1, _) = count_events(&rec1);
        let (_, d2, t2, l2, _) = count_events(&rec2);

        total_per_gene += d1 + t1 + l1;
        total_per_species += d2 + t2 + l2;
    }

    println!("Total DTL events over 10 runs:");
    println!("  Per-gene-copy model: {}", total_per_gene);
    println!("  Per-species model:   {}", total_per_species);

    // Per-species should generally have fewer events because duplications don't increase rate
    // But this isn't guaranteed for all seeds, so we just print for comparison
}

#[test]
fn test_per_species_require_extant() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(999);

    // High loss rate, but require extant genes
    let (rec_tree, _events) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        0.0,
        0.0,
        5.0,
        None,
        None,
        true,
        &mut rng,
    )
    .unwrap();

    let extant = count_extant_genes(&rec_tree);
    assert!(
        extant > 0,
        "Should have at least one extant gene when require_extant=true"
    );
    println!(
        "Per-species with high loss (require_extant=true): {} extant genes",
        extant
    );
}

#[test]
fn test_replacement_transfer_per_species() {
    let newick = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(42);

    // High duplication + transfer rates with 100% replacement
    let (rec_tree, _events) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        1.0,
        2.0,
        0.0,
        None,
        Some(1.0),
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Replacement per-species: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );

    // With replacement transfers, we should see loss events from replacements
    assert!(t > 0, "Should have transfers");
    assert!(l > 0, "Replacement transfers should cause loss events");
}

#[test]
fn test_replacement_transfer_per_gene() {
    let newick = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    let mut rng = StdRng::seed_from_u64(42);

    // High duplication + transfer rates with 100% replacement
    let (rec_tree, _events) = simulate_dtl(
        &species_tree,
        species_tree.root,
        1.0,
        2.0,
        0.0,
        None,
        Some(1.0),
        false,
        &mut rng,
    )
    .unwrap();

    let (s, d, t, l, leaves) = count_events(&rec_tree);
    println!(
        "Replacement per-gene: S={}, D={}, T={}, L={}, Leaves={}",
        s, d, t, l, leaves
    );

    // With replacement transfers, we should see both transfer and loss events
    assert!(t > 0, "Should have transfers");
    assert!(l > 0, "Replacement transfers should cause loss events");
}

#[test]
fn test_replacement_none_backward_compatible() {
    let newick = "((A:1,B:1)AB:1,C:2)root:0;";
    let mut species_tree = parse_tree(newick);
    species_tree.assign_depths();

    // None vs Some(0.0) should produce identical results
    let mut rng1 = StdRng::seed_from_u64(42);
    let mut rng2 = StdRng::seed_from_u64(42);

    let (rec1, _) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        1.0,
        1.0,
        0.5,
        None,
        None,
        false,
        &mut rng1,
    )
    .unwrap();
    let (rec2, _) = simulate_dtl_per_species(
        &species_tree,
        species_tree.root,
        1.0,
        1.0,
        0.5,
        None,
        Some(0.0),
        false,
        &mut rng2,
    )
    .unwrap();

    let events1 = count_events(&rec1);
    let events2 = count_events(&rec2);
    assert_eq!(
        events1, events2,
        "None and Some(0.0) should produce identical results"
    );
}

#[test]
fn test_transfer_left_child_in_donor_right_child_in_recipient() {
    // The convention documented on RecTree::transfer_recipient: at a transfer the left child is the copy that stays
    // in the donor (the node's own species) and the right child the copy that lands in the recipient.
    let mut species_tree = parse_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    species_tree.assign_depths();
    let mut rng = StdRng::seed_from_u64(7);
    let mut transfers = 0;
    for _ in 0..50 {
        let (mut rec_tree, events) = simulate_dtl(
            &species_tree,
            species_tree.root,
            0.2,
            1.0,
            0.3,
            None,
            None,
            false,
            &mut rng,
        )
        .unwrap();
        rec_tree.set_dtl_events(events.clone());
        for event in &events {
            if let DTLEvent::Transfer {
                gene_id,
                from_species,
                to_species,
                donor_child,
                recipient_child,
                ..
            } = event
            {
                let node = &rec_tree.gene_tree.nodes[*gene_id];
                assert_eq!(node.left_child, Some(*donor_child));
                assert_eq!(node.right_child, Some(*recipient_child));
                assert_eq!(rec_tree.node_mapping[*gene_id], Some(*from_species));
                assert_eq!(rec_tree.node_mapping[*donor_child], Some(*from_species));
                assert_eq!(rec_tree.node_mapping[*recipient_child], Some(*to_species));
                assert_eq!(rec_tree.transfer_recipient[*gene_id], Some(*to_species));
                transfers += 1;
            }
        }
    }
    assert!(transfers > 20, "only {transfers} transfers drawn");
}
