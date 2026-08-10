//! Unit tests for the AleRax integration.
//!
//! A child module rather than an integration test, because these exercise the
//! output-file parsers and the family-partitioning logic, which are internal.

use super::*;
use crate::node::Event;
use std::sync::Arc;

fn make_tree(newick: &str) -> FlatTree {
    let mut nodes = crate::newick::parse_newick(newick).unwrap();
    let mut root = nodes.pop().unwrap();
    root.assign_depths(0.0);
    root.to_flat_tree()
}

fn event_mapping_for_tree(tree: &FlatTree) -> Vec<Event> {
    tree.nodes
        .iter()
        .map(|node| {
            if node.left_child.is_none() && node.right_child.is_none() {
                Event::Leaf
            } else {
                Event::Speciation
            }
        })
        .collect()
}

#[test]
fn test_split_species_gene_id() {
    let set = |names: &[&str]| -> HashSet<String> { names.iter().map(|s| s.to_string()).collect() };
    // single-token species
    assert_eq!(
        split_species_gene_id("n5_20", &set(&["n5"])),
        ("n5".into(), "20".into())
    );
    // species name CONTAINS an underscore -> longest prefix wins (the old
    // first-'_' split would wrongly give "species")
    assert_eq!(
        split_species_gene_id("species_A_gene123", &set(&["species_A"])),
        ("species_A".into(), "gene123".into())
    );
    // ambiguous: both "A" and "A_1" are species -> longest match
    assert_eq!(
        split_species_gene_id("A_1_5", &set(&["A", "A_1"])),
        ("A_1".into(), "5".into())
    );
    // no species-name prefix matches -> fall back to first '_'
    assert_eq!(
        split_species_gene_id("foo_bar", &set(&["x"])),
        ("foo".into(), "bar".into())
    );
    // no underscore at all
    assert_eq!(
        split_species_gene_id("single", &set(&["single"])),
        ("single".into(), "".into())
    );
}

#[test]
fn test_create_families_file() {
    let families = vec![
        GeneFamily {
            name: "fam1".to_string(),
            gene_tree_path: PathBuf::from("/tmp/tree1.nwk"),
            gene_tree_newick: "".to_string(),
            gene_species: vec![("g1".to_string(), "sp1".to_string())],
        },
        GeneFamily {
            name: "fam2".to_string(),
            gene_tree_path: PathBuf::from("/tmp/tree2.nwk"),
            gene_tree_newick: "".to_string(),
            gene_species: vec![], // no explicit mapping
        },
    ];

    let content = create_families_file(&families);
    assert!(content.contains("[FAMILIES]"));
    assert!(content.contains("- fam1"));
    assert!(content.contains("gene_tree = /tmp/tree1.nwk"));
    assert!(content.contains("mapping = /tmp/tree1.link"));
    assert!(content.contains("- fam2"));
    assert!(content.contains("gene_tree = /tmp/tree2.nwk"));
    // fam2 has no gene_species -> no mapping line for it
    assert!(!content.contains("mapping = /tmp/tree2.link"));
}

#[test]
fn test_model_type_as_str() {
    assert_eq!(ModelType::PerFamily.as_str(), "PER-FAMILY");
    assert_eq!(ModelType::Global.as_str(), "GLOBAL");
}

#[test]
fn test_partition_handles_underscore_species_names() {
    // Species names contain underscores; gene leaves are `species_geneid`.
    // The old first-'_' split would yield "Homo" (unmapped) and error; the
    // longest-prefix splitter resolves them against the species set.
    let species_tree =
        make_tree("((Homo_sapiens:1,Pan_trog:1)AB:1,(Gorilla_g:1,Pongo_x:1)CD:1)root:0;");
    let gene_trees = vec![(
        "fam".to_string(),
        "((Homo_sapiens_1:1,Pan_trog_2:1):1,(Gorilla_g_3:1,Pongo_x_4:1):1)g:0;".to_string(),
    )];
    let (eligible, skipped) = partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap();
    assert!(
        skipped.is_empty(),
        "underscore species must not be skipped: {:?}",
        skipped
    );
    assert_eq!(eligible.len(), 1, "the family should be eligible");
}

#[test]
fn test_resolve_gene_species_exact_vs_split() {
    // Exact via node_mapping vs name-split fallback yield the same species.
    let species_tree = make_tree("(Homo_sapiens:1,Pan_trog:1)R:0;");
    let gene_tree = make_tree("(Homo_sapiens_7:1,Pan_trog_9:1)g:0;");
    let names = species_leaf_name_set(&species_tree);
    let homo = species_tree.find_node_index("Homo_sapiens").unwrap();
    let pan = species_tree.find_node_index("Pan_trog").unwrap();
    // node_mapping keyed by gene-leaf index
    let h = gene_tree.find_node_index("Homo_sapiens_7").unwrap();
    let p = gene_tree.find_node_index("Pan_trog_9").unwrap();
    let mut node_mapping = vec![None; gene_tree.nodes.len()];
    node_mapping[h] = Some(homo);
    node_mapping[p] = Some(pan);

    let exact = resolve_gene_species(&gene_tree, Some(&node_mapping), &species_tree, &names);
    let by_name = resolve_gene_species(&gene_tree, None, &species_tree, &names);
    let sorted = |mut v: Vec<(String, String)>| {
        v.sort();
        v
    };
    let by_name = sorted(by_name);
    assert_eq!(sorted(exact), by_name);
    assert!(by_name.contains(&("Homo_sapiens_7".to_string(), "Homo_sapiens".to_string())));
}

#[test]
fn test_partition_skips_families_with_less_than_four_leaves() {
    let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let gene_trees = vec![
        (
            "small".to_string(),
            "((A_0:1,B_0:1):1,C_0:1)g:0;".to_string(),
        ),
        (
            "eligible".to_string(),
            "((A_0:1,B_0:1):1,(C_0:1,D_0:1):1)g:0;".to_string(),
        ),
    ];

    let (eligible, skipped) = partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap();

    assert_eq!(eligible.len(), 1);
    assert_eq!(eligible[0].0, "eligible");
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0].family_name, "small");
    assert_eq!(skipped[0].leaf_count, 3);
    assert_eq!(skipped[0].species_count, 3);
}

#[test]
fn test_partition_skips_families_with_less_than_four_species() {
    let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let gene_trees = vec![(
        "duplicates".to_string(),
        "((A_0:1,A_1:1):1,(B_0:1,C_0:1):1)g:0;".to_string(),
    )];

    let (eligible, skipped) = partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap();

    assert!(eligible.is_empty());
    assert_eq!(skipped.len(), 1);
    assert_eq!(skipped[0].leaf_count, 4);
    assert_eq!(skipped[0].species_count, 3);
    assert!(skipped[0].reason.contains("covers only 3 species"));
}

#[test]
fn test_partition_errors_on_unmapped_species() {
    let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let gene_trees = vec![(
        "bad".to_string(),
        "((A_0:1,B_0:1):1,(C_0:1,X_0:1):1)g:0;".to_string(),
    )];

    let err = partition_gene_trees_for_alerax(&species_tree, &gene_trees).unwrap_err();
    assert!(err.contains("bad"));
    assert!(err.contains("X"));
}

#[test]
fn test_reconcile_forest_all_skipped_does_not_require_alerax() {
    let species_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let species_arc = Arc::new(species_tree);
    let small_gene_1 = make_tree("(A_0:1,B_0:1)g1:0;");
    let small_gene_2 = make_tree("((A_0:1,B_0:1):1,C_0:1)g2:0;");

    let rec_trees = vec![small_gene_1, small_gene_2]
        .into_iter()
        .map(|gene_tree| {
            let len = gene_tree.nodes.len();
            let event_mapping = event_mapping_for_tree(&gene_tree);
            RecTree::new(
                Arc::clone(&species_arc),
                gene_tree,
                vec![None; len],
                event_mapping,
            )
        })
        .collect();
    let forest = GeneForest::from_rec_trees(Arc::clone(&species_arc), rec_trees);

    let result = reconcile_forest(
        &forest,
        None,
        10,
        ModelType::PerFamily,
        None,
        Some(42),
        "definitely-not-an-alerax-binary",
        false,
    )
    .unwrap();

    assert!(result.family_results.is_empty());
    assert!(result.mean_species_event_counts.is_empty());
    assert!(result.total_species_event_counts.is_empty());
    assert!(result.total_transfers.is_empty());
    assert!(result.output_dir.is_none());
    assert_eq!(result.skipped_families.len(), 2);
}

#[test]
fn test_parse_species_event_counts_file() {
    let path = Path::new("testdata/alerax_output/family_1_meanSpeciesEventCounts.txt");
    assert!(path.exists(), "missing fixture: {}", path.display());
    let rows = parse_species_event_counts_file(path).unwrap();
    assert!(
        !rows.is_empty(),
        "Should have parsed species event count rows"
    );

    // Check that Root row exists
    let root_row = rows.iter().find(|r| r.species_label == "Root");
    assert!(root_row.is_some(), "Should have a Root row");
    let root = root_row.unwrap();
    assert!(root.speciations >= 0.0);
    assert!(root.copies >= 0.0);
}

#[test]
fn test_parse_total_species_event_counts() {
    let path = Path::new("testdata/alerax_output/totalSpeciesEventCounts.txt");
    assert!(path.exists(), "missing fixture: {}", path.display());
    let rows = parse_species_event_counts_file(path).unwrap();
    assert!(!rows.is_empty());

    // Total should have same species labels as per-family
    let labels: Vec<&str> = rows.iter().map(|r| r.species_label.as_str()).collect();
    assert!(labels.contains(&"Root"));
}

#[test]
fn test_parse_transfer_rows_file() {
    let path = Path::new("testdata/alerax_output/totalTransfers.txt");
    assert!(path.exists(), "missing fixture: {}", path.display());
    let rows = parse_transfer_rows_file(path).unwrap();
    assert!(!rows.is_empty(), "Should have parsed transfer rows");

    // Check structure
    for row in &rows {
        assert!(!row.source.is_empty());
        assert!(!row.destination.is_empty());
        assert!(row.count >= 0.0);
    }
}

#[test]
fn test_rename_species_event_rows() {
    let mut rows = vec![
        SpeciesEventRow {
            species_label: "n1".to_string(),
            speciations: 1.0,
            duplications: 0.0,
            losses: 0.0,
            transfers: 0.0,
            presence: 1.0,
            origination: 0.0,
            copies: 1.0,
            singletons: 1.0,
            transfers_to: 0.0,
        },
        SpeciesEventRow {
            species_label: "n2".to_string(),
            speciations: 2.0,
            duplications: 0.0,
            losses: 0.0,
            transfers: 0.0,
            presence: 1.0,
            origination: 0.0,
            copies: 2.0,
            singletons: 0.0,
            transfers_to: 0.0,
        },
    ];

    let mut mapping = HashMap::new();
    mapping.insert("n1".to_string(), "SpeciesA".to_string());
    mapping.insert("n2".to_string(), "SpeciesB".to_string());

    rename_species_event_rows(&mut rows, &mapping);
    assert_eq!(rows[0].species_label, "SpeciesA");
    assert_eq!(rows[1].species_label, "SpeciesB");
}

#[test]
fn test_rename_transfer_rows() {
    let mut rows = vec![TransferRow {
        source: "n1".to_string(),
        destination: "n2".to_string(),
        count: 1.0,
    }];

    let mut mapping = HashMap::new();
    mapping.insert("n1".to_string(), "SpeciesA".to_string());
    mapping.insert("n2".to_string(), "SpeciesB".to_string());

    rename_transfer_rows(&mut rows, &mapping);
    assert_eq!(rows[0].source, "SpeciesA");
    assert_eq!(rows[0].destination, "SpeciesB");
}
