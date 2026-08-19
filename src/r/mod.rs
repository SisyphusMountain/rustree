#![allow(clippy::too_many_arguments)]
//! R bindings for rustree using extendr.
//!
//! Provides R access to:
//! - Newick tree parsing
//! - Birth-death species tree simulation
//! - DTL gene tree simulation
//! - Export to Newick, XML, CSV
//! - SVG visualization via thirdkind
//!
//! Implementation is split across subfiles for maintainability,
//! included here so all `#[extendr]`-generated items share one module scope.

mod conversions;
use conversions::*;

use extendr_api::prelude::*;
use rand::rngs::StdRng;
use rand::SeedableRng;
use std::fs;

use crate::bd::{generate_events_from_tree, simulate_bd_tree_bwd};
use crate::dtl::simulate_dtl;
use crate::node::{remap_gene_tree_indices, Event, FlatTree, GeneForest, RecTree};
use crate::sampling::{extract_induced_subtree, extract_induced_subtree_by_names};

// ---------------------------------------------------------------------------
// Species tree & gene tree operations
// ---------------------------------------------------------------------------
include!("species.rs");

// ---------------------------------------------------------------------------
// DTL simulation
// ---------------------------------------------------------------------------
include!("dtl.rs");

// ---------------------------------------------------------------------------
// File I/O
// ---------------------------------------------------------------------------
include!("io.rs");

// ---------------------------------------------------------------------------
// Visualization
// ---------------------------------------------------------------------------
include!("viz.rs");

// ---------------------------------------------------------------------------
// Sampling
// ---------------------------------------------------------------------------
include!("sampling.rs");

// ---------------------------------------------------------------------------
// Analysis & metrics
// ---------------------------------------------------------------------------
include!("analysis.rs");

// ---------------------------------------------------------------------------
// Helpers (not exported to R)
// ---------------------------------------------------------------------------
include!("helpers.rs");

// ---------------------------------------------------------------------------
// Streaming DTL
// ---------------------------------------------------------------------------
include!("streaming.rs");

// Macro to generate exports.
// The `_r` suffix on each function name avoids collisions with the wrapper
// functions that extendr auto-generates (which use the unsuffixed names).
extendr_module! {
    mod rustree;
    fn simulate_species_tree_r;
    fn parse_newick_r;
    fn name_internal_nodes_r;
    fn tree_to_newick_r;
    fn tree_to_ape_r;
    fn trees_to_ape_multi_r;
    fn simulate_species_tree_ape_r;
    fn tree_num_leaves_r;
    fn tree_leaf_names_r;
    fn gene_tree_num_extant_r;
    fn gene_tree_to_newick_r;
    fn gene_tree_to_xml_r;
    fn simulate_dtl_r;
    fn simulate_dtl_batch_r;
    fn simulate_dtl_per_species_r;
    fn simulate_dtl_per_species_batch_r;
    fn simulate_dtl_ape_r;
    fn simulate_dtl_batch_ape_r;
    fn simulate_dtl_per_species_ape_r;
    fn simulate_dtl_per_species_batch_ape_r;
    fn save_newick_r;
    fn save_xml_r;
    fn save_csv_r;
    fn save_bd_events_csv_r;
    fn gene_tree_to_svg_r;
    fn sample_extant_r;
    fn sample_leaves_r;
    fn extract_induced_subtree_by_names_r;
    fn pairwise_distances_r;
    fn save_pairwise_distances_csv_r;
    fn parse_recphyloxml_r;
    fn induced_transfers_r;
    fn simulate_dtl_stream_xml_r;
    fn simulate_dtl_stream_newick_r;
    fn simulate_dtl_per_species_stream_xml_r;
    fn simulate_dtl_per_species_stream_newick_r;
}

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

#[cfg(all(test, feature = "r"))]
mod tests {
    use super::*;

    // -----------------------------------------------------------------------
    // parse_newick_to_flattree
    // -----------------------------------------------------------------------

    #[test]
    fn parse_newick_valid_simple_tree() {
        let tree = parse_newick_to_flattree("(A:1,B:1);").unwrap();
        assert_eq!(tree.nodes.len(), 3);
        let leaf_names: Vec<&str> = tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .map(|n| n.name.as_str())
            .collect();
        assert!(leaf_names.contains(&"A"));
        assert!(leaf_names.contains(&"B"));
    }

    #[test]
    fn parse_newick_valid_three_taxa() {
        let tree = parse_newick_to_flattree("((A:1,B:1):0.5,C:1.5);").unwrap();
        let leaf_count = tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .count();
        assert_eq!(leaf_count, 3);
    }

    #[test]
    fn parse_newick_empty_string() {
        let result = parse_newick_to_flattree("");
        assert!(result.is_err(), "Empty string should fail to parse");
    }

    #[test]
    fn parse_newick_malformed_missing_semicolon() {
        let result = parse_newick_to_flattree("(A:1,B:1)");
        assert!(result.is_err(), "Newick without semicolon should fail");
    }

    #[test]
    fn parse_newick_malformed_unbalanced_parens() {
        let result = parse_newick_to_flattree("((A:1,B:1);");
        assert!(result.is_err(), "Unbalanced parentheses should fail");
    }

    #[test]
    fn parse_newick_single_leaf() {
        let tree = parse_newick_to_flattree("A:1.0;");
        if let Ok(t) = tree {
            assert!(!t.nodes.is_empty());
        }
    }

    #[test]
    fn parse_newick_whitespace_only() {
        let result = parse_newick_to_flattree("   ");
        assert!(result.is_err(), "Whitespace-only string should fail");
    }

    #[test]
    fn parse_newick_depths_assigned() {
        let tree = parse_newick_to_flattree("(A:1,B:1):0;").unwrap();
        for node in &tree.nodes {
            assert!(
                node.depth.is_some(),
                "All nodes should have depth assigned, but '{}' does not",
                node.name
            );
        }
    }

    // -----------------------------------------------------------------------
    // make_rng
    // -----------------------------------------------------------------------

    #[test]
    fn make_rng_with_null() {
        test! {
            let seed = Robj::from(());
            let result = make_rng(&seed);
            assert!(result.is_ok());
        }
    }

    #[test]
    fn make_rng_with_integer_seed() {
        test! {
            let seed = Robj::from(42_i32);
            let result = make_rng(&seed);
            assert!(result.is_ok());
        }
    }

    #[test]
    fn make_rng_deterministic_with_same_seed() {
        test! {
            use rand::Rng;
            let seed1 = Robj::from(123_i32);
            let seed2 = Robj::from(123_i32);
            let mut rng1 = make_rng(&seed1).unwrap();
            let mut rng2 = make_rng(&seed2).unwrap();
            let val1: f64 = rng1.gen();
            let val2: f64 = rng2.gen();
            assert_eq!(val1, val2, "Same seed should produce same random values");
        }
    }

    #[test]
    fn make_rng_different_seeds_differ() {
        test! {
            use rand::Rng;
            let seed1 = Robj::from(1_i32);
            let seed2 = Robj::from(2_i32);
            let mut rng1 = make_rng(&seed1).unwrap();
            let mut rng2 = make_rng(&seed2).unwrap();
            let val1: f64 = rng1.gen();
            let val2: f64 = rng2.gen();
            assert_ne!(val1, val2, "Different seeds should produce different values");
        }
    }

    #[test]
    fn make_rng_with_string_fails() {
        test! {
            let seed = Robj::from("not a number");
            let result = make_rng(&seed);
            assert!(result.is_err());
        }
    }

    #[test]
    fn make_rng_with_float_fails() {
        test! {
            // `let _ = result;` used to swallow the outcome, so this test passed
            // whether or not a float was rejected.
            let seed = Robj::from(3.15);
            assert!(
                make_rng(&seed).is_err(),
                "a non-integer seed must be rejected"
            );
        }
    }

    #[test]
    fn rlist_to_flattree_rejects_out_of_range_child_indices() {
        test! {
            // Without `check_index`, `-1L` casts to usize::MAX and a stale index
            // panics out of an #[extendr] body instead of returning an R error.
            let tree = parse_newick_to_flattree("((A:1,B:1):1,C:2):0;").unwrap();
            let good = flattree_to_rlist(&tree);

            for (column, bad) in [("left_child", 99_i32), ("parent", 99), ("parent", -3)] {
                let mut values: Vec<Rint> = good
                    .dollar(column)
                    .unwrap()
                    .as_integer_vector()
                    .unwrap()
                    .into_iter()
                    .map(Rint::from)
                    .collect();
                values[0] = Rint::from(bad);

                let mut pairs: Vec<(&str, Robj)> = Vec::new();
                for (name, value) in good.iter() {
                    if name == column {
                        pairs.push((name, values.iter().map(|v| v.inner()).collect::<Vec<i32>>().into()));
                    } else {
                        pairs.push((name, value));
                    }
                }
                let broken = List::from_pairs(pairs);

                let err = rlist_to_flattree(&broken)
                    .expect_err("out-of-range child index must be rejected");
                assert!(
                    format!("{err}").contains(column),
                    "error should name the offending column: {err}"
                );
            }
        }
    }

    // -----------------------------------------------------------------------
    // extract_alpha
    // -----------------------------------------------------------------------

    #[test]
    fn extract_alpha_null() {
        test! {
            let alpha = Robj::from(());
            let result = extract_alpha(&alpha).unwrap();
            assert_eq!(result, None);
        }
    }

    #[test]
    fn extract_alpha_valid_number() {
        test! {
            let alpha = Robj::from(2.5);
            let result = extract_alpha(&alpha).unwrap();
            assert_eq!(result, Some(2.5));
        }
    }

    #[test]
    fn extract_alpha_zero() {
        test! {
            let alpha = Robj::from(0.0);
            let result = extract_alpha(&alpha).unwrap();
            assert_eq!(result, Some(0.0));
        }
    }

    #[test]
    fn extract_alpha_negative() {
        test! {
            let alpha = Robj::from(-1.0);
            let result = extract_alpha(&alpha).unwrap();
            assert_eq!(result, Some(-1.0));
        }
    }

    #[test]
    fn extract_alpha_string_fails() {
        test! {
            let alpha = Robj::from("not a number");
            let result = extract_alpha(&alpha);
            assert!(result.is_err(), "String should fail for transfer_alpha");
        }
    }

    // -----------------------------------------------------------------------
    // extract_replacement
    // -----------------------------------------------------------------------

    #[test]
    fn extract_replacement_null() {
        test! {
            let repl = Robj::from(());
            let result = extract_replacement(&repl).unwrap();
            assert_eq!(result, None);
        }
    }

    #[test]
    fn extract_replacement_valid_number() {
        test! {
            let repl = Robj::from(0.5);
            let result = extract_replacement(&repl).unwrap();
            assert_eq!(result, Some(0.5));
        }
    }

    #[test]
    fn extract_replacement_string_fails() {
        test! {
            let repl = Robj::from("bad");
            let result = extract_replacement(&repl);
            assert!(result.is_err(), "String should fail for replacement_transfer");
        }
    }

    // -----------------------------------------------------------------------
    // Validation patterns
    // -----------------------------------------------------------------------

    #[test]
    fn species_tree_negative_n_rejected() {
        test! {
            let result = simulate_species_tree_r(-1, 1.0, 0.5, Robj::from(()));
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("positive"), "Error should mention 'positive', got: {}", err_msg);
        }
    }

    #[test]
    fn species_tree_zero_n_rejected() {
        test! {
            let result = simulate_species_tree_r(0, 1.0, 0.5, Robj::from(()));
            assert!(result.is_err());
        }
    }

    #[test]
    fn species_tree_negative_lambda_rejected() {
        test! {
            let result = simulate_species_tree_r(5, -1.0, 0.5, Robj::from(()));
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("positive"), "Error should mention 'positive', got: {}", err_msg);
        }
    }

    #[test]
    fn species_tree_negative_mu_rejected() {
        test! {
            let result = simulate_species_tree_r(5, 1.0, -0.5, Robj::from(()));
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("non-negative"), "Error should mention 'non-negative', got: {}", err_msg);
        }
    }

    #[test]
    fn species_tree_mu_equals_lambda_rejected() {
        test! {
            let result = simulate_species_tree_r(5, 1.0, 1.0, Robj::from(()));
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("greater than"), "Error should say lambda > mu, got: {}", err_msg);
        }
    }

    #[test]
    fn species_tree_mu_greater_than_lambda_rejected() {
        test! {
            let result = simulate_species_tree_r(5, 1.0, 2.0, Robj::from(()));
            assert!(result.is_err());
        }
    }

    #[test]
    fn species_tree_valid_params_succeed() {
        test! {
            let result = simulate_species_tree_r(3, 2.0, 0.5, Robj::from(42_i32));
            assert!(result.is_ok(), "Valid parameters should succeed: {:?}", result.unwrap_err());
        }
    }

    #[test]
    fn species_tree_zero_mu_allowed() {
        test! {
            let result = simulate_species_tree_r(3, 1.0, 0.0, Robj::from(42_i32));
            assert!(result.is_ok(), "mu=0 (pure birth) should be allowed: {:?}", result.unwrap_err());
        }
    }

    #[test]
    fn species_tree_seed_determinism() {
        test! {
            let r1 = simulate_species_tree_r(5, 2.0, 0.5, Robj::from(99_i32)).unwrap();
            let r2 = simulate_species_tree_r(5, 2.0, 0.5, Robj::from(99_i32)).unwrap();
            let names1: Vec<String> = r1.dollar("name").unwrap().as_str_vector().unwrap()
                .iter().map(|s| s.to_string()).collect();
            let names2: Vec<String> = r2.dollar("name").unwrap().as_str_vector().unwrap()
                .iter().map(|s| s.to_string()).collect();
            assert_eq!(names1, names2, "Same seed should produce identical trees");
        }
    }

    #[test]
    fn species_tree_string_seed_rejected() {
        test! {
            let result = simulate_species_tree_r(5, 2.0, 0.5, Robj::from("abc"));
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("integer"), "Error should mention 'integer', got: {}", err_msg);
        }
    }

    // -----------------------------------------------------------------------
    // parse_newick_r: end-to-end
    // -----------------------------------------------------------------------

    #[test]
    fn parse_newick_r_valid() {
        test! {
            let result = parse_newick_r("(A:1,B:1);");
            assert!(result.is_ok());
            let list = result.unwrap();
            let names: Vec<String> = list.dollar("name").unwrap().as_str_vector().unwrap()
                .iter().map(|s| s.to_string()).collect();
            assert!(names.contains(&"A".to_string()));
            assert!(names.contains(&"B".to_string()));
        }
    }

    #[test]
    fn parse_newick_r_empty_string() {
        test! {
            let result = parse_newick_r("");
            assert!(result.is_err());
        }
    }

    #[test]
    fn parse_newick_r_malformed() {
        test! {
            let result = parse_newick_r("((A,B)");
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("parse") || err_msg.contains("Newick"),
                "Error should mention parsing failure, got: {}", err_msg);
        }
    }

    // -----------------------------------------------------------------------
    // DTL rate validation
    // -----------------------------------------------------------------------

    #[test]
    fn dtl_stream_negative_rate_rejected() {
        test! {
            let result = simulate_dtl_stream_xml_r(
                "(A:1,B:1);", 1, vec![-0.1], vec![0.1], vec![0.1],
                Robj::from(()), Robj::from(()), Robj::from(()), false,
                Robj::from(42_i32), "/tmp/rustree_test_should_not_exist",
            );
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("non-negative"), "Error should mention 'non-negative', got: {}", err_msg);
        }
    }

    #[test]
    fn dtl_stream_zero_n_rejected() {
        test! {
            let result = simulate_dtl_stream_xml_r(
                "(A:1,B:1);", 0, vec![0.1], vec![0.1], vec![0.1],
                Robj::from(()), Robj::from(()), Robj::from(()), false,
                Robj::from(42_i32), "/tmp/rustree_test_should_not_exist",
            );
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("positive"), "Error should mention 'positive', got: {}", err_msg);
        }
    }

    #[test]
    fn dtl_stream_negative_n_rejected() {
        test! {
            let result = simulate_dtl_stream_xml_r(
                "(A:1,B:1);", -5, vec![0.1], vec![0.1], vec![0.1],
                Robj::from(()), Robj::from(()), Robj::from(()), false,
                Robj::from(42_i32), "/tmp/rustree_test_should_not_exist",
            );
            assert!(result.is_err());
        }
    }

    // -----------------------------------------------------------------------
    // name_internal_nodes_r
    // -----------------------------------------------------------------------

    #[test]
    fn name_internal_nodes_rejects_existing_internal_prefix() {
        test! {
            let tree = parse_newick_r("(internal0:1,B:1);");
            assert!(tree.is_ok());
            let result = name_internal_nodes_r(tree.unwrap());
            assert!(result.is_err());
            let err_msg = format!("{:?}", result.unwrap_err());
            assert!(err_msg.contains("internal"),
                "Error should mention 'internal' name conflict, got: {}", err_msg);
        }
    }

    // -----------------------------------------------------------------------
    // rlist_to_flattree / rlist_to_genetree / rlist_to_bd_events /
    // rlist_to_dtl_events — column-length and root-index validation.
    //
    // These converters used to build a range from one column's length and
    // index the others unchecked, so any hand-built or subsetted R list with
    // ragged columns panicked out of an `#[extendr]` function (which takes the
    // whole R session with it). They must return an R error instead.
    // -----------------------------------------------------------------------

    /// A well-formed 3-node species tree list: ((A,B)root).
    fn well_formed_tree_list() -> List {
        list!(
            name = vec!["root", "A", "B"],
            parent = vec![Rint::na(), Rint::from(0), Rint::from(0)],
            left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
            right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
            length = vec![0.0, 1.0, 1.0],
            depth = vec![0.0, 1.0, 1.0],
            root = 0_i32
        )
    }

    #[test]
    fn rlist_to_flattree_round_trips() {
        test! {
            let tree = parse_newick_to_flattree("((A:1,B:1):2,C:3):5;").unwrap();
            let list = flattree_to_rlist(&tree);
            let back = rlist_to_flattree(&list).unwrap();

            assert_eq!(back.root, tree.root);
            assert_eq!(back.nodes.len(), tree.nodes.len());
            for (orig, rt) in tree.nodes.iter().zip(back.nodes.iter()) {
                assert_eq!(orig.name, rt.name);
                assert_eq!(orig.parent, rt.parent);
                assert_eq!(orig.left_child, rt.left_child);
                assert_eq!(orig.right_child, rt.right_child);
                assert_eq!(orig.length, rt.length);
                assert_eq!(orig.depth, rt.depth);
            }
        }
    }

    #[test]
    fn rlist_to_flattree_accepts_well_formed_list() {
        test! {
            let tree = rlist_to_flattree(&well_formed_tree_list()).unwrap();
            assert_eq!(tree.nodes.len(), 3);
            assert_eq!(tree.root, 0);
        }
    }

    #[test]
    fn rlist_to_flattree_rejects_short_column() {
        test! {
            // `parent` has 2 entries where `name` has 3.
            let list = list!(
                name = vec!["root", "A", "B"],
                parent = vec![Rint::na(), Rint::from(0)],
                left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
                right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
                length = vec![0.0, 1.0, 1.0],
                depth = vec![0.0, 1.0, 1.0],
                root = 0_i32
            );
            let result = rlist_to_flattree(&list);
            assert!(result.is_err(), "ragged columns must be an error, not a panic");
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("parent"), "error should name the bad column, got: {}", msg);
        }
    }

    #[test]
    fn rlist_to_flattree_rejects_short_depth_column() {
        test! {
            let list = list!(
                name = vec!["root", "A", "B"],
                parent = vec![Rint::na(), Rint::from(0), Rint::from(0)],
                left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
                right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
                length = vec![0.0, 1.0, 1.0],
                depth = vec![0.0],
                root = 0_i32
            );
            assert!(rlist_to_flattree(&list).is_err());
        }
    }

    #[test]
    fn rlist_to_flattree_rejects_out_of_range_root() {
        test! {
            let list = list!(
                name = vec!["root", "A", "B"],
                parent = vec![Rint::na(), Rint::from(0), Rint::from(0)],
                left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
                right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
                length = vec![0.0, 1.0, 1.0],
                depth = vec![0.0, 1.0, 1.0],
                root = 99_i32
            );
            let result = rlist_to_flattree(&list);
            assert!(result.is_err());
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("root"), "error should mention the root index, got: {}", msg);
        }
    }

    #[test]
    fn rlist_to_flattree_rejects_negative_root() {
        test! {
            let list = list!(
                name = vec!["root", "A", "B"],
                parent = vec![Rint::na(), Rint::from(0), Rint::from(0)],
                left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
                right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
                length = vec![0.0, 1.0, 1.0],
                depth = vec![0.0, 1.0, 1.0],
                root = -1_i32
            );
            let result = rlist_to_flattree(&list);
            assert!(result.is_err());
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("negative"), "error should say the root is negative, got: {}", msg);
        }
    }

    /// A well-formed gene tree list mapped onto `well_formed_tree_list`.
    fn well_formed_gene_tree_list(n_events: usize) -> List {
        let events: Vec<&str> = vec!["Speciation", "Leaf", "Leaf"]
            .into_iter()
            .take(n_events)
            .collect();
        list!(
            name = vec!["g0", "g1", "g2"],
            parent = vec![Rint::na(), Rint::from(0), Rint::from(0)],
            left_child = vec![Rint::from(1), Rint::na(), Rint::na()],
            right_child = vec![Rint::from(2), Rint::na(), Rint::na()],
            length = vec![0.0, 1.0, 1.0],
            depth = vec![0.0, 1.0, 1.0],
            species_node = vec!["root", "A", "B"],
            event = events,
            root = 0_i32,
            species_tree = well_formed_tree_list()
        )
    }

    #[test]
    fn rlist_to_genetree_accepts_well_formed_list() {
        test! {
            let (gene_tree, species_tree, node_mapping, event_mapping) =
                rlist_to_genetree(&well_formed_gene_tree_list(3)).unwrap();
            assert_eq!(gene_tree.nodes.len(), 3);
            assert_eq!(species_tree.nodes.len(), 3);
            assert_eq!(node_mapping.len(), 3);
            assert_eq!(event_mapping.len(), 3);
        }
    }

    #[test]
    fn rlist_to_genetree_rejects_short_event_column() {
        test! {
            // 3 names, 2 events: this is the case that used to reach the
            // panicking `RecTree::new_owned` with mismatched mappings.
            let result = rlist_to_genetree(&well_formed_gene_tree_list(2));
            assert!(result.is_err(), "ragged columns must be an error, not a panic");
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("event"), "error should name the bad column, got: {}", msg);
        }
    }

    /// The `#[extendr]` entry point itself must surface an R error, never a
    /// panic, for a gene tree list whose `event` column is shorter than `name`.
    #[test]
    fn gene_tree_to_xml_r_rejects_mismatched_event_column() {
        test! {
            let result = gene_tree_to_xml_r(well_formed_gene_tree_list(2));
            assert!(result.is_err(), "must return an R error, not abort the session");
        }
    }

    #[test]
    fn save_csv_r_rejects_mismatched_event_column() {
        test! {
            let result = save_csv_r(
                well_formed_gene_tree_list(2),
                "/tmp/rustree_test_should_not_be_written.csv",
            );
            assert!(result.is_err(), "must return an R error, not abort the session");
        }
    }

    #[test]
    fn rlist_to_bd_events_round_trips() {
        test! {
            let tree = parse_newick_to_flattree("((A:1,B:1):2,C:3);").unwrap();
            let events = generate_events_from_tree(&tree).unwrap();
            let list = bd_events_to_rlist(&events);
            let back = rlist_to_bd_events(&list).unwrap();

            assert_eq!(back.len(), events.len());
            for (orig, rt) in events.iter().zip(back.iter()) {
                assert_eq!(orig.time, rt.time);
                assert_eq!(orig.node_id, rt.node_id);
                assert_eq!(orig.event_type, rt.event_type);
            }
        }
    }

    #[test]
    fn rlist_to_bd_events_rejects_short_column() {
        test! {
            let list = list!(
                time = vec![0.0, 1.0, 1.0],
                node_id = vec![0_i32, 1, 2],
                event_type = vec!["Speciation", "Leaf"],
                child1 = vec![Rint::from(1), Rint::na(), Rint::na()],
                child2 = vec![Rint::from(2), Rint::na(), Rint::na()]
            );
            let result = rlist_to_bd_events(&list);
            assert!(result.is_err(), "ragged columns must be an error, not a panic");
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("event_type"), "error should name the bad column, got: {}", msg);
        }
    }

    #[test]
    fn rlist_to_dtl_events_accepts_well_formed_list() {
        test! {
            let species_tree = rlist_to_flattree(&well_formed_tree_list()).unwrap();
            let list = list!(
                event_type = vec!["Speciation", "Leaf"],
                time = vec![0.0, 1.0],
                gene_id = vec![0_i32, 1],
                species = vec!["root", "A"],
                from_species = vec![Rstr::na(), Rstr::na()],
                to_species = vec![Rstr::na(), Rstr::na()]
            );
            let events = rlist_to_dtl_events(&list, &species_tree).unwrap();
            assert_eq!(events.len(), 2);
        }
    }

    #[test]
    fn rlist_to_dtl_events_rejects_short_column() {
        test! {
            let species_tree = rlist_to_flattree(&well_formed_tree_list()).unwrap();
            let list = list!(
                event_type = vec!["Speciation", "Leaf"],
                time = vec![0.0],
                gene_id = vec![0_i32, 1],
                species = vec!["root", "A"],
                from_species = vec![Rstr::na(), Rstr::na()],
                to_species = vec![Rstr::na(), Rstr::na()]
            );
            let result = rlist_to_dtl_events(&list, &species_tree);
            assert!(result.is_err(), "ragged columns must be an error, not a panic");
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("time"), "error should name the bad column, got: {}", msg);
        }
    }

    /// `derive_missing_depth` used to recurse on tree depth. A caterpillar
    /// tree list with no `depth` column forces it to walk the full parent
    /// chain, which overflowed the native stack; the explicit-stack version
    /// must handle it.
    #[test]
    fn rlist_to_flattree_derives_depths_on_a_deep_caterpillar() {
        test! {
            const N: usize = 100_000;

            // Node i is the parent of node i+1 (a pure chain), no depth column.
            let names: Vec<String> = (0..N).map(|i| format!("n{}", i)).collect();
            let parents: Vec<Rint> = (0..N)
                .map(|i| if i == 0 { Rint::na() } else { Rint::from((i - 1) as i32) })
                .collect();
            let left_children: Vec<Rint> = (0..N)
                .map(|i| if i + 1 < N { Rint::from((i + 1) as i32) } else { Rint::na() })
                .collect();
            let right_children: Vec<Rint> = vec![Rint::na(); N];
            let lengths: Vec<f64> = vec![1.0; N];

            let list = list!(
                name = names,
                parent = parents,
                left_child = left_children,
                right_child = right_children,
                length = lengths,
                root = 0_i32
            );

            let tree = rlist_to_flattree(&list).expect("deep chain must not overflow the stack");
            assert_eq!(tree.nodes.len(), N);
            assert_eq!(tree.nodes[0].depth, Some(0.0), "root depth is 0");
            assert_eq!(
                tree.nodes[N - 1].depth,
                Some((N - 1) as f64),
                "the deepest node accumulates one unit per ancestor"
            );
        }
    }

    /// A cycle in the parent links must be reported, not spun on forever.
    #[test]
    fn rlist_to_flattree_rejects_a_parent_cycle() {
        test! {
            // 0 -> 1 -> 0: every node has a parent, so no node ever bottoms out.
            let list = list!(
                name = vec!["a", "b"],
                parent = vec![Rint::from(1), Rint::from(0)],
                left_child = vec![Rint::na(), Rint::na()],
                right_child = vec![Rint::na(), Rint::na()],
                length = vec![1.0, 1.0],
                root = 0_i32
            );
            let result = rlist_to_flattree(&list);
            assert!(result.is_err());
            let msg = format!("{:?}", result.unwrap_err());
            assert!(msg.contains("cycle"), "error should mention the cycle, got: {}", msg);
        }
    }

    // -----------------------------------------------------------------------
    // Python/R depth parity (shared parse/normalise contract)
    // -----------------------------------------------------------------------

    /// The R `parse_newick_r` path and the Python `parse_species_tree` path
    /// must produce identical depths, including for a tree with a non-zero
    /// root stem length. Both route through
    /// `bindings_common::parse_newick_normalized`, so comparing the R helper
    /// against that helper pins the parity down.
    #[test]
    fn r_and_python_agree_on_depths_with_nonzero_root_length() {
        test! {
            let newick = "((A:1,B:1):2,C:3):5;";
            let r_tree = parse_newick_to_flattree(newick).unwrap();
            let shared = crate::bindings_common::parse_newick_normalized(newick).unwrap();

            let r_depths: Vec<Option<f64>> = r_tree.nodes.iter().map(|n| n.depth).collect();
            let shared_depths: Vec<Option<f64>> = shared.nodes.iter().map(|n| n.depth).collect();
            assert_eq!(r_depths, shared_depths);

            // And the contract itself: the root stem is discarded.
            assert_eq!(r_tree.nodes[r_tree.root].depth, Some(0.0));
            let max_depth = r_tree
                .nodes
                .iter()
                .filter_map(|n| n.depth)
                .fold(0.0_f64, f64::max);
            assert_eq!(max_depth, 3.0, "tree height must ignore the :5 root stem");
        }
    }
}
