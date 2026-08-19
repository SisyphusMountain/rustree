//! Tests for the Damien-style algorithm.

use super::support::{fnv1a, leaf_names, make_tree, random_transfer_events, random_tree, Lcg};
use crate::dtl::DTLEvent;
use crate::induced_transfers::damien::collect_leaf_order;
use crate::induced_transfers::{
    induced_transfers_with_algorithm, InducedTransfer, InducedTransferAlgorithm,
};
use crate::newick::parse_newick;
use crate::node::FlatTree;
use std::collections::HashSet;
use std::fs;
use std::path::Path;

fn render_induced(tree: &FlatTree, induced: &[InducedTransfer]) -> String {
    induced
        .iter()
        .map(|t| {
            format!(
                "{:.3}|{}|{}|{}|{:?}|{:?}\n",
                t.time,
                t.gene_id,
                tree.nodes[t.from_species_complete].name,
                tree.nodes[t.to_species_complete].name,
                t.from_species_sampled,
                t.to_species_sampled
            )
        })
        .collect()
}

/// Full behavioural transcript of the Damien-style algorithm over the
/// random corpus. Used as a before/after equivalence check for refactors
/// and pinned by `test_damien_style_corpus_fingerprint`.
fn damien_corpus_transcript() -> String {
    let mut out = String::new();
    for seed in 0..40u64 {
        let mut rng = Lcg::new(seed);
        let n_leaves = 3 + rng.below(20);
        let tree = random_tree(&mut rng, n_leaves);
        let all_leaves = leaf_names(&tree);
        let n_events = 1 + rng.below(6);
        let events = random_transfer_events(&mut rng, &tree, n_events);

        for subset in 0..3usize {
            let mut sampled: Vec<String> = all_leaves
                .iter()
                .enumerate()
                .filter(|(i, _)| (i + subset) % (2 + subset) != 0)
                .map(|(_, name)| name.clone())
                .collect();
            if sampled.len() < 2 {
                sampled = all_leaves.clone();
            }
            sampled.sort();

            for remove_undetectable in [false, true] {
                out.push_str(&format!("== {seed} {subset} {remove_undetectable}\n"));
                match induced_transfers_with_algorithm(
                    &tree,
                    &sampled,
                    &events,
                    InducedTransferAlgorithm::DamienStyle,
                    remove_undetectable,
                ) {
                    Ok(induced) => out.push_str(&render_induced(&tree, &induced)),
                    Err(err) => out.push_str(&format!("ERR {err}\n")),
                }
            }
        }
    }
    out
}

/// Pins the Damien-style output over the whole random corpus.
///
/// Captured before the iterative/memoised refactor of `compute_projection`,
/// `collect_leaf_order` and the `the_path` keying change, and unchanged
/// after them.
#[test]
fn test_damien_style_corpus_fingerprint() {
    let transcript = damien_corpus_transcript();
    assert_eq!(
        transcript.lines().filter(|l| l.starts_with("ERR")).count(),
        0,
        "corpus should not hit error paths"
    );
    assert_eq!(
        transcript.lines().filter(|l| l.contains('|')).count(),
        409,
        "corpus should still produce 409 induced-transfer rows"
    );
    assert_eq!(
        format!("{:016x}", fnv1a(&transcript)),
        "65ad88d06fbb1f6e",
        "Damien-style output over the random corpus changed"
    );
}

/// Reference implementation: the recursive left-to-right leaf walk that
/// `collect_leaf_order` replaced.
fn collect_leaf_order_recursive(tree: &FlatTree, idx: usize, out: &mut Vec<usize>) {
    let n = &tree.nodes[idx];
    if n.left_child.is_none() && n.right_child.is_none() {
        out.push(idx);
        return;
    }
    if let Some(l) = n.left_child {
        collect_leaf_order_recursive(tree, l, out);
    }
    if let Some(r) = n.right_child {
        collect_leaf_order_recursive(tree, r, out);
    }
}

#[test]
fn test_leaf_order_matches_recursive_left_to_right_walk() {
    for seed in 0..200u64 {
        let mut rng = Lcg::new(seed);
        let n_leaves = 1 + rng.below(25);
        let tree = random_tree(&mut rng, n_leaves);

        let mut expected = Vec::new();
        collect_leaf_order_recursive(&tree, tree.root, &mut expected);
        assert_eq!(
            collect_leaf_order(&tree),
            expected,
            "post-order leaf filter must reproduce the recursive tip order (seed {seed})"
        );
    }
}

/// Exercises the `the_path` keying: species `C` receives a transfer and then
/// donates one, so the extended graph stacks `(-k0) -> (+k1) -> C` and the
/// upward walk from `C` produces a negative (recipient-side) `up` value.
///
/// Both `the_path` keying policies (raw, and the previous `abs()`) produce
/// this same output — see the comment on `collect_damien_rows_for_tip` for
/// why they cannot differ. The test exists to pin the behaviour of the code
/// path where negative ids flow through `the_path`.
#[test]
fn test_damien_style_species_receives_then_donates_transfer() {
    let complete = make_tree("(((A:1,B:1)AB:1,(C:1,D:1)CD:1)ABCD:1,(E:1,F:1)EF:1)root:0;");
    let idx = |name: &str| complete.find_node_index(name).unwrap();

    let events = vec![
        // C receives from A...
        DTLEvent::Transfer {
            time: 1.0,
            gene_id: 0,
            species_id: idx("A"),
            from_species: idx("A"),
            to_species: idx("C"),
            donor_child: 0,
            recipient_child: 0,
            vertical_recipient_parent: None,
        },
        // ...and then donates to E.
        DTLEvent::Transfer {
            time: 2.0,
            gene_id: 1,
            species_id: idx("C"),
            from_species: idx("C"),
            to_species: idx("E"),
            donor_child: 0,
            recipient_child: 0,
            vertical_recipient_parent: None,
        },
    ];

    // D and F are ghosts, so the walk from E runs through extinct nodes and
    // consults `the_path`.
    let sampled: Vec<String> = vec!["A".into(), "B".into(), "C".into(), "E".into()];
    let induced = induced_transfers_with_algorithm(
        &complete,
        &sampled,
        &events,
        InducedTransferAlgorithm::DamienStyle,
        false,
    )
    .unwrap();

    let rows: Vec<(f64, String, String)> = induced
        .iter()
        .map(|t| {
            (
                t.time,
                complete.nodes[t.from_species_complete].name.clone(),
                complete.nodes[t.to_species_complete].name.clone(),
            )
        })
        .collect();
    assert_eq!(
        rows,
        vec![
            (1.0, "A".to_string(), "C".to_string()),
            (2.0, "C".to_string(), "E".to_string()),
        ]
    );
}

#[test]
fn test_damien_style_matches_expected_fixture() {
    let base = "testdata/induced_tr";
    assert!(
        Path::new(base).exists(),
        "missing fixture directory: {base}"
    );

    let complete_newick = fs::read_to_string(format!("{}/complete_tree.nwk", base)).unwrap();
    let sampled_newick = fs::read_to_string(format!("{}/sampled_tree.nwk", base)).unwrap();
    let events_tsv = fs::read_to_string(format!("{}/complete_events.tsv", base)).unwrap();
    let expected_tsv = fs::read_to_string(format!("{}/expected_induced.tsv", base)).unwrap();

    let complete = parse_newick(complete_newick.trim()).unwrap();

    let sampled = parse_newick(sampled_newick.trim()).unwrap();
    let sampled_names_set: HashSet<String> = sampled
        .nodes
        .iter()
        .filter(|n| n.left_child.is_none() && n.right_child.is_none())
        .map(|n| {
            n.name
                .split('_')
                .next()
                .unwrap_or(n.name.as_str())
                .to_string()
        })
        .collect();
    let mut sampled_names: Vec<String> = sampled_names_set.into_iter().collect();
    sampled_names.sort();

    let mut events: Vec<DTLEvent> = Vec::new();
    for (i, line) in events_tsv.lines().enumerate() {
        if i == 0 || line.trim().is_empty() {
            continue;
        }
        let mut cols = line.split('\t');
        let time_s = cols.next().unwrap();
        let event_type = cols.next().unwrap();
        let nodes_s = cols.next().unwrap();
        if event_type != "T" {
            continue;
        }
        let p: Vec<&str> = nodes_s.split(';').collect();
        let from_species_name = p[0];
        let gene_id: usize = p[1].parse().unwrap();
        let to_species_name = p[4];
        let time: f64 = time_s.parse().unwrap();

        let from_species = complete.find_node_index(from_species_name).unwrap();
        let to_species = complete.find_node_index(to_species_name).unwrap();

        events.push(DTLEvent::Transfer {
            time,
            gene_id,
            species_id: from_species,
            from_species,
            to_species,
            donor_child: 0,
            recipient_child: 0,
            vertical_recipient_parent: None,
        });
    }

    let induced = induced_transfers_with_algorithm(
        &complete,
        &sampled_names,
        &events,
        InducedTransferAlgorithm::DamienStyle,
        false,
    )
    .unwrap();

    let observed: Vec<(String, String)> = induced
        .iter()
        .map(|t| {
            (
                complete.nodes[t.from_species_complete].name.clone(),
                complete.nodes[t.to_species_complete].name.clone(),
            )
        })
        .collect();

    let expected: Vec<(String, String)> = expected_tsv
        .lines()
        .skip(1)
        .filter(|l| !l.trim().is_empty())
        .map(|l| {
            let mut c = l.split('\t');
            (c.next().unwrap().to_string(), c.next().unwrap().to_string())
        })
        .collect();

    assert_eq!(
        observed, expected,
        "Damien-style induced transfers should match expected_induced.tsv exactly"
    );

    let reduced = induced_transfers_with_algorithm(
        &complete,
        &sampled_names,
        &events,
        InducedTransferAlgorithm::DamienStyle,
        true,
    )
    .unwrap();
    assert_eq!(
        reduced.len(),
        0,
        "With remove_undetectable=true this compact fixture should yield no detectable transfers"
    );
}
