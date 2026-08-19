//! Tests for the `induced_tr` algorithm and its gene-tree helpers.
//!
//! `test_induced_donor_grafting_diagram_commutes_on_simulated_dtl_histories` is
//! the load-bearing one: it checks that computing the induced donor and then
//! reducing to the sampled leaves gives the same topology as reducing first and
//! then grafting — the diagram the algorithm is derived from.

use super::support::{
    canonical_topology_for_induced_leaves, canonical_topology_with_graft, make_tree, random_tree,
    Lcg,
};
use crate::bd::simulate_bd_tree_bwd;
use crate::dtl::{simulate_dtl, DTLConfig, DTLEvent};
use crate::error::RustreeError;
use crate::induced_transfers::event::{
    transfer_events_from_dtl, validate_gene_transfer_event, RawTransferEvent,
};
use crate::induced_transfers::induced_tr::{
    descendant_sampled_gene_leaves, reduced_gene_topology, sampled_gene_leaves,
};
use crate::induced_transfers::{
    induced_transfers_with_algorithm_from_rec_tree, InducedTransferAlgorithm,
};
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use crate::sampling::{extract_induced_subtree, find_extant_leaf_indices};
use rand::rngs::StdRng;
use rand::SeedableRng;
use std::collections::HashSet;
use std::sync::Arc;

fn diagram_commutes_for_transfer(
    rec_tree: &RecTree,
    sampled_names: &[String],
    transfer: &RawTransferEvent,
) -> Result<Option<(String, String)>, RustreeError> {
    validate_gene_transfer_event(rec_tree, transfer)?;
    let sampled_gene_leaves = sampled_gene_leaves(rec_tree, sampled_names)?;
    let descendant_sets = descendant_sampled_gene_leaves(&rec_tree.gene_tree, &sampled_gene_leaves);
    let b_e = &descendant_sets[transfer.recipient_child];
    if b_e.is_empty() {
        return Ok(None);
    }
    let y_e: HashSet<usize> = sampled_gene_leaves.difference(b_e).copied().collect();
    if y_e.is_empty() {
        return Ok(None);
    }

    let mut a_e = transfer.gene_id;
    while descendant_sets[a_e].intersection(&y_e).next().is_none() {
        let Some(parent) = rec_tree.gene_tree.nodes[a_e].parent else {
            return Ok(None);
        };
        a_e = parent;
    }

    let right_path =
        canonical_topology_for_induced_leaves(&rec_tree.gene_tree, &sampled_gene_leaves)
            .ok_or_else(|| RustreeError::Tree("empty sampled full gene tree".to_string()))?;
    let transferred_subtree = canonical_topology_for_induced_leaves(&rec_tree.gene_tree, b_e)
        .ok_or_else(|| RustreeError::Tree("empty transferred subtree".to_string()))?;

    let (base_y_tree, old_to_new) = extract_induced_subtree(&rec_tree.gene_tree, &y_e)?
        .ok_or_else(|| RustreeError::Tree("empty Y_e gene tree".to_string()))?;
    let mut y_a_iter = descendant_sets[a_e].intersection(&y_e).map(|leaf| {
        old_to_new[*leaf].ok_or_else(|| {
            RustreeError::Tree(format!("sampled gene leaf {} collapsed out of G|Y_e", leaf))
        })
    });
    let mut induced_donor = y_a_iter
        .next()
        .ok_or_else(|| RustreeError::Tree("empty Y_e(a_e) set".to_string()))??;
    for mapped_leaf in y_a_iter {
        induced_donor = base_y_tree.find_lca(induced_donor, mapped_leaf?)?;
    }
    let bottom_path = canonical_topology_with_graft(
        &base_y_tree,
        base_y_tree.root,
        induced_donor,
        &transferred_subtree,
    );

    Ok(Some((right_path, bottom_path)))
}

fn sampled_species_names_for_test(
    tree: &FlatTree,
    tree_idx: usize,
) -> (HashSet<usize>, Vec<String>) {
    let mut all_leaves: Vec<usize> = find_extant_leaf_indices(tree).into_iter().collect();
    all_leaves.sort_unstable();
    let stride = 2 + (tree_idx % 3);
    let mut keep_indices: HashSet<usize> = all_leaves
        .iter()
        .enumerate()
        .filter(|(pos, _)| {
            (pos + tree_idx).is_multiple_of(stride) || (pos + 2 * tree_idx).is_multiple_of(5)
        })
        .map(|(_, leaf)| *leaf)
        .collect();

    for leaf in &all_leaves {
        if keep_indices.len() >= 2 {
            break;
        }
        keep_indices.insert(*leaf);
    }
    if keep_indices.len() == all_leaves.len() {
        if let Some(last) = all_leaves.last() {
            keep_indices.remove(last);
        }
    }

    let mut sampled_names: Vec<String> = keep_indices
        .iter()
        .map(|idx| tree.nodes[*idx].name.clone())
        .collect();
    sampled_names.sort();

    (keep_indices, sampled_names)
}

/// Reference implementation: the recursive post-order that
/// `descendant_sampled_gene_leaves` replaced.
fn descendant_sampled_gene_leaves_recursive(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
) -> Vec<HashSet<usize>> {
    fn fill(
        tree: &FlatTree,
        idx: usize,
        sampled_gene_leaves: &HashSet<usize>,
        out: &mut [HashSet<usize>],
    ) {
        if sampled_gene_leaves.contains(&idx) {
            out[idx].insert(idx);
        }
        if let Some(left) = tree.nodes[idx].left_child {
            fill(tree, left, sampled_gene_leaves, out);
            let child = out[left].clone();
            out[idx].extend(child);
        }
        if let Some(right) = tree.nodes[idx].right_child {
            fill(tree, right, sampled_gene_leaves, out);
            let child = out[right].clone();
            out[idx].extend(child);
        }
    }

    let mut out = vec![HashSet::new(); gene_tree.nodes.len()];
    fill(gene_tree, gene_tree.root, sampled_gene_leaves, &mut out);
    out
}

#[test]
fn test_descendant_sampled_gene_leaves_matches_recursive_reference() {
    for seed in 0..200u64 {
        let mut rng = Lcg::new(seed);
        let n_leaves = 1 + rng.below(25);
        let tree = random_tree(&mut rng, n_leaves);

        let mut sampled: HashSet<usize> = HashSet::new();
        for idx in 0..tree.nodes.len() {
            let is_leaf =
                tree.nodes[idx].left_child.is_none() && tree.nodes[idx].right_child.is_none();
            if is_leaf && rng.below(3) != 0 {
                sampled.insert(idx);
            }
        }

        assert_eq!(
            descendant_sampled_gene_leaves(&tree, &sampled),
            descendant_sampled_gene_leaves_recursive(&tree, &sampled),
            "iterative descendant sets must equal the recursive ones (seed {seed})"
        );
    }
}

/// Reference implementation: the recursive reduction that
/// `reduced_gene_topology` replaced.
fn reduced_gene_topology_recursive(
    gene_tree: &FlatTree,
    sampled_gene_leaves: &HashSet<usize>,
    transfer_parent: usize,
    transferred_child: usize,
    counterfactual_parent: Option<usize>,
) -> Result<Option<String>, RustreeError> {
    fn visit(
        tree: &FlatTree,
        idx: usize,
        sampled_gene_leaves: &HashSet<usize>,
        transfer_parent: usize,
        transferred_child: usize,
        counterfactual_parent: Option<usize>,
        seen: &mut HashSet<usize>,
    ) -> Result<Option<String>, RustreeError> {
        if !seen.insert(idx) {
            return Err(RustreeError::Tree(format!(
                "cycle while reducing counterfactual gene topology at node {}",
                idx
            )));
        }
        if sampled_gene_leaves.contains(&idx) {
            seen.remove(&idx);
            return Ok(Some(tree.nodes[idx].name.clone()));
        }

        let mut children = Vec::new();
        if let Some(left) = tree.nodes[idx].left_child {
            children.push(left);
        }
        if let Some(right) = tree.nodes[idx].right_child {
            children.push(right);
        }
        if counterfactual_parent.is_some() && idx == transfer_parent {
            children.retain(|&child| child != transferred_child);
        }
        if counterfactual_parent == Some(idx) && !children.contains(&transferred_child) {
            children.push(transferred_child);
        }

        let mut parts = Vec::new();
        for child in children {
            if let Some(part) = visit(
                tree,
                child,
                sampled_gene_leaves,
                transfer_parent,
                transferred_child,
                counterfactual_parent,
                seen,
            )? {
                parts.push(part);
            }
        }

        seen.remove(&idx);
        match parts.len() {
            0 => Ok(None),
            1 => Ok(parts.pop()),
            _ => {
                parts.sort();
                Ok(Some(format!("({})", parts.join(","))))
            }
        }
    }

    visit(
        gene_tree,
        gene_tree.root,
        sampled_gene_leaves,
        transfer_parent,
        transferred_child,
        counterfactual_parent,
        &mut HashSet::new(),
    )
}

#[test]
fn test_reduced_gene_topology_matches_recursive_reference() {
    let mut compared = 0usize;
    for seed in 0..150u64 {
        let mut rng = Lcg::new(seed);
        let n_leaves = 2 + rng.below(15);
        let tree = random_tree(&mut rng, n_leaves);

        let mut sampled: HashSet<usize> = HashSet::new();
        for idx in 0..tree.nodes.len() {
            let is_leaf =
                tree.nodes[idx].left_child.is_none() && tree.nodes[idx].right_child.is_none();
            if is_leaf && rng.below(3) != 0 {
                sampled.insert(idx);
            }
        }

        // Pick a real (parent, child) pair as the transfer, and try every
        // node in the tree as the counterfactual re-attachment point.
        let transferred_child = 1 + rng.below(tree.nodes.len() - 1);
        let transfer_parent = tree.nodes[transferred_child].parent.unwrap();

        for counterfactual_parent in std::iter::once(None)
            .chain((0..tree.nodes.len()).map(Some))
            .take(8)
        {
            let expected = reduced_gene_topology_recursive(
                &tree,
                &sampled,
                transfer_parent,
                transferred_child,
                counterfactual_parent,
            );
            let actual = reduced_gene_topology(
                &tree,
                &sampled,
                transfer_parent,
                transferred_child,
                counterfactual_parent,
            );
            match (expected, actual) {
                (Ok(e), Ok(a)) => assert_eq!(e, a, "seed {seed}"),
                (Err(_), Err(_)) => {}
                (e, a) => panic!("mismatch on seed {seed}: {e:?} vs {a:?}"),
            }
            compared += 1;
        }
    }
    assert!(compared > 500, "expected a large comparison corpus");
}

#[test]
fn test_induced_donor_grafting_diagram_commutes_on_simulated_dtl_histories() {
    let mut rng = StdRng::seed_from_u64(17);
    let species_configs = [
        (5usize, 10.0, 0.0),
        (6usize, 10.0, 0.0),
        (7usize, 10.0, 0.1),
        (8usize, 10.0, 0.1),
        (9usize, 10.0, 0.2),
    ];
    let mut checked_transfers = 0usize;
    let mut histories_with_eligible_transfer = 0usize;

    for (tree_idx, (n_species, birth_rate, death_rate)) in
        species_configs.iter().copied().enumerate()
    {
        let (mut complete_tree, _) =
            simulate_bd_tree_bwd(n_species, birth_rate, death_rate, &mut rng).unwrap();
        complete_tree.nodes[complete_tree.root].length = 0.0;
        complete_tree.assign_depths();
        let extant_leaf_indices = find_extant_leaf_indices(&complete_tree);
        assert_eq!(
            extant_leaf_indices.len(),
            n_species,
            "BD simulation should produce the requested extant species count"
        );

        let (keep_indices, sampled_names) =
            sampled_species_names_for_test(&complete_tree, tree_idx);
        let (sampled_species_tree, old_to_new) =
            extract_induced_subtree(&complete_tree, &keep_indices)
                .unwrap()
                .unwrap();
        assert!(
            sampled_species_tree.nodes.len() >= keep_indices.len(),
            "sampled species tree should contain at least the sampled leaves"
        );
        assert!(
            keep_indices.iter().all(|idx| old_to_new[*idx].is_some()),
            "all sampled species leaves should survive induced-subtree extraction"
        );

        let (rec_trees, event_lists) = simulate_dtl(
            &complete_tree,
            &DTLConfig::per_gene(0.0, 1.0, 0.0).unwrap(),
            40,
            true,
            &mut rng,
        )
        .unwrap()
        .collect_all()
        .unwrap();

        for (history_idx, (mut rec_tree, events)) in
            rec_trees.into_iter().zip(event_lists).enumerate()
        {
            rec_tree.dtl_events = Some(events.clone());
            let transfers = transfer_events_from_dtl(&events, complete_tree.nodes.len()).unwrap();
            let mut history_checked = false;

            for transfer in transfers {
                let Some((right_path, bottom_path)) =
                    diagram_commutes_for_transfer(&rec_tree, &sampled_names, &transfer).unwrap()
                else {
                    continue;
                };
                assert_eq!(
                    right_path,
                    bottom_path,
                    "commuting diagram failed for species_tree={} history={} transfer gene_id={} time={} sampled_species={:?}",
                    tree_idx,
                    history_idx,
                    transfer.gene_id,
                    transfer.time,
                    sampled_names
                );
                checked_transfers += 1;
                history_checked = true;
            }

            if history_checked {
                histories_with_eligible_transfer += 1;
            }
        }
    }

    assert!(
        checked_transfers >= 20,
        "expected many eligible simulated transfers, checked only {}",
        checked_transfers
    );
    assert!(
        histories_with_eligible_transfer >= 10,
        "expected many simulated histories with eligible transfers, found only {}",
        histories_with_eligible_transfer
    );
}

#[test]
fn test_induced_tr_uses_sampled_gene_history_not_species_projection() {
    let complete_tree = make_tree("((A:1,B:1)AB:1,C:2)root:0;");
    let species_a = complete_tree.find_node_index("A").unwrap();
    let species_b = complete_tree.find_node_index("B").unwrap();
    let species_c = complete_tree.find_node_index("C").unwrap();
    let species_ab = complete_tree.find_node_index("AB").unwrap();

    let gene_tree = FlatTree {
        nodes: vec![
            FlatNode {
                name: "root_gene".into(),
                left_child: Some(1),
                right_child: Some(2),
                parent: None,
                depth: Some(0.0),
                length: 0.0,
                bd_event: None,
            },
            FlatNode {
                name: "A_gene".into(),
                left_child: None,
                right_child: None,
                parent: Some(0),
                depth: Some(1.0),
                length: 1.0,
                bd_event: None,
            },
            FlatNode {
                name: "transfer_gene".into(),
                left_child: Some(3),
                right_child: Some(4),
                parent: Some(0),
                depth: Some(0.5),
                length: 0.5,
                bd_event: None,
            },
            FlatNode {
                name: "B_lost".into(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: Some(1.0),
                length: 0.5,
                bd_event: None,
            },
            FlatNode {
                name: "C_gene".into(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: Some(1.0),
                length: 0.5,
                bd_event: None,
            },
        ],
        root: 0,
    };
    let node_mapping = vec![
        Some(species_ab),
        Some(species_a),
        Some(species_b),
        Some(species_b),
        Some(species_c),
    ];
    let event_mapping = vec![
        Event::Duplication,
        Event::Leaf,
        Event::Transfer,
        Event::Loss,
        Event::Leaf,
    ];
    let events = vec![DTLEvent::Transfer {
        time: 0.5,
        gene_id: 2,
        species_id: species_b,
        from_species: species_b,
        to_species: species_c,
        donor_child: 3,
        recipient_child: 4,
        vertical_recipient_parent: None,
    }];
    let rec_tree = RecTree::with_dtl_events(
        Arc::new(complete_tree.clone()),
        gene_tree,
        node_mapping,
        event_mapping,
        events,
    );
    let sampled_names: Vec<String> = vec!["A".into(), "B".into(), "C".into()];

    let projection = induced_transfers_with_algorithm_from_rec_tree(
        &rec_tree,
        &sampled_names,
        InducedTransferAlgorithm::Projection,
        false,
    )
    .unwrap();
    assert_eq!(projection[0].from_species_complete, species_b);

    let induced = induced_transfers_with_algorithm_from_rec_tree(
        &rec_tree,
        &sampled_names,
        InducedTransferAlgorithm::InducedTr,
        true,
    )
    .unwrap();
    assert_eq!(
        induced.len(),
        1,
        "additive transfers have undefined counterfactual visibility and should be kept"
    );

    let induced = induced_transfers_with_algorithm_from_rec_tree(
        &rec_tree,
        &sampled_names,
        InducedTransferAlgorithm::InducedTr,
        false,
    )
    .unwrap();
    assert_eq!(induced.len(), 1);
    assert_eq!(induced[0].from_species_complete, species_a);
    assert_eq!(induced[0].to_species_complete, species_c);
}

#[test]
fn test_induced_tr_replacement_visibility_discards_unchanged_topology() {
    let complete_tree = make_tree("((A:1,B:1)AB:1,C:2)root:0;");
    let species_a = complete_tree.find_node_index("A").unwrap();
    let species_b = complete_tree.find_node_index("B").unwrap();
    let species_c = complete_tree.find_node_index("C").unwrap();
    let species_ab = complete_tree.find_node_index("AB").unwrap();

    let gene_tree = FlatTree {
        nodes: vec![
            FlatNode {
                name: "root_gene".into(),
                left_child: Some(1),
                right_child: Some(2),
                parent: None,
                depth: Some(0.0),
                length: 0.0,
                bd_event: None,
            },
            FlatNode {
                name: "recipient_parent".into(),
                left_child: Some(3),
                right_child: None,
                parent: Some(0),
                depth: Some(0.2),
                length: 0.2,
                bd_event: None,
            },
            FlatNode {
                name: "transfer_gene".into(),
                left_child: Some(4),
                right_child: Some(5),
                parent: Some(0),
                depth: Some(0.5),
                length: 0.5,
                bd_event: None,
            },
            FlatNode {
                name: "A_gene".into(),
                left_child: None,
                right_child: None,
                parent: Some(1),
                depth: Some(1.0),
                length: 0.8,
                bd_event: None,
            },
            FlatNode {
                name: "B_lost".into(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: Some(1.0),
                length: 0.5,
                bd_event: None,
            },
            FlatNode {
                name: "C_gene".into(),
                left_child: None,
                right_child: None,
                parent: Some(2),
                depth: Some(1.0),
                length: 0.5,
                bd_event: None,
            },
        ],
        root: 0,
    };
    let node_mapping = vec![
        Some(species_ab),
        Some(species_a),
        Some(species_b),
        Some(species_a),
        Some(species_b),
        Some(species_c),
    ];
    let event_mapping = vec![
        Event::Duplication,
        Event::Loss,
        Event::Transfer,
        Event::Leaf,
        Event::Loss,
        Event::Leaf,
    ];
    let events = vec![DTLEvent::Transfer {
        time: 0.5,
        gene_id: 2,
        species_id: species_b,
        from_species: species_b,
        to_species: species_c,
        donor_child: 4,
        recipient_child: 5,
        vertical_recipient_parent: Some(1),
    }];
    let rec_tree = RecTree::with_dtl_events(
        Arc::new(complete_tree),
        gene_tree,
        node_mapping,
        event_mapping,
        events,
    );
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];

    let kept = induced_transfers_with_algorithm_from_rec_tree(
        &rec_tree,
        &sampled_names,
        InducedTransferAlgorithm::InducedTr,
        false,
    )
    .unwrap();
    assert_eq!(kept.len(), 1);

    let filtered = induced_transfers_with_algorithm_from_rec_tree(
        &rec_tree,
        &sampled_names,
        InducedTransferAlgorithm::InducedTr,
        true,
    )
    .unwrap();
    assert_eq!(
        filtered.len(),
        0,
        "replacement transfers with unchanged counterfactual topology should be discarded"
    );
}
