//! Unit tests for the induced-transfer algorithms.
//!
//! Kept as a child module rather than an integration test under tests/ because
//! they exercise internals that are not part of the public API:
//! compute_projection, sampled_gene_leaves, descendant_sampled_gene_leaves,
//! transfer_events_from_dtl and validate_gene_transfer_event. Moving them here
//! halves the length of induced_transfers.rs without widening its visibility.

use super::*;
use crate::bd::simulate_bd_tree_bwd;
use crate::dtl::{simulate_dtl_batch, DTLEvent};
use crate::newick::parse_newick;
use crate::node::FlatNode;
use crate::sampling::{
    extract_induced_subtree, extract_induced_subtree_by_names, find_extant_leaf_indices,
};
use rand::rngs::StdRng;
use rand::SeedableRng;
use std::collections::HashSet;
use std::fs;
use std::path::Path;
use std::sync::Arc;

fn make_tree(newick: &str) -> FlatTree {
    let mut nodes = parse_newick(newick).unwrap();
    let mut tree = nodes.pop().unwrap().to_flat_tree();
    tree.assign_depths();
    tree
}

fn canonical_topology(tree: &FlatTree, idx: usize) -> String {
    let mut parts = Vec::new();
    if let Some(left) = tree.nodes[idx].left_child {
        parts.push(canonical_topology(tree, left));
    }
    if let Some(right) = tree.nodes[idx].right_child {
        parts.push(canonical_topology(tree, right));
    }

    match parts.len() {
        0 => tree.nodes[idx].name.clone(),
        1 => parts.pop().unwrap(),
        _ => {
            parts.sort();
            format!("({})", parts.join(","))
        }
    }
}

fn canonical_topology_for_induced_leaves(
    tree: &FlatTree,
    leaves: &HashSet<usize>,
) -> Option<String> {
    let (induced, _) = extract_induced_subtree(tree, leaves)?;
    Some(canonical_topology(&induced, induced.root))
}

fn canonical_topology_with_graft(
    tree: &FlatTree,
    idx: usize,
    graft_at: usize,
    graft_subtree: &str,
) -> String {
    if idx == graft_at {
        let base = canonical_topology(tree, idx);
        let mut parts = [base, graft_subtree.to_string()];
        parts.sort();
        return format!("({})", parts.join(","));
    }

    let mut parts = Vec::new();
    if let Some(left) = tree.nodes[idx].left_child {
        parts.push(canonical_topology_with_graft(
            tree,
            left,
            graft_at,
            graft_subtree,
        ));
    }
    if let Some(right) = tree.nodes[idx].right_child {
        parts.push(canonical_topology_with_graft(
            tree,
            right,
            graft_at,
            graft_subtree,
        ));
    }

    match parts.len() {
        0 => tree.nodes[idx].name.clone(),
        1 => parts.pop().unwrap(),
        _ => {
            parts.sort();
            format!("({})", parts.join(","))
        }
    }
}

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

    let (base_y_tree, old_to_new) = extract_induced_subtree(&rec_tree.gene_tree, &y_e)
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
        induced_donor = base_y_tree
            .find_lca(induced_donor, mapped_leaf?)
            .map_err(RustreeError::Tree)?;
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

#[test]
fn test_projection_balanced_tree() {
    // Tree: ((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;
    // Sample: {A, C}
    // Expected projections:
    //   A → A (Keep), B → A (sibling), C → C (Keep), D → C (sibling)
    //   AB → A (HasDescendant, left child A is Keep)
    //   CD → C (HasDescendant, left child C is Keep)
    //   root → root (Keep, both subtrees have kept descendants)
    let tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];

    let keep_indices = find_leaf_indices_by_names(&tree, &sampled_names);
    let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
    mark_nodes_postorder(&tree, tree.root, &keep_indices, &mut marks);

    let projection = compute_projection(&tree, &marks);

    // Get node indices by name
    let idx = |name: &str| tree.find_node_index(name).unwrap();

    // Keep nodes project to themselves
    assert_eq!(projection[idx("A")], Some(idx("A")));
    assert_eq!(projection[idx("C")], Some(idx("C")));
    assert_eq!(projection[idx("root")], Some(idx("root")));

    // B projects to its sibling A
    assert_eq!(projection[idx("B")], Some(idx("A")));
    // D projects to its sibling C
    assert_eq!(projection[idx("D")], Some(idx("C")));

    // AB (HasDescendant) projects down to A
    assert_eq!(projection[idx("AB")], Some(idx("A")));
    // CD (HasDescendant) projects down to C
    assert_eq!(projection[idx("CD")], Some(idx("C")));
}

#[test]
fn test_projection_one_subtree_sampled() {
    // Tree: ((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;
    // Sample: {A, B} — only left subtree
    // root is HasDescendant, CD subtree is all Discard
    let tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "B".into()];

    let keep_indices = find_leaf_indices_by_names(&tree, &sampled_names);
    let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
    mark_nodes_postorder(&tree, tree.root, &keep_indices, &mut marks);

    let projection = compute_projection(&tree, &marks);

    let idx = |name: &str| tree.find_node_index(name).unwrap();

    // AB is Keep (MRCA of A, B)
    assert_eq!(projection[idx("AB")], Some(idx("AB")));
    assert_eq!(projection[idx("A")], Some(idx("A")));
    assert_eq!(projection[idx("B")], Some(idx("B")));

    // root is HasDescendant → projects down to AB
    assert_eq!(projection[idx("root")], Some(idx("AB")));

    // CD is Discard → sibling AB has kept descendants → projects to AB
    assert_eq!(projection[idx("CD")], Some(idx("AB")));

    // C is Discard → sibling D is Discard → go up to CD (Discard) →
    // sibling of CD is AB → projects to AB
    assert_eq!(projection[idx("C")], Some(idx("AB")));
    assert_eq!(projection[idx("D")], Some(idx("AB")));
}

/// Swap the left/right child slots of every node, producing a topologically
/// identical tree with child slots relabelled. Node indices and names are
/// unchanged, so the projection (an index->index map) is identical across the
/// swap iff `project_node` is independent of child order.
fn swap_all_children(tree: &mut FlatTree) {
    for node in tree.nodes.iter_mut() {
        std::mem::swap(&mut node.left_child, &mut node.right_child);
    }
}

fn projection_for_sample(tree: &FlatTree, sampled_names: &[String]) -> Vec<Option<usize>> {
    let keep_indices = find_leaf_indices_by_names(tree, sampled_names);
    let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
    mark_nodes_postorder(tree, tree.root, &keep_indices, &mut marks);
    compute_projection(tree, &marks)
}

/// The projection map `pi` is single-valued and order-invariant. rustree trees
/// are strictly binary (the Newick parser rejects non-binary input), so a
/// `HasDescendant` node has exactly one non-`Discard` child and a `Discard` node
/// a unique non-`Discard` sibling-or-ancestor: there is no tie to break. This
/// property test proves, on simulated ghost-containing trees, that the projection
/// is (a) invariant to child-slot order (full swap and random per-node swaps),
/// (b) the identity on `Keep` nodes, and (c) total whenever the sample is
/// non-empty.
#[test]
fn test_projection_is_order_invariant_and_well_defined() {
    use rand::Rng;
    let mut rng = StdRng::seed_from_u64(2027);
    let configs = [
        (5usize, 10.0, 0.0),
        (7usize, 10.0, 0.1),
        (9usize, 10.0, 0.2),
        (12usize, 10.0, 0.3),
    ];
    let mut checked = 0usize;
    for (n_species, birth, death) in configs.iter().copied() {
        for _rep in 0..8 {
            let (mut tree, _) = simulate_bd_tree_bwd(n_species, birth, death, &mut rng).unwrap();
            tree.nodes[tree.root].length = 0.0;
            tree.assign_depths();

            let extant = find_extant_leaf_indices(&tree);
            let mut sampled_names: Vec<String> = extant
                .iter()
                .enumerate()
                .filter(|(i, _)| i % 2 == 0)
                .map(|(_, &idx)| tree.nodes[idx].name.clone())
                .collect();
            if sampled_names.len() < 2 {
                sampled_names = extant
                    .iter()
                    .take(2)
                    .map(|&i| tree.nodes[i].name.clone())
                    .collect();
            }
            if sampled_names.len() < 2 {
                continue;
            }

            let base = projection_for_sample(&tree, &sampled_names);

            // (b) identity on Keep nodes; (c) totality under a non-empty sample.
            let keep_indices = find_leaf_indices_by_names(&tree, &sampled_names);
            let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
            mark_nodes_postorder(&tree, tree.root, &keep_indices, &mut marks);
            for (i, m) in marks.iter().enumerate() {
                if *m == NodeMark::Keep {
                    assert_eq!(base[i], Some(i), "Keep node {i} must project to itself");
                }
                assert!(
                    base[i].is_some(),
                    "non-empty sample => every node must project (totality); node {i} did not"
                );
            }

            // (a) order-invariance under a full child swap.
            let mut swapped = tree.clone();
            swap_all_children(&mut swapped);
            assert_eq!(
                base,
                projection_for_sample(&swapped, &sampled_names),
                "projection changed under a full child-slot swap"
            );

            // (a') order-invariance under random per-node swaps.
            for _ in 0..4 {
                let mut perm = tree.clone();
                for node in perm.nodes.iter_mut() {
                    if rng.gen::<bool>() {
                        std::mem::swap(&mut node.left_child, &mut node.right_child);
                    }
                }
                assert_eq!(
                    base,
                    projection_for_sample(&perm, &sampled_names),
                    "projection changed under a random child-slot swap"
                );
            }
            checked += 1;
        }
    }
    assert!(checked >= 20, "expected many checked trees, got {checked}");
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
            extract_induced_subtree(&complete_tree, &keep_indices).unwrap();
        assert!(
            sampled_species_tree.nodes.len() >= keep_indices.len(),
            "sampled species tree should contain at least the sampled leaves"
        );
        assert!(
            keep_indices.iter().all(|idx| old_to_new[*idx].is_some()),
            "all sampled species leaves should survive induced-subtree extraction"
        );

        let (rec_trees, event_lists) = simulate_dtl_batch(
            &complete_tree,
            complete_tree.root,
            0.0,
            1.0,
            0.0,
            None,
            None,
            40,
            true,
            &mut rng,
        )
        .unwrap();

        for (history_idx, (mut rec_tree, events)) in rec_trees
            .into_iter()
            .zip(event_lists.into_iter())
            .enumerate()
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
fn test_induced_transfers_basic() {
    let complete_tree = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];

    let idx = |name: &str| complete_tree.find_node_index(name).unwrap();

    // A transfer from B (complete) to D (complete)
    let events = vec![DTLEvent::Transfer {
        time: 0.5,
        gene_id: 0,
        species_id: idx("B"),
        from_species: idx("B"),
        to_species: idx("D"),
        donor_child: 1,
        recipient_child: 2,
        vertical_recipient_parent: None,
    }];

    let induced = induced_transfers(&complete_tree, &sampled_names, &events).unwrap();
    assert_eq!(induced.len(), 1);

    let t = &induced[0];
    assert_eq!(t.from_species_complete, idx("B"));
    assert_eq!(t.to_species_complete, idx("D"));

    // B projects to A in the complete tree, then A maps to sampled tree
    let sampled_tree = extract_induced_subtree_by_names(&complete_tree, &sampled_names)
        .unwrap()
        .0;
    let sampled_a = sampled_tree.find_node_index("A").unwrap();
    let sampled_c = sampled_tree.find_node_index("C").unwrap();
    assert_eq!(t.from_species_sampled, Some(sampled_a));
    assert_eq!(t.to_species_sampled, Some(sampled_c));
}

#[test]
fn test_ghost_lengths_balanced() {
    // Tree: ((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;
    // Sample: {A, C}
    //
    // Non-Keep nodes and their projections:
    //   B  (length 1) → projects to A
    //   D  (length 1) → projects to C
    //   AB (length 1) → projects to A
    //   CD (length 1) → projects to C
    //
    // Ghost lengths: A = 1 + 1 = 2, C = 1 + 1 = 2, root = 0
    let complete = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];

    let (sampled, ghost) = ghost_lengths(&complete, &sampled_names).unwrap();

    let sampled_a = sampled.find_node_index("A").unwrap();
    let sampled_c = sampled.find_node_index("C").unwrap();

    assert!(
        (ghost[sampled_a] - 2.0).abs() < 1e-10,
        "Ghost length of A should be 2.0, got {}",
        ghost[sampled_a]
    );
    assert!(
        (ghost[sampled_c] - 2.0).abs() < 1e-10,
        "Ghost length of C should be 2.0, got {}",
        ghost[sampled_c]
    );
}

#[test]
fn test_ghost_lengths_one_subtree() {
    // Tree: ((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;
    // Sample: {A, B} — only left subtree
    //
    // Non-Keep nodes: root (length 0), CD (length 1), C (length 1), D (length 1)
    // All project to AB.
    // Ghost length of AB = 0 + 1 + 1 + 1 = 3
    let complete = make_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "B".into()];

    let (sampled, ghost) = ghost_lengths(&complete, &sampled_names).unwrap();

    let sampled_ab = sampled.find_node_index("AB").unwrap();
    let sampled_a = sampled.find_node_index("A").unwrap();
    let sampled_b = sampled.find_node_index("B").unwrap();

    assert!(
        (ghost[sampled_ab] - 3.0).abs() < 1e-10,
        "Ghost length of AB should be 3.0, got {}",
        ghost[sampled_ab]
    );
    assert!(
        (ghost[sampled_a]).abs() < 1e-10,
        "Ghost length of A should be 0.0"
    );
    assert!(
        (ghost[sampled_b]).abs() < 1e-10,
        "Ghost length of B should be 0.0"
    );
}

#[test]
fn test_induced_transfers_non_transfer_events_filtered() {
    let complete_tree = make_tree("((A:1,B:1)AB:1,C:2)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];

    let events = vec![
        DTLEvent::Duplication {
            time: 0.3,
            gene_id: 0,
            species_id: 0,
            child1: 1,
            child2: 2,
        },
        DTLEvent::Loss {
            time: 0.4,
            gene_id: 1,
            species_id: 0,
        },
        DTLEvent::Leaf {
            time: 1.0,
            gene_id: 2,
            species_id: 0,
        },
    ];

    let induced = induced_transfers(&complete_tree, &sampled_names, &events).unwrap();
    assert_eq!(
        induced.len(),
        0,
        "Non-transfer events should be filtered out"
    );
}

#[test]
fn test_induced_transfers_duplicate_internal_names_use_index_mapping() {
    let complete_tree = make_tree("((A:1,B:1)X:1,(C:1,D:1)X:1)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "B".into(), "C".into(), "D".into()];

    let complete_a = complete_tree.find_node_index("A").unwrap();
    let complete_c = complete_tree.find_node_index("C").unwrap();
    let left_x = complete_tree.nodes[complete_a].parent.unwrap();
    let right_x = complete_tree.nodes[complete_c].parent.unwrap();
    assert_ne!(left_x, right_x);
    assert_eq!(complete_tree.nodes[left_x].name, "X");
    assert_eq!(complete_tree.nodes[right_x].name, "X");

    let events = vec![DTLEvent::Transfer {
        time: 0.5,
        gene_id: 0,
        species_id: left_x,
        from_species: left_x,
        to_species: right_x,
        donor_child: 1,
        recipient_child: 2,
        vertical_recipient_parent: None,
    }];

    let induced = induced_transfers(&complete_tree, &sampled_names, &events).unwrap();
    assert_eq!(induced.len(), 1);

    let sampled_tree = extract_induced_subtree_by_names(&complete_tree, &sampled_names)
        .unwrap()
        .0;
    let sampled_a = sampled_tree.find_node_index("A").unwrap();
    let sampled_c = sampled_tree.find_node_index("C").unwrap();
    let sampled_left_x = sampled_tree.nodes[sampled_a].parent.unwrap();
    let sampled_right_x = sampled_tree.nodes[sampled_c].parent.unwrap();

    assert_ne!(sampled_left_x, sampled_right_x);
    assert_eq!(sampled_tree.nodes[sampled_left_x].name, "X");
    assert_eq!(sampled_tree.nodes[sampled_right_x].name, "X");
    assert_eq!(induced[0].from_species_sampled, Some(sampled_left_x));
    assert_eq!(induced[0].to_species_sampled, Some(sampled_right_x));
}

#[test]
fn test_induced_transfers_invalid_species_index_returns_error() {
    let complete_tree = make_tree("((A:1,B:1)AB:1,C:2)root:0;");
    let sampled_names: Vec<String> = vec!["A".into(), "C".into()];
    let invalid_idx = complete_tree.nodes.len();
    let to_species = complete_tree.find_node_index("C").unwrap();
    let events = vec![DTLEvent::Transfer {
        time: 0.5,
        gene_id: 0,
        species_id: invalid_idx,
        from_species: invalid_idx,
        to_species,
        donor_child: 1,
        recipient_child: 2,
        vertical_recipient_parent: None,
    }];

    let err = induced_transfers(&complete_tree, &sampled_names, &events).unwrap_err();
    assert!(matches!(
        err,
        RustreeError::Index(msg) if msg.contains("donor species index")
    ));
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

    let mut complete_nodes = parse_newick(complete_newick.trim()).unwrap();
    let complete = complete_nodes.pop().unwrap().to_flat_tree();

    let mut sampled_nodes = parse_newick(sampled_newick.trim()).unwrap();
    let sampled = sampled_nodes.pop().unwrap().to_flat_tree();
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
    let reduced_pairs: Vec<(String, String)> = reduced
        .iter()
        .map(|t| {
            (
                complete.nodes[t.from_species_complete].name.clone(),
                complete.nodes[t.to_species_complete].name.clone(),
            )
        })
        .collect();
    assert_eq!(
        reduced_pairs,
        vec![("AB".to_string(), "C".to_string())],
        "remove_undetectable should drop the sister-pair transfer A->B and keep the ghost-induced AB->C"
    );
}

/// A reconciliation parsed from RecPhyloXML must carry reconstructed
/// `dtl_events`, and its Transfer events must match the simulator's by
/// species name (round-trip: simulate -> to_xml -> from_xml).
#[test]
fn test_parsed_reconciliation_recovers_transfers() {
    let mut rng = StdRng::seed_from_u64(23);
    let (mut complete_tree, _) = simulate_bd_tree_bwd(8, 10.0, 0.1, &mut rng).unwrap();
    complete_tree.nodes[complete_tree.root].length = 0.0;
    complete_tree.assign_depths();

    let (rec_trees, event_lists) = simulate_dtl_batch(
        &complete_tree,
        complete_tree.root,
        0.3,
        1.0,
        0.2,
        None,
        None,
        30,
        true,
        &mut rng,
    )
    .unwrap();

    let names = |sp: &FlatTree, e: &DTLEvent| -> Option<(String, String)> {
        match e {
            DTLEvent::Transfer {
                from_species,
                to_species,
                ..
            } => Some((
                sp.nodes[*from_species].name.clone(),
                sp.nodes[*to_species].name.clone(),
            )),
            _ => None,
        }
    };

    let mut total = 0usize;
    for (mut rec_tree, events) in rec_trees.into_iter().zip(event_lists) {
        rec_tree.dtl_events = Some(events.clone());
        let mut original: Vec<(String, String)> = events
            .iter()
            .filter_map(|e| names(&rec_tree.species_tree, e))
            .collect();

        let rec2 = RecTree::from_xml(&rec_tree.to_xml()).unwrap();
        let parsed = rec2
            .dtl_events
            .as_ref()
            .expect("a parsed reconciliation should carry reconstructed dtl_events");
        let mut recon: Vec<(String, String)> = parsed
            .iter()
            .filter_map(|e| names(&rec2.species_tree, e))
            .collect();

        original.sort();
        recon.sort();
        assert_eq!(
            recon, original,
            "parsed transfers must match the simulator's transfers by species names"
        );
        total += original.len();
    }
    assert!(
        total >= 10,
        "expected several simulated transfers, got {}",
        total
    );
}

/// The reconstructed `dtl_events` of a parsed reconciliation must have
/// exactly one event per gene node, of the type recorded in `event_mapping`
/// — i.e. the reconstruction is complete and consistent (a parsed tree
/// carries a full event history, not only transfers).
#[test]
fn test_reconstructed_dtl_events_are_complete_and_consistent() {
    let mut rng = StdRng::seed_from_u64(31);
    let (mut complete_tree, _) = simulate_bd_tree_bwd(7, 10.0, 0.15, &mut rng).unwrap();
    complete_tree.nodes[complete_tree.root].length = 0.0;
    complete_tree.assign_depths();
    let (rec_trees, _) = simulate_dtl_batch(
        &complete_tree,
        complete_tree.root,
        0.4,
        0.6,
        0.3,
        None,
        None,
        25,
        true,
        &mut rng,
    )
    .unwrap();

    let mut seen_types = HashSet::new();
    for rec_tree in rec_trees {
        let rec2 = RecTree::from_xml(&rec_tree.to_xml()).unwrap();
        let parsed = rec2.dtl_events.as_ref().unwrap();
        assert_eq!(
            parsed.len(),
            rec2.gene_tree.nodes.len(),
            "reconstruction must emit exactly one event per gene node"
        );
        for e in parsed {
            let (gene_id, expected) = match e {
                DTLEvent::Speciation { gene_id, .. } => (*gene_id, Event::Speciation),
                DTLEvent::Duplication { gene_id, .. } => (*gene_id, Event::Duplication),
                DTLEvent::Transfer { gene_id, .. } => (*gene_id, Event::Transfer),
                DTLEvent::Loss { gene_id, .. } => (*gene_id, Event::Loss),
                DTLEvent::Leaf { gene_id, .. } => (*gene_id, Event::Leaf),
            };
            assert_eq!(
                rec2.event_mapping[gene_id], expected,
                "reconstructed event type must match event_mapping at node {gene_id}"
            );
            seen_types.insert(expected);
        }
    }
    assert!(
        seen_types.len() >= 3,
        "expected the corpus to exercise several event types, saw {seen_types:?}"
    );
}

/// A "self" transfer (both children mapped to the donor species) is malformed
/// and must be rejected by dtl_events reconstruction.
#[test]
fn test_reconstruct_dtl_events_rejects_self_transfer() {
    let species_tree = make_tree("(A:1,B:1)R:0;");
    let a_idx = species_tree.find_node_index("A").unwrap();
    let gene_tree = make_tree("(g1:1,g2:1)g0:0;");
    let n = gene_tree.nodes.len();
    let root = gene_tree.root;
    // every gene node maps to species A -> the transfer's recipient is also A
    let node_mapping: Vec<Option<usize>> = vec![Some(a_idx); n];
    let mut event_mapping = vec![Event::Leaf; n];
    event_mapping[root] = Event::Transfer;
    let rec = RecTree::new_owned(species_tree, gene_tree, node_mapping, event_mapping);
    let err = rec
        .reconstruct_dtl_events()
        .expect_err("a same-species transfer must be rejected");
    assert!(
        format!("{err}").contains("malformed"),
        "expected a 'malformed transfer' error, got: {err}"
    );
}

/// `induced_tr` on a parsed reconciliation (via reconstruction) must produce
/// the same induced transfers as on the original simulated history. Compared
/// with `remove_undetectable=false` so the (unavailable) replacing-transfer
/// counterfactual does not enter; defined induced transfers compared by
/// complete-species name.
#[test]
fn test_induced_tr_on_parsed_matches_original() {
    let mut rng = StdRng::seed_from_u64(5);
    let (mut complete_tree, _) = simulate_bd_tree_bwd(8, 10.0, 0.1, &mut rng).unwrap();
    complete_tree.nodes[complete_tree.root].length = 0.0;
    complete_tree.assign_depths();
    let sampled_names: Vec<String> = find_extant_leaf_indices(&complete_tree)
        .iter()
        .take(5)
        .map(|&i| complete_tree.nodes[i].name.clone())
        .collect();

    let (rec_trees, event_lists) = simulate_dtl_batch(
        &complete_tree,
        complete_tree.root,
        0.3,
        1.0,
        0.2,
        None,
        None,
        20,
        true,
        &mut rng,
    )
    .unwrap();

    let defined = |its: &[InducedTransfer], sp: &FlatTree| -> Vec<(String, String)> {
        let mut v: Vec<(String, String)> = its
            .iter()
            .filter(|t| t.from_species_sampled.is_some() && t.to_species_sampled.is_some())
            .map(|t| {
                (
                    sp.nodes[t.from_species_complete].name.clone(),
                    sp.nodes[t.to_species_complete].name.clone(),
                )
            })
            .collect();
        v.sort();
        v
    };

    let mut compared = 0usize;
    for (mut rec_tree, events) in rec_trees.into_iter().zip(event_lists) {
        rec_tree.dtl_events = Some(events);
        let reference = induced_transfers_induced_tr(&rec_tree, &sampled_names, false).unwrap();
        let rec2 = RecTree::from_xml(&rec_tree.to_xml()).unwrap();
        let test = induced_transfers_induced_tr(&rec2, &sampled_names, false).unwrap();
        assert_eq!(
            defined(&test, &rec2.species_tree),
            defined(&reference, &rec_tree.species_tree),
            "induced_tr on reconstructed events must match induced_tr on the original"
        );
        compared += defined(&reference, &rec_tree.species_tree).len();
    }
    assert!(
        compared > 0,
        "expected some defined induced transfers across histories"
    );
}
