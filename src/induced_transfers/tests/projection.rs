//! Tests for `SampleProjection`, `ghost_lengths` and the `Projection` algorithm.

use super::support::{leaf_names, make_tree, random_tree, Lcg};
use crate::dtl::DTLEvent;
use crate::error::RustreeError;
use crate::induced_transfers::ghost_lengths;
use crate::induced_transfers::projection::{compute_projection, get_sibling, induced_transfers};
use crate::node::FlatTree;
use crate::sampling::{
    extract_induced_subtree_by_names, find_leaf_indices_by_names, mark_nodes_postorder, NodeMark,
};

/// Reference implementation: the recursive projection walk that
/// `projection_step` + memoisation replaced.
fn project_node_recursive(tree: &FlatTree, marks: &[NodeMark], node_idx: usize) -> Option<usize> {
    match marks[node_idx] {
        NodeMark::Keep => Some(node_idx),
        NodeMark::HasDescendant => {
            let left = tree.nodes[node_idx].left_child;
            let right = tree.nodes[node_idx].right_child;
            let next = match (left, right) {
                (Some(l), _) if marks[l] != NodeMark::Discard => l,
                (_, Some(r)) => r,
                _ => return None,
            };
            project_node_recursive(tree, marks, next)
        }
        NodeMark::Discard => match get_sibling(tree, node_idx) {
            Some(s) if marks[s] != NodeMark::Discard => project_node_recursive(tree, marks, s),
            _ => {
                let parent = tree.nodes[node_idx].parent?;
                project_node_recursive(tree, marks, parent)
            }
        },
    }
}

#[test]
fn test_compute_projection_matches_unmemoised_recursive_walk() {
    for seed in 0..200u64 {
        let mut rng = Lcg::new(seed);
        let n_leaves = 2 + rng.below(25);
        let tree = random_tree(&mut rng, n_leaves);
        let leaves = leaf_names(&tree);

        for subset in 0..3usize {
            let sampled: Vec<String> = leaves
                .iter()
                .enumerate()
                .filter(|(i, _)| (i + subset) % (2 + subset) != 0)
                .map(|(_, name)| name.clone())
                .collect();
            let keep_indices = find_leaf_indices_by_names(&tree, &sampled);
            let mut marks = vec![NodeMark::Discard; tree.nodes.len()];
            mark_nodes_postorder(&tree, tree.root, &keep_indices, &mut marks);

            let expected: Vec<Option<usize>> = (0..tree.nodes.len())
                .map(|idx| project_node_recursive(&tree, &marks, idx))
                .collect();
            assert_eq!(
                compute_projection(&tree, &marks),
                expected,
                "memoised projection must equal the per-node walk (seed {seed}, subset {subset})"
            );
        }
    }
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
