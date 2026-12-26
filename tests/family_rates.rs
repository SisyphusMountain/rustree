use rand::rngs::StdRng;
use rand::SeedableRng;
use rustree::bd::simulate_bd_tree_bwd;
use rustree::dtl::{simulate_dtl, simulate_dtl_iter, BatchWithAbandoned};
use rustree::error::RustreeError;
use rustree::{FlatTree, RecTree};

const ALPHA: Option<f64> = Some(2.0);
const REPLACEMENT: Option<f64> = Some(0.5);

fn species_tree() -> FlatTree {
    let mut rng = StdRng::seed_from_u64(3);
    let (mut tree, _) = simulate_bd_tree_bwd(30, 1.0, 0.3, &mut rng).unwrap();
    tree.assign_depths();
    tree
}

fn newicks(trees: &[RecTree]) -> Vec<String> {
    trees
        .iter()
        .map(|t| t.gene_tree.to_newick().unwrap())
        .collect()
}

fn batch(rates: Option<Vec<[f64; 3]>>, n: usize, require_extant: bool) -> Vec<String> {
    let sp = species_tree();
    let mut rng = StdRng::seed_from_u64(7);
    let it = simulate_dtl_iter(
        &sp,
        sp.root,
        0.3,
        0.4,
        0.2,
        ALPHA,
        REPLACEMENT,
        n,
        require_extant,
        &mut rng,
    )
    .unwrap();
    let it = match rates {
        Some(rates) => it.with_family_rates(rates).unwrap(),
        None => it,
    };
    newicks(&it.collect_all().unwrap().0)
}

fn with_ceiling(rates: Option<Vec<[f64; 3]>>, n: usize) -> BatchWithAbandoned {
    let sp = species_tree();
    let mut rng = StdRng::seed_from_u64(7);
    let it = simulate_dtl_iter(
        &sp,
        sp.root,
        0.3,
        0.4,
        0.2,
        ALPHA,
        REPLACEMENT,
        n,
        false,
        &mut rng,
    )
    .unwrap();
    match rates {
        Some(rates) => it.with_family_rates(rates).unwrap(),
        None => it,
    }
    .collect_with_ceiling(40)
    .unwrap()
}

#[test]
fn equal_family_rates_give_the_batch_with_one_set_of_rates() {
    for require_extant in [false, true] {
        assert_eq!(
            batch(Some(vec![[0.3, 0.4, 0.2]; 50]), 50, require_extant),
            batch(None, 50, require_extant)
        );
    }
    let (trees, _, abandoned) = with_ceiling(Some(vec![[0.3, 0.4, 0.2]; 100]), 100);
    let (expected, _, expected_abandoned) = with_ceiling(None, 100);
    assert!(!abandoned.is_empty() && !trees.is_empty());
    assert_eq!(newicks(&trees), newicks(&expected));
    assert_eq!(abandoned, expected_abandoned);
}

#[test]
fn gene_tree_i_is_simulated_with_rates_i() {
    // the same random stream, one tree at a time with its own rates
    let rates: Vec<[f64; 3]> = (0..40)
        .map(|i| [0.01 * i as f64, 0.02 * i as f64, 0.3 - 0.005 * i as f64])
        .collect();
    let sp = species_tree();
    let mut rng = StdRng::seed_from_u64(7);
    let one_by_one: Vec<RecTree> = rates
        .iter()
        .map(|&[d, t, l]| {
            simulate_dtl(&sp, sp.root, d, t, l, ALPHA, REPLACEMENT, true, &mut rng)
                .unwrap()
                .0
        })
        .collect();
    assert_eq!(batch(Some(rates), 40, true), newicks(&one_by_one));
}

#[test]
fn wrong_family_rates_are_refused() {
    let sp = species_tree();
    for rates in [
        vec![[0.1; 3]; 4],
        vec![[0.1, -0.1, 0.1]; 5],
        vec![[f64::NAN; 3]; 5],
    ] {
        let mut rng = StdRng::seed_from_u64(7);
        let it = simulate_dtl_iter(&sp, sp.root, 0.1, 0.1, 0.1, None, None, 5, false, &mut rng);
        assert!(matches!(
            it.unwrap().with_family_rates(rates),
            Err(RustreeError::Validation(_))
        ));
    }
}

#[test]
fn histories_and_trees_share_the_same_draws_and_family_rates() {
    use rand::RngCore;
    use rustree::dtl::{count_events, count_extant_genes};

    let sp = species_tree();
    let rates = vec![[0.0; 3], [0.2, 0.6, 0.2], [0.2, 0.8, 0.3], [0.3, 0.1, 0.5]];
    let mut rng = StdRng::seed_from_u64(7);
    let mut reference_rng = rng.clone();
    let mut iter = simulate_dtl_iter(
        &sp,
        sp.root,
        0.,
        0.,
        0.,
        ALPHA,
        REPLACEMENT,
        rates.len(),
        true,
        &mut rng,
    )
    .unwrap()
    .with_family_rates(rates.clone())
    .unwrap();

    for (i, [d, t, l]) in rates.into_iter().enumerate() {
        let (mut reference, events) = simulate_dtl(
            &sp,
            sp.root,
            d,
            t,
            l,
            ALPHA,
            REPLACEMENT,
            true,
            &mut reference_rng,
        )
        .unwrap();
        if i % 2 == 0 {
            let (tree, actual) = iter.next().unwrap().unwrap();
            assert_eq!(tree.to_xml(), reference.to_xml());
            assert_eq!(format!("{actual:?}"), format!("{events:?}"));
        } else {
            let history = iter.next_history().unwrap().unwrap();
            assert_eq!(history.num_nodes(), reference.gene_tree.nodes.len());
            assert_eq!(history.to_xml(), reference.to_xml());
            assert_eq!(
                history.to_newick().unwrap(),
                reference.gene_tree.to_newick().unwrap()
            );
            assert_eq!(history.num_extant(), count_extant_genes(&reference));
            assert_eq!(history.count_events(), count_events(&reference));
            assert_eq!(history.species_tree().root, sp.root);
            assert_eq!(format!("{:?}", history.events()), format!("{events:?}"));
            reference.set_dtl_events(events);
            let tree = history.into_tree();
            assert_eq!(tree.to_xml(), reference.to_xml());
            assert_eq!(tree.transfer_recipient, reference.transfer_recipient);
            assert!(tree.dtl_events.is_some());
        }
    }
    assert!(iter.next_history().is_none());
    assert!(iter.next().is_none());
    assert_eq!(rng.next_u64(), reference_rng.next_u64());
}

#[test]
fn ceiling_only_visits_remaining_draws_and_preserves_original_indices() {
    let sp = species_tree();
    let mut rng = StdRng::seed_from_u64(9);
    let mut iter =
        simulate_dtl_iter(&sp, sp.root, 0., 0., 0., None, None, 4, false, &mut rng).unwrap();
    iter.next_history().unwrap().unwrap();
    iter.next().unwrap().unwrap();
    assert_eq!(iter.size_hint(), (2, Some(2)));
    let (trees, events, abandoned) = iter.collect_with_ceiling(0).unwrap();
    assert!(trees.is_empty() && events.is_empty());
    assert_eq!(abandoned, vec![2, 3]);
}
