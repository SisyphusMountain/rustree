"""One species tree may serve interleaved simulations with unrelated rates."""

from concurrent.futures import ThreadPoolExecutor

import pytest
import rustree


def species():
    return rustree.simulate_species_tree(25, 1.0, 0.3, seed=7)


def test_branch_calendar_keeps_draw_rates_and_origins_independent():
    sp = species()
    size = sp.num_nodes()
    varying = [0.05 * (i % 5 + 1) for i in range(size)]
    fixed = [0.2] * size

    def stream(tree, per_species, duplication, transfer, origin):
        method = (tree.simulate_dtl_per_species_iter_with_branch_rates if per_species
                  else tree.simulate_dtl_iter_with_branch_rates)
        p = [0.0] * size
        p[origin] = 1.0
        return method(duplication, transfer, [0.1] * size, p, n=3, seed=41)

    pending = stream(sp, True, varying, fixed, -1)
    for model in (True, False, True):
        # Swapping the two rates keeps each total identical. Changing one
        # vector then invalidates the per-species interval sums.
        for args in [(fixed, varying, -1), (fixed, varying, 0), (fixed, fixed, -1)]:
            actual = stream(sp, model, *args)
            expected = stream(species(), model, *args)
            assert [g.to_xml() for g in actual] == [g.to_xml() for g in expected]
        method = (sp.simulate_dtl_per_species_iter_with_branch_rates if model
                  else sp.simulate_dtl_iter_with_branch_rates)
        with pytest.raises(ValueError, match="one value per species-tree"):
            method([0.1], [0.2], [0.1], [1.0], seed=123)
    assert [g.to_xml() for g in pending] == [
        g.to_xml() for g in stream(species(), True, varying, fixed, -1)
    ]


def test_switch_models_and_rates_between_draws():
    sp = species()
    args = (0.25, 0.15, 0.2)
    first = sp.simulate_dtl(*args, seed=13).to_xml()
    stream = sp.simulate_dtl_iter(*args, transfer_alpha=2.0, n=3, seed=15)
    reference = species().simulate_dtl_iter(*args, transfer_alpha=2.0, n=3, seed=15)
    assert next(stream).to_xml() == next(reference).to_xml()
    size = sp.num_nodes()
    for model in ("simulate_dtl", "simulate_dtl_per_species"):
        method = getattr(sp, model)
        for alpha in (1.0, None, 0.0):
            expected = getattr(species(), model)(*args, transfer_alpha=alpha, seed=8)
            assert method(*args, transfer_alpha=alpha, seed=8).to_xml() == expected.to_xml()
        branch = model + "_with_branch_rates"
        for origin in (0, size - 1):
            probabilities = [0.0] * size
            probabilities[origin] = 1.0
            rates = ([0.1] * size, [0.2] * size, [0.3] * size, probabilities)
            expected = getattr(species(), branch)(*rates, seed=42)
            assert getattr(sp, branch)(*rates, seed=42).to_xml() == expected.to_xml()
    assert [t.to_xml() for t in stream] == [t.to_xml() for t in reference]
    assert sp.simulate_dtl(*args, seed=13).to_xml() == first


def test_deterministic_batches_preserve_names_and_ceiling_indices():
    sp = species()
    rates = (0.0, 0.0, 0.0)
    expected = sp.simulate_dtl(*rates, seed=42).to_xml()
    for forest in (sp.simulate_dtl_batch(5, *rates, None, seed=42),
                   sp.simulate_dtl_per_species_batch(5, *rates, seed=42)):
        assert forest.family_names == [f"family_{i}" for i in range(5)]
        assert forest.abandoned_draws == []
        assert [t.to_xml() for t in forest] == [expected] * 5
        forest[0].find_node_index(forest[0].extant_gene_names()[0])
        assert forest[1].to_xml() == expected

    skipped = sp.simulate_dtl_batch(5, *rates, 1, seed=42)
    assert len(skipped) == 0
    assert skipped.abandoned_draws == list(range(5))
    assert len(sp.simulate_dtl_batch(0, *rates, None, seed=42)) == 0


def test_nonzero_family_or_near_rates_still_produce_independent_histories():
    sp = species()
    family = sp.simulate_dtl_batch(3, [0.0, 0.4, 0.0], 0.0, 0.0, None, seed=42)
    assert family[0].to_xml() == family[2].to_xml() != family[1].to_xml()
    near = sp.simulate_dtl_batch(5, 0.0, 0.0, 0.0, None, seed=42,
                                  near_transfer_rate=0.25, near_transfer_alpha=1.0,
                                  near_transfer_replacement=0.3)
    assert len({t.to_xml() for t in near}) > 1


def test_concurrent_batches_share_only_the_species_tree_setup():
    sp = species()

    def batch(tree, seed):
        forest = tree.simulate_dtl_batch(12, 0.2, 0.2, 0.1, None,
                                         transfer_alpha=seed % 3, seed=seed)
        return [t.to_xml() for t in forest]

    with ThreadPoolExecutor(max_workers=4) as pool:
        actual = list(pool.map(lambda seed: batch(sp, seed), range(8)))
    assert actual == [batch(species(), seed) for seed in range(8)]


def test_forest_views_survive_independently_and_preserve_counts():
    sp = species()
    forest = sp.simulate_dtl_batch(12, 0.2, 0.3, 0.1, None,
                                   replacement_transfer=0.5, seed=13)
    trees = forest.gene_trees
    first = forest[0]
    stream = iter(forest)
    del forest
    assert next(stream).to_xml() == first.to_xml()
    assert [t.to_newick() for t in stream] == [t.to_newick() for t in trees[1:]]
    rebuilt = rustree.GeneForest(sp, trees)
    assert rebuilt.family_names == [f"family_{i}" for i in range(len(trees))]
    assert [t.to_xml() for t in rebuilt] == [t.to_xml() for t in trees]
    del sp, trees, rebuilt
    assert len(first.extant_gene_names()) == first.num_extant()


def test_node_lookup_checks_the_prefix_and_respects_sampled_indices():
    sp = rustree.parse_species_tree("((A_one:1,B_two:1)Y:1,Z:2)X:0.5;")
    gene = sp.simulate_dtl(0.0, 0.0, 0.0, seed=41)
    assert gene.find_node_index("A_one_3") == 3
    for name in ("X_3", "A_one_03", "A_one_-1", "missing", "A_one_18446744073709551616"):
        with pytest.raises(ValueError, match="not found"):
            gene.find_node_index(name)
    sampled = gene.sample_by_names(["A_one_3", "B_two_4"])
    assert sampled.find_node_index("A_one_3") == 1


def test_tree_summaries_and_concurrent_exports_agree():
    sp = species()
    rates = (0.25, 0.3, 0.2)
    forest = sp.simulate_dtl_batch(1, *rates, None, seed=13)
    tree = forest[0]
    counts = tree.count_events()
    assert sum(counts.values()) == tree.num_nodes()
    assert counts["leaves"] == tree.num_extant()
    assert f'leaves={counts["leaves"] + counts["losses"]},' in repr(tree)
    with ThreadPoolExecutor(max_workers=4) as pool:
        exports = list(pool.map(lambda _: forest[0].to_xml(), range(16)))
    assert exports == [sp.simulate_dtl(*rates, seed=13).to_xml()] * 16
    assert tree.num_extant() == len(tree.extant_gene_names())
    assert counts == tree.count_events()


def test_pruning_and_exports_match_before_and_after_node_access():
    sp = species()
    for draw, extra in ((sp.simulate_dtl_batch, {"max_alive_copies": None}),
                        (sp.simulate_dtl_per_species_batch, {})):
        forest = draw(40, 0.1, 0.35, 0.4, transfer_alpha=2.0,
                      replacement_transfer=0.8, seed=619, **extra)
        # Keep the original trees lazy through every operation here.
        sample = forest.sample_extant()
        direct = []
        for tree in forest:
            names = tree.extant_gene_names()
            pruned = tree.sample_extant().to_xml() if names else None
            direct.append((names, tree.to_xml(), tree.to_newick(), pruned))

        for tree, (names, xml, newick, pruned) in zip(forest, direct):
            if names:
                tree.find_node_index(names[0])
            else:
                # Name lookup forces construction even when the tree is lost.
                with pytest.raises(ValueError):
                    tree.find_node_index("absent")
            assert tree.extant_gene_names() == names
            assert tree.to_xml() == xml
            assert tree.to_newick() == newick
            if names:
                assert tree.sample_extant().to_xml() == pruned

        expected = forest.sample_extant()
        assert sample.family_names == expected.family_names
        assert [t.to_xml() for t in sample] == [t.to_xml() for t in expected]
