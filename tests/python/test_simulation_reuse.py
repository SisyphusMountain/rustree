"""One species tree may serve interleaved simulations with unrelated rates."""

from concurrent.futures import ThreadPoolExecutor

import rustree


def species():
    return rustree.simulate_species_tree(25, 1.0, 0.3, seed=7)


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


def test_concurrent_batches_share_only_the_species_tree_setup():
    sp = species()

    def batch(tree, seed):
        forest = tree.simulate_dtl_batch(12, 0.2, 0.2, 0.1, None,
                                         transfer_alpha=seed % 3, seed=seed)
        return [t.to_xml() for t in forest]

    with ThreadPoolExecutor(max_workers=4) as pool:
        actual = list(pool.map(lambda seed: batch(sp, seed), range(8)))
    assert actual == [batch(species(), seed) for seed in range(8)]
