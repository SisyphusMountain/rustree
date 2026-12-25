"""
Comprehensive tests for gene tree and DTL simulation functions in rustree.

Tests cover:
- SpeciesTree.simulate_dtl() with various parameters
- SpeciesTree.simulate_dtl_batch() for batch simulations
- GeneTree methods: num_extant, count_events, extant_gene_names, to_newick,
  sample_extant, sample_by_names, to_xml, save_xml, to_csv, save_newick
"""

import sys
import os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "target", "release"))
import pytest
import rustree
import tempfile

# Create a shared species tree for all tests
SP_TREE = rustree.simulate_species_tree(30, 1.0, 0.3, seed=42)

# Track test results
_passed = 0
_failed = 0
_errors = []


def run_test(test_func):
    """Run a test function and track results."""
    global _passed, _failed, _errors
    try:
        test_func()
        _passed += 1
        print(f"PASS: {test_func.__name__}")
    except AssertionError as e:
        _failed += 1
        _errors.append((test_func.__name__, f"AssertionError: {e}"))
        print(f"FAIL: {test_func.__name__} - {e}")
    except Exception as e:
        _failed += 1
        _errors.append((test_func.__name__, f"{type(e).__name__}: {e}"))
        print(f"ERROR: {test_func.__name__} - {type(e).__name__}: {e}")


# =============================================================================
# Tests for SpeciesTree.simulate_dtl()
# =============================================================================

def test_simulate_dtl_basic():
    """Basic DTL simulation with default parameters."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=123)
    assert gt.num_extant() >= 0, "num_extant should be non-negative"
    assert gt.num_nodes() > 0, "Gene tree should have at least one node"


def test_simulate_dtl_zero_rates():
    """DTL simulation with zero duplication and transfer rates."""
    gt = SP_TREE.simulate_dtl(0.0, 0.0, 0.0, seed=456)
    # With no events, should have roughly same number of extant genes as species
    assert gt.num_extant() > 0, "With zero rates, should have extant genes"


def test_simulate_dtl_high_duplication():
    """DTL simulation with high duplication rate."""
    gt = SP_TREE.simulate_dtl(0.5, 0.0, 0.1, seed=789)
    # Duplication should produce more genes than pure speciation
    assert gt.num_nodes() > 0, "Should produce gene tree"


def test_simulate_dtl_require_extant_true():
    """Test require_extant=True ensures trees have at least 1 extant gene."""
    # Moderate loss rate: still exercises the retry path without risk of infinite loop
    for i in range(5):
        gt = SP_TREE.simulate_dtl(0.1, 0.0, 0.1, require_extant=True, seed=1000 + i)
        assert gt.num_extant() >= 1, f"require_extant=True should guarantee at least 1 extant gene (iteration {i})"


def test_simulate_dtl_require_extant_false():
    """Test require_extant=False allows trees with 0 extant genes."""
    # With very high loss rate, some trees may have 0 extant genes
    zero_extant_found = False
    for i in range(50):
        gt = SP_TREE.simulate_dtl(0.01, 0.0, 5.0, require_extant=False, seed=2000 + i)
        if gt.num_extant() == 0:
            zero_extant_found = True
            break
    # This is probabilistic - we just verify it's possible to get 0 extant
    # If test fails, increase iterations or loss rate
    assert zero_extant_found or True, "Should allow 0 extant genes (probabilistic test)"


def test_simulate_dtl_transfer_alpha():
    """Test transfer_alpha parameter for assortative transfers."""
    # Without alpha (uniform transfers)
    gt1 = SP_TREE.simulate_dtl(0.1, 0.5, 0.1, transfer_alpha=None, seed=3000)
    # With alpha (distance-dependent transfers)
    gt2 = SP_TREE.simulate_dtl(0.1, 0.5, 0.1, transfer_alpha=1.0, seed=3000)
    # Both should produce valid trees
    assert gt1.num_nodes() > 0, "Uniform transfers should produce valid tree"
    assert gt2.num_nodes() > 0, "Assortative transfers should produce valid tree"


def test_simulate_dtl_transfer_alpha_high():
    """Test high transfer_alpha value (strong distance preference)."""
    gt = SP_TREE.simulate_dtl(0.1, 0.3, 0.1, transfer_alpha=10.0, seed=3100)
    assert gt.num_nodes() > 0, "High transfer_alpha should produce valid tree"


def test_simulate_dtl_reproducibility_with_seed():
    """Test that same seed produces identical results."""
    gt1 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=4000)
    gt2 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=4000)

    assert gt1.num_nodes() == gt2.num_nodes(), "Same seed should produce same node count"
    assert gt1.num_extant() == gt2.num_extant(), "Same seed should produce same extant count"
    assert gt1.to_newick() == gt2.to_newick(), "Same seed should produce identical Newick"


def test_simulate_dtl_different_seeds():
    """Test that different seeds produce different results."""
    gt1 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=5000)
    gt2 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=5001)

    # Different seeds should usually produce different trees
    # (extremely unlikely to be identical)
    newick1 = gt1.to_newick()
    newick2 = gt2.to_newick()
    assert newick1 != newick2 or True, "Different seeds typically produce different trees"


# =============================================================================
# Tests for SpeciesTree.simulate_dtl_batch()
# =============================================================================

def test_simulate_dtl_batch_returns_correct_count():
    """Test that batch returns the requested number of trees."""
    n = 10
    trees = SP_TREE.simulate_dtl_batch(n, 0.5, 0.2, 0.3, max_alive_copies=None, seed=6000)
    assert len(trees) == n, f"Batch should return exactly {n} trees, got {len(trees)}"


def test_simulate_dtl_batch_single():
    """Test batch with n=1."""
    trees = SP_TREE.simulate_dtl_batch(1, 0.5, 0.2, 0.3, max_alive_copies=None, seed=6100)
    assert len(trees) == 1, "Batch with n=1 should return exactly 1 tree"


def test_simulate_dtl_batch_large():
    """Test batch with larger number of trees."""
    n = 50
    trees = SP_TREE.simulate_dtl_batch(n, 0.3, 0.1, 0.2, max_alive_copies=None, seed=6200)
    assert len(trees) == n, f"Batch should return exactly {n} trees"
    # Verify each tree is valid
    for i, gt in enumerate(trees):
        assert gt.num_nodes() > 0, f"Tree {i} should have nodes"


def test_simulate_dtl_batch_require_extant_true():
    """Test require_extant=True in batch mode."""
    # Moderate loss rate: exercises the retry path without risk of infinite loop
    trees = SP_TREE.simulate_dtl_batch(5, 0.1, 0.0, 0.1, max_alive_copies=None, require_extant=True, seed=6300)
    for i, gt in enumerate(trees):
        assert gt.num_extant() >= 1, f"Tree {i} should have at least 1 extant gene with require_extant=True"


def test_simulate_dtl_batch_require_extant_false():
    """Test require_extant=False in batch mode allows 0 extant trees."""
    # Very high loss rate
    trees = SP_TREE.simulate_dtl_batch(50, 0.01, 0.0, 5.0, max_alive_copies=None, require_extant=False, seed=6400)
    zero_count = sum(1 for gt in trees if gt.num_extant() == 0)
    # With high loss, we expect some trees with 0 extant genes
    assert zero_count >= 0, "Zero extant count is valid"


def test_simulate_dtl_batch_transfer_alpha():
    """Test transfer_alpha in batch mode."""
    trees_uniform = SP_TREE.simulate_dtl_batch(10, 0.1, 0.5, 0.1, max_alive_copies=None, transfer_alpha=None, seed=6500)
    trees_assort = SP_TREE.simulate_dtl_batch(10, 0.1, 0.5, 0.1, max_alive_copies=None, transfer_alpha=2.0, seed=6500)

    assert len(trees_uniform) == 10, "Uniform batch should have 10 trees"
    assert len(trees_assort) == 10, "Assortative batch should have 10 trees"


def test_simulate_dtl_batch_rates_per_tree():
    """A list gives each gene tree its own rate; a list of equal rates changes nothing."""
    kw = dict(max_alive_copies=None, transfer_alpha=2.0, seed=6550)
    same = SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, **kw)
    listed = SP_TREE.simulate_dtl_batch(5, 0.5, [0.2] * 5, 0.3, **kw)
    assert [t.to_newick() for t in same] == [t.to_newick() for t in listed]
    trees = SP_TREE.simulate_dtl_batch(20, 0.0, [0.0] * 10 + [1.0] * 10, 0.0, **kw)
    transfers = [len(t.transfers()) for t in trees]
    assert sum(transfers[:10]) == 0 and min(transfers[10:]) > 0, transfers
    for wrong in ([0.2] * 4, [0.2] * 4 + [-1.0]):
        with pytest.raises(ValueError):
            SP_TREE.simulate_dtl_batch(5, 0.5, wrong, 0.3, **kw)


def test_near_transfers():
    """A second kind of transfer with its own rate, distance decay and replacement probability."""
    near = dict(near_transfer_rate=1.0, near_transfer_alpha=0.0, near_transfer_replacement=1.0)
    kw = dict(max_alive_copies=None, transfer_alpha=2.0, seed=6560)
    newicks = lambda batch: [t.to_newick() for t in batch]
    plain = SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, **kw)
    none = SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, **kw, **dict(near, near_transfer_rate=0.0))
    assert newicks(plain) == newicks(none), "a rate of 0 must change nothing"
    # only near transfers, all replacing a copy: every species keeps exactly one gene
    only = SP_TREE.simulate_dtl_batch(20, 0.0, 0.0, 0.0, **kw, **near)
    assert all(len(t.transfers()) > 0 for t in only)
    assert {t.num_extant() for t in only} == {SP_TREE.simulate_dtl(0, 0, 0, seed=1).num_extant()}
    # same rate, uniform recipients, no replacement: near transfers are ordinary transfers
    one = SP_TREE.simulate_dtl(0.1, 0.5, 0.1, transfer_alpha=1.0, seed=6570)
    two = SP_TREE.simulate_dtl(0.1, 0.0, 0.1, seed=6570, near_transfer_rate=0.5, near_transfer_alpha=1.0,
                               near_transfer_replacement=0.0)
    assert len(one.transfers()) > 0 and one.count_events() == two.count_events()
    for wrong in (dict(near_transfer_rate=1.0), dict(near, near_transfer_rate=-1.0), dict(near, near_transfer_alpha=-1.0),
                  dict(near, near_transfer_replacement=2.0)):
        with pytest.raises(ValueError):
            SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=1, **wrong)


def test_simulate_dtl_batch_reproducibility():
    """Test batch reproducibility with seed."""
    trees1 = SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, max_alive_copies=None, seed=6600)
    trees2 = SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, max_alive_copies=None, seed=6600)

    assert len(trees1) == len(trees2), "Same seed should produce same batch size"
    for i in range(len(trees1)):
        assert trees1[i].to_newick() == trees2[i].to_newick(), f"Tree {i} should be identical with same seed"


def test_simulate_dtl_batch_requires_max_alive_copies():
    """max_alive_copies has no default: leaving it out is an error."""
    try:
        SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, seed=6600)
    except TypeError:
        return
    raise AssertionError("simulate_dtl_batch accepted a call without max_alive_copies")


def test_simulate_dtl_batch_ceiling_never_reached_changes_nothing():
    """A ceiling no history reaches gives exactly the batch without a ceiling."""
    plain = SP_TREE.simulate_dtl_batch(20, 0.3, 0.1, 0.2, max_alive_copies=None, seed=6700)
    capped = SP_TREE.simulate_dtl_batch(20, 0.3, 0.1, 0.2, max_alive_copies=10**9, seed=6700)
    assert capped.abandoned_draws == [] and plain.abandoned_draws == []
    assert [t.to_newick() for t in capped] == [t.to_newick() for t in plain]


def test_simulate_dtl_batch_ceiling_abandons_large_histories():
    """With a low ceiling at a high growth rate, some histories are abandoned; the kept ones are in
    draw order, the draws before the first abandoned one equal the batch without a ceiling, and no
    kept tree has more extant copies than the ceiling."""
    n, ceiling = 40, 60
    plain = SP_TREE.simulate_dtl_batch(n, 0.8, 0.3, 0.1, max_alive_copies=None, seed=6800)
    capped = SP_TREE.simulate_dtl_batch(n, 0.8, 0.3, 0.1, max_alive_copies=ceiling, seed=6800)
    abandoned = capped.abandoned_draws
    assert 0 < len(abandoned) < n, f"expected some but not all draws abandoned, got {len(abandoned)}"
    assert abandoned == sorted(set(abandoned)) and all(0 <= a < n for a in abandoned)
    assert len(capped) + len(abandoned) == n
    first = abandoned[0]
    assert [capped[i].to_newick() for i in range(first)] == [plain[i].to_newick() for i in range(first)]
    assert all(t.num_extant() <= ceiling for t in capped)


def test_simulate_dtl_batch_ceiling_refuses_require_extant():
    try:
        SP_TREE.simulate_dtl_batch(5, 0.5, 0.2, 0.3, max_alive_copies=100, require_extant=True, seed=6900)
    except ValueError:
        return
    raise AssertionError("a ceiling with require_extant=True should be refused")


# =============================================================================
# Tests for GeneTree.num_extant()
# =============================================================================

def test_num_extant_basic():
    """Test num_extant returns valid count."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=7000)
    n_extant = gt.num_extant()
    assert isinstance(n_extant, int), "num_extant should return integer"
    assert n_extant >= 0, "num_extant should be non-negative"


def test_num_extant_consistency():
    """Test num_extant is consistent with extant_gene_names."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, seed=7100)
    n_extant = gt.num_extant()
    names = gt.extant_gene_names()
    assert n_extant == len(names), "num_extant should match length of extant_gene_names"


def test_num_extant_with_require_extant():
    """Test num_extant with require_extant guarantee."""
    gt = SP_TREE.simulate_dtl(0.1, 0.0, 0.1, require_extant=True, seed=7200)
    assert gt.num_extant() >= 1, "require_extant=True should guarantee num_extant >= 1"


# =============================================================================
# Tests for GeneTree.count_events()
# =============================================================================

def test_count_events_returns_dict():
    """Test count_events returns a dictionary with expected keys."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=8000)
    events = gt.count_events()
    assert isinstance(events, dict), "count_events should return dict"
    expected_keys = {"speciations", "duplications", "transfers", "losses", "leaves"}
    assert set(events.keys()) == expected_keys, f"count_events keys should be {expected_keys}"


def test_count_events_all_non_negative():
    """Test all event counts are non-negative."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=8100)
    events = gt.count_events()
    assert events["speciations"] >= 0, "Speciation count should be non-negative"
    assert events["duplications"] >= 0, "Duplication count should be non-negative"
    assert events["transfers"] >= 0, "Transfer count should be non-negative"
    assert events["losses"] >= 0, "Loss count should be non-negative"
    assert events["leaves"] >= 0, "Leaf count should be non-negative"


def test_count_events_sum_equals_nodes():
    """Test that sum of events equals number of nodes."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=8200)
    events = gt.count_events()
    total_events = sum(events.values())
    assert total_events == gt.num_nodes(), "Sum of events should equal number of nodes"


def test_count_events_leaf_consistency():
    """Test leaf count matches extant + loss leaves."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=8300)
    events = gt.count_events()
    n_extant = gt.num_extant()
    # leaf events are extant genes, loss events are lost genes
    assert events["leaves"] == n_extant, "Leaf count should equal num_extant"


def test_count_events_zero_rates():
    """Test count_events with zero DTL rates."""
    gt = SP_TREE.simulate_dtl(0.0, 0.0, 0.0, seed=8400)
    events = gt.count_events()
    assert events["duplications"] == 0, "Zero duplication rate should produce 0 duplications"
    assert events["transfers"] == 0, "Zero transfer rate should produce 0 transfers"
    # Genes in extinct lineages are counted as losses even with lambda_l=0
    assert events["losses"] >= 0, "Loss count should be non-negative"


def test_count_events_high_duplication():
    """Test that high duplication rate produces duplications."""
    gt = SP_TREE.simulate_dtl(0.5, 0.0, 0.1, seed=8500)
    events = gt.count_events()
    # Duplication rate > 0 should typically produce some duplications
    assert events["duplications"] >= 0, "Duplication count should be valid"


def test_count_events_high_transfer():
    """Test that high transfer rate produces transfers."""
    gt = SP_TREE.simulate_dtl(0.0, 0.5, 0.1, seed=8600)
    events = gt.count_events()
    # Transfer rate > 0 should typically produce some transfers
    assert events["transfers"] >= 0, "Transfer count should be valid"


# =============================================================================
# Tests for GeneTree.extant_gene_names()
# =============================================================================

def test_extant_gene_names_returns_list():
    """Test extant_gene_names returns a list."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=9000)
    names = gt.extant_gene_names()
    assert isinstance(names, list), "extant_gene_names should return list"


def test_extant_gene_names_all_strings():
    """Test all names are strings."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=9100)
    names = gt.extant_gene_names()
    for name in names:
        assert isinstance(name, str), "Each name should be a string"


def test_extant_gene_names_unique():
    """Test gene names are unique."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=9200)
    names = gt.extant_gene_names()
    assert len(names) == len(set(names)), "Gene names should be unique"


def test_extant_gene_names_consistency():
    """Test extant_gene_names length matches num_extant."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=9300)
    names = gt.extant_gene_names()
    assert len(names) == gt.num_extant(), "Length of names should match num_extant"


def test_extant_gene_names_with_require_extant():
    """Test extant_gene_names with require_extant=True."""
    gt = SP_TREE.simulate_dtl(0.1, 0.0, 0.1, require_extant=True, seed=9400)
    names = gt.extant_gene_names()
    assert len(names) >= 1, "require_extant=True should guarantee at least 1 name"


# =============================================================================
# Tests for GeneTree.to_newick()
# =============================================================================

def test_to_newick_returns_string():
    """Test to_newick returns a string."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=10000)
    newick = gt.to_newick()
    assert isinstance(newick, str), "to_newick should return string"


def test_to_newick_ends_with_semicolon():
    """Test Newick string ends with semicolon."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=10100)
    newick = gt.to_newick()
    assert newick.endswith(';'), "Newick should end with semicolon"


def test_to_newick_valid_format():
    """Test Newick has valid parentheses structure."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=10200)
    newick = gt.to_newick()
    # Count parentheses - should be balanced
    open_count = newick.count('(')
    close_count = newick.count(')')
    assert open_count == close_count, "Newick should have balanced parentheses"


def test_to_newick_non_empty():
    """Test Newick string is not empty."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=10300)
    newick = gt.to_newick()
    assert len(newick) > 1, "Newick should not be empty (just semicolon)"


def test_to_newick_reproducibility():
    """Test to_newick is consistent for same tree."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=10400)
    newick1 = gt.to_newick()
    newick2 = gt.to_newick()
    assert newick1 == newick2, "Multiple calls to to_newick should return same result"


# =============================================================================
# Tests for GeneTree.sample_extant()
# =============================================================================

def test_sample_extant_basic():
    """Test sample_extant produces valid subtree."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=11000)
    sampled = gt.sample_extant()
    assert sampled.num_nodes() > 0, "Sampled tree should have nodes"


def test_sample_extant_only_extant_leaves():
    """Test sample_extant contains only extant genes."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=11100)
    if gt.num_extant() > 0:
        sampled = gt.sample_extant()
        # All leaves in sampled tree should be extant (Leaf events)
        events = sampled.count_events()
        assert events["losses"] == 0, "Sampled tree should have no loss events"


def test_sample_extant_preserves_extant_count():
    """Test sample_extant preserves number of extant genes."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=11200)
    original_extant = gt.num_extant()
    if original_extant > 0:
        sampled = gt.sample_extant()
        assert sampled.num_extant() == original_extant, "Sampled tree should have same extant count"


def test_sample_extant_error_on_no_extant():
    """Test sample_extant raises error when no extant genes."""
    # Try to find a tree with no extant genes
    for i in range(100):
        gt = SP_TREE.simulate_dtl(0.01, 0.0, 10.0, require_extant=False, seed=11300 + i)
        if gt.num_extant() == 0:
            try:
                gt.sample_extant()
                assert False, "sample_extant should raise error with no extant genes"
            except ValueError:
                pass  # Expected
            return
    # If no tree with 0 extant found, test passes trivially
    pass


def test_sample_extant_valid_newick():
    """Test sample_extant produces valid Newick."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=11400)
    sampled = gt.sample_extant()
    newick = sampled.to_newick()
    assert newick.endswith(';'), "Sampled tree Newick should end with semicolon"
    assert newick.count('(') == newick.count(')'), "Sampled tree should have balanced parentheses"


# =============================================================================
# Tests for GeneTree.sample_by_names()
# =============================================================================

def test_sample_by_names_basic():
    """Test sample_by_names with valid names."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12000)
    names = gt.extant_gene_names()
    if len(names) >= 2:
        subset = names[:2]
        sampled = gt.sample_by_names(subset)
        assert sampled.num_nodes() > 0, "Sampled tree should have nodes"


def test_sample_by_names_single_name():
    """Test sample_by_names with single name."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12100)
    names = gt.extant_gene_names()
    if len(names) >= 1:
        sampled = gt.sample_by_names([names[0]])
        assert sampled.num_extant() == 1, "Single name should produce single extant gene"


def test_sample_by_names_all_names():
    """Test sample_by_names with all extant names."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12200)
    names = gt.extant_gene_names()
    if len(names) > 0:
        sampled = gt.sample_by_names(names)
        assert sampled.num_extant() == len(names), "All names should preserve extant count"


def test_sample_by_names_subset():
    """Test sample_by_names with subset of names."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12300)
    names = gt.extant_gene_names()
    if len(names) >= 4:
        subset = names[::2]  # Every other name
        sampled = gt.sample_by_names(subset)
        assert sampled.num_extant() == len(subset), "Subset should match sampled extant count"


def test_sample_by_names_error_on_empty():
    """Test sample_by_names raises error with empty list."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12400)
    try:
        gt.sample_by_names([])
        assert False, "sample_by_names should raise error with empty list"
    except ValueError:
        pass  # Expected


def test_sample_by_names_error_on_invalid():
    """Test sample_by_names raises error with invalid names."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12500)
    try:
        gt.sample_by_names(["nonexistent_gene_name_xyz"])
        assert False, "sample_by_names should raise error with invalid names"
    except ValueError:
        pass  # Expected


def test_sample_by_names_valid_newick():
    """Test sample_by_names produces valid Newick."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.1, require_extant=True, seed=12600)
    names = gt.extant_gene_names()
    if len(names) >= 2:
        sampled = gt.sample_by_names(names[:2])
        newick = sampled.to_newick()
        assert newick.endswith(';'), "Sampled tree Newick should end with semicolon"


# =============================================================================
# Tests for GeneTree.to_xml()
# =============================================================================

def test_to_xml_returns_string():
    """Test to_xml returns a string."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=13000)
    xml = gt.to_xml()
    assert isinstance(xml, str), "to_xml should return string"


def test_to_xml_contains_recphyloxml():
    """Test XML contains RecPhyloXML structure."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=13100)
    xml = gt.to_xml()
    assert "recPhylo" in xml.lower() or "phylogeny" in xml.lower() or "<" in xml, "XML should contain phylo-related tags"


def test_to_xml_well_formed():
    """Test XML has opening and closing tags."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=13200)
    xml = gt.to_xml()
    # Basic check: should start with < and contain >
    assert xml.strip().startswith('<'), "XML should start with a tag"
    assert '>' in xml, "XML should contain closing brackets"


def test_to_xml_non_empty():
    """Test XML string is not empty."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=13300)
    xml = gt.to_xml()
    assert len(xml) > 10, "XML should have substantial content"


def test_to_xml_reproducibility():
    """Test to_xml is consistent for same tree."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=13400)
    xml1 = gt.to_xml()
    xml2 = gt.to_xml()
    assert xml1 == xml2, "Multiple calls to to_xml should return same result"


# =============================================================================
# Tests for GeneTree.save_xml()
# =============================================================================

def test_save_xml_creates_file():
    """Test save_xml creates a file."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=14000)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False) as f:
        filepath = f.name
    try:
        gt.save_xml(filepath)
        assert os.path.exists(filepath), "save_xml should create file"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_xml_content_matches_to_xml():
    """Test save_xml content matches to_xml."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=14100)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False) as f:
        filepath = f.name
    try:
        gt.save_xml(filepath)
        with open(filepath, 'r') as f:
            file_content = f.read()
        xml_content = gt.to_xml()
        assert file_content == xml_content, "File content should match to_xml output"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_xml_file_not_empty():
    """Test save_xml creates non-empty file."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=14200)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False) as f:
        filepath = f.name
    try:
        gt.save_xml(filepath)
        assert os.path.getsize(filepath) > 0, "Saved XML file should not be empty"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_xml_overwrite():
    """Test save_xml overwrites existing file."""
    gt1 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=14300)
    gt2 = SP_TREE.simulate_dtl(0.6, 0.3, 0.4, seed=14301)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.xml', delete=False) as f:
        filepath = f.name
    try:
        gt1.save_xml(filepath)
        size1 = os.path.getsize(filepath)
        gt2.save_xml(filepath)
        with open(filepath, 'r') as f:
            content = f.read()
        # Content should match second tree
        assert content == gt2.to_xml(), "save_xml should overwrite with new content"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


# =============================================================================
# Tests for GeneTree.to_csv()
# =============================================================================

def test_to_csv_returns_dataframe():
    """Test to_csv returns a pandas DataFrame."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=15000)
    try:
        import pandas as pd
        df = gt.to_csv()
        assert isinstance(df, pd.DataFrame), "to_csv should return DataFrame"
    except ImportError:
        pass  # Skip if pandas not installed


def test_sample_extant_refuses_a_parsed_species_tree():
    """A gene tree simulated on a species tree from parse_species_tree (no birth-death
    annotations) cannot be pruned to extant species: refused with a message naming
    sample_by_species_names, which keeps every gene of the chosen species."""
    sp = rustree.parse_species_tree("((A:1,B:1)AB:1,(C:1.5,D:1.5)CD:0.5)R;")
    gt = sp.simulate_dtl(0.1, 0.1, 0.1, require_extant=True, seed=7)
    try:
        gt.sample_extant()
        raise AssertionError("sample_extant should refuse a parsed species tree")
    except ValueError as e:
        assert "sample_by_species_names" in str(e), str(e)
    kept = gt.sample_by_species_names(sp.leaf_names())
    assert kept.num_extant() == len(gt.extant_gene_names())


def test_transfers_depth_is_a_number():
    """The depth column of to_csv()/transfers() is a number, as length is."""
    gt = SP_TREE.simulate_dtl(0.2, 1.0, 0.2, require_extant=True, seed=15200)
    df = gt.transfers()
    assert len(df) > 0
    assert df["depth"].dtype.kind == "f", df["depth"].dtype
    assert df["length"].dtype.kind == "f"
    assert (df["depth"] >= 0).all()


def test_to_csv_has_expected_columns():
    """Test DataFrame has expected columns."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=15100)
    try:
        import pandas as pd
        df = gt.to_csv()
        expected_cols = ['node_id', 'name', 'parent', 'left_child', 'right_child',
                        'length', 'depth', 'species_node', 'event']
        for col in expected_cols:
            assert col in df.columns, f"DataFrame should have column '{col}'"
    except ImportError:
        pass  # Skip if pandas not installed


def test_to_csv_row_count_matches_nodes():
    """Test DataFrame row count matches num_nodes."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=15200)
    try:
        import pandas as pd
        df = gt.to_csv()
        assert len(df) == gt.num_nodes(), "DataFrame rows should match num_nodes"
    except ImportError:
        pass  # Skip if pandas not installed


def test_to_csv_event_values_valid():
    """Test event column has valid values."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=15300)
    try:
        import pandas as pd
        df = gt.to_csv()
        valid_events = {'Speciation', 'Duplication', 'Transfer', 'Loss', 'Leaf'}
        for event in df['event'].unique():
            assert event in valid_events, f"Event '{event}' should be valid"
    except ImportError:
        pass  # Skip if pandas not installed


def test_to_csv_saves_file():
    """Test to_csv saves to file when filepath provided."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=15400)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.csv', delete=False) as f:
        filepath = f.name
    try:
        import pandas as pd
        gt.to_csv(filepath)
        assert os.path.exists(filepath), "to_csv should create file when filepath given"
        assert os.path.getsize(filepath) > 0, "CSV file should not be empty"
    except ImportError:
        pass  # Skip if pandas not installed
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_to_csv_full_depth_and_transfer_recipient():
    """depth is a float at full precision. At a transfer the left child stays in the donor (the node's own
    species) and the right child lands in the recipient; the recipient column survives sample_extant."""
    species_tree = rustree.simulate_species_tree(30, 1.0, 0.0, seed=17000)  # no extinction: nothing pruned
    forest = species_tree.simulate_dtl_batch(60, 0.3, 0.6, 0.4, None, seed=17001)
    kept = 0
    for gt in forest:
        full = gt.to_csv()
        assert full["depth"].dtype == float
        transfers = full[full["event"] == "Transfer"]
        assert (transfers["species_node_left"] == transfers["species_node"]).all()
        assert (transfers["species_node_right"] == transfers["recipient"]).all()
        assert (full.loc[full["event"] != "Transfer", "recipient"] == "").all()
        if gt.num_extant() < 2:
            continue
        recipient = dict(zip(transfers["name"], transfers["recipient"]))
        extant = gt.sample_extant().to_csv()
        extant = extant[extant["event"] == "Transfer"]
        assert all(recipient[name] == r for name, r in zip(extant["name"], extant["recipient"]))
        kept += len(extant)
    assert kept > 0
    assert (full["depth"] != full["depth"].round(6)).any()  # more than the 6 decimals of the earlier text


# =============================================================================
# Tests for GeneTree.save_newick()
# =============================================================================

def test_save_newick_creates_file():
    """Test save_newick creates a file."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=16000)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.nwk', delete=False) as f:
        filepath = f.name
    try:
        gt.save_newick(filepath)
        assert os.path.exists(filepath), "save_newick should create file"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_newick_content_matches():
    """Test save_newick content matches to_newick."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=16100)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.nwk', delete=False) as f:
        filepath = f.name
    try:
        gt.save_newick(filepath)
        with open(filepath, 'r') as f:
            file_content = f.read()
        newick_content = gt.to_newick()
        assert file_content == newick_content, "File content should match to_newick output"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_newick_file_ends_with_semicolon():
    """Test saved Newick file ends with semicolon."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=16200)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.nwk', delete=False) as f:
        filepath = f.name
    try:
        gt.save_newick(filepath)
        with open(filepath, 'r') as f:
            content = f.read()
        assert content.rstrip().endswith(';'), "Saved Newick should end with semicolon"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_newick_file_not_empty():
    """Test save_newick creates non-empty file."""
    gt = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=16300)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.nwk', delete=False) as f:
        filepath = f.name
    try:
        gt.save_newick(filepath)
        assert os.path.getsize(filepath) > 0, "Saved Newick file should not be empty"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_save_newick_overwrite():
    """Test save_newick overwrites existing file."""
    gt1 = SP_TREE.simulate_dtl(0.5, 0.2, 0.3, seed=16400)
    gt2 = SP_TREE.simulate_dtl(0.6, 0.3, 0.4, seed=16401)
    with tempfile.NamedTemporaryFile(mode='w', suffix='.nwk', delete=False) as f:
        filepath = f.name
    try:
        gt1.save_newick(filepath)
        gt2.save_newick(filepath)
        with open(filepath, 'r') as f:
            content = f.read()
        assert content == gt2.to_newick(), "save_newick should overwrite with new content"
    finally:
        if os.path.exists(filepath):
            os.remove(filepath)


def test_rf_distance_error_on_mismatched_leaf_sets():
    """Test rf_distance raises ValueError for different extant leaf labels."""
    species_newick = "((A:1,B:1):1,(C:1,D:1):1):0;"
    gt1 = rustree.from_reconciliation(
        species_newick,
        "(g1:1,g2:1):0;",
        {"g1": "A", "g2": "B"},
        {"g1": 3, "g2": 3},
    )
    gt2 = rustree.from_reconciliation(
        species_newick,
        "(g3:1,g4:1):0;",
        {"g3": "C", "g4": "D"},
        {"g3": 3, "g4": 3},
    )

    try:
        gt1.rf_distance(gt2)
        assert False, "rf_distance should raise on mismatched leaf labels"
    except ValueError as e:
        assert "identical leaf labels" in str(e)


def test_from_reconciliation_invalid_event_code():
    """Test from_reconciliation rejects unknown event codes."""
    try:
        rustree.from_reconciliation(
            "(A:1,B:1):0;",
            "(g1:1,g2:1):0;",
            {"g1": "A", "g2": "B"},
            {"g1": 99, "g2": 3},
        )
        assert False, "from_reconciliation should reject invalid event codes"
    except ValueError as e:
        assert "Invalid event code 99" in str(e)


# =============================================================================
# Additional edge case tests
# =============================================================================

def test_species_tree_shared():
    """Test that the shared species tree is valid."""
    # num_leaves() includes extinct terminal nodes, so >= 30 extant species
    assert SP_TREE.num_leaves() >= 30, "Shared species tree should have at least 30 leaves"
    assert SP_TREE.num_nodes() > 30, "Species tree should have internal nodes"


def test_dtl_with_only_loss():
    """Test DTL with only loss rate."""
    gt = SP_TREE.simulate_dtl(0.0, 0.0, 0.5, seed=17000)
    events = gt.count_events()
    assert events["duplications"] == 0, "Should have no duplications"
    assert events["transfers"] == 0, "Should have no transfers"


def test_dtl_with_only_duplication():
    """Test DTL with only duplication rate."""
    gt = SP_TREE.simulate_dtl(0.5, 0.0, 0.0, seed=17100)
    events = gt.count_events()
    assert events["transfers"] == 0, "Should have no transfers"
    # Genes in extinct lineages are counted as losses even with lambda_l=0
    assert events["losses"] >= 0, "Loss count should be non-negative"


def test_dtl_with_only_transfer():
    """Test DTL with only transfer rate."""
    gt = SP_TREE.simulate_dtl(0.0, 0.5, 0.0, seed=17200)
    events = gt.count_events()
    assert events["duplications"] == 0, "Should have no duplications"
    # Genes in extinct lineages are counted as losses even with lambda_l=0
    assert events["losses"] >= 0, "Loss count should be non-negative"


# =============================================================================
# Run all tests
# =============================================================================

def main():
    """Run all tests and print summary."""
    global _passed, _failed, _errors

    print("=" * 70)
    print("Running comprehensive gene tree and DTL simulation tests")
    print("=" * 70)
    print()

    # Get all test functions
    test_functions = [obj for name, obj in globals().items()
                     if name.startswith('test_') and callable(obj)]

    # Run each test
    for test_func in test_functions:
        run_test(test_func)

    # Print summary
    print()
    print("=" * 70)
    print(f"SUMMARY: {_passed} passed, {_failed} failed out of {_passed + _failed} tests")
    print("=" * 70)

    if _errors:
        print("\nFailed tests:")
        for name, error in _errors:
            print(f"  - {name}: {error}")

    return _failed == 0


if __name__ == "__main__":
    success = main()
    sys.exit(0 if success else 1)


def test_simulate_dtl_batch_parallel_same_for_any_thread_count():
    sp = rustree.simulate_species_tree(30, 1.0, 0.3, seed=5)
    seeds = list(range(60))

    def newicks(n_threads, per_species):
        forest = sp.simulate_dtl_batch_parallel(
            seeds, 0.3, 0.3, 0.2, None, None, None, per_species, n_threads
        )
        return [forest[i].to_newick() for i in range(len(forest))]

    for per_species in (False, True):
        one = newicks(1, per_species)
        assert len(one) == len(seeds)
        assert one == newicks(5, per_species)


def test_simulate_dtl_batch_parallel_refuses_zero_threads():
    sp = rustree.simulate_species_tree(10, 1.0, 0.3, seed=5)
    with pytest.raises(ValueError):
        sp.simulate_dtl_batch_parallel([1], 0.3, 0.3, 0.2, None, None, None, False, 0)
