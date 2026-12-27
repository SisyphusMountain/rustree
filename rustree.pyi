"""Type stubs for the rustree Python module.

rustree provides Python bindings for birth-death species tree simulation,
DTL gene tree simulation, gene tree sampling, and reconciliation with ALERax.
"""

from __future__ import annotations

from typing import Any, Dict, FrozenSet, Iterator, List, Literal, Optional, Sequence, Tuple, Union

import numpy as np
import pandas as pd
import pyarrow as pa

EVENT_NAMES: Tuple[str, ...]

# =============================================================================
# Module-level functions
# =============================================================================

def simulate_species_tree(
    n: int,
    lambda_: float,
    mu: float,
    seed: Optional[int] = None,
) -> SpeciesTree:
    """Simulate a birth-death species tree.

    Args:
        n: Number of extant species (must be > 0).
        lambda_: Speciation/birth rate (must be > 0).
        mu: Extinction/death rate (must be >= 0 and < lambda_).
        seed: Random seed for reproducibility.

    Returns:
        A SpeciesTree with *n* extant species simulated under the birth-death
        process.

    Raises:
        ValueError: If parameters are out of range.
    """
    ...

def parse_species_tree(newick_str: str) -> SpeciesTree:
    """Parse a Newick string or file into a species tree.

    Args:
        newick_str: A Newick formatted string **or** path to a Newick file.

    Returns:
        A SpeciesTree parsed from the Newick input.

    Raises:
        ValueError: If parsing fails.
    """
    ...

def parse_recphyloxml(filepath: str) -> GeneTree:
    """Parse a RecPhyloXML file into a reconciled gene tree.

    Args:
        filepath: Path to the RecPhyloXML file (e.g. from ALERax).

    Returns:
        A GeneTree containing both the species tree and reconciled gene tree
        with event mappings.

    Raises:
        ValueError: If parsing fails.
    """
    ...

def reconcile_with_alerax(
    species_tree: Union[SpeciesTree, str],
    gene_trees: Union[
        GeneTree,
        GeneForest,
        List[GeneTree],
        str,
        List[str],
        Dict[str, str],
    ],
    output_dir: Optional[str] = None,
    num_samples: int = 100,
    model: str = "PER-FAMILY",
    gene_tree_rooting: Optional[str] = None,
    seed: Optional[int] = None,
    keep_output: bool = False,
    alerax_path: str = "alerax",
) -> Dict[str, AleRaxResult]:
    """Reconcile gene trees with a species tree using ALERax.

    Calls the external ALERax tool to perform phylogenetic reconciliation,
    inferring duplication, transfer, and loss events.

    Args:
        species_tree: Species tree as a SpeciesTree object, Newick string,
            or file path.
        gene_trees: Gene trees as a single GeneTree, GeneForest,
            list of GeneTree objects, Newick string, file path,
            list of Newick strings/paths, or dict mapping family names to
            Newick strings/paths.
        output_dir: Output directory (default: temporary directory).
        num_samples: Number of reconciliation samples per family.
        model: Model parametrization: ``"PER-FAMILY"`` or ``"GLOBAL"``.
        gene_tree_rooting: Gene tree rooting strategy (optional).
        seed: Random seed for reproducibility.
        keep_output: Whether to preserve ALERax output files.
        alerax_path: Path to the ``alerax`` executable.

    Returns:
        Dictionary mapping successfully reconciled family names to
        AleRaxResult objects. Families below ALERax's minimum size are
        skipped with a warning.

    Raises:
        ValueError: If inputs are invalid or ALERax execution fails.
    """
    ...

def compare_reconciliations(
    truth: GeneTree,
    inferred: GeneTree,
) -> ReconciliationComparison:
    """Compare two reconciliations (truth vs inferred).

    Matches nodes by their clade (set of descendant extant leaf names).
    Both gene trees must have the same extant leaf set.

    Args:
        truth: Ground truth reconciliation (e.g. from simulation + sample_extant()).
        inferred: Inferred reconciliation (e.g. from ALERax).

    Returns:
        A ReconciliationComparison with accuracy metrics and per-node details.

    Raises:
        ValueError: If trees cannot be compared.
    """
    ...

def compare_reconciliations_multi(
    truth: GeneTree,
    samples: List[GeneTree],
) -> MultiSampleComparison:
    """Compare truth reconciliation against multiple inferred samples.

    Computes per-sample metrics and a consensus comparison (majority vote
    per clade).

    Args:
        truth: Ground truth reconciliation.
        samples: List of inferred reconciliations.

    Returns:
        A MultiSampleComparison with per-sample and consensus accuracy.

    Raises:
        ValueError: If trees cannot be compared.
    """
    ...

def from_reconciliation(
    sp_newick: str,
    g_newick: str,
    node_species: Dict[str, str],
    node_events: Dict[str, int],
) -> GeneTree:
    """Build a GeneTree from Newick strings and per-node reconciliation annotations.

    Allows constructing a fully annotated reconciled gene tree without going
    through RecPhyloXML, e.g. from model predictions.

    Args:
        sp_newick: Species tree in Newick format (string, not file path).
        g_newick: Gene tree in Newick format (string, not file path).
        node_species: Dict mapping gene node name to species node name.
        node_events: Dict mapping gene node name to event code
            (0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss).

    Returns:
        A GeneTree with the given reconciliation annotations.

    Raises:
        ValueError: If parsing fails or species names do not match.
    """
    ...

# =============================================================================
# Classes
# =============================================================================

class SpeciesTree:
    """A species tree simulated under the birth-death process."""

    def to_numpy(self, columns: Optional[Sequence[str]] = None) -> Dict[str, np.ndarray]:
        """One array per selected column in node-index order. Request 'name' for labels."""
        ...

    def to_arrow(self, columns: Optional[Sequence[str]] = None) -> pa.Table:
        """One table in node-index order, with missing links and annotations as nulls."""
        ...

    def to_newick(self) -> str:
        """Convert the species tree to Newick format.

        Raises:
            ValueError: If conversion fails.
        """
        ...

    def num_nodes(self) -> int:
        """Get the number of nodes in the tree."""
        ...

    def num_leaves(self) -> int:
        """Get the number of extant species (leaves)."""
        ...

    def tree_height(self) -> float:
        """Get the total tree height (depth of deepest leaf)."""
        ...

    def root_index(self) -> int:
        """Get the root node index."""
        ...

    def leaf_names(self) -> List[str]:
        """Get leaf names."""
        ...

    def clades(self) -> Dict[str, FrozenSet[str]]:
        """Per-node clades as ``{node_name: frozenset(descendant leaf names)}``.

        A clade is a naming-invariant branch identifier: branches of two
        differently-labelled trees over the same leaf set correspond iff their
        clades are equal. Useful for matching species branches across a tree and
        its pruned/relabelled counterpart without relying on internal node names.
        """
        ...

    def unrooted_topology_hash(self, unlabeled: bool = False) -> int:
        """Compute a stable hash for the unrooted species-tree topology.

        Args:
            unlabeled: If True, ignore leaf names and hash only the unrooted
                tree shape.

        Raises:
            ValueError: If topology hashing fails.
        """
        ...

    def get_node(self, index: int) -> SpeciesNode:
        """Get a node by its index.

        Raises:
            ValueError: If index is out of range.
        """
        ...

    def iter(self, order: str = "preorder") -> SpeciesTreeIter:
        """Iterate over nodes in a given traversal order.

        Args:
            order: Traversal order: ``"preorder"``, ``"inorder"``, or
                ``"postorder"``.

        Raises:
            ValueError: If order is not recognized.
        """
        ...

    def __iter__(self) -> SpeciesTreeIter:
        """Default iteration (preorder traversal)."""
        ...

    def sample_leaf_names(
        self,
        n: Optional[int] = None,
        fraction: Optional[float] = None,
        seed: Optional[int] = None,
    ) -> List[str]:
        """Uniformly sample leaf names from extant species in the tree.

        Exactly one of *n* or *fraction* must be provided.

        Args:
            n: Number of leaf names to sample.
            fraction: Fraction of leaves to sample (0.0--1.0).
            seed: Random seed for reproducibility.

        Raises:
            ValueError: If arguments are invalid.
        """
        ...

    def extract_induced_subtree_by_names(self, names: List[str]) -> SpeciesTree:
        """Extract an induced subtree keeping only the specified leaf names.

        Creates a new species tree containing only the specified leaves and
        their most recent common ancestors (MRCAs).

        Args:
            names: List of leaf names to keep in the subtree.

        Raises:
            ValueError: If names list is empty or no matching leaves found.
        """
        ...

    def sample_extant(self) -> SpeciesTree:
        """Extract only extant species from the tree (remove extinct lineages).

        Only works on trees from ``simulate_species_tree()``.

        Raises:
            ValueError: If no extant species are found.
        """
        ...

    def save_newick(self, filepath: str) -> None:
        """Save the species tree to a Newick file.

        Raises:
            ValueError: If writing fails.
        """
        ...

    def to_svg(
        self,
        filepath: Optional[str] = None,
        open_browser: bool = False,
        internal_names: bool = True,
        color: Optional[str] = None,
        fontsize: Optional[float] = None,
        thickness: Optional[float] = None,
        symbol_size: Optional[float] = None,
        background: Optional[str] = None,
        landscape: bool = False,
        sampled_species_names: Optional[List[str]] = None,
        keep_color: str = "green",
        has_descendant_color: str = "orange",
        discard_color: str = "grey",
    ) -> str:
        """Generate an SVG visualization of the species tree using thirdkind.

        Requires ``thirdkind`` to be installed (``cargo install thirdkind``).

        Args:
            filepath: Path to save the SVG file. If None, only returns the
                SVG as a string.
            open_browser: Open the SVG in a web browser.
            internal_names: Display internal node names.
            color: Color for the tree (e.g. ``"blue"``, ``"#4A38C4"``).
            fontsize: Font size for node labels.
            thickness: Thickness of tree lines.
            symbol_size: Size of event symbols.
            background: Background color.
            landscape: Display in landscape orientation.
            sampled_species_names: Species leaf names to keep; when provided,
                node labels are colored by their NodeMark.
            keep_color: Color for Keep nodes.
            has_descendant_color: Color for HasDescendant nodes.
            discard_color: Color for Discard nodes.

        Returns:
            The SVG content as a string.

        Raises:
            ValueError: If thirdkind is not installed or fails.
        """
        ...

    def display(
        self,
        internal_names: bool = True,
        color: Optional[str] = None,
        fontsize: Optional[float] = None,
        thickness: Optional[float] = None,
        symbol_size: Optional[float] = None,
        background: Optional[str] = None,
        landscape: bool = False,
        sampled_species_names: Optional[List[str]] = None,
        keep_color: str = "green",
        has_descendant_color: str = "orange",
        discard_color: str = "grey",
    ) -> object:
        """Display the species tree visualization in a Jupyter notebook.

        Requires ``thirdkind`` and IPython/Jupyter.  Accepts the same styling
        options as ``to_svg()``.

        Returns:
            An ``IPython.display.SVG`` object.

        Raises:
            ValueError: If thirdkind is not installed or fails.
        """
        ...

    def save_bd_events_csv(
        self,
        filepath: str,
        eps: Optional[float] = None,
    ) -> None:
        """Save birth-death events to a CSV file.

        Raises:
            ValueError: If event generation or writing fails.
        """
        ...

    def get_bd_events(
        self,
        eps: Optional[float] = None,
    ) -> dict:
        """Get birth-death events as a dictionary.

        Returns:
            A dict with keys ``time``, ``node_name``, ``event_type``,
            ``child1_name``, ``child2_name``.

        Raises:
            ValueError: If event generation fails.
        """
        ...

    def get_ltt_data(
        self,
        eps: Optional[float] = None,
    ) -> dict:
        """Get Lineages Through Time (LTT) data for plotting.

        Returns:
            A dict with keys ``times`` and ``lineages``.

        Raises:
            ValueError: If event generation fails.
        """
        ...

    def plot_ltt(
        self,
        filepath: Optional[str] = None,
        title: Optional[str] = None,
        xlabel: Optional[str] = None,
        ylabel: Optional[str] = None,
    ) -> None:
        """Plot Lineages Through Time (LTT) using matplotlib.

        Args:
            filepath: Path to save the plot. If None, displays interactively.
            title: Plot title.
            xlabel: X-axis label.
            ylabel: Y-axis label.

        Raises:
            ValueError: If plotting fails.
        """
        ...

    def simulate_dtl(
        self,
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
        near_transfer_rate: Optional[float] = None,
        near_transfer_alpha: Optional[float] = None,
        near_transfer_replacement: Optional[float] = None,
    ) -> GeneTree:
        """Simulate a gene tree along this species tree using the DTL model.

        Args:
            lambda_d: Duplication rate per unit time.
            lambda_t: Transfer rate per unit time.
            lambda_l: Loss rate per unit time.
            transfer_alpha: Distance decay for assortative transfers
                (None = uniform).
            replacement_transfer: Probability of replacement transfer
                (0.0--1.0).
            require_extant: If True, retry until a tree with extant genes
                is produced.
            seed: Random seed for reproducibility.
            near_transfer_rate, near_transfer_alpha, near_transfer_replacement: A second
                kind of transfer (all three or none), on top of ``lambda_t``, with its own
                rate per unit time, distance decay and replacement probability. With a large
                alpha: frequent exchange between close relatives only.

        Returns:
            A GeneTree containing the simulated gene tree.

        Raises:
            ValueError: If rates are invalid or simulation fails.
        """
        ...

    def simulate_dtl_batch(
        self,
        n: int,
        lambda_d: Union[float, List[float]],
        lambda_t: Union[float, List[float]],
        lambda_l: Union[float, List[float]],
        max_alive_copies: Optional[int],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
        near_transfer_rate: Optional[float] = None,
        near_transfer_alpha: Optional[float] = None,
        near_transfer_replacement: Optional[float] = None,
    ) -> GeneForest:
        """Simulate multiple gene trees efficiently with shared pre-computed data.

        Faster than calling ``simulate_dtl`` multiple times. Each rate is one number for all
        gene trees, or a list with one value per gene tree.

        Args:
            n: Number of gene trees to simulate.
            lambda_d: Duplication rate per unit time.
            lambda_t: Transfer rate per unit time.
            lambda_l: Loss rate per unit time.
            max_alive_copies: Required (no default). None: no ceiling. A number: abandon a history
                as soon as more than this many gene copies are alive at once; abandoned histories
                are left out of the forest and their draw positions listed in its
                ``abandoned_draws``. A batch with no abandoned history is identical to the batch
                without a ceiling. Not with ``require_extant``.
            transfer_alpha: Distance decay for assortative transfers.
            replacement_transfer: Probability of replacement transfer.
            require_extant: If True, only include trees with extant genes.
            seed: Random seed for reproducibility.
            near_transfer_rate, near_transfer_alpha, near_transfer_replacement: A second
                kind of transfer (all three or none), on top of ``lambda_t``, with its own
                rate per unit time, distance decay and replacement probability. With a large
                alpha: frequent exchange between close relatives only.

        Returns:
            A GeneForest containing the simulated gene trees.

        Raises:
            ValueError: If rates are invalid or simulation fails.
        """
        ...

    def simulate_dtl_batch_parallel(
        self,
        seeds: List[int],
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float],
        replacement_transfer: Optional[float],
        max_alive_copies: Optional[int],
        per_species: bool,
        n_threads: int,
    ) -> GeneForest:
        """Simulate one gene tree per seed on ``n_threads`` threads.

        Gene tree ``i`` draws from its own random stream seeded with ``seeds[i]``, so the batch
        is the same for any ``n_threads``. Every argument is required.

        Args:
            seeds: One seed per gene tree.
            lambda_d: Duplication rate per unit time.
            lambda_t: Transfer rate per unit time.
            lambda_l: Loss rate per unit time.
            transfer_alpha: Distance decay for assortative transfers; None: uniform.
            replacement_transfer: Probability of replacement transfer; None: additive only.
            max_alive_copies: None: no ceiling. A number: abandon a history as soon as more than
                this many gene copies are alive at once; the positions of abandoned seeds are in
                the forest's ``abandoned_draws``.
            per_species: False: rates per gene copy (as ``simulate_dtl``). True: rates per
                living species (as ``simulate_dtl_per_species``).
            n_threads: Number of threads (at least 1). The caller reuses its last worker
                pool when the effective size matches. Single-seed and one-thread calls
                run inline.

        Raises:
            ValueError: If rates are invalid, n_threads is 0, or a simulation fails.
        """
        ...

    def simulate_dtl_per_species(
        self,
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneTree:
        """Simulate a gene tree using the Zombi-style per-species DTL model.

        Each living species contributes to the proposal rate. A proposal
        that hits an empty species leaves the population unchanged.

        Args:
            lambda_d: Duplication rate per species per unit time.
            lambda_t: Transfer rate per species per unit time.
            lambda_l: Loss rate per species per unit time.
            transfer_alpha: Distance decay for assortative transfers.
            replacement_transfer: Probability of replacement transfer.
            require_extant: If True, retry until at least one extant gene
                exists.
            seed: Random seed for reproducibility.

        Returns:
            A GeneTree containing the simulated gene tree.

        Raises:
            ValueError: If rates are invalid or simulation fails.
        """
        ...

    def simulate_dtl_per_species_batch(
        self,
        n: int,
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneForest:
        """Simulate multiple gene trees using the Zombi-style per-species DTL model.

        Faster than calling ``simulate_dtl_per_species`` multiple times.

        Args:
            n: Number of gene trees to simulate.
            lambda_d: Duplication rate per species per unit time.
            lambda_t: Transfer rate per species per unit time.
            lambda_l: Loss rate per species per unit time.
            transfer_alpha: Distance decay for assortative transfers.
            replacement_transfer: Probability of replacement transfer.
            require_extant: If True, only include trees with extant genes.
            seed: Random seed for reproducibility.

        Returns:
            A GeneForest containing the simulated gene trees.

        Raises:
            ValueError: If rates are invalid or simulation fails.
        """
        ...

    def simulate_dtl_iter(
        self,
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        n: int = 1,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> DtlSimIter:
        """Create a lazy iterator that generates gene trees one at a time (per-gene-copy model).

        Each call to ``next()`` runs one Gillespie simulation and yields a
        GeneTree.  Only one gene tree lives in memory at a time.

        Args:
            lambda_d: Duplication rate per unit time.
            lambda_t: Transfer rate per unit time.
            lambda_l: Loss rate per unit time.
            transfer_alpha: Distance decay for assortative transfers.
            replacement_transfer: Probability of replacement transfer.
            n: Number of gene trees to generate.
            require_extant: If True, retry until a tree with extant genes
                is produced.
            seed: Random seed for reproducibility.

        Returns:
            A DtlSimIter that implements the Python iterator protocol.

        Raises:
            ValueError: If rates are invalid.
        """
        ...

    def simulate_dtl_per_species_iter(
        self,
        lambda_d: float,
        lambda_t: float,
        lambda_l: float,
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        n: int = 1,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> DtlSimIter:
        """Create a lazy iterator that generates gene trees one at a time (per-species model).

        In the per-species (Zombi-style) model, the DTL proposal rate scales
        with the number of living species. Empty species skip the proposal.

        Args:
            lambda_d: Duplication rate per species per unit time.
            lambda_t: Transfer rate per species per unit time.
            lambda_l: Loss rate per species per unit time.
            transfer_alpha: Distance decay for assortative transfers.
            replacement_transfer: Probability of replacement transfer.
            n: Number of gene trees to generate.
            require_extant: If True, retry until a tree with extant genes
                is produced.
            seed: Random seed for reproducibility.

        Returns:
            A DtlSimIter that implements the Python iterator protocol.

        Raises:
            ValueError: If rates are invalid.
        """
        ...

    def simulate_dtl_with_branch_rates(
        self,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneTree:
        """Simulate a DTL gene tree with full branch-specific rates."""
        ...

    def simulate_dtl_batch_with_branch_rates(
        self,
        n: int,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneForest:
        """Simulate a DTL batch with full branch-specific rates."""
        ...

    def simulate_dtl_iter_with_branch_rates(
        self,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        n: int = 1,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> DtlSimIter:
        """Create a lazy per-gene DTL iterator with full branch-specific rates."""
        ...

    def simulate_dtl_per_species_with_branch_rates(
        self,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneTree:
        """Simulate a per-species DTL gene tree with full branch-specific rates."""
        ...

    def simulate_dtl_per_species_batch_with_branch_rates(
        self,
        n: int,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> GeneForest:
        """Simulate a per-species DTL batch with full branch-specific rates."""
        ...

    def simulate_dtl_per_species_iter_with_branch_rates(
        self,
        lambda_d: List[float],
        lambda_t: List[float],
        lambda_l: List[float],
        origination_probability: List[float],
        transfer_alpha: Optional[float] = None,
        replacement_transfer: Optional[float] = None,
        n: int = 1,
        require_extant: bool = False,
        seed: Optional[int] = None,
    ) -> DtlSimIter:
        """Create a lazy per-species DTL iterator with full branch-specific rates."""
        ...

    def pairwise_distances(
        self,
        distance_type: str,
        leaves_only: bool = True,
    ) -> pd.DataFrame:
        """Compute all pairwise distances between nodes in the species tree.

        Args:
            distance_type: ``"topological"`` (number of edges) or ``"metric"``
                (sum of branch lengths).
            leaves_only: If True, only compute distances between leaf nodes.

        Returns:
            A pandas DataFrame with columns: ``node1``, ``node2``,
            ``distance``.

        Raises:
            ValueError: If distance_type is invalid.
        """
        ...

    def save_pairwise_distances_csv(
        self,
        filepath: str,
        distance_type: str,
        leaves_only: bool = True,
    ) -> None:
        """Save pairwise distances between nodes to a CSV file.

        Args:
            filepath: Path to save the CSV file.
            distance_type: ``"topological"`` or ``"metric"``.
            leaves_only: If True, only compute distances between leaf nodes.

        Raises:
            ValueError: If distance_type is invalid or writing fails.
        """
        ...

    def compute_ghost_lengths(
        self,
        sampled_leaf_names: List[str],
    ) -> pd.DataFrame:
        """Compute ghost branch lengths for a sampled species tree.

        The ghost length of a sampled-tree branch is the sum of branch
        lengths of all non-sampled nodes in the complete tree that project
        onto that branch.

        Args:
            sampled_leaf_names: Names of species leaves to keep.

        Returns:
            A pandas DataFrame with columns: ``node_index``, ``node_name``,
            ``ghost_length``.
        """
        ...

    def compute_induced_transfers(
        self,
        sampled_leaf_names: List[str],
        transfers: List[Tuple[float, int, str, str]],
        mode: str = "projection",
        remove_undetectable: bool = False,
    ) -> pd.DataFrame:
        """Compute induced transfers from an externally-supplied list of events.

        Mirrors :py:meth:`GeneTree.compute_induced_transfers`, but takes the
        transfer events as input instead of pulling them from a simulated
        gene tree. Use this when the events come from a file or another
        simulator.

        Args:
            sampled_leaf_names: Names of species leaves to keep.
            transfers: List of ``(time, gene_id, donor_species_name,
                recipient_species_name)`` tuples.
            mode: ``"projection"`` or ``"damien"``. ``"induced_tr"``
                requires a complete gene history and is only supported by
                :py:meth:`GeneTree.compute_induced_transfers`.
            remove_undetectable: Whether to filter undetectable transfers.

        Returns:
            A pandas DataFrame with columns: ``time``, ``gene_id``,
            ``from_species_complete``, ``to_species_complete``,
            ``from_species_sampled``, ``to_species_sampled``.

        Raises:
            ValueError: If a species name is not found or projection fails.
        """
        ...

class SpeciesNode:
    """A single node from a species tree."""

    @property
    def name(self) -> str:
        """Node name."""
        ...

    @property
    def index(self) -> int:
        """Node index in the tree."""
        ...

    @property
    def depth(self) -> Optional[float]:
        """Node depth (distance from root)."""
        ...

    @property
    def length(self) -> float:
        """Branch length to parent."""
        ...

    @property
    def left_child(self) -> Optional[int]:
        """Left child index, or None for leaves."""
        ...

    @property
    def right_child(self) -> Optional[int]:
        """Right child index, or None for leaves."""
        ...

    @property
    def parent(self) -> Optional[int]:
        """Parent index, or None for root."""
        ...

    @property
    def bd_event(self) -> Optional[str]:
        """Birth-death event type, or None for parsed trees."""
        ...

class SpeciesTreeIter:
    """Iterator over species tree nodes in a given traversal order."""

    def __iter__(self) -> SpeciesTreeIter: ...
    def __next__(self) -> SpeciesNode: ...

class GeneTree:
    """A gene tree simulated under the DTL model (or parsed from file).

    Contains the reconciled gene tree with species mapping, event annotations,
    and a reference to the associated species tree. A simulated family has
    a complete event history. Operations that need the full named tree
    construct it once, on demand.
    """

    @property
    def species_tree(self) -> SpeciesTree:
        """Species tree indexed by the species_node and recipient columns."""
        ...

    def to_numpy(self, columns: Optional[Sequence[str]] = None) -> Dict[str, np.ndarray]:
        """Numeric node columns by default. Request 'name' for gene labels."""
        ...

    def to_arrow(self, columns: Optional[Sequence[str]] = None) -> pa.Table:
        """The same node columns as to_numpy, using Arrow nulls."""
        ...

    def to_newick(self) -> str:
        """Convert the gene tree to Newick format.

        Raises:
            ValueError: If conversion fails.
        """
        ...

    def save_newick(self, filepath: str) -> None:
        """Save the gene tree to a Newick file.

        Raises:
            ValueError: If writing fails.
        """
        ...

    def num_nodes(self) -> int:
        """Get the number of nodes in the gene tree."""
        ...

    def num_extant(self) -> int:
        """Get the number of extant genes (leaves that survived, not losses)."""
        ...

    def count_events(self) -> Dict[str, int]:
        """Get the number of events by type.

        Returns:
            Dict with keys: ``speciations``, ``duplications``, ``transfers``,
            ``losses``, ``leaves``.
        """
        ...

    def extant_gene_names(self) -> List[str]:
        """Get names of extant genes (genes that survived to present)."""
        ...

    def find_node_index(self, name: str) -> int:
        """Return the first gene node with this exact name, or raise ValueError."""
        ...

    def sample_extant(self) -> GeneTree:
        """Sample the gene tree by keeping only genes from extant species.

        Returns a new gene tree containing only the induced subtree of
        extant genes.

        Every kept transfer keeps its ``recipient`` (``to_csv``).

        Raises:
            ValueError: If no extant genes to sample, or if the gene tree was
                simulated on a species tree without birth-death annotations
                (from ``parse_species_tree``), which does not say which species
                are extinct: use ``sample_by_species_names`` there.
        """
        ...

    def sample_by_names(self, names: List[str]) -> GeneTree:
        """Sample the gene tree by keeping only genes with the specified names.

        Args:
            names: List of gene names to keep.

        Raises:
            ValueError: If no matching genes found.
        """
        ...

    def sample_by_species_names(self, species_names: List[str]) -> GeneTree:
        """Sample the gene tree by keeping only genes from the specified species.

        Gene leaves are matched to species by the naming convention
        ``speciesName_geneId``.

        Args:
            species_names: List of species names to keep.

        Raises:
            ValueError: If no genes found for the specified species.
        """
        ...

    def to_xml(self) -> str:
        """Export the reconciled tree to RecPhyloXML format as a string."""
        ...

    def save_xml(self, filepath: str) -> None:
        """Save the reconciled tree to a RecPhyloXML file.

        Raises:
            ValueError: If writing fails.
        """
        ...

    def to_svg(
        self,
        filepath: Optional[str] = None,
        open_browser: bool = False,
        gene_colors: Optional[str] = None,
        species_color: Optional[str] = None,
        internal_gene_names: bool = False,
        internal_species_names: bool = False,
        gene_fontsize: Optional[float] = None,
        species_fontsize: Optional[float] = None,
        gene_thickness: Optional[float] = None,
        species_thickness: Optional[float] = None,
        symbol_size: Optional[float] = None,
        background: Optional[str] = None,
        landscape: bool = False,
        fill_species: bool = False,
        gene_only: bool = False,
        sampled_species_names: Optional[List[str]] = None,
        keep_color: str = "green",
        has_descendant_color: str = "orange",
        discard_color: str = "grey",
        color_transfers_by: Optional[str] = None,
    ) -> str:
        """Generate an SVG visualization of the reconciled tree using thirdkind.

        Requires ``thirdkind`` to be installed (``cargo install thirdkind``).

        Args:
            filepath: Path to save the SVG file.
            open_browser: Open the SVG in a web browser.
            gene_colors: Comma-separated colors for gene trees.
            species_color: Color for the species tree.
            internal_gene_names: Display internal gene node names.
            internal_species_names: Display internal species node names.
            gene_fontsize: Font size for gene tree labels.
            species_fontsize: Font size for species tree labels.
            gene_thickness: Thickness of gene tree lines.
            species_thickness: Thickness of species tree lines.
            symbol_size: Size of event symbols.
            background: Background color.
            landscape: Display in landscape orientation.
            fill_species: Fill the species tree.
            gene_only: Show only the gene tree (Newick mode).
            sampled_species_names: Species leaf names for NodeMark coloring.
            keep_color: Color for Keep nodes.
            has_descendant_color: Color for HasDescendant nodes.
            discard_color: Color for Discard nodes.
            color_transfers_by: ``"donor"`` or ``"recipient"`` to color
                transfers by NodeMark.

        Returns:
            The SVG content as a string.

        Raises:
            ValueError: If thirdkind is not installed or fails.
        """
        ...

    def display(
        self,
        gene_colors: Optional[str] = None,
        species_color: Optional[str] = None,
        internal_gene_names: bool = False,
        internal_species_names: bool = False,
        gene_fontsize: Optional[float] = None,
        species_fontsize: Optional[float] = None,
        gene_thickness: Optional[float] = None,
        species_thickness: Optional[float] = None,
        symbol_size: Optional[float] = None,
        background: Optional[str] = None,
        landscape: bool = False,
        fill_species: bool = False,
        gene_only: bool = False,
        sampled_species_names: Optional[List[str]] = None,
        keep_color: str = "green",
        has_descendant_color: str = "orange",
        discard_color: str = "grey",
        color_transfers_by: Optional[str] = None,
    ) -> object:
        """Display the reconciled tree visualization in a Jupyter notebook.

        Requires ``thirdkind`` and IPython/Jupyter.  Accepts the same
        styling options as ``to_svg()``.

        Returns:
            An ``IPython.display.SVG`` object.

        Raises:
            ValueError: If thirdkind is not installed or fails.
        """
        ...

    def to_csv(
        self,
        filepath: Optional[str] = None,
    ) -> pd.DataFrame:
        """Export gene tree data as a pandas DataFrame.

        Columns: ``node_id``, ``name``, ``parent``, ``left_child``,
        ``left_child_name``, ``right_child``, ``right_child_name``,
        ``length``, ``depth``, ``species_node``, ``species_node_left``,
        ``species_node_right``, ``event``, ``recipient``. ``node_id``,
        ``length`` and ``depth`` are numeric. The other columns are text.

        ``depth`` is the node's time from the species tree's origin. Unknown
        depths are missing. The file preserves the full precision of depths
        and writes lengths with six decimal places. Use ``save_csv`` for
        file-only export without pandas.

        At a transfer of a simulated tree, the left child is the copy that stays
        in the donor (the node's own ``species_node``) and the right child is the
        copy that lands in the recipient. ``recipient`` is the species node the
        transferred copy landed in (empty for the other events, and when not
        known: a tree read from a file whose event history could not be
        rebuilt). It survives ``sample_extant`` and the other sampling methods,
        whereas ``species_node_right`` of a pruned tree is the species of the
        next surviving node below the transfer, which can lie further down than
        the recipient.

        Args:
            filepath: Optional path to save as CSV file.

        Returns:
            A pandas DataFrame with the gene tree data.

        Raises:
            ValueError: If writing fails.
        """
        ...

    def save_csv(self, filepath: str) -> None:
        """Write the same labeled CSV as ``to_csv(filepath)`` without pandas.

        Returns None. Raises ValueError if the file cannot be written.
        """
        ...

    def transfers(self) -> pd.DataFrame:
        """Return a DataFrame of transfer events."""
        ...

    def transfers_by_clade(self) -> pd.DataFrame:
        """Transfers with donor/recipient as naming-invariant species CLADES.

        Columns: ``donor_species``, ``recipient_species`` (names), and
        ``donor_clade``, ``recipient_clade`` (frozensets of descendant species
        leaf names). The recipient is the child species that differs from the
        donor. Clade keys let transfers be matched across differently-labelled
        species trees without re-deriving descendant-leaf sets in Python.
        """
        ...

    def duplications(self) -> pd.DataFrame:
        """Return a DataFrame of duplication events."""
        ...

    def losses(self) -> pd.DataFrame:
        """Return a DataFrame of loss events."""
        ...

    def speciations(self) -> pd.DataFrame:
        """Return a DataFrame of speciation events."""
        ...

    def leaves(self) -> pd.DataFrame:
        """Return a DataFrame of leaf events."""
        ...

    def pairwise_distances(
        self,
        distance_type: str,
        leaves_only: bool = True,
    ) -> pd.DataFrame:
        """Compute all pairwise distances between nodes in the gene tree.

        Args:
            distance_type: ``"topological"`` or ``"metric"``.
            leaves_only: If True, only compute distances between leaf nodes.

        Returns:
            A pandas DataFrame with columns: ``node1``, ``node2``,
            ``distance``.

        Raises:
            ValueError: If distance_type is invalid.
        """
        ...

    def save_pairwise_distances_csv(
        self,
        filepath: str,
        distance_type: str,
        leaves_only: bool = True,
    ) -> None:
        """Save pairwise distances between nodes in the gene tree to a CSV file.

        Args:
            filepath: Path to save the CSV file.
            distance_type: ``"topological"`` or ``"metric"``.
            leaves_only: If True, only compute distances between leaf nodes.

        Raises:
            ValueError: If distance_type is invalid or writing fails.
        """
        ...

    def compute_induced_transfers(
        self,
        sampled_leaf_names: List[str],
        mode: str = "projection",
        remove_undetectable: bool = False,
    ) -> pd.DataFrame:
        """Compute induced transfers on a sampled species tree.

        Args:
            sampled_leaf_names: Names of species leaves to keep.
            mode: ``"projection"``, ``"damien"``, or ``"induced_tr"``.
                ``"induced_tr"`` uses the complete copy-resolved gene history.
            remove_undetectable: Whether to filter undetectable transfers.

        Returns:
            A pandas DataFrame with columns: ``time``, ``gene_id``,
            ``from_species_complete``, ``to_species_complete``,
            ``from_species_sampled``, ``to_species_sampled`` (species-tree /
            sampled-tree node indices) and the corresponding names
            ``from_species_complete_name``, ``to_species_complete_name``,
            ``from_species_sampled_name``, ``to_species_sampled_name``.

        Works on both simulated reconciliations (with ``dtl_events``) and parsed
        reconciliations (e.g. from RecPhyloXML / AleRax): for the latter the
        Transfer events are reconstructed from the per-node event and species
        mappings, so no simulated DTL event history is required.
        """
        ...

    def compare_reconciliation(
        self,
        other: GeneTree,
    ) -> ReconciliationComparison:
        """Compare this reconciliation (truth) against another (inferred).

        Args:
            other: The inferred reconciliation to compare against.

        Returns:
            A ReconciliationComparison with accuracy metrics.

        Raises:
            ValueError: If trees cannot be compared.
        """
        ...

    def compare_reconciliation_multi(
        self,
        samples: List[GeneTree],
    ) -> MultiSampleComparison:
        """Compare this reconciliation (truth) against multiple inferred samples.

        Args:
            samples: List of inferred reconciliations.

        Returns:
            A MultiSampleComparison with per-sample and consensus accuracy.

        Raises:
            ValueError: If trees cannot be compared.
        """
        ...

    def rf_distance(
        self,
        other: GeneTree,
        rooted: bool = False,
    ) -> int:
        """Compute Robinson-Foulds distance to another gene tree.

        Loss nodes are automatically stripped before comparison.

        Args:
            other: The other gene tree.
            rooted: If True, compare rooted clades. If False (default),
                compare unrooted bipartitions.

        Returns:
            The RF distance (number of differing splits).

        Raises:
            ValueError: If comparison fails.
        """
        ...

    def unrooted_topology_hash(
        self,
        unlabeled: bool = False,
        extant_only: bool = True,
    ) -> int:
        """Compute a stable hash for this gene-tree topology.

        Args:
            unlabeled: If True, ignore leaf names and hash only the unrooted
                tree shape.
            extant_only: If True, hash only the extant induced subtree,
                matching ``rf_distance()`` behavior.

        Raises:
            ValueError: If topology hashing fails.
        """
        ...

class DtlSimIter:
    """Lazy iterator for DTL gene tree simulation.

    Generates one gene tree per ``next()`` call using the Gillespie algorithm.
    Created by ``SpeciesTree.simulate_dtl_iter()`` or
    ``SpeciesTree.simulate_dtl_per_species_iter()``.
    """

    @property
    def remaining(self) -> int:
        """Number of simulations remaining."""
        ...

    @property
    def total(self) -> int:
        """Total number of simulations requested."""
        ...

    @property
    def completed(self) -> int:
        """Number of simulations completed so far."""
        ...

    def __iter__(self) -> DtlSimIter: ...

    def __next__(self) -> GeneTree:
        """Generate the next gene tree.

        Raises:
            ValueError: If the simulation fails.
            StopIteration: When all requested simulations are done.
        """
        ...

    def __len__(self) -> int: ...

    def single(self) -> GeneTree:
        """Run a single simulation and return the result directly.

        Raises:
            ValueError: If no simulations remain or the simulation fails.
        """
        ...

    def to_numpy(
        self,
        columns: Optional[Sequence[str]] = None,
        *,
        level: Literal["node", "family"] = "node",
        limit: Optional[int] = None,
    ) -> Dict[str, np.ndarray]:
        """Consume up to limit families, or all remaining draws, into NumPy columns."""
        ...

    def to_arrow(
        self,
        columns: Optional[Sequence[str]] = None,
        *,
        level: Literal["node", "family"] = "node",
        limit: Optional[int] = None,
    ) -> pa.Table:
        """Consume up to limit families, or all remaining draws, into a PyArrow Table."""
        ...

    def collect_all(self) -> GeneForest:
        """Collect all remaining simulations into a GeneForest.

        Warning: this loads all trees into memory at once.
        """
        ...

    def save_xml(self, dir: str) -> None:
        """Save each remaining gene tree as RecPhyloXML to the given directory.

        Files are named ``gene_0000.xml``, ``gene_0001.xml``, etc.

        Raises:
            ValueError: If writing fails.
        """
        ...

    def save_newick(self, dir: str) -> None:
        """Save each remaining gene tree as Newick to the given directory.

        Files are named ``gene_0000.nwk``, ``gene_0001.nwk``, etc.
        Newick format does not preserve reconciliation information.

        Raises:
            ValueError: If writing fails.
        """
        ...

class GeneForest:
    """A collection of gene trees associated with a single species tree.

    Provides methods for pruning by species tree or species leaf names,
    reconciliation with ALERax, and batch access to gene trees.
    """

    def __init__(
        self,
        species_tree: SpeciesTree,
        gene_trees: List[GeneTree],
    ) -> None:
        """Create a new GeneForest from a species tree and list of gene trees."""
        ...

    @property
    def abandoned_draws(self) -> List[int]:
        """Draw positions of the histories ``simulate_dtl_batch`` abandoned at its
        ``max_alive_copies`` ceiling (not in the forest); empty for any other forest."""
        ...

    def __len__(self) -> int:
        """Number of gene trees in the forest."""
        ...

    def __getitem__(self, idx: int) -> GeneTree:
        """Get a gene tree by index.

        Raises:
            ValueError: If index is out of range.
        """
        ...

    @property
    def species_tree(self) -> SpeciesTree:
        """Get the species tree."""
        ...

    @property
    def family_names(self) -> List[str]:
        """Family names in retained tree order."""
        ...

    def to_numpy(
        self,
        columns: Optional[Sequence[str]] = None,
        *,
        level: Literal["node", "family"] = "node",
    ) -> Dict[str, np.ndarray]:
        """One array per selected column, with one row per node or per family."""
        ...

    def to_arrow(
        self,
        columns: Optional[Sequence[str]] = None,
        *,
        level: Literal["node", "family"] = "node",
    ) -> pa.Table:
        """The same node or family columns as to_numpy, using Arrow nulls."""
        ...

    @property
    def gene_trees(self) -> List[GeneTree]:
        """Get all gene trees."""
        ...

    def sample_extant(self) -> GeneForest:
        """Return a new forest with each gene tree pruned to extant leaves only.

        Gene trees with zero extant leaves are dropped.

        Raises:
            ValueError: If sampling fails.
        """
        ...

    def prune_to_species_tree(self, target: SpeciesTree) -> GeneForest:
        """Prune the forest to match a target species tree.

        The target species tree's leaves must be a subset of this forest's
        species tree leaves.

        Raises:
            ValueError: If pruning fails.
        """
        ...

    def sample_leaves(self, names: List[str]) -> GeneForest:
        """Sample leaves and filter all trees accordingly.

        Args:
            names: List of species leaf names to keep.

        Raises:
            ValueError: If sampling fails.
        """
        ...

    def reconcile_with_alerax(
        self,
        output_dir: Optional[str] = None,
        num_samples: int = 100,
        model: str = "PER-FAMILY",
        gene_tree_rooting: Optional[str] = None,
        seed: Optional[int] = None,
        keep_output: bool = False,
        alerax_path: str = "alerax",
    ) -> AleRaxForestResult:
        """Reconcile the gene forest with ALERax.

        Runs ALERax on all gene trees, parses all results, and auto-renames
        species tree nodes back to their original names.

        Args:
            output_dir: Output directory (default: temp directory).
            num_samples: Number of reconciliation samples per family.
            model: ``"PER-FAMILY"`` or ``"GLOBAL"``.
            gene_tree_rooting: Gene tree rooting strategy.
            seed: Random seed for reproducibility.
            keep_output: Preserve ALERax output files.
            alerax_path: Path to ``alerax`` executable.

        Returns:
            An AleRaxForestResult containing reconciliation data for eligible
            families and skipped-family metadata for too-small families.

        Raises:
            ValueError: If reconciliation fails.
        """
        ...

    def __iter__(self) -> Iterator[GeneTree]: ...

class AleRaxResult:
    """Result of ALERax reconciliation for a gene family.

    Contains all reconciliation samples, estimated evolutionary rates,
    log-likelihood, and summary statistics.
    """

    @property
    def gene_trees(self) -> List[GeneTree]:
        """All reconciliation samples (typically 100)."""
        ...

    @property
    def duplication_rate(self) -> float:
        """Estimated duplication rate."""
        ...

    @property
    def loss_rate(self) -> float:
        """Estimated loss rate."""
        ...

    @property
    def transfer_rate(self) -> float:
        """Estimated transfer rate."""
        ...

    @property
    def likelihood(self) -> float:
        """Log-likelihood of the reconciliation."""
        ...

    @property
    def statistics(self) -> ReconciliationStatistics:
        """Summary statistics across all reconciliation samples."""
        ...

class SkippedAleRaxFamily:
    """Gene family skipped before ALERax execution."""

    @property
    def family_name(self) -> str:
        """Family name."""
        ...

    @property
    def leaf_count(self) -> int:
        """Number of gene-tree leaves."""
        ...

    @property
    def species_count(self) -> int:
        """Number of distinct mapped species."""
        ...

    @property
    def reason(self) -> str:
        """Reason the family was skipped."""
        ...

class AleRaxForestResult:
    """Comprehensive result of reconciling a GeneForest with ALERax.

    Contains per-family results, skipped-family metadata, aggregate species
    event counts, and total transfers.
    """

    @property
    def family_results(self) -> Dict[str, AleRaxResult]:
        """Per-family reconciliation results."""
        ...

    @property
    def output_dir(self) -> Optional[str]:
        """Output directory path, if preserved."""
        ...

    @property
    def skipped_families(self) -> List[SkippedAleRaxFamily]:
        """Families skipped because they do not meet ALERax input requirements."""
        ...

    def mean_species_event_counts(
        self,
        family_name: str,
    ) -> pd.DataFrame:
        """Get mean species event counts for a specific family as a pandas DataFrame.

        Columns: ``species_label``, ``speciations``, ``duplications``,
        ``losses``, ``transfers``, ``presence``, ``origination``, ``copies``,
        ``singletons``, ``transfers_to``.

        Raises:
            ValueError: If family_name is not found.
        """
        ...

    @property
    def total_species_event_counts(self) -> pd.DataFrame:
        """Get total (aggregate) species event counts as a pandas DataFrame.

        Columns: ``species_label``, ``speciations``, ``duplications``,
        ``losses``, ``transfers``, ``presence``, ``origination``, ``copies``,
        ``singletons``, ``transfers_to``.
        """
        ...

    @property
    def total_transfers(self) -> pd.DataFrame:
        """Get total (aggregate) transfers as a pandas DataFrame.

        Columns: ``source``, ``destination``, ``count``.
        """
        ...

    def family_names(self) -> List[str]:
        """List all family names."""
        ...

class EventCounts:
    """Event counts from reconciliation analysis."""

    @property
    def speciations(self) -> float:
        """Number of speciation events."""
        ...

    @property
    def speciation_losses(self) -> float:
        """Number of speciation loss events."""
        ...

    @property
    def duplications(self) -> float:
        """Number of duplication events."""
        ...

    @property
    def duplication_losses(self) -> float:
        """Number of duplication loss events."""
        ...

    @property
    def transfers(self) -> float:
        """Number of transfer events."""
        ...

    @property
    def transfer_losses(self) -> float:
        """Number of transfer loss events."""
        ...

    @property
    def losses(self) -> float:
        """Number of loss events."""
        ...

    @property
    def leaves(self) -> float:
        """Number of leaf nodes."""
        ...

class ReconciliationStatistics:
    """Summary statistics for reconciliation analysis."""

    @property
    def mean_event_counts(self) -> EventCounts:
        """Mean event counts across all samples."""
        ...

    @property
    def mean_transfers(self) -> Dict[str, Dict[str, float]]:
        """Mean transfers between species pairs.

        Structure: ``{source_species: {dest_species: mean_count}}``.
        """
        ...

    @property
    def events_per_species(self) -> Dict[str, EventCounts]:
        """Mean events per species node.

        Structure: ``{species_name: EventCounts}``.
        """
        ...

    def transfers_df(self) -> pd.DataFrame:
        """Returns a pandas DataFrame of mean transfers between species pairs.

        Columns: ``source``, ``destination``, ``mean_count``.
        """
        ...

    def events_df(self) -> pd.DataFrame:
        """Returns a pandas DataFrame of mean events per species.

        Columns: ``species``, ``speciations``, ``speciation_losses``,
        ``duplications``, ``duplication_losses``, ``transfers``,
        ``transfer_losses``, ``losses``, ``leaves``.
        """
        ...

class ReconciliationComparison:
    """Result of comparing two reconciliations (truth vs inferred).

    Provides accuracy metrics, per-node details, and confusion matrix.
    """

    @property
    def mapping_accuracy(self) -> float:
        """Fraction of correctly inferred species mappings."""
        ...

    @property
    def event_accuracy(self) -> float:
        """Fraction of correctly inferred events."""
        ...

    @property
    def both_accuracy(self) -> float:
        """Fraction of nodes correct on both mapping and event."""
        ...

    @property
    def nodes_compared(self) -> int:
        """Number of nodes matched by clade (topology agreement)."""
        ...

    @property
    def correct_mappings(self) -> int:
        """Number of correct species mappings."""
        ...

    @property
    def correct_events(self) -> int:
        """Number of correct events."""
        ...

    @property
    def mappings_evaluated(self) -> int:
        """Number of nodes where mapping was evaluable."""
        ...

    @property
    def unmatched_truth_clades(self) -> int:
        """Number of truth clades not found in inferred tree."""
        ...

    @property
    def unmatched_inferred_clades(self) -> int:
        """Number of inferred clades not found in truth tree."""
        ...

    @property
    def leaf_check(self) -> Tuple[int, int]:
        """Leaf mapping sanity check: ``(correct, total)``."""
        ...

    def to_dataframe(self) -> pd.DataFrame:
        """Per-node comparison as a pandas DataFrame.

        Columns: ``truth_node_idx``, ``truth_node_name``,
        ``inferred_node_idx``, ``inferred_node_name``, ``clade``,
        ``truth_species``, ``inferred_species``, ``truth_event``,
        ``inferred_event``, ``mapping_correct``, ``event_correct``.
        """
        ...

    def confusion_matrix(self) -> pd.DataFrame:
        """Event confusion matrix as a pandas DataFrame.

        Columns: ``truth_event``, ``inferred_event``, ``count``.
        """
        ...

    def to_svg(
        self,
        truth_color: str = "green",
        inferred_color: str = "red",
        internal_gene_names: bool = False,
        internal_species_names: bool = True,
        landscape: bool = False,
        fill_species: bool = True,
        species_color: str = "#cccccc",
        species_fontsize: float = 40.0,
        background: str = "white",
    ) -> str:
        """Generate SVG showing both reconciliations overlaid on the same species tree.

        Returns:
            The post-processed SVG string.

        Raises:
            ValueError: If trees are not available or thirdkind fails.
        """
        ...

    def display(
        self,
        truth_color: str = "green",
        inferred_color: str = "red",
        internal_gene_names: bool = False,
        internal_species_names: bool = True,
        landscape: bool = False,
        fill_species: bool = True,
        species_color: str = "#cccccc",
        species_fontsize: float = 40.0,
        background: str = "white",
    ) -> object:
        """Display both reconciliations overlaid in a Jupyter notebook.

        Returns:
            An ``IPython.display.SVG`` object.

        Raises:
            ValueError: If trees are not available or thirdkind fails.
        """
        ...

class MultiSampleComparison:
    """Result of comparing truth against multiple reconciliation samples.

    Provides per-sample metrics, consensus comparison, and mean accuracies.
    """

    @property
    def mean_mapping_accuracy(self) -> float:
        """Mean mapping accuracy across all samples."""
        ...

    @property
    def mean_event_accuracy(self) -> float:
        """Mean event accuracy across all samples."""
        ...

    @property
    def num_samples(self) -> int:
        """Number of samples compared."""
        ...

    @property
    def consensus(self) -> ReconciliationComparison:
        """Consensus comparison (majority vote across samples)."""
        ...

    @property
    def sample_mapping_accuracies(self) -> List[float]:
        """Per-sample mapping accuracies."""
        ...

    @property
    def sample_event_accuracies(self) -> List[float]:
        """Per-sample event accuracies."""
        ...

    def get_sample(self, index: int) -> ReconciliationComparison:
        """Get the comparison for a specific sample index.

        Raises:
            ValueError: If index is out of range.
        """
        ...

# The classes above are also available under their old "Py"-prefixed names
# (PySpeciesTree, PyGeneTree, ...). Those aliases point at the same objects and
# are kept only so existing scripts keep working. Use the unprefixed names.
