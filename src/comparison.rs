// Comparing two trees, to see whether they are identical.
// + Reconciliation accuracy comparison (clade-based).

use crate::error::RustreeError;
use crate::node::{rectree::Event, FlatTree, RecTree};
use std::collections::{BTreeMap, BTreeSet, HashMap, HashSet};

// ============================================================================
// Topology comparison (existing)
// ============================================================================

/// The children of a node, in `[left, right]` order, without heap allocation.
///
/// A `FlatTree` node has either zero or two children, so a two-slot buffer is
/// always enough; `children_of` is called several times per node during a
/// comparison, and a `Vec` per call showed up as pure allocator noise.
#[derive(Clone, Copy, Debug)]
struct Children {
    buf: [usize; 2],
    len: usize,
}

impl Children {
    fn as_slice(&self) -> &[usize] {
        &self.buf[..self.len]
    }

    fn as_mut_slice(&mut self) -> &mut [usize] {
        &mut self.buf[..self.len]
    }
}

/// Returns the child indices of `index`, in `[left, right]` order.
///
/// Child indices are validated here so that every caller can index the arena
/// with them directly; a corrupt arena yields `RustreeError::Index` rather than
/// panicking somewhere further downstream.
fn children_of(tree: &FlatTree, index: usize) -> Result<Children, RustreeError> {
    let node = tree.nodes.get(index).ok_or_else(|| {
        RustreeError::Index(format!(
            "Node index {index} is out of bounds for comparison"
        ))
    })?;
    let mut children = Children {
        buf: [0; 2],
        len: 0,
    };
    for child in [node.left_child, node.right_child].into_iter().flatten() {
        if child >= tree.nodes.len() {
            return Err(RustreeError::Index(format!(
                "Node {index} has child index {child}, which is out of bounds for comparison"
            )));
        }
        children.buf[children.len] = child;
        children.len += 1;
    }
    Ok(children)
}

/// For every node, the index of the node holding the lexicographically smallest
/// leaf name in its subtree.
///
/// Used to order siblings canonically so that comparison is O(n) rather than
/// the O(2^h) of trying both child orderings at every internal node. Computed
/// in one iterative post-order sweep, so tree depth costs heap, not call stack.
fn min_leaf_indices(tree: &FlatTree) -> Result<Vec<usize>, RustreeError> {
    let n = tree.nodes.len();
    let mut order: Vec<usize> = Vec::with_capacity(n);
    let mut stack = vec![tree.root];
    while let Some(index) = stack.pop() {
        if order.len() > n {
            return Err(RustreeError::Tree(
                "Cycle detected while comparing trees".to_string(),
            ));
        }
        order.push(index);
        stack.extend_from_slice(children_of(tree, index)?.as_slice());
    }

    // Reversing yields an order in which every node follows its descendants.
    let mut min_leaf = vec![usize::MAX; n];
    for &index in order.iter().rev() {
        let children = children_of(tree, index)?;
        min_leaf[index] = match children.len {
            0 => index,
            _ => children
                .as_slice()
                .iter()
                .map(|&c| min_leaf[c])
                .min_by(|&a, &b| tree.nodes[a].name.cmp(&tree.nodes[b].name))
                .unwrap_or(index),
        };
    }
    Ok(min_leaf)
}

/// Returns a leaf name that occurs on more than one leaf, if any.
///
/// Scanned in arena order so the reported name is deterministic.
/// Unnamed leaves are exempt: the Newick grammar admits them (`(,)`) and
/// RecPhyloXML clades default to an empty name, so rejecting them would refuse
/// trees this crate itself produces. They remain subject to the ambiguity
/// described on [`compare_trees`], which is the behaviour that predates the
/// uniqueness check.
fn duplicate_leaf_name(tree: &FlatTree) -> Option<String> {
    let mut seen: HashSet<&str> = HashSet::with_capacity(tree.nodes.len());
    for node in &tree.nodes {
        if node.left_child.is_none()
            && node.right_child.is_none()
            && !node.name.is_empty()
            && !seen.insert(&node.name)
        {
            return Some(node.name.clone());
        }
    }
    None
}

/// Compares two trees for equality, ignoring the order of children.
///
/// # Precondition: leaf names must be unique
///
/// Sibling subtrees are matched by the name of their smallest leaf, which is
/// only a well-defined pairing when leaf names are unique. Two sibling subtrees
/// sharing their smallest leaf name cannot be told apart by that key, and the
/// comparison would then silently pair them in arena order and report equal
/// trees as different. Rather than return that wrong answer, a tree with a
/// repeated leaf name is rejected with `RustreeError::Validation`.
///
/// Unnamed leaves (an empty name) are exempt from this check, since the Newick
/// grammar admits them and RecPhyloXML clades default to one; a tree carrying
/// several of them can still return a false negative when siblings are flipped,
/// which is the long-standing behaviour.
///
/// (Trying both pairings on a tie instead would be exponential in the number of
/// tied siblings, and every caller in this crate compares trees whose leaves are
/// genuinely distinct taxa, so the precondition is cheap to meet and cheap to
/// check. Internal node names may repeat freely.)
///
/// The traversal is iterative and therefore safe at any depth.
///
/// When `use_lengths` is true, branch lengths must additionally agree to within
/// `tol`.
pub fn compare_trees(
    t1: &FlatTree,
    t2: &FlatTree,
    use_lengths: bool,
    tol: f64,
) -> Result<bool, RustreeError> {
    for tree in [t1, t2] {
        if let Some(name) = duplicate_leaf_name(tree) {
            return Err(RustreeError::Validation(format!(
                "compare_trees requires unique leaf names, but leaf name '{name}' occurs more \
                 than once; sibling subtrees cannot be matched unambiguously"
            )));
        }
    }

    let min1 = min_leaf_indices(t1)?;
    let min2 = min_leaf_indices(t2)?;

    let mut stack = vec![(t1.root, t2.root)];
    let mut visited = 0usize;
    let limit = t1.nodes.len();

    while let Some((a, b)) = stack.pop() {
        // Bounds before the cycle guard, so that a corrupt or empty arena is
        // reported as the index error it is rather than as a spurious cycle.
        let na = t1.nodes.get(a).ok_or_else(|| {
            RustreeError::Index(format!("Node index {a} is out of bounds for comparison"))
        })?;
        let nb = t2.nodes.get(b).ok_or_else(|| {
            RustreeError::Index(format!("Node index {b} is out of bounds for comparison"))
        })?;

        visited += 1;
        if visited > limit {
            return Err(RustreeError::Tree(
                "Cycle detected while comparing trees".to_string(),
            ));
        }

        if na.name != nb.name {
            return Ok(false);
        }
        if use_lengths && (na.length - nb.length).abs() > tol {
            return Ok(false);
        }

        let mut ca = children_of(t1, a)?;
        let mut cb = children_of(t2, b)?;
        if ca.len != cb.len {
            return Ok(false);
        }

        match ca.len {
            0 => continue,
            2 => {
                ca.as_mut_slice()
                    .sort_by(|&x, &y| t1.nodes[min1[x]].name.cmp(&t1.nodes[min1[y]].name));
                cb.as_mut_slice()
                    .sort_by(|&x, &y| t2.nodes[min2[x]].name.cmp(&t2.nodes[min2[y]].name));
                stack.push((ca.buf[0], cb.buf[0]));
                stack.push((ca.buf[1], cb.buf[1]));
            }
            k => {
                return Err(RustreeError::Tree(format!(
                    "Invalid binary tree: node '{}' has {} children (expected 0 or 2)",
                    na.name, k
                )))
            }
        }
    }
    Ok(true)
}

/// Convenience wrapper for topology-only comparison (ignores branch lengths).
///
/// Shares the unique-leaf-name precondition of [`compare_trees`].
pub fn compare_trees_topology(t1: &FlatTree, t2: &FlatTree) -> Result<bool, RustreeError> {
    compare_trees(t1, t2, false, 0.0)
}

// ============================================================================
// Reconciliation accuracy comparison
// ============================================================================

/// Value of [`NodeComparison::inferred_node_idx`] on consensus rows, which
/// summarise many samples and therefore have no single inferred node.
///
/// The Python binding decodes this sentinel into `None`, so the field stays a
/// plain `usize` rather than an `Option<usize>`.
pub const NO_SINGLE_INFERRED_NODE: usize = usize::MAX;

/// Per-node comparison detail.
#[derive(Clone, Debug)]
pub struct NodeComparison {
    /// The clade (set of descendant extant leaf names) identifying this node
    pub clade: BTreeSet<String>,
    /// Node index in the truth gene tree
    pub truth_node_idx: usize,
    /// Node name in the truth gene tree
    pub truth_node_name: String,
    /// Node index in the inferred gene tree, or [`NO_SINGLE_INFERRED_NODE`]
    pub inferred_node_idx: usize,
    /// Node name in the inferred gene tree
    pub inferred_node_name: String,
    /// Species name from truth tree (None if mapping unknown)
    pub truth_species: Option<String>,
    /// Species name from inferred tree (None if mapping unknown)
    pub inferred_species: Option<String>,
    /// Event from truth tree
    pub truth_event: Event,
    /// Event from inferred tree
    pub inferred_event: Event,
    /// Whether species mapping was correct (None if either side unknown)
    pub mapping_correct: Option<bool>,
    /// Whether event was correct
    pub event_correct: bool,
}

/// Result of comparing two reconciliations (truth vs inferred).
#[derive(Clone, Debug)]
pub struct ReconciliationComparison {
    /// Number of nodes matched by clade
    pub nodes_compared: usize,
    /// Number of correct species mappings (among evaluated)
    pub correct_mappings: usize,
    /// Number of correct events
    pub correct_events: usize,
    /// Number of nodes correct on both mapping and event
    pub correct_both: usize,
    /// Number of nodes where both sides had species info
    pub mappings_evaluated: usize,
    /// Per-node comparison details, ordered by clade
    pub node_details: Vec<NodeComparison>,
    /// Confusion matrix: (truth_event, predicted_event) -> count
    pub event_confusion: HashMap<(Event, Event), usize>,
    /// Leaf mapping sanity check: correct count
    pub leaf_correct: usize,
    /// Leaf mapping sanity check: total leaves
    pub leaf_total: usize,
    /// Number of truth clades not found in inferred tree (topology mismatches)
    pub unmatched_truth_clades: usize,
    /// Number of inferred clades not found in truth tree
    pub unmatched_inferred_clades: usize,
}

/// One clade matched between the truth and the inferred (or consensus) side.
struct MatchedNode<'a> {
    clade: &'a BTreeSet<String>,
    truth_node_idx: usize,
    truth_node_name: String,
    inferred_node_idx: usize,
    inferred_node_name: String,
    truth_species: Option<String>,
    inferred_species: Option<String>,
    truth_event: &'a Event,
    inferred_event: &'a Event,
    truth_species_clade: Option<&'a BTreeSet<String>>,
    inferred_species_clade: Option<&'a BTreeSet<String>>,
}

impl ReconciliationComparison {
    /// An all-zero comparison for a truth tree with `leaf_total` extant leaves.
    fn empty(leaf_total: usize) -> Self {
        Self {
            nodes_compared: 0,
            correct_mappings: 0,
            correct_events: 0,
            correct_both: 0,
            mappings_evaluated: 0,
            node_details: Vec::new(),
            event_confusion: HashMap::new(),
            leaf_correct: 0,
            leaf_total,
            unmatched_truth_clades: 0,
            unmatched_inferred_clades: 0,
        }
    }

    /// Scores one matched clade and appends its per-node row.
    fn record(&mut self, matched: MatchedNode<'_>) {
        self.nodes_compared += 1;

        let event_correct = matched.truth_event == matched.inferred_event;
        let mapping_correct = match (matched.truth_species_clade, matched.inferred_species_clade) {
            (Some(truth_clade), Some(inferred_clade)) => {
                self.mappings_evaluated += 1;
                let correct = truth_clade == inferred_clade;
                if correct {
                    self.correct_mappings += 1;
                }
                Some(correct)
            }
            _ => None,
        };

        if event_correct {
            self.correct_events += 1;
        }
        if event_correct && mapping_correct == Some(true) {
            self.correct_both += 1;
        }

        *self
            .event_confusion
            .entry((matched.truth_event.clone(), matched.inferred_event.clone()))
            .or_insert(0) += 1;

        self.node_details.push(NodeComparison {
            clade: matched.clade.clone(),
            truth_node_idx: matched.truth_node_idx,
            truth_node_name: matched.truth_node_name,
            inferred_node_idx: matched.inferred_node_idx,
            inferred_node_name: matched.inferred_node_name,
            truth_species: matched.truth_species,
            inferred_species: matched.inferred_species,
            truth_event: matched.truth_event.clone(),
            inferred_event: matched.inferred_event.clone(),
            mapping_correct,
            event_correct,
        });
    }

    /// Fraction of correctly inferred species mappings.
    pub fn mapping_accuracy(&self) -> f64 {
        if self.mappings_evaluated == 0 {
            return 0.0;
        }
        self.correct_mappings as f64 / self.mappings_evaluated as f64
    }

    /// Fraction of correctly inferred events.
    pub fn event_accuracy(&self) -> f64 {
        if self.nodes_compared == 0 {
            return 0.0;
        }
        self.correct_events as f64 / self.nodes_compared as f64
    }

    /// Fraction of nodes correct on both mapping and event.
    pub fn both_accuracy(&self) -> f64 {
        if self.mappings_evaluated == 0 {
            return 0.0;
        }
        self.correct_both as f64 / self.mappings_evaluated as f64
    }
}

/// Result of comparing truth against multiple reconciliation samples.
#[derive(Clone, Debug)]
pub struct MultiSampleComparison {
    /// Per-sample comparisons
    pub per_sample: Vec<ReconciliationComparison>,
    /// Consensus comparison (majority vote across samples per clade)
    pub consensus: ReconciliationComparison,
    /// Mean mapping accuracy across samples
    pub mean_mapping_accuracy: f64,
    /// Mean event accuracy across samples
    pub mean_event_accuracy: f64,
}

// ============================================================================
// Internal helpers
// ============================================================================

/// Find indices of extant leaves (Event::Leaf) in the gene tree.
fn extant_leaf_indices(tree: &FlatTree, event_mapping: &[Event]) -> HashSet<usize> {
    tree.nodes
        .iter()
        .enumerate()
        .filter(|(i, n)| {
            n.left_child.is_none() && n.right_child.is_none() && event_mapping[*i] == Event::Leaf
        })
        .map(|(i, _)| i)
        .collect()
}

/// Build a mapping from clade (set of extant leaf names) to node index.
///
/// One post-order sweep accumulating each node's extant descendants into its
/// parent, in the same shape as `build_species_clades`. Accumulating leaf
/// *indices* rather than matching on names means a loss or extinct leaf that
/// happens to share a name with an extant leaf is not counted into any clade.
///
/// A node with no extant descendants gets no entry, which is exactly the set of
/// nodes a `mark_nodes_postorder` sweep would mark `Discard`.
///
/// When multiple nodes share the same clade (e.g., SL/DL chains in ALERax),
/// keeps the most rootward one (post-order, so the last insert wins).
///
/// The map is ordered, so everything downstream of it — including the
/// `node_details` row order that becomes the pandas DataFrame row order — is
/// reproducible from run to run.
fn build_extant_clade_map(
    tree: &FlatTree,
    event_mapping: &[Event],
) -> BTreeMap<BTreeSet<String>, usize> {
    let extant_indices = extant_leaf_indices(tree, event_mapping);
    let mut clades: Vec<BTreeSet<String>> = vec![BTreeSet::new(); tree.nodes.len()];
    let mut map = BTreeMap::new();

    for idx in tree.postorder_indices() {
        let node = &tree.nodes[idx];
        let mut clade = BTreeSet::new();
        if node.left_child.is_none() && node.right_child.is_none() {
            if extant_indices.contains(&idx) {
                clade.insert(node.name.clone());
            }
        } else {
            for child in [node.left_child, node.right_child].into_iter().flatten() {
                clade.extend(clades[child].iter().cloned());
            }
        }

        if !clade.is_empty() {
            map.insert(clade.clone(), idx);
        }
        clades[idx] = clade;
    }

    map
}

/// Get species name for a gene node, or None if mapping is absent.
fn species_name_for(rec_tree: &RecTree, gene_node_idx: usize) -> Option<String> {
    rec_tree.node_mapping[gene_node_idx]
        .map(|sp_idx| rec_tree.species_tree.nodes[sp_idx].name.clone())
}

/// Precompute species clade (set of descendant leaf names) for each species node.
/// Used for comparing species mappings across different species tree instances.
fn build_species_clades(species_tree: &FlatTree) -> Vec<BTreeSet<String>> {
    let mut clades = vec![BTreeSet::new(); species_tree.nodes.len()];
    let postorder = species_tree.postorder_indices();
    for &idx in &postorder {
        let node = &species_tree.nodes[idx];
        if node.left_child.is_none() && node.right_child.is_none() {
            clades[idx].insert(node.name.clone());
        } else {
            if let Some(left) = node.left_child {
                let left_clade = clades[left].clone();
                clades[idx].extend(left_clade);
            }
            if let Some(right) = node.right_child {
                let right_clade = clades[right].clone();
                clades[idx].extend(right_clade);
            }
        }
    }
    clades
}

/// Everything about one reconciliation that a comparison needs, computed once.
///
/// `compare_reconciliations_multi` compares one truth against many samples, so
/// the truth side is prepared once and reused instead of being rebuilt per
/// sample.
struct PreparedRec<'a> {
    rec: &'a RecTree,
    /// Names of the extant (Event::Leaf) gene leaves.
    extant: BTreeSet<String>,
    /// Extant leaf name -> gene node index, first match in arena order.
    extant_leaf_by_name: HashMap<String, usize>,
    /// Extant-leaf clade -> most rootward gene node carrying it.
    clade_map: BTreeMap<BTreeSet<String>, usize>,
    /// Leaf-name clade of every species node, for cross-tree mapping equality.
    species_clades: Vec<BTreeSet<String>>,
}

impl<'a> PreparedRec<'a> {
    fn new(rec: &'a RecTree) -> Self {
        let extant_indices = extant_leaf_indices(&rec.gene_tree, &rec.event_mapping);
        let mut sorted_indices: Vec<usize> = extant_indices.iter().copied().collect();
        sorted_indices.sort_unstable();

        let mut extant = BTreeSet::new();
        let mut extant_leaf_by_name = HashMap::with_capacity(sorted_indices.len());
        for idx in sorted_indices {
            let name = &rec.gene_tree.nodes[idx].name;
            extant.insert(name.clone());
            extant_leaf_by_name.entry(name.clone()).or_insert(idx);
        }

        Self {
            rec,
            extant,
            extant_leaf_by_name,
            clade_map: build_extant_clade_map(&rec.gene_tree, &rec.event_mapping),
            species_clades: build_species_clades(&rec.species_tree),
        }
    }

    /// Species clade of a gene node, or None if the mapping is absent.
    fn species_clade(&self, gene_node_idx: usize) -> Option<&BTreeSet<String>> {
        self.rec.node_mapping[gene_node_idx].map(|sp_idx| &self.species_clades[sp_idx])
    }

    fn species_name(&self, gene_node_idx: usize) -> Option<String> {
        species_name_for(self.rec, gene_node_idx)
    }

    fn event(&self, gene_node_idx: usize) -> &Event {
        &self.rec.event_mapping[gene_node_idx]
    }

    fn node_name(&self, gene_node_idx: usize) -> String {
        self.rec.gene_tree.nodes[gene_node_idx].name.clone()
    }
}

/// Stable ordinal of an event.
///
/// `Event` lives in `node::rectree` and derives no `Ord`, so votes are keyed on
/// this ordinal instead. It is exhaustive on purpose: adding a variant there is
/// a compile error here.
pub(crate) fn event_rank(event: &Event) -> u8 {
    match event {
        Event::Speciation => 0,
        Event::Duplication => 1,
        Event::Transfer => 2,
        Event::Loss => 3,
        Event::Leaf => 4,
    }
}

/// Inverse of [`event_rank`]; only ever called on ranks it produced.
fn event_from_rank(rank: u8) -> Event {
    match rank {
        0 => Event::Speciation,
        1 => Event::Duplication,
        2 => Event::Transfer,
        3 => Event::Loss,
        _ => Event::Leaf,
    }
}

/// Returns the key with the most votes.
///
/// **Tie-break:** the smallest key in the map's own ordering wins — the
/// lexicographically smallest species clade, or the lowest [`event_rank`]
/// (speciation < duplication < transfer < loss < leaf). Ties are routine (a
/// 50/50 split over an even number of samples), so this must not be left to
/// iteration order: `HashMap` + `max_by_key` returned the *last* maximum in
/// hash order, which reseeds per process and made the consensus — and therefore
/// `correct_events` and `mapping_accuracy()` — differ between runs of the same
/// binary on the same input.
fn majority_vote<K: Ord + Clone>(votes: &BTreeMap<K, usize>) -> Option<K> {
    let mut best: Option<(&K, usize)> = None;
    for (key, &count) in votes {
        let better = match best {
            Some((_, best_count)) => count > best_count,
            None => true,
        };
        if better {
            best = Some((key, count));
        }
    }
    best.map(|(key, _)| key.clone())
}

// ============================================================================
// Public API
// ============================================================================

/// Compare two reconciliations by matching nodes via their extant leaf clades.
///
/// Both trees must have the same set of extant leaves (leaves with Event::Leaf).
/// The truth tree should typically come from simulation + `sample_extant()`.
/// The inferred tree typically comes from ALERax reconciliation.
///
/// Returns per-node comparison details and aggregate accuracy metrics.
pub fn compare_reconciliations(
    truth: &RecTree,
    inferred: &RecTree,
) -> Result<ReconciliationComparison, RustreeError> {
    compare_prepared(&PreparedRec::new(truth), &PreparedRec::new(inferred))
}

fn compare_prepared(
    truth: &PreparedRec<'_>,
    inferred: &PreparedRec<'_>,
) -> Result<ReconciliationComparison, RustreeError> {
    // Verify same extant leaf sets
    if truth.extant != inferred.extant {
        let only_truth: Vec<_> = truth.extant.difference(&inferred.extant).take(5).collect();
        let only_inf: Vec<_> = inferred.extant.difference(&truth.extant).take(5).collect();
        return Err(RustreeError::Validation(format!(
            "Extant leaf sets differ: truth has {}, inferred has {}. \
             Only in truth (first 5): {:?}. Only in inferred (first 5): {:?}",
            truth.extant.len(),
            inferred.extant.len(),
            only_truth,
            only_inf
        )));
    }

    let mut comparison = ReconciliationComparison::empty(truth.extant.len());

    // Leaf mapping sanity check (by species clade)
    for leaf_name in &truth.extant {
        let truth_leaf_idx = truth.extant_leaf_by_name.get(leaf_name);
        let inf_leaf_idx = inferred.extant_leaf_by_name.get(leaf_name);

        if let (Some(&ti), Some(&ii)) = (truth_leaf_idx, inf_leaf_idx) {
            let truth_sp_clade = truth.species_clade(ti);
            let inf_sp_clade = inferred.species_clade(ii);
            if truth_sp_clade.is_some() && truth_sp_clade == inf_sp_clade {
                comparison.leaf_correct += 1;
            }
        }
    }

    // Compare internal + leaf nodes by clade
    for (clade, &truth_idx) in &truth.clade_map {
        let Some(&inf_idx) = inferred.clade_map.get(clade) else {
            comparison.unmatched_truth_clades += 1;
            continue;
        };

        comparison.record(MatchedNode {
            clade,
            truth_node_idx: truth_idx,
            truth_node_name: truth.node_name(truth_idx),
            inferred_node_idx: inf_idx,
            inferred_node_name: inferred.node_name(inf_idx),
            truth_species: truth.species_name(truth_idx),
            inferred_species: inferred.species_name(inf_idx),
            truth_event: truth.event(truth_idx),
            inferred_event: inferred.event(inf_idx),
            // Compare species mappings by clade, which is robust to truth and
            // inferred referencing different species tree instances.
            truth_species_clade: truth.species_clade(truth_idx),
            inferred_species_clade: inferred.species_clade(inf_idx),
        });
    }

    // Count inferred clades not in truth
    for clade in inferred.clade_map.keys() {
        if !truth.clade_map.contains_key(clade) {
            comparison.unmatched_inferred_clades += 1;
        }
    }

    Ok(comparison)
}

/// Compare truth reconciliation against multiple inferred samples.
///
/// Computes per-sample metrics and a consensus comparison where
/// the species mapping and event for each clade are determined by
/// majority vote across all samples (see [`majority_vote`] for how ties are
/// resolved).
pub fn compare_reconciliations_multi(
    truth: &RecTree,
    samples: &[RecTree],
) -> Result<MultiSampleComparison, RustreeError> {
    if samples.is_empty() {
        return Err(RustreeError::Validation(
            "No samples to compare".to_string(),
        ));
    }

    // The truth side is identical for every sample, so prepare it once instead
    // of rebuilding its clade map, extant set and species clades per sample.
    let truth_prepared = PreparedRec::new(truth);

    // For each clade, collect votes across samples using species clades (not names)
    let mut species_clade_votes: BTreeMap<BTreeSet<String>, BTreeMap<BTreeSet<String>, usize>> =
        BTreeMap::new();
    let mut species_name_for_clade: BTreeMap<BTreeSet<String>, BTreeMap<BTreeSet<String>, String>> =
        BTreeMap::new();
    let mut event_votes: BTreeMap<BTreeSet<String>, BTreeMap<u8, usize>> = BTreeMap::new();
    let mut per_sample: Vec<ReconciliationComparison> = Vec::with_capacity(samples.len());

    // One pass per sample: score it and collect its votes off the same prepared
    // side, then drop it, so only one sample's clade map is alive at a time.
    for sample in samples {
        let sample = PreparedRec::new(sample);
        per_sample.push(compare_prepared(&truth_prepared, &sample)?);

        for (clade, &inf_idx) in &sample.clade_map {
            if !truth_prepared.clade_map.contains_key(clade) {
                continue; // Only vote on clades present in truth
            }

            if let Some(sp_clade) = sample.species_clade(inf_idx) {
                *species_clade_votes
                    .entry(clade.clone())
                    .or_default()
                    .entry(sp_clade.clone())
                    .or_insert(0) += 1;
                // Store the species name for display
                if let Some(sp_name) = sample.species_name(inf_idx) {
                    species_name_for_clade
                        .entry(clade.clone())
                        .or_default()
                        .entry(sp_clade.clone())
                        .or_insert(sp_name);
                }
            }

            *event_votes
                .entry(clade.clone())
                .or_default()
                .entry(event_rank(sample.event(inf_idx)))
                .or_insert(0) += 1;
        }
    }

    // Mean accuracies
    let mean_mapping_accuracy =
        per_sample.iter().map(|c| c.mapping_accuracy()).sum::<f64>() / per_sample.len() as f64;
    let mean_event_accuracy =
        per_sample.iter().map(|c| c.event_accuracy()).sum::<f64>() / per_sample.len() as f64;

    // Build consensus comparison
    let mut consensus = ReconciliationComparison::empty(truth_prepared.extant.len());

    // Leaf sanity check (same as single sample, using first sample)
    consensus.leaf_correct = per_sample[0].leaf_correct;

    for (clade, &truth_idx) in &truth_prepared.clade_map {
        // Get majority-vote species clade
        let consensus_sp_clade = species_clade_votes.get(clade).and_then(majority_vote);
        // Get the display name for the winning species clade
        let consensus_sp = consensus_sp_clade.as_ref().and_then(|sc| {
            species_name_for_clade
                .get(clade)
                .and_then(|m| m.get(sc).cloned())
        });

        // Get majority-vote event
        let consensus_event = event_votes
            .get(clade)
            .and_then(majority_vote)
            .map(event_from_rank);

        let Some(cons_event) = consensus_event else {
            consensus.unmatched_truth_clades += 1;
            continue;
        };

        consensus.record(MatchedNode {
            clade,
            truth_node_idx: truth_idx,
            truth_node_name: truth_prepared.node_name(truth_idx),
            inferred_node_idx: NO_SINGLE_INFERRED_NODE,
            inferred_node_name: String::new(),
            truth_species: truth_prepared.species_name(truth_idx),
            inferred_species: consensus_sp,
            truth_event: truth_prepared.event(truth_idx),
            inferred_event: &cons_event,
            truth_species_clade: truth_prepared.species_clade(truth_idx),
            inferred_species_clade: consensus_sp_clade.as_ref(),
        });
    }

    Ok(MultiSampleComparison {
        per_sample,
        consensus,
        mean_mapping_accuracy,
        mean_event_accuracy,
    })
}

// ============================================================================
// Tests
// ============================================================================

#[cfg(test)]
mod tests {
    use super::*;
    use crate::node::{rectree::Event, FlatNode, FlatTree, RecTree};
    use std::sync::Arc;

    /// Build a simple species tree: (A, B)root
    fn make_species_tree() -> FlatTree {
        FlatTree {
            nodes: vec![
                FlatNode {
                    name: "root".into(),
                    left_child: Some(1),
                    right_child: Some(2),
                    parent: None,
                    depth: None,
                    length: 0.0,
                    bd_event: None,
                },
                FlatNode {
                    name: "A".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
                FlatNode {
                    name: "B".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
            ],
            root: 0,
        }
    }

    /// Build a gene tree: ((a1, a2), b1)
    /// Mapped as: a1->A, a2->A, b1->B, internal1->A (dup), root->root (spec)
    fn make_truth_gene_tree(species: &Arc<FlatTree>) -> RecTree {
        let gene_tree = FlatTree {
            nodes: vec![
                // 0: root (speciation at root)
                FlatNode {
                    name: "root".into(),
                    left_child: Some(1),
                    right_child: Some(4),
                    parent: None,
                    depth: None,
                    length: 0.0,
                    bd_event: None,
                },
                // 1: internal (duplication in A)
                FlatNode {
                    name: "dup_A".into(),
                    left_child: Some(2),
                    right_child: Some(3),
                    parent: Some(0),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 2: leaf a1
                FlatNode {
                    name: "A_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 3: leaf a2
                FlatNode {
                    name: "A_2".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 4: leaf b1
                FlatNode {
                    name: "B_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
            ],
            root: 0,
        };
        // species indices: root=0, A=1, B=2
        let node_mapping = vec![Some(0), Some(1), Some(1), Some(1), Some(2)];
        let event_mapping = vec![
            Event::Speciation,
            Event::Duplication,
            Event::Leaf,
            Event::Leaf,
            Event::Leaf,
        ];
        RecTree::new(Arc::clone(species), gene_tree, node_mapping, event_mapping)
    }

    #[test]
    fn test_compare_identical() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);
        let inferred = make_truth_gene_tree(&sp);

        let result = compare_reconciliations(&truth, &inferred).unwrap();
        assert_eq!(result.mapping_accuracy(), 1.0);
        assert_eq!(result.event_accuracy(), 1.0);
        assert_eq!(result.both_accuracy(), 1.0);
        assert_eq!(result.leaf_correct, 3);
        assert_eq!(result.leaf_total, 3);
        assert_eq!(result.unmatched_truth_clades, 0);
    }

    #[test]
    fn test_compare_wrong_event() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // Inferred: same tree but duplication is marked as speciation
        let mut inferred = make_truth_gene_tree(&sp);
        inferred.event_mapping[1] = Event::Speciation; // was Duplication

        let result = compare_reconciliations(&truth, &inferred).unwrap();
        assert_eq!(result.mapping_accuracy(), 1.0); // mappings still correct
                                                    // 5 nodes total, all matched by clade. 4 correct events, 1 wrong.
        assert_eq!(result.correct_events, 4);
        assert_eq!(result.nodes_compared, 5);
    }

    #[test]
    fn test_compare_wrong_mapping() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // Inferred: duplication node mapped to B instead of A
        let mut inferred = make_truth_gene_tree(&sp);
        inferred.node_mapping[1] = Some(2); // mapped to B instead of A

        let result = compare_reconciliations(&truth, &inferred).unwrap();
        // 5 nodes compared, 4 correct mappings (one wrong), 5 correct events
        assert_eq!(result.correct_mappings, 4);
        assert_eq!(result.mappings_evaluated, 5);
        assert_eq!(result.correct_events, 5);
    }

    #[test]
    fn test_compare_with_loss_nodes() {
        // Inferred tree has extra loss nodes (like ALERax output)
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // Inferred: same topology + a loss node under root (SL pattern)
        // Tree: ((a1, a2)dup, (b1, LOSS)sl)root
        let gene_tree = FlatTree {
            nodes: vec![
                // 0: root (speciation)
                FlatNode {
                    name: "root".into(),
                    left_child: Some(1),
                    right_child: Some(4),
                    parent: None,
                    depth: None,
                    length: 0.0,
                    bd_event: None,
                },
                // 1: duplication in A
                FlatNode {
                    name: "dup_A".into(),
                    left_child: Some(2),
                    right_child: Some(3),
                    parent: Some(0),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 2: A_1
                FlatNode {
                    name: "A_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 3: A_2
                FlatNode {
                    name: "A_2".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                // 4: SL node (speciation, one child survives, one is loss)
                FlatNode {
                    name: "sl_B".into(),
                    left_child: Some(5),
                    right_child: Some(6),
                    parent: Some(0),
                    depth: None,
                    length: 0.8,
                    bd_event: None,
                },
                // 5: B_1
                FlatNode {
                    name: "B_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(4),
                    depth: None,
                    length: 0.2,
                    bd_event: None,
                },
                // 6: loss
                FlatNode {
                    name: "loss_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(4),
                    depth: None,
                    length: 0.2,
                    bd_event: None,
                },
            ],
            root: 0,
        };
        let node_mapping = vec![
            Some(0),
            Some(1),
            Some(1),
            Some(1),
            Some(2),
            Some(2),
            Some(2),
        ];
        let event_mapping = vec![
            Event::Speciation,
            Event::Duplication,
            Event::Leaf,
            Event::Leaf,
            Event::Speciation,
            Event::Leaf,
            Event::Loss,
        ];
        let inferred = RecTree::new(Arc::clone(&sp), gene_tree, node_mapping, event_mapping);

        let result = compare_reconciliations(&truth, &inferred).unwrap();
        // Clades in truth: {A_1}=leaf, {A_2}=leaf, {B_1}=leaf, {A_1,A_2}=dup, {A_1,A_2,B_1}=root
        // Clades in inferred: same leaves, {A_1,A_2}=dup, {B_1}=SL node (overwritten to idx 4),
        //   {A_1,A_2,B_1}=root
        // The SL node (idx 4) has clade {B_1} and overwrites the leaf B_1 (idx 5).
        // So comparing {B_1}: truth event=Leaf (idx 4 in truth), inferred event=Speciation (idx 4 in inferred)
        // Wait, {B_1} clade: in truth it maps to the leaf B_1. In inferred, it maps to SL node (idx 4).
        // The SL node event is Speciation. Truth leaf event is Leaf. So event differs.
        //
        // Actually: the SL pattern means B_1's clade appears for both the SL node and the B_1 leaf.
        // In postorder, leaf B_1 (idx 5) comes before SL (idx 4). So the map overwrites to idx 4.
        // So {B_1} → idx 4 (SL, Speciation event, species B).
        // In truth: {B_1} → idx 4 (B_1 leaf, Leaf event, species B).
        // Mapping: both B → correct. Event: Leaf vs Speciation → wrong.
        assert_eq!(result.nodes_compared, 5);
        assert_eq!(result.correct_mappings, 5); // all mappings correct
        assert_eq!(result.correct_events, 4); // SL vs Leaf mismatch
    }

    #[test]
    fn test_compare_different_leaves() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // Inferred with different leaf set
        let gene_tree = FlatTree {
            nodes: vec![
                FlatNode {
                    name: "root".into(),
                    left_child: Some(1),
                    right_child: Some(2),
                    parent: None,
                    depth: None,
                    length: 0.0,
                    bd_event: None,
                },
                FlatNode {
                    name: "A_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
                FlatNode {
                    name: "C_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
            ],
            root: 0,
        };
        let inferred = RecTree::new(
            Arc::clone(&sp),
            gene_tree,
            vec![Some(0), Some(1), Some(2)],
            vec![Event::Speciation, Event::Leaf, Event::Leaf],
        );

        let result = compare_reconciliations(&truth, &inferred);
        assert!(result.is_err());
    }

    #[test]
    fn test_compare_multi_identical() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);
        let samples = vec![
            make_truth_gene_tree(&sp),
            make_truth_gene_tree(&sp),
            make_truth_gene_tree(&sp),
        ];

        let result = compare_reconciliations_multi(&truth, &samples).unwrap();
        assert_eq!(result.per_sample.len(), 3);
        assert_eq!(result.mean_mapping_accuracy, 1.0);
        assert_eq!(result.mean_event_accuracy, 1.0);
        assert_eq!(result.consensus.mapping_accuracy(), 1.0);
        assert_eq!(result.consensus.event_accuracy(), 1.0);
    }

    #[test]
    fn test_compare_multi_consensus() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // 3 samples: 2 agree with truth, 1 has wrong event for dup node
        let s1 = make_truth_gene_tree(&sp);
        let s2 = make_truth_gene_tree(&sp);
        let mut s3 = make_truth_gene_tree(&sp);
        s3.event_mapping[1] = Event::Transfer; // wrong

        let result = compare_reconciliations_multi(&truth, &[s1, s2, s3]).unwrap();
        // Consensus should pick Duplication (2 votes) over Transfer (1 vote)
        assert_eq!(result.consensus.event_accuracy(), 1.0);
    }

    /// A 50/50 split between two samples must resolve the same way on every
    /// run of the process, not according to hash-map iteration order.
    #[test]
    fn test_consensus_is_deterministic_under_ties() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);

        // Two samples that disagree on both the event and the species mapping
        // of the duplication node, giving a perfect tie on both votes.
        let s1 = make_truth_gene_tree(&sp);
        let mut s2 = make_truth_gene_tree(&sp);
        s2.event_mapping[1] = Event::Transfer;
        s2.node_mapping[1] = Some(2); // species B instead of A

        let mut seen: BTreeSet<String> = BTreeSet::new();
        for _ in 0..50 {
            let result = compare_reconciliations_multi(&truth, &[s1.clone(), s2.clone()]).unwrap();
            let rendered: Vec<String> = result
                .consensus
                .node_details
                .iter()
                .map(|d| {
                    format!(
                        "{:?}=>{:?}/{:?}",
                        d.clade, d.inferred_event, d.inferred_species
                    )
                })
                .collect();
            seen.insert(format!(
                "{}|{}|{:?}",
                result.consensus.correct_events, result.consensus.correct_mappings, rendered
            ));
        }

        assert_eq!(
            seen.len(),
            1,
            "consensus must not depend on hash iteration order, saw {} distinct outcomes: {:#?}",
            seen.len(),
            seen
        );

        // And the documented tie-break: lowest event rank, smallest species clade.
        let result = compare_reconciliations_multi(&truth, &[s1, s2]).unwrap();
        let dup_clade: BTreeSet<String> = ["A_1".to_string(), "A_2".to_string()].into();
        let row = result
            .consensus
            .node_details
            .iter()
            .find(|d| d.clade == dup_clade)
            .expect("duplication clade should be in the consensus");
        assert_eq!(row.inferred_event, Event::Duplication);
        assert_eq!(row.inferred_species.as_deref(), Some("A"));
        assert_eq!(row.inferred_node_idx, NO_SINGLE_INFERRED_NODE);
    }

    #[test]
    fn test_node_details_are_ordered_by_clade() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);
        let inferred = make_truth_gene_tree(&sp);

        let result = compare_reconciliations(&truth, &inferred).unwrap();
        let clades: Vec<&BTreeSet<String>> = result.node_details.iter().map(|d| &d.clade).collect();
        let mut sorted = clades.clone();
        sorted.sort();
        assert_eq!(
            clades, sorted,
            "per-node rows drive the DataFrame row order and must be sorted by clade"
        );
    }

    /// A non-extant leaf that happens to share a name with an extant leaf must
    /// not be counted into any clade.
    #[test]
    fn test_clade_map_ignores_non_extant_leaf_sharing_a_name() {
        // ((A_1, A_1[lost]) , B_1): the lost leaf reuses the extant leaf's name.
        let gene_tree = FlatTree {
            nodes: vec![
                FlatNode {
                    name: "root".into(),
                    left_child: Some(1),
                    right_child: Some(4),
                    parent: None,
                    depth: None,
                    length: 0.0,
                    bd_event: None,
                },
                FlatNode {
                    name: "dup_A".into(),
                    left_child: Some(2),
                    right_child: Some(3),
                    parent: Some(0),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                FlatNode {
                    name: "A_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                FlatNode {
                    name: "A_1".into(), // same name, but a loss
                    left_child: None,
                    right_child: None,
                    parent: Some(1),
                    depth: None,
                    length: 0.5,
                    bd_event: None,
                },
                FlatNode {
                    name: "B_1".into(),
                    left_child: None,
                    right_child: None,
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                },
            ],
            root: 0,
        };
        let event_mapping = vec![
            Event::Speciation,
            Event::Duplication,
            Event::Leaf,
            Event::Loss,
            Event::Leaf,
        ];

        let clade_map = build_extant_clade_map(&gene_tree, &event_mapping);
        let a1: BTreeSet<String> = ["A_1".to_string()].into();

        // The lost leaf (index 3) has no extant descendant, so it gets no entry
        // at all, and {A_1} still resolves to the extant leaf's own subtree —
        // here the duplication node, which is the most rootward node whose
        // extant clade is exactly {A_1}.
        assert_eq!(clade_map[&a1], 1);
        assert_eq!(clade_map.len(), 3); // {A_1}, {B_1}, {A_1,B_1}
    }

    /// Two identically named leaves make the smallest-leaf-name sibling key
    /// ambiguous, so the comparison refuses rather than reporting equal trees
    /// as different.
    #[test]
    fn test_compare_trees_accepts_unnamed_leaves() {
        // `(,)` is valid Newick and RecPhyloXML clades default to an empty
        // name, so unnamed leaves must not trip the uniqueness check.
        let tree = crate::newick::parse_newick("((,),(A,B));").unwrap();
        assert!(compare_trees(&tree, &tree, false, 1e-9).unwrap());
    }

    #[test]
    fn test_compare_trees_rejects_duplicate_leaf_names() {
        // ((X,Y),(X,Z)) versus the same tree with the two subtrees swapped.
        let build = |flipped: bool| {
            // node 1 is the "L" subtree, node 4 is the "R" subtree
            let (first, second) = if flipped {
                (4usize, 1usize)
            } else {
                (1usize, 4usize)
            };
            let mut nodes = vec![FlatNode {
                name: "root".into(),
                left_child: Some(first),
                right_child: Some(second),
                parent: None,
                depth: None,
                length: 0.0,
                bd_event: None,
            }];
            for (parent_name, leaves) in [("L", ["X", "Y"]), ("R", ["X", "Z"])] {
                let parent_idx = nodes.len();
                nodes.push(FlatNode {
                    name: parent_name.into(),
                    left_child: Some(parent_idx + 1),
                    right_child: Some(parent_idx + 2),
                    parent: Some(0),
                    depth: None,
                    length: 1.0,
                    bd_event: None,
                });
                for leaf in leaves {
                    nodes.push(FlatNode {
                        name: leaf.into(),
                        left_child: None,
                        right_child: None,
                        parent: Some(parent_idx),
                        depth: None,
                        length: 1.0,
                        bd_event: None,
                    });
                }
            }
            FlatTree::try_new(nodes, 0).unwrap()
        };

        let straight = build(false);
        let flipped = build(true);

        let err = compare_trees(&straight, &flipped, false, 0.0).unwrap_err();
        assert!(
            matches!(&err, RustreeError::Validation(msg) if msg.contains("unique leaf names")),
            "unexpected error: {err:?}"
        );

        // Also rejected when comparing a tree against itself, so the
        // precondition is never silently assumed.
        assert!(compare_trees(&straight, &straight, false, 0.0).is_err());
    }

    #[test]
    fn test_compare_trees_still_accepts_flipped_siblings_with_unique_leaves() {
        let mut a = make_species_tree();
        let b = make_species_tree();
        a.nodes[0].left_child = Some(2);
        a.nodes[0].right_child = Some(1);
        assert!(compare_trees(&a, &b, true, 1e-12).unwrap());
    }

    #[test]
    fn test_extant_leaf_names() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);
        let names = PreparedRec::new(&truth).extant;
        assert_eq!(names.len(), 3);
        assert!(names.contains("A_1"));
        assert!(names.contains("A_2"));
        assert!(names.contains("B_1"));
    }

    #[test]
    fn test_clade_map() {
        let sp = Arc::new(make_species_tree());
        let truth = make_truth_gene_tree(&sp);
        let clade_map = build_extant_clade_map(&truth.gene_tree, &truth.event_mapping);

        // Expected clades: {A_1}, {A_2}, {B_1}, {A_1,A_2}, {A_1,A_2,B_1}
        assert_eq!(clade_map.len(), 5);

        let a1: BTreeSet<String> = ["A_1".to_string()].into();
        let a2: BTreeSet<String> = ["A_2".to_string()].into();
        let b1: BTreeSet<String> = ["B_1".to_string()].into();
        let a1a2: BTreeSet<String> = ["A_1".to_string(), "A_2".to_string()].into();
        let all: BTreeSet<String> =
            ["A_1".to_string(), "A_2".to_string(), "B_1".to_string()].into();

        assert_eq!(clade_map[&a1], 2); // leaf A_1
        assert_eq!(clade_map[&a2], 3); // leaf A_2
        assert_eq!(clade_map[&b1], 4); // leaf B_1
        assert_eq!(clade_map[&a1a2], 1); // dup node
        assert_eq!(clade_map[&all], 0); // root
    }
}
