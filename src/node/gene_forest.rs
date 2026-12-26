//! A container for a species tree and its associated gene trees.
//!
//! `GeneForest` groups a single species tree (shared via `Arc`) with
//! multiple reconciled gene trees. This is useful for:
//! - Pruning a species tree and all associated gene trees at once
//! - Batch reconciliation with ALERax
//! - Batch export to Newick/XML/CSV

use crate::node::rectree::Event;
use crate::node::{FlatTree, RecTree};
use crate::sampling::{extract_induced_subtree, extract_induced_subtree_by_names};
use std::borrow::Borrow;
use std::collections::HashSet;
use std::sync::Arc;

/// A collection of gene trees associated with a single species tree.
///
/// By default the forest owns each [`RecTree`]. Read-only operations also
/// work on handles that borrow a tree, so bindings can share trees without
/// duplicating their nodes. The species tree is shared via `Arc<FlatTree>`.
#[derive(Clone, Debug)]
pub struct GeneForest<T = RecTree> {
    pub species_tree: Arc<FlatTree>,
    pub gene_trees: Vec<T>,
    /// Per-gene-tree family name (`len == gene_trees.len()`). Preserved across
    /// sampling/pruning so a family keeps its identity; defaults to `family_{i}`.
    pub family_names: Vec<String>,
}

/// Default positional family names `family_0 .. family_{n-1}`.
pub(crate) fn default_family_names(n: usize) -> Vec<String> {
    (0..n).map(|i| format!("family_{i}")).collect()
}

impl GeneForest {
    /// Create an empty forest with the given species tree.
    pub fn new(species_tree: FlatTree) -> Self {
        GeneForest {
            species_tree: Arc::new(species_tree),
            gene_trees: Vec::new(),
            family_names: Vec::new(),
        }
    }

    /// Create a forest from a species tree and pre-built gene tree components.
    ///
    /// Each tuple is `(gene_tree, node_mapping, event_mapping)`.
    /// All resulting `RecTree`s share the same species tree Arc.
    pub fn with_gene_trees(
        species_tree: FlatTree,
        gene_trees: Vec<(FlatTree, Vec<Option<usize>>, Vec<Event>)>,
    ) -> Self {
        let species_arc = Arc::new(species_tree);
        let rec_trees: Vec<RecTree> = gene_trees
            .into_iter()
            .map(|(gt, nm, em)| RecTree::new(Arc::clone(&species_arc), gt, nm, em))
            .collect();
        let family_names = default_family_names(rec_trees.len());
        GeneForest {
            species_tree: species_arc,
            gene_trees: rec_trees,
            family_names,
        }
    }

    /// Create a forest from a shared species tree Arc and existing RecTrees.
    ///
    /// The RecTrees' species_tree fields are replaced with the shared Arc.
    /// Families are auto-named `family_{i}`; use [`from_rec_trees_named`](Self::from_rec_trees_named)
    /// to supply names.
    pub fn from_rec_trees(species_tree: Arc<FlatTree>, gene_trees: Vec<RecTree>) -> Self {
        let names = default_family_names(gene_trees.len());
        Self::from_rec_trees_named(species_tree, gene_trees, names)
    }

    /// Create a forest from a shared species tree Arc, existing RecTrees, and
    /// explicit family names (one per gene tree).
    pub fn from_rec_trees_named(
        species_tree: Arc<FlatTree>,
        mut gene_trees: Vec<RecTree>,
        family_names: Vec<String>,
    ) -> Self {
        assert_eq!(
            gene_trees.len(),
            family_names.len(),
            "family_names length must match the number of gene trees"
        );
        for rt in &mut gene_trees {
            if !Arc::ptr_eq(&rt.species_tree, &species_tree) {
                rt.species_tree = Arc::clone(&species_tree);
            }
        }
        GeneForest {
            species_tree,
            gene_trees,
            family_names,
        }
    }

    /// Add a gene tree to the forest with an auto-generated `family_{i}` name.
    ///
    /// The gene tree is wrapped in a `RecTree` sharing this forest's species tree.
    pub fn push(
        &mut self,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
    ) {
        let name = format!("family_{}", self.gene_trees.len());
        self.push_named(name, gene_tree, node_mapping, event_mapping);
    }

    /// Add a named gene tree to the forest.
    pub fn push_named(
        &mut self,
        family_name: String,
        gene_tree: FlatTree,
        node_mapping: Vec<Option<usize>>,
        event_mapping: Vec<Event>,
    ) {
        self.gene_trees.push(RecTree::new(
            Arc::clone(&self.species_tree),
            gene_tree,
            node_mapping,
            event_mapping,
        ));
        self.family_names.push(family_name);
    }
}
impl<T: Borrow<RecTree>> GeneForest<T> {
    /// Family names, one per gene tree.
    pub fn family_names(&self) -> &[String] {
        &self.family_names
    }

    /// Family name for a gene-tree index (falls back to `family_{idx}`).
    pub fn family_name(&self, idx: usize) -> String {
        self.family_names
            .get(idx)
            .cloned()
            .unwrap_or_else(|| format!("family_{idx}"))
    }

    /// Number of gene trees in the forest.
    pub fn len(&self) -> usize {
        self.gene_trees.len()
    }

    /// Returns true if the forest has no gene trees.
    pub fn is_empty(&self) -> bool {
        self.gene_trees.is_empty()
    }

    /// Iterate over the gene trees.
    pub fn iter(&self) -> impl Iterator<Item = &RecTree> {
        self.gene_trees.iter().map(Borrow::borrow)
    }

    /// Get a gene tree by index.
    pub fn get(&self, idx: usize) -> Option<&RecTree> {
        self.gene_trees.get(idx).map(Borrow::borrow)
    }

    /// Get a reference to the shared species tree.
    pub fn species_tree(&self) -> &FlatTree {
        &self.species_tree
    }

    /// Sample leaves and filter all trees accordingly.
    ///
    /// Prunes the species tree to keep only the specified leaves, then
    /// filters each gene tree to keep only genes mapping to the remaining
    /// species. Returns a new `GeneForest` with the pruned trees.
    pub fn sample_leaves(&self, names: &[String]) -> Result<GeneForest, String> {
        Ok(self.sample_leaves_with_survivors(names)?.0)
    }

    /// Like [`sample_leaves`](Self::sample_leaves) but also returns the ORIGINAL
    /// indices of the families that survived. Families with no gene leaves in the
    /// sampled species are dropped (with a warning) rather than failing the whole
    /// forest; surviving families keep their names.
    pub fn sample_leaves_with_survivors(
        &self,
        names: &[String],
    ) -> Result<(GeneForest, Vec<usize>), String> {
        let (sampled_species_tree, species_old_to_new) =
            extract_induced_subtree_by_names(&self.species_tree, names)
                .ok_or_else(|| "Failed to sample species tree".to_string())?;

        if self.gene_trees.is_empty() {
            return Ok((GeneForest::new(sampled_species_tree), Vec::new()));
        }

        let shared_species = Arc::new(sampled_species_tree);
        let species_leaf_name_set: HashSet<&str> = names.iter().map(|s| s.as_str()).collect();

        let mut sampled_trees = Vec::with_capacity(self.gene_trees.len());
        let mut survivors = Vec::with_capacity(self.gene_trees.len());
        for (idx, rt) in self.iter().enumerate() {
            match sample_single_gene_tree(
                rt,
                &species_leaf_name_set,
                &species_old_to_new,
                &shared_species,
            )? {
                Some(sampled) => {
                    sampled_trees.push(sampled);
                    survivors.push(idx);
                }
                None => log::warn!(
                    "GeneForest::sample_leaves: dropping family '{}' (index {}): \
                     no gene leaves map to the sampled species",
                    self.family_name(idx),
                    idx
                ),
            }
        }

        let family_names = survivors
            .iter()
            .map(|&i| self.family_names[i].clone())
            .collect();
        Ok((
            GeneForest {
                species_tree: shared_species,
                gene_trees: sampled_trees,
                family_names,
            },
            survivors,
        ))
    }

    /// Prune the forest to match a target species tree.
    ///
    /// The target species tree's leaves must be a subset of this forest's
    /// species tree leaves. The forest's species tree is pruned to keep only
    /// those leaves, and all gene trees are filtered accordingly.
    ///
    /// This is a convenience wrapper around `sample_leaves` that
    /// accepts a `FlatTree` instead of a list of leaf names.
    pub fn prune_to_species_tree(
        &self,
        target_species_tree: &FlatTree,
    ) -> Result<GeneForest, String> {
        let leaf_names: Vec<String> = target_species_tree
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .map(|n| n.name.clone())
            .collect();
        if leaf_names.is_empty() {
            return Err("Target species tree has no leaves".to_string());
        }
        self.sample_leaves(&leaf_names)
    }

    /// Return a new forest with each gene tree pruned to extant leaves only.
    ///
    /// For each gene tree, keeps only leaf nodes whose event is `Event::Leaf`
    /// (i.e., extant genes). Gene trees with zero extant leaves are dropped.
    pub fn sample_extant(&self) -> Result<GeneForest, String> {
        let shared_species = Arc::clone(&self.species_tree);
        let mut sampled_trees = Vec::with_capacity(self.gene_trees.len());
        let mut survivors = Vec::with_capacity(self.gene_trees.len());

        for (idx, rt) in self.iter().enumerate() {
            // Find extant leaf indices
            let extant_indices: HashSet<usize> = rt
                .gene_tree
                .nodes
                .iter()
                .enumerate()
                .filter(|(i, n)| {
                    n.left_child.is_none()
                        && n.right_child.is_none()
                        && rt.event_mapping[*i] == Event::Leaf
                })
                .map(|(i, _)| i)
                .collect();

            if extant_indices.is_empty() {
                continue; // skip gene trees with no extant genes
            }

            let (sampled_gene_tree, gene_old_to_new) =
                extract_induced_subtree(&rt.gene_tree, &extant_indices)
                    .ok_or_else(|| "Failed to extract extant gene subtree".to_string())?;

            // Identity species mapping (species tree is unchanged)
            let identity: Vec<Option<usize>> =
                (0..self.species_tree.nodes.len()).map(Some).collect();

            let (new_node_mapping, new_event_mapping) = remap_gene_tree_indices(
                &sampled_gene_tree,
                &gene_old_to_new,
                &rt.node_mapping,
                &rt.event_mapping,
                &identity,
            )?;

            let recipients = remap_transfer_recipients(
                &gene_old_to_new,
                &rt.transfer_recipient,
                &identity,
                sampled_gene_tree.nodes.len(),
            );
            sampled_trees.push(
                RecTree::new(
                    Arc::clone(&shared_species),
                    sampled_gene_tree,
                    new_node_mapping,
                    new_event_mapping,
                )
                .with_transfer_recipient(recipients),
            );
            survivors.push(idx);
        }

        let family_names = survivors.iter().map(|&i| self.family_name(i)).collect();
        Ok(GeneForest {
            species_tree: shared_species,
            gene_trees: sampled_trees,
            family_names,
        })
    }
}

/// Sample a single gene tree to match a pruned species tree.
///
/// Given a `RecTree` and the set of species leaf names being kept,
/// this function:
/// 1. Identifies which gene leaves map to the kept species
/// 2. Extracts the induced gene subtree for those leaves
/// 3. Remaps node_mapping and event_mapping to the new indices
///
/// Returns `Ok(None)` when no gene leaf maps to the sampled species (the family
/// is then dropped by the caller); `Err` is reserved for genuine failures.
fn sample_single_gene_tree(
    rt: &RecTree,
    species_leaf_names: &HashSet<&str>,
    species_old_to_new: &[Option<usize>],
    shared_species: &Arc<FlatTree>,
) -> Result<Option<RecTree>, String> {
    let gene_leaves_to_keep = find_gene_leaves_for_species(rt, species_leaf_names);

    if gene_leaves_to_keep.is_empty() {
        return Ok(None);
    }

    let (sampled_gene_tree, gene_old_to_new) =
        extract_induced_subtree(&rt.gene_tree, &gene_leaves_to_keep)
            .ok_or_else(|| "Failed to extract gene subtree".to_string())?;

    let (new_node_mapping, new_event_mapping) = remap_gene_tree_indices(
        &sampled_gene_tree,
        &gene_old_to_new,
        &rt.node_mapping,
        &rt.event_mapping,
        species_old_to_new,
    )?;

    let recipients = remap_transfer_recipients(
        &gene_old_to_new,
        &rt.transfer_recipient,
        species_old_to_new,
        sampled_gene_tree.nodes.len(),
    );
    Ok(Some(
        RecTree::new(
            Arc::clone(shared_species),
            sampled_gene_tree,
            new_node_mapping,
            new_event_mapping,
        )
        .with_transfer_recipient(recipients),
    ))
}

/// Find gene tree leaf indices whose species mapping is in the kept set.
fn find_gene_leaves_for_species(
    rt: &RecTree,
    species_leaf_names: &HashSet<&str>,
) -> HashSet<usize> {
    rt.gene_tree
        .nodes
        .iter()
        .enumerate()
        .filter(|(idx, node)| {
            node.left_child.is_none()
                && node.right_child.is_none()
                && rt.node_mapping[*idx]
                    .map(|sp_idx| {
                        species_leaf_names.contains(rt.species_tree.nodes[sp_idx].name.as_str())
                    })
                    .unwrap_or(false)
        })
        .map(|(idx, _)| idx)
        .collect()
}

/// Rebuild node_mapping and event_mapping for a sampled gene tree.
///
/// `gene_old_to_new` maps original gene indices to new indices (None if pruned).
/// `species_old_to_new` maps original species indices to new indices.
/// Returns `(new_node_mapping, new_event_mapping)` indexed by new gene tree nodes.
pub fn remap_gene_tree_indices(
    sampled_gene_tree: &FlatTree,
    gene_old_to_new: &[Option<usize>],
    old_node_mapping: &[Option<usize>],
    old_event_mapping: &[Event],
    species_old_to_new: &[Option<usize>],
) -> Result<(Vec<Option<usize>>, Vec<Event>), String> {
    let n = sampled_gene_tree.nodes.len();

    // Invert gene_old_to_new: for each new index, find the original index
    let mut gene_new_to_old: Vec<Option<usize>> = vec![None; n];
    for (old_idx, new_idx_opt) in gene_old_to_new.iter().enumerate() {
        if let Some(new_idx) = new_idx_opt {
            gene_new_to_old[*new_idx] = Some(old_idx);
        }
    }

    let mut new_node_mapping: Vec<Option<usize>> = vec![None; n];
    let mut new_event_mapping = vec![Event::Leaf; n];

    for new_idx in 0..n {
        let old_idx = gene_new_to_old[new_idx]
            .ok_or_else(|| format!("New gene node {} has no original mapping", new_idx))?;

        new_event_mapping[new_idx] = old_event_mapping[old_idx].clone();

        if let Some(old_species_idx) = old_node_mapping[old_idx] {
            if let Some(new_species_idx) = species_old_to_new[old_species_idx] {
                new_node_mapping[new_idx] = Some(new_species_idx);
            }
        }
    }

    Ok((new_node_mapping, new_event_mapping))
}

/// The `transfer_recipient` of a pruned gene tree (`RecTree::transfer_recipient`): every kept node keeps the
/// recipient it had in the original tree, renumbered in the pruned species tree (`None` where that species node was
/// pruned away, as `remap_gene_tree_indices` does for `node_mapping`). `nodes`: the pruned gene tree's node count.
pub fn remap_transfer_recipients(
    gene_old_to_new: &[Option<usize>],
    old_recipients: &[Option<usize>],
    species_old_to_new: &[Option<usize>],
    nodes: usize,
) -> Vec<Option<usize>> {
    let mut recipients = vec![None; nodes];
    for (old_idx, new_idx) in gene_old_to_new.iter().enumerate() {
        if let (Some(new_idx), Some(species)) = (new_idx, old_recipients[old_idx]) {
            recipients[*new_idx] = species_old_to_new[species];
        }
    }
    recipients
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse_newick;

    fn make_species_tree(newick: &str) -> FlatTree {
        let mut nodes = parse_newick(newick).unwrap();
        let root = nodes.pop().unwrap();
        let mut tree = root.to_flat_tree();
        tree.assign_depths();
        tree
    }

    #[test]
    fn test_new_empty_forest() {
        let species = make_species_tree("((A:1,B:1)AB:1,C:2)root:0;");
        let forest = GeneForest::new(species);
        assert!(forest.is_empty());
        assert_eq!(forest.len(), 0);
    }

    #[test]
    fn test_push_and_iterate() {
        let species = make_species_tree("((A:1,B:1)AB:1,C:2)root:0;");
        let mut forest = GeneForest::new(species);

        // Push a minimal gene tree (just a root)
        let gene = FlatTree {
            nodes: vec![crate::node::FlatNode {
                name: "g0".to_string(),
                left_child: None,
                right_child: None,
                parent: None,
                depth: Some(0.0),
                length: 0.0,
                bd_event: None,
            }],
            root: 0,
        };
        forest.push(gene, vec![Some(0)], vec![Event::Leaf]);

        assert_eq!(forest.len(), 1);
        assert_eq!(forest.get(0).unwrap().gene_tree.nodes[0].name, "g0");

        // All gene trees share the same species tree Arc
        assert!(Arc::ptr_eq(
            &forest.species_tree,
            &forest.gene_trees[0].species_tree
        ));
    }

    #[test]
    fn test_prune_to_species_tree() {
        let species = make_species_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;");
        let species_arc = Arc::new(species);

        // Create a gene tree with leaves mapping to A and C
        let gene = FlatTree {
            nodes: vec![
                crate::node::FlatNode {
                    name: "A_0".to_string(),
                    left_child: None,
                    right_child: None,
                    parent: Some(2),
                    depth: Some(0.0),
                    length: 1.0,
                    bd_event: None,
                },
                crate::node::FlatNode {
                    name: "C_0".to_string(),
                    left_child: None,
                    right_child: None,
                    parent: Some(2),
                    depth: Some(0.0),
                    length: 1.0,
                    bd_event: None,
                },
                crate::node::FlatNode {
                    name: "root".to_string(),
                    left_child: Some(0),
                    right_child: Some(1),
                    parent: None,
                    depth: Some(1.0),
                    length: 0.0,
                    bd_event: None,
                },
            ],
            root: 2,
        };

        // Map leaves to species: A_0 -> A (idx 1), C_0 -> C (idx 3)
        // Species tree nodes: root(0), AB(1), A(2), B(3), CD(4), C(5), D(6)
        // Wait, let's find the actual indices
        let a_idx = species_arc
            .nodes
            .iter()
            .position(|n| n.name == "A")
            .unwrap();
        let c_idx = species_arc
            .nodes
            .iter()
            .position(|n| n.name == "C")
            .unwrap();
        let root_sp_idx = species_arc
            .nodes
            .iter()
            .position(|n| n.name == "root")
            .unwrap();

        let node_mapping = vec![Some(a_idx), Some(c_idx), Some(root_sp_idx)];
        let event_mapping = vec![Event::Leaf, Event::Leaf, Event::Speciation];

        let rt = RecTree::new(Arc::clone(&species_arc), gene, node_mapping, event_mapping);
        let forest = GeneForest::from_rec_trees(species_arc, vec![rt]);

        // Target species tree with only A and C
        let target = make_species_tree("(A:1,C:1)root:0;");
        let pruned = forest.prune_to_species_tree(&target).unwrap();

        // Check pruned species tree has only A and C as leaves
        let leaf_names: Vec<String> = pruned
            .species_tree()
            .nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .map(|n| n.name.clone())
            .collect();
        assert!(leaf_names.contains(&"A".to_string()));
        assert!(leaf_names.contains(&"C".to_string()));
        assert!(!leaf_names.contains(&"B".to_string()));
        assert!(!leaf_names.contains(&"D".to_string()));

        // Gene tree should be preserved (both leaves map to sampled species)
        assert_eq!(pruned.len(), 1);
    }

    #[test]
    fn test_prune_to_species_tree_empty_target() {
        let species = make_species_tree("((A:1,B:1)AB:1,C:2)root:0;");
        let forest = GeneForest::new(species);

        let empty_tree = FlatTree {
            nodes: vec![],
            root: 0,
        };
        let result = forest.prune_to_species_tree(&empty_tree);
        assert!(result.is_err());
    }

    #[test]
    fn test_from_rec_trees_shares_arc() {
        let species = make_species_tree("((A:1,B:1)AB:1,C:2)root:0;");
        let species_arc = Arc::new(species);

        let rt1 = RecTree::new(
            Arc::clone(&species_arc),
            FlatTree {
                nodes: vec![],
                root: 0,
            },
            vec![],
            vec![],
        );
        let rt2 = RecTree::new(
            Arc::new(make_species_tree("(X:1,Y:1)root:0;")), // different Arc
            FlatTree {
                nodes: vec![],
                root: 0,
            },
            vec![],
            vec![],
        );

        let forest = GeneForest::from_rec_trees(Arc::clone(&species_arc), vec![rt1, rt2]);

        // Both should now share the same species tree Arc
        assert!(Arc::ptr_eq(
            &forest.species_tree,
            &forest.gene_trees[0].species_tree
        ));
        assert!(Arc::ptr_eq(
            &forest.species_tree,
            &forest.gene_trees[1].species_tree
        ));
    }

    // A 2-leaf gene tree mapping its leaves to the named species, with the given
    // leaf event (Leaf for extant, Loss for a fully-lost family).
    fn mk_family(
        sp: &Arc<FlatTree>,
        l1: &str,
        s1: &str,
        l2: &str,
        s2: &str,
        leaf_event: Event,
    ) -> RecTree {
        let idx = |n: &str| sp.nodes.iter().position(|x| x.name == n).unwrap();
        let node = |name: &str, parent| crate::node::FlatNode {
            name: name.to_string(),
            left_child: None,
            right_child: None,
            parent,
            depth: Some(0.0),
            length: 1.0,
            bd_event: None,
        };
        let mut root = node("r", None);
        root.left_child = Some(0);
        root.right_child = Some(1);
        root.depth = Some(1.0);
        let gene = FlatTree {
            nodes: vec![node(l1, Some(2)), node(l2, Some(2)), root],
            root: 2,
        };
        RecTree::new(
            Arc::clone(sp),
            gene,
            vec![Some(idx(s1)), Some(idx(s2)), None],
            vec![leaf_event.clone(), leaf_event, Event::Speciation],
        )
    }

    #[test]
    fn test_sample_leaves_drops_empty_family_and_tracks_survivors() {
        let sp = Arc::new(make_species_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;"));
        // fam_AB maps to A,B; fam_CD maps to C,D
        let forest = GeneForest::from_rec_trees_named(
            Arc::clone(&sp),
            vec![
                mk_family(&sp, "A_0", "A", "B_0", "B", Event::Leaf),
                mk_family(&sp, "C_0", "C", "D_0", "D", Event::Leaf),
            ],
            vec!["fam_AB".to_string(), "fam_CD".to_string()],
        );

        // Sampling to {A,B}: fam_CD has no genes there and must be DROPPED (not error).
        let (sampled, survivors) = forest
            .sample_leaves_with_survivors(&["A".to_string(), "B".to_string()])
            .unwrap();
        assert_eq!(
            sampled.len(),
            1,
            "the empty family must be dropped, not error"
        );
        assert_eq!(survivors, vec![0]);
        assert_eq!(sampled.family_names(), &["fam_AB".to_string()]);
    }

    #[test]
    fn test_family_names_preserved_across_sample_extant() {
        let sp = Arc::new(make_species_tree("((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;"));
        // "alpha" extant; "beta" fully lost (no extant leaf -> dropped by sample_extant)
        let forest = GeneForest::from_rec_trees_named(
            Arc::clone(&sp),
            vec![
                mk_family(&sp, "A_0", "A", "B_0", "B", Event::Leaf),
                mk_family(&sp, "C_0", "C", "D_0", "D", Event::Loss),
            ],
            vec!["alpha".to_string(), "beta".to_string()],
        );
        let extant = forest.sample_extant().unwrap();
        assert_eq!(extant.len(), 1, "the all-loss family should be dropped");
        assert_eq!(extant.family_names(), &["alpha".to_string()]);
    }
}
