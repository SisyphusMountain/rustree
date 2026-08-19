//! Node-name generation and transfer between corresponding trees.

use super::{FlatTree, RecTree};
use crate::error::RustreeError;
use std::collections::HashMap;

impl FlatTree {
    /// Assign `internal0`, `internal1`, etc. to unnamed internal nodes.
    ///
    /// Returns an error if any existing node name starts with `"internal"`, to avoid
    /// ambiguity between original and generated names.
    pub fn assign_missing_internal_node_names(&mut self) -> Result<(), RustreeError> {
        if self
            .nodes
            .iter()
            .any(|node| node.name.starts_with("internal"))
        {
            return Err(RustreeError::Validation(
                "Cannot auto-name internal nodes: at least one node already has a name starting with \"internal\"".to_string()
            ));
        }

        let mut counter = 0usize;
        for node in &mut self.nodes {
            let is_internal = node.left_child.is_some() || node.right_child.is_some();
            if is_internal && node.name.is_empty() {
                node.name = format!("internal{counter}");
                counter += 1;
            }
        }
        Ok(())
    }
}

/// Match node indices between two trees with identical topology.
///
/// The returned map is keyed by indices in `target_tree`; its values are the
/// corresponding indices in `source_tree`. Correspondence is determined by
/// postorder position, allowing the arenas and node names to differ.
///
/// # Errors
///
/// Returns an error if the trees have different node counts or their postorder
/// traversals disagree on whether a corresponding node is a leaf.
///
/// # Example
///
/// ```rust
/// # use rustree::parse_newick;
/// # use rustree::node::map_node_indices_by_topology;
/// # let source = parse_newick("(A,B)Root;")?;
/// # let target = parse_newick("(X,Y)Top;")?;
/// let mapping = map_node_indices_by_topology(&source, &target)?;
/// // mapping[&target_idx] == source_idx for corresponding nodes
/// # Ok::<(), rustree::RustreeError>(())
/// ```
pub fn map_node_indices_by_topology(
    source_tree: &FlatTree,
    target_tree: &FlatTree,
) -> Result<HashMap<usize, usize>, RustreeError> {
    if source_tree.nodes.len() != target_tree.nodes.len() {
        return Err(RustreeError::Tree(format!(
            "Trees have different number of nodes: source={}, target={}",
            source_tree.nodes.len(),
            target_tree.nodes.len()
        )));
    }

    let source_postorder = source_tree.postorder_indices();
    let target_postorder = target_tree.postorder_indices();

    if source_postorder.len() != target_postorder.len() {
        return Err(RustreeError::Tree(
            "Trees have different structures (postorder lengths differ)".to_string(),
        ));
    }

    let mut mapping = HashMap::new();
    for (position, (&target_index, &source_index)) in target_postorder
        .iter()
        .zip(source_postorder.iter())
        .enumerate()
    {
        let source_is_leaf = source_tree.nodes[source_index].left_child.is_none()
            && source_tree.nodes[source_index].right_child.is_none();
        let target_is_leaf = target_tree.nodes[target_index].left_child.is_none()
            && target_tree.nodes[target_index].right_child.is_none();

        if source_is_leaf != target_is_leaf {
            return Err(RustreeError::Tree(format!(
                "Structural mismatch at postorder position {position}: source node {source_index} and target node {target_index} differ in leaf/internal status"
            )));
        }

        mapping.insert(target_index, source_index);
    }

    Ok(mapping)
}

/// Copy node names from a reference tree to a reconciled gene tree.
///
/// Both gene trees must have identical topology. Reconciliation mappings remain
/// valid because this operation changes names without changing node indices.
pub fn copy_gene_tree_node_names(
    reference_tree: &FlatTree,
    rec_tree: &mut RecTree,
) -> Result<(), RustreeError> {
    let mapping = map_node_indices_by_topology(reference_tree, &rec_tree.gene_tree)?;

    for (gene_index, &reference_index) in &mapping {
        rec_tree.gene_tree.rename_node(
            *gene_index,
            reference_tree.nodes[reference_index].name.clone(),
        )?;
    }

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::node::Event;
    use crate::parse_newick;
    use std::sync::Arc;

    #[test]
    fn maps_corresponding_indices_between_identical_topologies() {
        let source = parse_newick("((A,B)Inner,C)Root;").unwrap();
        let target = parse_newick("((X,Y)Other,Z)Top;").unwrap();

        let mapping = map_node_indices_by_topology(&source, &target).unwrap();

        assert_eq!(mapping.len(), source.len());
        for index in 0..target.len() {
            assert_eq!(mapping[&index], index);
        }
    }

    #[test]
    fn rejects_different_node_counts() {
        let source = parse_newick("A;").unwrap();
        let target = parse_newick("(X,Y)Root;").unwrap();

        let error = map_node_indices_by_topology(&source, &target).unwrap_err();
        assert!(error.to_string().contains("different number of nodes"));
    }

    #[test]
    fn assigns_names_only_to_unnamed_internal_nodes() {
        let mut tree = parse_newick("((A,B),C)Root;").unwrap();

        tree.assign_missing_internal_node_names().unwrap();

        assert_eq!(tree.find_node_index("internal0"), Some(1));
        assert_eq!(tree.find_node_index("Root"), Some(0));
    }

    #[test]
    fn copies_reference_names_without_changing_reconciliation_indices() {
        let reference = parse_newick("(A,B)Root;").unwrap();
        let species_tree = Arc::new(parse_newick("(S1,S2)SpeciesRoot;").unwrap());
        let gene_tree = parse_newick("(X,Y)GeneRoot;").unwrap();
        let node_mapping = vec![Some(0), Some(1), Some(2)];
        let event_mapping = vec![Event::Speciation, Event::Leaf, Event::Leaf];
        let mut rec_tree =
            RecTree::try_new(species_tree, gene_tree, node_mapping.clone(), event_mapping).unwrap();

        copy_gene_tree_node_names(&reference, &mut rec_tree).unwrap();

        let names: Vec<&str> = rec_tree
            .gene_tree
            .nodes()
            .iter()
            .map(|node| node.name.as_str())
            .collect();
        assert_eq!(names, ["Root", "A", "B"]);
        assert_eq!(rec_tree.node_mapping, node_mapping);
    }
}
