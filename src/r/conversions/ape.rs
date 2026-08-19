//! Conversion from Rustree arenas to `ape::phylo` and `multiPhylo` objects.

use extendr_api::prelude::*;

use crate::node::FlatTree;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum ApeOrder {
    Cladewise,
    Postorder,
}

impl ApeOrder {
    fn parse(order: &str) -> Result<Self> {
        match order {
            "cladewise" => Ok(Self::Cladewise),
            "postorder" | "pruningwise" => Ok(Self::Postorder),
            other => Err(Error::Other(format!(
                "Unsupported ape edge order '{other}'. Expected 'cladewise' or 'postorder'."
            ))),
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Cladewise => "cladewise",
            Self::Postorder => "postorder",
        }
    }
}

fn preorder_indices_checked(tree: &FlatTree) -> Result<Vec<usize>> {
    let n = tree.nodes.len();
    if n == 0 {
        return Err(Error::Other(
            "tree must contain at least one node".to_string(),
        ));
    }
    if tree.root >= n {
        return Err(Error::Other(format!(
            "tree root index {} is outside the valid node range 0..{}",
            tree.root,
            n.saturating_sub(1)
        )));
    }

    let mut stack = Vec::with_capacity(n);
    let mut visited = vec![false; n];
    let mut preorder = Vec::with_capacity(n);
    stack.push(tree.root);

    while let Some(index) = stack.pop() {
        if index >= n {
            return Err(Error::Other(format!(
                "tree contains child index {index} outside the valid node range 0..{}",
                n.saturating_sub(1)
            )));
        }
        if visited[index] {
            return Err(Error::Other(
                "tree contains a cycle or a node with multiple parents".to_string(),
            ));
        }

        visited[index] = true;
        preorder.push(index);
        let node = &tree.nodes[index];
        if let Some(right) = node.right_child {
            stack.push(right);
        }
        if let Some(left) = node.left_child {
            stack.push(left);
        }
    }

    if preorder.len() != n {
        return Err(Error::Other(
            "tree contains nodes that are not reachable from the root".to_string(),
        ));
    }
    Ok(preorder)
}

pub(crate) fn flattree_to_ape_phylo(
    tree: &FlatTree,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    let order = ApeOrder::parse(order)?;
    let n = tree.nodes.len();
    if n > i32::MAX as usize {
        return Err(Error::Other(format!(
            "ape phylo objects use 32-bit R integer node IDs; tree has {n} nodes"
        )));
    }

    let preorder = preorder_indices_checked(tree)?;
    let mut tip_nodes = Vec::new();
    let mut internal_nodes = Vec::new();
    for &index in &preorder {
        let node = &tree.nodes[index];
        match (node.left_child, node.right_child) {
            (None, None) => tip_nodes.push(index),
            (Some(_), Some(_)) => internal_nodes.push(index),
            _ => {
                return Err(Error::Other(format!(
                    "ape conversion expects binary or leaf nodes; node {index} ('{}') has exactly one child",
                    node.name
                )))
            }
        }
    }
    if tip_nodes.is_empty() {
        return Err(Error::Other(
            "tree must contain at least one tip".to_string(),
        ));
    }

    let n_tip = tip_nodes.len();
    let n_node = internal_nodes.len();
    let mut rustree_to_ape = vec![0_i32; n];
    for (position, &index) in tip_nodes.iter().enumerate() {
        rustree_to_ape[index] = (position + 1) as i32;
    }
    for (position, &index) in internal_nodes.iter().enumerate() {
        rustree_to_ape[index] = (n_tip + position + 1) as i32;
    }

    let mut derived_parent = vec![None; n];
    for &index in &preorder {
        let node = &tree.nodes[index];
        for child in [node.left_child, node.right_child].into_iter().flatten() {
            if child >= n {
                return Err(Error::Other(format!(
                    "tree contains child index {child} outside the valid node range 0..{}",
                    n.saturating_sub(1)
                )));
            }
            if let Some(existing_parent) = derived_parent[child] {
                return Err(Error::Other(format!(
                    "node {child} has multiple parents: {existing_parent} and {index}"
                )));
            }
            derived_parent[child] = Some(index);
        }
    }

    for (index, node) in tree.nodes.iter().enumerate() {
        let expected_parent = if index == tree.root {
            None
        } else {
            derived_parent[index]
        };
        if node.parent != expected_parent {
            return Err(Error::Other(format!(
                "parent and child links are inconsistent at node {index} ('{}'): parent={:?}, child-derived parent={expected_parent:?}",
                node.name, node.parent
            )));
        }
    }

    let edge_order = match order {
        ApeOrder::Cladewise => {
            let mut edges = preorder.clone();
            edges.retain(|&index| index != tree.root);
            edges
        }
        ApeOrder::Postorder => {
            let mut edges = Vec::with_capacity(n.saturating_sub(1));
            for &parent in internal_nodes.iter().rev() {
                let node = &tree.nodes[parent];
                edges.extend([node.left_child, node.right_child].into_iter().flatten());
            }
            edges
        }
    };
    let n_edge = edge_order.len();
    if n_edge > i32::MAX as usize {
        return Err(Error::Other(format!(
            "ape phylo edge matrices use 32-bit R dimensions; tree has {n_edge} edges"
        )));
    }
    for &index in &edge_order {
        if derived_parent[index].is_none() {
            return Err(Error::Other(format!("non-root node {index} has no parent")));
        }
    }

    let edge = Robj::from(RMatrix::<i32>::new_matrix(n_edge, 2, |row, column| {
        let index = edge_order[row];
        match column {
            0 => {
                let parent = derived_parent[index].expect("edge parent checked before allocation");
                rustree_to_ape[parent]
            }
            _ => rustree_to_ape[index],
        }
    }));
    let edge_lengths: Vec<f64> = edge_order
        .iter()
        .map(|&index| tree.nodes[index].length)
        .collect();
    let tip_labels: Vec<String> = tip_nodes
        .iter()
        .map(|&index| tree.nodes[index].name.clone())
        .collect();

    let mut names = vec!["edge", "edge.length", "tip.label", "Nnode"];
    let mut values = vec![
        edge,
        Robj::from(edge_lengths),
        Robj::from(tip_labels),
        Robj::from(n_node as i32),
    ];
    if use_node_labels && n_node > 0 {
        let node_labels: Vec<String> = internal_nodes
            .iter()
            .map(|&index| tree.nodes[index].name.clone())
            .collect();
        if node_labels.iter().any(|label| !label.is_empty()) {
            names.push("node.label");
            values.push(Robj::from(node_labels));
        }
    }

    let root_length = tree.nodes[tree.root].length;
    if include_root_edge && root_length.is_finite() {
        names.push("root.edge");
        values.push(Robj::from(root_length));
    }

    let phylo = List::from_names_and_values(names, values)?;
    let phylo = Robj::from(phylo).set_class(["phylo"])?;
    phylo.set_attrib(Symbol::from_string("order"), order.as_str())
}

pub(crate) fn flattrees_to_ape_multiphylo<'a, I>(
    trees: I,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj>
where
    I: IntoIterator<Item = &'a FlatTree>,
{
    let phylo_values: Vec<Robj> = trees
        .into_iter()
        .map(|tree| flattree_to_ape_phylo(tree, order, use_node_labels, include_root_edge))
        .collect::<Result<Vec<_>>>()?;
    Robj::from(List::from_values(phylo_values)).set_class(["multiPhylo"])
}
