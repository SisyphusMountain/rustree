use crate::error::RustreeError;
use crate::node::{FlatNode, FlatTree};

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ChildSide {
    Left,
    Right,
}

impl ChildSide {
    fn child(self, node: &FlatNode) -> Option<usize> {
        match self {
            Self::Left => node.left_child,
            Self::Right => node.right_child,
        }
    }

    fn set_child(self, node: &mut FlatNode, child: Option<usize>) {
        match self {
            Self::Left => node.left_child = child,
            Self::Right => node.right_child = child,
        }
    }

    fn opposite(self) -> Self {
        match self {
            Self::Left => Self::Right,
            Self::Right => Self::Left,
        }
    }
}

fn child_side(node: &FlatNode, child_idx: usize) -> Option<ChildSide> {
    match (
        node.left_child == Some(child_idx),
        node.right_child == Some(child_idx),
    ) {
        (true, false) => Some(ChildSide::Left),
        (false, true) => Some(ChildSide::Right),
        _ => None,
    }
}

fn child_link(
    flat_tree: &FlatTree,
    parent_idx: usize,
    child_idx: usize,
    context: &str,
) -> Result<ChildLink, RustreeError> {
    let parent = flat_tree.nodes.get(parent_idx).ok_or_else(|| {
        RustreeError::Index(format!(
            "{context}: Parent index {parent_idx} out of bounds."
        ))
    })?;

    let side = child_side(parent, child_idx).ok_or_else(|| {
        RustreeError::Tree(format!(
            "{context}: Parent {parent_idx} does not list node {child_idx} as exactly one child."
        ))
    })?;
    Ok(ChildLink {
        parent: parent_idx,
        side,
    })
}

#[derive(Clone, Copy)]
struct ChildLink {
    parent: usize,
    side: ChildSide,
}

impl ChildLink {
    fn replace(self, flat_tree: &mut FlatTree, child: usize) {
        self.side
            .set_child(&mut flat_tree.nodes[self.parent], Some(child));
    }
}

fn validated_parent_link(
    flat_tree: &FlatTree,
    node_idx: usize,
    context: &str,
) -> Result<Option<ChildLink>, RustreeError> {
    let node = flat_tree.nodes.get(node_idx).ok_or_else(|| {
        RustreeError::Index(format!("{context}: Node index {node_idx} out of bounds."))
    })?;

    match node.parent {
        Some(parent_idx) => child_link(flat_tree, parent_idx, node_idx, context).map(Some),
        None if node_idx == flat_tree.root => Ok(None),
        None => Err(RustreeError::Tree(format!(
            "{context}: Node {node_idx} has no parent but is not the tree root ({}).",
            flat_tree.root
        ))),
    }
}

/// Returns whether one node is a strict ancestor of another.
pub fn is_ancestor(flat_tree: &FlatTree, potential_ancestor_idx: usize, node_idx: usize) -> bool {
    let node_count = flat_tree.nodes.len();
    if potential_ancestor_idx >= node_count
        || node_idx >= node_count
        || potential_ancestor_idx == node_idx
    {
        return false;
    }

    let mut seen = vec![false; node_count];
    let mut current = flat_tree.nodes[node_idx].parent;
    while let Some(current_idx) = current {
        let Some(node) = flat_tree.nodes.get(current_idx) else {
            log::warn!("Out-of-bounds parent {current_idx} during ancestry check");
            return false;
        };
        if current_idx == potential_ancestor_idx {
            return true;
        }
        if std::mem::replace(&mut seen[current_idx], true) {
            log::warn!("Cycle detected during ancestry check from node {node_idx}");
            return false;
        }
        current = node.parent;
    }
    false
}

struct DetachedSubtree {
    root: usize,
    occupied_side: ChildSide,
}

/// Reuses the moving node's parent as the detached subtree root and promotes its sibling.
fn detach(
    flat_tree: &mut FlatTree,
    node_to_detach_idx: usize,
) -> Result<DetachedSubtree, RustreeError> {
    let moving_node = flat_tree.nodes.get(node_to_detach_idx).ok_or_else(|| {
        RustreeError::Index(format!(
            "Node index {node_to_detach_idx} out of bounds during detach."
        ))
    })?;
    let parent_idx = moving_node.parent.ok_or_else(|| {
        RustreeError::Tree(format!(
            "detach consistency error: Non-root node {} has no parent.",
            node_to_detach_idx
        ))
    })?;

    let parent = flat_tree.nodes.get(parent_idx).ok_or_else(|| {
        RustreeError::Index(format!(
            "detach consistency error: Parent index {parent_idx} out of bounds."
        ))
    })?;
    let moving_side = child_side(parent, node_to_detach_idx).ok_or_else(|| {
        RustreeError::Tree(format!(
            "detach consistency error: Node {} is not a child of its claimed parent {} or parent is malformed. L:{:?}, R:{:?}",
            node_to_detach_idx, parent_idx, parent.left_child, parent.right_child
        ))
    })?;
    let sibling_side = moving_side.opposite();
    let sibling_idx = sibling_side.child(parent).ok_or_else(|| {
        RustreeError::Tree(format!(
            "detach error: Parent P ({parent_idx}) of node N ({node_to_detach_idx}) is missing its {} child (sibling). Tree must be binary.",
            match sibling_side {
                ChildSide::Left => "left",
                ChildSide::Right => "right",
            }
        ))
    })?;
    if flat_tree.nodes.get(sibling_idx).is_none() {
        return Err(RustreeError::Index(format!(
            "detach consistency error: Sibling index {sibling_idx} out of bounds."
        )));
    }

    let grandparent_link = parent
        .parent
        .map(|grandparent_idx| {
            child_link(
                flat_tree,
                grandparent_idx,
                parent_idx,
                "detach consistency error",
            )
        })
        .transpose()?;

    match grandparent_link {
        Some(link) => {
            link.replace(flat_tree, sibling_idx);
            flat_tree.nodes[sibling_idx].parent = Some(link.parent);
        }
        None => {
            flat_tree.root = sibling_idx;
            flat_tree.nodes[sibling_idx].parent = None;
        }
    }

    let parent = &mut flat_tree.nodes[parent_idx];
    parent.parent = None;
    sibling_side.set_child(parent, None);

    Ok(DetachedSubtree {
        root: parent_idx,
        occupied_side: moving_side,
    })
}

/// Inserts a previously detached subtree immediately above the target node.
fn attach(
    flat_tree: &mut FlatTree,
    detached: DetachedSubtree,
    target_node_idx: usize,
    recipient_link: Option<ChildLink>,
) {
    match recipient_link {
        Some(link) => {
            link.replace(flat_tree, detached.root);
            flat_tree.nodes[detached.root].parent = Some(link.parent);
        }
        None => {
            flat_tree.root = detached.root;
            flat_tree.nodes[detached.root].parent = None;
        }
    }

    detached
        .occupied_side
        .opposite()
        .set_child(&mut flat_tree.nodes[detached.root], Some(target_node_idx));
    flat_tree.nodes[target_node_idx].parent = Some(detached.root);
}

/// Performs a subtree-prune-and-regraft move on a rooted tree.
///
/// The moving node cannot be the root or an ancestor of the recipient. Moving
/// onto itself, its parent, or its sibling is a no-op. The recipient may be the
/// root, an ancestor of the moving node, or a descendant of its sibling.
pub fn spr_topology(
    flat_tree: &mut FlatTree,
    moving_node_index: usize,
    recipient_idx: usize,
) -> Result<(), RustreeError> {
    let moving_node = flat_tree.nodes.get(moving_node_index).ok_or_else(|| {
        RustreeError::Index(format!("Donor index {moving_node_index} out of bounds."))
    })?;
    let recipient = flat_tree.nodes.get(recipient_idx).ok_or_else(|| {
        RustreeError::Index(format!("Recipient index {recipient_idx} out of bounds."))
    })?;

    if is_ancestor(flat_tree, moving_node_index, recipient_idx) {
        return Err(RustreeError::Validation(format!(
            "Invalid SPR: moving node '{}' is an ancestor of recipient '{}'. Move would create a cycle.",
            moving_node.name, recipient.name,
        )));
    }
    if moving_node_index == recipient_idx {
        return Ok(());
    }

    let moving_parent = moving_node.parent.ok_or_else(|| {
        RustreeError::Tree(format!(
            "SPR consistency error: moving node {moving_node_index} has no parent."
        ))
    })?;
    if moving_parent == recipient_idx {
        return Ok(());
    }

    let parent = flat_tree.nodes.get(moving_parent).ok_or_else(|| {
        RustreeError::Index(format!(
            "SPR consistency error: Parent index {moving_parent} out of bounds."
        ))
    })?;
    let sibling =
        child_side(parent, moving_node_index).and_then(|side| side.opposite().child(parent));
    if sibling == Some(recipient_idx) {
        return Ok(());
    }

    let recipient_link =
        validated_parent_link(flat_tree, recipient_idx, "SPR attach consistency error")?;
    let detached = detach(flat_tree, moving_node_index)?;
    attach(flat_tree, detached, recipient_idx, recipient_link);

    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::newick::parse_newick;

    fn topology(tree: &FlatTree) -> (usize, Vec<(Option<usize>, Option<usize>, Option<usize>)>) {
        (
            tree.root,
            tree.nodes
                .iter()
                .map(|node| (node.parent, node.left_child, node.right_child))
                .collect(),
        )
    }

    #[test]
    fn inconsistent_recipient_is_rejected_before_detaching() {
        let mut tree = parse_newick("((A,B),(C,D));").unwrap();
        let donor = tree.find_node_index("A").unwrap();
        let recipient = tree.find_node_index("C").unwrap();

        // Claim that C is attached directly to the root, without updating the
        // root's child pointers, to model malformed caller-provided topology.
        tree.nodes[recipient].parent = Some(tree.root);
        let before = topology(&tree);

        assert!(spr_topology(&mut tree, donor, recipient).is_err());
        assert_eq!(topology(&tree), before);
    }

    #[test]
    fn ancestry_check_handles_invalid_parent_indices() {
        let mut tree = parse_newick("((A,B),C);").unwrap();
        let a = tree.find_node_index("A").unwrap();
        let c = tree.find_node_index("C").unwrap();
        tree.nodes[a].parent = Some(tree.nodes.len());

        assert!(!is_ancestor(&tree, c, a));
    }

    #[test]
    fn ancestry_check_terminates_on_unrelated_cycle() {
        let mut tree = parse_newick("((A,B),C);").unwrap();
        let a = tree.find_node_index("A").unwrap();
        let b = tree.find_node_index("B").unwrap();
        let c = tree.find_node_index("C").unwrap();
        tree.nodes[a].parent = Some(b);
        tree.nodes[b].parent = Some(a);

        assert!(!is_ancestor(&tree, c, a));
    }
}
