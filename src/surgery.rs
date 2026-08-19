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
) -> Result<ChildSide, RustreeError> {
    let parent = flat_tree.nodes.get(parent_idx).ok_or_else(|| {
        RustreeError::Index(format!(
            "{context}: Parent index {parent_idx} out of bounds."
        ))
    })?;

    child_side(parent, child_idx).ok_or_else(|| {
        RustreeError::Tree(format!(
            "{context}: Parent {parent_idx} does not list node {child_idx} as exactly one child."
        ))
    })
}

fn replace_child(
    flat_tree: &mut FlatTree,
    parent_idx: usize,
    expected_child_idx: usize,
    replacement_idx: usize,
    context: &str,
) -> Result<(), RustreeError> {
    let side = child_link(flat_tree, parent_idx, expected_child_idx, context)?;
    side.set_child(&mut flat_tree.nodes[parent_idx], Some(replacement_idx));
    Ok(())
}

fn validated_parent_link(
    flat_tree: &FlatTree,
    node_idx: usize,
    context: &str,
) -> Result<Option<usize>, RustreeError> {
    let node = flat_tree.nodes.get(node_idx).ok_or_else(|| {
        RustreeError::Index(format!("{context}: Node index {node_idx} out of bounds."))
    })?;

    match node.parent {
        Some(parent_idx) => {
            child_link(flat_tree, parent_idx, node_idx, context)?;
            Ok(Some(parent_idx))
        }
        None if node_idx == flat_tree.root => Ok(None),
        None => Err(RustreeError::Tree(format!(
            "{context}: Node {node_idx} has no parent but is not the tree root ({}).",
            flat_tree.root
        ))),
    }
}

fn only_child(node: &FlatNode, node_idx: usize) -> Result<(ChildSide, usize), RustreeError> {
    match (node.left_child, node.right_child) {
        (Some(child_idx), None) => Ok((ChildSide::Left, child_idx)),
        (None, Some(child_idx)) => Ok((ChildSide::Right, child_idx)),
        (None, None) => Err(RustreeError::Tree(format!(
            "Attach error: Detached node P ({node_idx}) has no children."
        ))),
        (Some(_), Some(_)) => Err(RustreeError::Tree(format!(
            "Attach error: Detached node P ({node_idx}) should only have one child."
        ))),
    }
}

/// Validates ancestry relationship. Returns true if ancestor_idx is an ancestor of descendant_idx.
pub fn is_ancestor(flat_tree: &FlatTree, potential_ancestor_idx: usize, node_idx: usize) -> bool {
    // Check if indices are valid first
    if potential_ancestor_idx >= flat_tree.nodes.len() || node_idx >= flat_tree.nodes.len() {
        return false; // Or consider returning an error/panic depending on desired strictness
    }
    // A node is not its own ancestor in the context of SPR movement checks
    if potential_ancestor_idx == node_idx {
        return false;
    }

    let mut current_idx_opt = flat_tree[node_idx].parent;
    while let Some(current_idx) = current_idx_opt {
        if current_idx == potential_ancestor_idx {
            return true;
        }
        // Basic cycle check / prevent infinite loop if root's parent is not None
        if current_idx == flat_tree.root && flat_tree[flat_tree.root].parent.is_some() {
            log::warn!(
                "Root node {} has an unexpected parent during is_ancestor check.",
                flat_tree.root
            );
            return false; // Avoid potential infinite loop
        }
        // More robust cycle check (if current node points back to original node_idx)
        if current_idx == node_idx {
            log::warn!(
                "Cycle detected involving node {} during is_ancestor check.",
                node_idx
            );
            return false;
        }

        current_idx_opt = flat_tree[current_idx].parent;
    }
    false
}

/// Detaches the subtree rooted at `node_to_detach_idx` (`N`).
/// Reuses N's parent `P`, promotes N's sibling `S`.
/// Returns the index of the detached subtree's root (`P`).
/// Assumes `node_to_detach_idx` is valid and not the root (checked by `spr_topology`).
/// Uses `Result` for errors like missing sibling (violates binary assumption).
fn detach(flat_tree: &mut FlatTree, node_to_detach_idx: usize) -> Result<usize, RustreeError> {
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

    let grandparent_idx = parent.parent;
    if let Some(grandparent_idx) = grandparent_idx {
        child_link(
            flat_tree,
            grandparent_idx,
            parent_idx,
            "detach consistency error",
        )?;
    }

    match grandparent_idx {
        Some(gp_idx) => {
            replace_child(
                flat_tree,
                gp_idx,
                parent_idx,
                sibling_idx,
                "detach consistency error",
            )?;
            flat_tree.nodes[sibling_idx].parent = Some(gp_idx);
        }
        None => {
            flat_tree.root = sibling_idx;
            flat_tree.nodes[sibling_idx].parent = None;
        }
    }

    let parent = &mut flat_tree.nodes[parent_idx];
    parent.parent = None;
    sibling_side.set_child(parent, None);

    Ok(parent_idx)
}

/// Attaches a detached subtree (rooted at `P` = `detached_root_idx`)
/// above a target node `R` (`target_node_idx`).
/// Handles `Option`s gracefully. Uses `Result` for consistency errors.
fn attach(
    flat_tree: &mut FlatTree,
    detached_root_idx: usize,
    target_node_idx: usize,
) -> Result<(), RustreeError> {
    let occupied_side = {
        let p_node = flat_tree.nodes.get(detached_root_idx).ok_or_else(|| {
            RustreeError::Index(format!(
                "Detached root index {} out of bounds.",
                detached_root_idx
            ))
        })?;

        if p_node.parent.is_some() {
            return Err(RustreeError::Tree(format!(
                "Attach error: Node P ({}) to attach is not detached (parent: {:?}).",
                detached_root_idx, p_node.parent
            )));
        }

        only_child(p_node, detached_root_idx)?.0
    };

    let recipient_parent_idx =
        validated_parent_link(flat_tree, target_node_idx, "Attach consistency error")?;

    match recipient_parent_idx {
        Some(rp_idx) => {
            replace_child(
                flat_tree,
                rp_idx,
                target_node_idx,
                detached_root_idx,
                "Attach consistency error",
            )?;
            flat_tree.nodes[detached_root_idx].parent = Some(rp_idx);
        }
        None => {
            flat_tree.root = detached_root_idx;
            flat_tree.nodes[detached_root_idx].parent = None;
        }
    }

    occupied_side.opposite().set_child(
        &mut flat_tree.nodes[detached_root_idx],
        Some(target_node_idx),
    );
    flat_tree.nodes[target_node_idx].parent = Some(detached_root_idx);

    Ok(())
}

/// SPR moves for ROOTED trees. Otherwise, another kind of SPR move exists.
///
/// Performs SPR using the "reuse parent" method, handling Options explicitly.
/// See `detach` and `attach` for implementation details.
/// Rules & Limitations:
/// - Moved node `N` cannot be the root.
/// - Recipient `R` can be the root (P becomes new root).
/// - Cycle prevention: Recipient `R` cannot be a descendant of donor `N`.
/// - Ancestors of `N` and descendants of `N`'s sibling remain valid recipients.
/// - Trivial Moves (R is sibling of N) result in no change.
pub fn spr_topology(
    flat_tree: &mut FlatTree,
    moving_node_index: usize,
    recipient_idx: usize,
) -> Result<(), RustreeError> {
    // --- Pre-checks ---
    // 1. Basic index validity (using .get().is_none() is safer than direct index)
    if flat_tree.nodes.get(moving_node_index).is_none() {
        return Err(RustreeError::Index(format!(
            "Donor index {} out of bounds.",
            moving_node_index
        )));
    }
    if flat_tree.nodes.get(recipient_idx).is_none() {
        return Err(RustreeError::Index(format!(
            "Recipient index {} out of bounds.",
            recipient_idx
        )));
    }

    // 2. Moving node N cannot be an ancestor of the recipient node R.
    // --- Ancestry Check (Cycle Prevention) ---
    if is_ancestor(flat_tree, moving_node_index, recipient_idx) {
        return Err(RustreeError::Validation(format!(
            "Invalid SPR: moving node '{moving}' is an ancestor of recipient '{recipient}'. Move would create a cycle.",
            moving = flat_tree[moving_node_index].name,
            recipient = flat_tree[recipient_idx].name,
        )));
    }

    // 3. If the moved node and recipient are the same node, do nothing
    if moving_node_index == recipient_idx {
        return Ok(()); // Valid move, no change needed
    }

    // 4. Get moving node's parent P. Error if non-root has no parent.
    let moving_node_parent_index = flat_tree[moving_node_index].parent.ok_or_else(|| {
        RustreeError::Tree(format!(
            "SPR consistency error: moving node {} has no parent.",
            moving_node_index
        ))
    })?;

    // 5. If the recipient is the parent of the moving node, do nothing.
    if moving_node_parent_index == recipient_idx {
        return Ok(()); // Valid move, no change needed
    }

    // --- Check for Trivial Move ---
    // 6. If R is the sibling of N. Access parent P safely.
    // Note: We already know moving_node_parent_index is valid from step 4.
    let moving_node_parent = &flat_tree[moving_node_parent_index];
    let sibling_is_recipient =
        // Check if R is the right child and N is the left
        (moving_node_parent.left_child == Some(moving_node_index) && moving_node_parent.right_child == Some(recipient_idx)) ||
        // Check if R is the left child and N is the right
        (moving_node_parent.right_child == Some(moving_node_index) && moving_node_parent.left_child == Some(recipient_idx));

    if sibling_is_recipient {
        return Ok(()); // Valid move, no change needed
    }

    // Check the recipient's reverse parent link before detaching anything. The
    // attach step then cannot discover a pre-existing inconsistency after the
    // donor subtree has already been modified.
    validated_parent_link(flat_tree, recipient_idx, "SPR attach consistency error")?;

    // --- Perform the SPR move ---
    // Use `?` to propagate potential errors from detach/attach
    let detached_parent_idx = detach(flat_tree, moving_node_index)?;
    attach(flat_tree, detached_parent_idx, recipient_idx)?;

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
}
