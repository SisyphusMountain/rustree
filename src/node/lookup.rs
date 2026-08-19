//! Read-only lookup helpers for `FlatTree`.

use super::{FlatNode, FlatTree};

impl FlatTree {
    /// Find a node by name and return its index.
    pub fn find_node_index(&self, name: &str) -> Option<usize> {
        self.nodes.iter().position(|n| n.name == name)
    }

    /// Returns the number of nodes in the tree.
    #[allow(clippy::len_without_is_empty)] // A valid FlatTree is never empty.
    pub fn len(&self) -> usize {
        self.nodes.len()
    }

    /// Returns all structural leaf nodes (nodes with no children).
    pub fn get_leaves(&self) -> Vec<&FlatNode> {
        self.nodes
            .iter()
            .filter(|n| n.left_child.is_none() && n.right_child.is_none())
            .collect()
    }

    /// Returns extant leaf nodes — leaves whose birth-death event is `BDEvent::Leaf`.
    pub fn get_extant_leaves(&self) -> Vec<&FlatNode> {
        use crate::bd::BDEvent;
        self.nodes
            .iter()
            .filter(|n| {
                n.left_child.is_none()
                    && n.right_child.is_none()
                    && n.bd_event == Some(BDEvent::Leaf)
            })
            .collect()
    }
}
