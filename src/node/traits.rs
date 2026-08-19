//! Traits and operator implementations for tree types.

use super::{FlatNode, FlatTree};
use std::ops::Index;

/// Trait for types that have a name field.
pub trait HasName {
    fn name(&self) -> &str;
}

impl HasName for FlatNode {
    fn name(&self) -> &str {
        &self.name
    }
}

impl HasName for &FlatNode {
    fn name(&self) -> &str {
        &self.name
    }
}

impl Index<usize> for FlatTree {
    type Output = FlatNode;

    fn index(&self, index: usize) -> &Self::Output {
        &self.nodes[index]
    }
}
