//! Python trees are immutable. Indexing a forest, iterating it, or passing
//! trees to another binding can share each tree independently. Holding one
//! tree never keeps the rest of the batch alive.

use crate::dtl::DtlHistory;
use crate::{FlatTree, RecTree};
use std::borrow::Borrow;
use std::ops::Deref;
use std::sync::{Arc, LazyLock};

#[derive(Clone)]
pub(crate) struct SharedTree(Arc<Storage>);

enum Storage {
    Ready(RecTree),
    Simulated {
        species: Arc<FlatTree>,
        nodes: usize,
        counts: (usize, usize, usize, usize, usize),
        // The entire random process has finished. Only the deterministic
        // conversion from events to named nodes is deferred, at most once.
        tree: LazyLock<RecTree, Box<dyn FnOnce() -> RecTree + Send + Sync>>,
    },
}

impl SharedTree {
    pub fn simulated(history: DtlHistory) -> Self {
        // A degenerate calendar (e.g. simultaneous zero-length branches)
        // can leave nodes without a terminal event. In that case consult
        // the actual node annotations, just as for parsed trees.
        if history.events().len() != history.num_nodes() {
            return history.into_tree().into();
        }
        Self(Arc::new(Storage::Simulated {
            species: Arc::clone(history.species_tree()),
            nodes: history.num_nodes(),
            counts: history.count_events(),
            tree: LazyLock::new(Box::new(move || history.into_tree())),
        }))
    }

    pub fn species(&self) -> &Arc<FlatTree> {
        match self.0.as_ref() {
            Storage::Ready(tree) => &tree.species_tree,
            Storage::Simulated { species, .. } => species,
        }
    }

    pub fn count_events(&self) -> (usize, usize, usize, usize, usize) {
        match self.0.as_ref() {
            Storage::Ready(tree) => crate::dtl::count_events(tree),
            Storage::Simulated { counts, .. } => *counts,
        }
    }

    pub fn num_leaves(&self) -> usize {
        match self.0.as_ref() {
            Storage::Ready(tree) => tree
                .gene_tree
                .nodes
                .iter()
                .filter(|n| n.left_child.is_none() && n.right_child.is_none())
                .count(),
            Storage::Simulated { nodes, .. } => nodes / 2 + 1,
        }
    }

    pub fn num_nodes(&self) -> usize {
        match self.0.as_ref() {
            Storage::Ready(tree) => tree.gene_tree.nodes.len(),
            Storage::Simulated { nodes, .. } => *nodes,
        }
    }

    pub fn num_extant(&self) -> usize {
        match self.0.as_ref() {
            Storage::Ready(tree) => tree
                .gene_tree
                .nodes
                .iter()
                .zip(&tree.event_mapping)
                .filter(|(node, event)| {
                    node.left_child.is_none()
                        && node.right_child.is_none()
                        && **event == crate::Event::Leaf
                })
                .count(),
            Storage::Simulated { counts, .. } => counts.4,
        }
    }
}

impl From<RecTree> for SharedTree {
    fn from(tree: RecTree) -> Self {
        Self(Arc::new(Storage::Ready(tree)))
    }
}

impl Deref for SharedTree {
    type Target = RecTree;

    fn deref(&self) -> &Self::Target {
        match self.0.as_ref() {
            Storage::Ready(tree) => tree,
            Storage::Simulated { tree, .. } => tree,
        }
    }
}

impl Borrow<RecTree> for SharedTree {
    fn borrow(&self) -> &RecTree {
        self
    }
}
