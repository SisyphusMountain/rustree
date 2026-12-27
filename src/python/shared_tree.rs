//! Python trees are immutable. Indexing a forest, iterating it, or passing
//! trees to another binding can share each tree independently. Holding one
//! tree never keeps the rest of the batch alive.

use crate::dtl::{DTLEvent, DtlHistory};
use crate::sampling::MarkedTree;
use crate::{FlatTree, RecTree};
use std::borrow::Borrow;
use std::ops::Deref;
use std::sync::{Arc, Mutex, OnceLock};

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
        history: Mutex<Option<DtlHistory>>,
        tree: OnceLock<RecTree>,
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
            history: Mutex::new(Some(history)),
            tree: OnceLock::new(),
        }))
    }

    /// If another thread has already taken the history, the caller
    /// falls back to the full tree via Deref after dropping the guard.
    pub(super) fn with_history<T>(&self, read: impl FnOnce(&DtlHistory) -> T) -> Option<T> {
        if let Storage::Simulated { history, tree, .. } = self.0.as_ref() {
            if tree.get().is_none() {
                let guard = history.lock().expect("history lock poisoned");
                return guard.as_ref().map(read);
            }
        }
        None
    }

    pub fn to_newick(&self) -> Result<String, crate::RustreeError> {
        self.with_history(DtlHistory::to_newick)
            .unwrap_or_else(|| self.gene_tree.to_newick())
    }

    pub fn to_xml(&self) -> String {
        self.with_history(DtlHistory::to_xml)
            .unwrap_or_else(|| self.deref().to_xml())
    }

    pub fn extant_gene_names(&self) -> Vec<String> {
        self.with_history(DtlHistory::extant_gene_names)
            .unwrap_or_else(|| {
                let tree = self.deref();
                tree.gene_tree
                    .nodes
                    .iter()
                    .zip(&tree.event_mapping)
                    .filter(|(node, event)| {
                        node.left_child.is_none()
                            && node.right_child.is_none()
                            && **event == crate::Event::Leaf
                    })
                    .map(|(node, _)| node.name.clone())
                    .collect()
            })
    }

    pub fn sample_extant_on(
        &self,
        species: &Arc<FlatTree>,
        remap: Option<&[Option<usize>]>,
    ) -> Option<RecTree> {
        self.with_history(|h| h.sample_extant_on(Arc::clone(species), remap))
            .unwrap_or_else(|| {
                let tree = self.deref();
                MarkedTree::extant_genes(&tree.gene_tree, &tree.event_mapping)
                    .map(|selected| selected.reconcile(tree, Arc::clone(species), remap))
            })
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

    /// Species at each transfer and its two children, in gene node order.
    /// Clade tables never need gene names or the other eleven CSV columns.
    pub(super) fn transfer_locations(&self) -> Vec<[Option<usize>; 3]> {
        if let Some(mut events) = self.with_history(|history| {
            let mut events = Vec::with_capacity(history.count_events().2);
            for event in history.events() {
                if let DTLEvent::Transfer {
                    gene_id,
                    species_id,
                    to_species,
                    ..
                } = *event
                {
                    events.push((gene_id, species_id, to_species));
                }
            }
            events
        }) {
            events.sort_unstable_by_key(|event| event.0);
            return events
                .into_iter()
                .map(|(_, donor, recipient)| [Some(donor), Some(donor), Some(recipient)])
                .collect();
        }

        // After sampling a child may lie farther down the species tree.
        // Preserve the actual mappings for the clade consistency checks.
        let tree = self.deref();
        tree.event_mapping
            .iter()
            .enumerate()
            .filter(|(_, event)| **event == crate::Event::Transfer)
            .map(|(i, _)| {
                let node = &tree.gene_tree.nodes[i];
                [
                    tree.node_mapping[i],
                    node.left_child.and_then(|j| tree.node_mapping[j]),
                    node.right_child.and_then(|j| tree.node_mapping[j]),
                ]
            })
            .collect()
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

    pub(super) fn find_node_index(&self, name: &str) -> Option<usize> {
        let nodes = &self.gene_tree.nodes;
        if matches!(self.0.as_ref(), Storage::Simulated { .. }) {
            // Only untouched simulations guarantee a canonical _<node ID>
            // suffix. Verify the entire name, including the species prefix.
            let (_, suffix) = name.rsplit_once('_')?;
            let i = suffix.parse::<usize>().ok()?;
            return (nodes.get(i)?.name == name).then_some(i);
        }
        // Parsed or sampled trees can have arbitrary or duplicate names.
        nodes.iter().position(|node| node.name == name)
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
            Storage::Simulated { history, tree, .. } => tree.get_or_init(|| {
                let draw = history
                    .lock()
                    .expect("history lock poisoned")
                    .take()
                    .expect("only the tree initializer consumes the history");
                draw.into_tree()
            }),
        }
    }
}

impl Borrow<RecTree> for SharedTree {
    fn borrow(&self) -> &RecTree {
        self
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bd::simulate_bd_tree, dtl::simulate_dtl_iter};
    use rand::{rngs::StdRng, SeedableRng};
    use std::sync::Barrier;

    #[test]
    fn exports_and_sampling_can_share_a_draw_with_materialization() {
        let mut rng = StdRng::seed_from_u64(42);
        let mut sp = simulate_bd_tree(100, 1., 0.3, &mut rng).unwrap();
        sp.nodes[0].name = "a_long_label_Δ".into();
        let mut iter = simulate_dtl_iter(
            &sp,
            sp.root,
            0.2,
            0.3,
            0.2,
            Some(2.),
            Some(0.5),
            1,
            true,
            &mut rng,
        )
        .unwrap();
        let draw = iter.next_history().unwrap().unwrap();
        let counts = draw.count_events();
        let shared = SharedTree::simulated(draw);
        let Storage::Simulated { tree, history, .. } = shared.0.as_ref() else {
            panic!()
        };
        let expected = shared.to_newick().unwrap();
        let xml = shared.to_xml();
        let names = shared.extant_gene_names();
        let sampled = shared.sample_extant_on(shared.species(), None).unwrap();
        assert_eq!(shared.count_events(), counts);
        assert!(tree.get().is_none());
        let barrier = Barrier::new(4);
        std::thread::scope(|scope| {
            for i in 0..4 {
                let (handle, start, reference) = (shared.clone(), &barrier, &expected);
                scope.spawn(move || {
                    start.wait();
                    if i % 2 == 0 {
                        assert_eq!(handle.to_newick().unwrap(), *reference);
                    } else {
                        assert_eq!(handle.gene_tree.to_newick().unwrap(), *reference);
                        assert_eq!(crate::dtl::count_events(&handle), counts);
                    }
                });
            }
        });
        assert!(history.lock().unwrap().is_none());
        assert!(std::ptr::eq(tree.get().unwrap(), &*shared));
        assert_eq!(shared.to_newick().unwrap(), expected);
        assert_eq!(shared.to_xml(), xml);
        assert_eq!(shared.extant_gene_names(), names);
        let full = shared.sample_extant_on(shared.species(), None).unwrap();
        assert_eq!(full.to_xml(), sampled.to_xml());
        assert_eq!(full.transfer_recipient, sampled.transfer_recipient);
    }
}
