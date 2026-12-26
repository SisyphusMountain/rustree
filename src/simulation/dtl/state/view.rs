//! Temporary topology for operations that visit a history in tree order.
//! The reconciliation and names can be read without constructing a RecTree.

use super::{DTLEvent, DtlHistory};
use crate::io::rectree_csv::TableView;
use crate::node::view::{GeneView, Label, TreeView};
use crate::node::{Event, FlatTree, RecTree};
use crate::sampling::MarkedTree;
use std::sync::Arc;

struct Edge {
    species: usize,
    // Splits create consecutive children. The root (0) is never a child.
    left: usize,
    // Holds the edge's start until the corresponding event is visited.
    length: f64,
}

impl Edge {
    fn new(species: usize, start: f64) -> Self {
        Self {
            species,
            left: 0,
            length: start,
        }
    }
}

struct HistoryTree<const ANNOTATED: bool, const TABLE: bool> {
    edges: Vec<Edge>,
    kinds: Vec<Event>,
    species: Arc<FlatTree>,
    // Only tables need parents and exact end times. The root has no parent.
    coordinates: Vec<(usize, f64)>,
}

impl DtlHistory {
    // Keep annotations in a separate array so Newick only needs three
    // words per edge. Only the annotated version implements GeneView.
    fn topology<const ANNOTATED: bool, const TABLE: bool>(&self) -> HistoryTree<ANNOTATED, TABLE> {
        let mut edges = Vec::with_capacity(self.nodes);
        edges.push(Edge::new(self.origin, self.start));
        let mut kinds = if ANNOTATED {
            vec![Event::Speciation; self.nodes]
        } else {
            Vec::new()
        };
        let mut coordinates = Vec::new();
        if TABLE {
            coordinates.reserve(self.nodes);
            coordinates.push((0, self.start));
        }
        for event in &self.events {
            let (id, time, kind, children) = Self::step(event, &self.species_tree);
            let next = edges.len();
            let edge = &mut edges[id];
            edge.length = time - edge.length;
            if ANNOTATED {
                kinds[id] = kind;
            }
            if TABLE {
                coordinates[id].1 = time;
            }
            if let Some([a, b]) = children {
                edge.left = next;
                edges.push(Edge::new(a, time));
                edges.push(Edge::new(b, time));
                if TABLE {
                    coordinates.extend([(id, time); 2]);
                }
            }
        }
        // Simultaneous zero-length branches can leave a node without
        // a terminal event. It retains zero length and its parent's kind.
        if self.events.len() != self.nodes {
            let mut finished = vec![false; self.nodes];
            for event in &self.events {
                finished[Self::step(event, &self.species_tree).0] = true;
            }
            for (id, edge) in edges.iter_mut().enumerate() {
                if !finished[id] {
                    edge.length = 0.0;
                } else if ANNOTATED && edge.left != 0 {
                    for child in [edge.left, edge.left + 1] {
                        if !finished[child] {
                            kinds[child] = kinds[id].clone();
                        }
                    }
                }
            }
        }
        HistoryTree {
            edges,
            kinds,
            species: Arc::clone(&self.species_tree),
            coordinates,
        }
    }

    // The returned view owns its topology so the Python wrapper can release
    // its history lock before doing any file I/O or calling Python.
    pub(crate) fn table_view(&self) -> impl TableView {
        self.topology::<true, true>()
    }

    /// Write the same reconciled node table as [`RecTree::save_csv`]
    /// without constructing a named tree.
    pub fn save_csv(&self, filepath: &str) -> std::io::Result<()> {
        crate::io::rectree_csv::save_table(&self.table_view(), filepath)
    }

    /// The ape converter only needs topology, labels and branch lengths.
    #[cfg(feature = "r")]
    pub(crate) fn gene_topology(&self) -> impl TreeView + '_ {
        self.topology::<false, false>()
    }

    /// Write the gene tree directly from the history, without a trailing
    /// semicolon, as in [`FlatTree::to_newick`].
    pub fn to_newick(&self) -> Result<String, crate::RustreeError> {
        let out = crate::newick::newick_bytes(&self.topology::<false, false>())?;
        String::from_utf8(out).map_err(|e| crate::RustreeError::Tree(e.to_string()))
    }

    /// Export the complete reconciled history as RecPhyloXML.
    pub fn to_xml(&self) -> String {
        crate::io::rectree_xml::write_trees(&[&self.topology::<true, false>()])
    }

    /// Names of surviving genes in node-index order, matching the full tree.
    pub fn extant_gene_names(&self) -> Vec<String> {
        let mut names = Vec::with_capacity(self.extant);
        if self.extant == 0 {
            return names;
        }
        // Leaf events arrive in time order. Scatter their species by gene ID
        // so we can reproduce node order without sorting or naming losses.
        let mut extant = vec![usize::MAX; self.nodes];
        for event in &self.events {
            if let DTLEvent::Leaf {
                gene_id,
                species_id,
                ..
            } = *event
            {
                extant[gene_id] = species_id;
            }
        }
        for (i, sp) in extant.into_iter().enumerate() {
            if sp != usize::MAX {
                names.push(Label::Simulated(&self.species_tree.nodes[sp].name, i).into_string());
            }
        }
        names
    }

    /// Return the subtree of extant genes on the original species tree,
    /// or None when no copies survive. Only retained genes receive names.
    pub fn sample_extant(&self) -> Option<RecTree> {
        self.sample_extant_on(Arc::clone(&self.species_tree), None)
    }

    pub(crate) fn sample_extant_on(
        &self,
        species: Arc<FlatTree>,
        remap: Option<&[Option<usize>]>,
    ) -> Option<RecTree> {
        if self.extant == 0 {
            return None;
        }
        let tree = self.topology::<true, false>();
        let selection = MarkedTree::new(&tree, |id| *tree.event(id) == Event::Leaf)?;
        Some(selection.reconcile(&tree, species, remap))
    }
}

impl<const ANNOTATED: bool, const TABLE: bool> TreeView for HistoryTree<ANNOTATED, TABLE> {
    fn len(&self) -> usize {
        self.edges.len()
    }
    fn root(&self) -> usize {
        0
    }
    fn children(&self, i: usize) -> (Option<usize>, Option<usize>) {
        match self.edges[i].left {
            0 => (None, None),
            left => (Some(left), Some(left + 1)),
        }
    }
    fn length(&self, i: usize) -> f64 {
        self.edges[i].length
    }
    fn label(&self, i: usize) -> Label<'_> {
        Label::Simulated(&self.species.nodes[self.edges[i].species].name, i)
    }
}

impl<const TABLE: bool> GeneView for HistoryTree<true, TABLE> {
    type Tree = Self;
    fn genes(&self) -> &Self {
        self
    }
    fn species(&self) -> &FlatTree {
        &self.species
    }
    fn location(&self, i: usize) -> Option<usize> {
        Some(self.edges[i].species)
    }
    fn event(&self, i: usize) -> &Event {
        &self.kinds[i]
    }
    fn recipient(&self, i: usize) -> Option<usize> {
        let edge = &self.edges[i];
        (self.kinds[i] == Event::Transfer && edge.left != 0)
            .then(|| self.edges[edge.left + 1].species)
    }
}

impl TableView for HistoryTree<true, true> {
    fn parent(&self, i: usize) -> Option<usize> {
        (i != 0).then(|| self.coordinates[i].0)
    }
    fn depth(&self, i: usize) -> Option<f64> {
        Some(self.coordinates[i].1)
    }
}
