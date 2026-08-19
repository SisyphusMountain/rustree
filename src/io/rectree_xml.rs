//! XML serialization and parsing for reconciled trees (RecTree).
//!
//! Serialization walks the arena with an explicit stack, like
//! [`crate::newick`]'s writer, so a ladder-shaped gene tree cannot overflow the
//! call stack on the way out any more than it can on the way in.
//!
//! Indentation is capped (see [`indent_for`]). Emitting one tab per level makes
//! the output quadratic in depth — a 60,000-node ladder used to serialise to
//! 9.9 GB, essentially all of it tabs — and RecPhyloXML consumers, `thirdkind`
//! included, are fed a file rather than a person reading it. The cap keeps the
//! shallow output readable while making the size linear in node count.

use crate::error::RustreeError;
use crate::node::rectree::Event;
use crate::node::{FlatTree, RecTree};
use std::fmt::Write as _;

/// Indentation levels beyond this one reuse the deepest prefix.
const MAX_INDENT_DEPTH: usize = 8;

const INDENTS: [&str; MAX_INDENT_DEPTH + 1] = [
    "",
    "\t",
    "\t\t",
    "\t\t\t",
    "\t\t\t\t",
    "\t\t\t\t\t",
    "\t\t\t\t\t\t",
    "\t\t\t\t\t\t\t",
    "\t\t\t\t\t\t\t\t",
];

/// The indentation prefix for `depth`, saturating at [`MAX_INDENT_DEPTH`].
///
/// Returning a `&'static str` rather than building a `String` also removes the
/// per-clade allocation the old helper made on every line it indented.
fn indent_for(depth: usize) -> &'static str {
    INDENTS[depth.min(MAX_INDENT_DEPTH)]
}

/// Writes the shared `<?xml ?>` declaration and `<recPhylo>` opening tag.
fn push_header(xml: &mut String) {
    xml.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    xml.push_str("<recPhylo\n");
    xml.push_str("\txmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"\n");
    xml.push_str("\txsi:schemaLocation=\"http://www.recg.org ./recGeneTreeXML.xsd\"\n");
    xml.push_str("\txmlns=\"http://www.recg.org\">\n");
}

/// Appends a branch length in the same form `f64::to_string` produces.
fn push_length(xml: &mut String, length: f64) {
    // Writing into a String is infallible; the Result exists only for the
    // generic fmt::Write signature.
    let _ = write!(xml, "{length}");
}

/// One pending action in an iterative clade walk.
enum Step {
    /// Emit the opening tags of this clade, then queue its children.
    Descend { index: usize, depth: usize },
    /// Emit the `</clade>` that closes a clade opened at this depth.
    Close { depth: usize },
}

/// Queues the `</clade>` for `index` and then its children, so the children are
/// emitted left-to-right before the clade closes.
fn push_children(stack: &mut Vec<Step>, tree: &FlatTree, index: usize, depth: usize) {
    let node = &tree.nodes[index];
    stack.push(Step::Close { depth });
    // Popped in reverse, so the left child is emitted first.
    for child in [node.right_child, node.left_child].into_iter().flatten() {
        stack.push(Step::Descend {
            index: child,
            depth: depth + 1,
        });
    }
}

/// Guards an iterative walk against an arena whose child indices form a cycle.
///
/// A well-formed tree descends into each node at most once, so exceeding the
/// node count proves a child index points back at an ancestor. Rather than
/// spinning until memory runs out, the walk stops descending and drains the
/// `Close` steps already queued, which keeps the emitted XML balanced.
struct DescentBudget {
    remaining: usize,
    exhausted: bool,
}

impl DescentBudget {
    fn new(limit: usize) -> Self {
        DescentBudget {
            remaining: limit,
            exhausted: false,
        }
    }

    /// Returns `true` while descending is still allowed.
    fn take(&mut self) -> bool {
        if self.exhausted {
            return false;
        }
        match self.remaining.checked_sub(1) {
            Some(left) => {
                self.remaining = left;
                true
            }
            None => {
                log::warn!(
                    "Cycle detected during RecPhyloXML serialization: stopping after visiting \
                     every node once; the output is truncated"
                );
                self.exhausted = true;
                false
            }
        }
    }
}

/// Generate RecPhyloXML with multiple gene trees sharing one species tree.
///
/// The species tree is taken from the first RecTree. All gene trees are written
/// as separate `<recGeneTree>` sections, which thirdkind renders overlaid.
pub fn multi_to_xml(rec_trees: &[&RecTree]) -> String {
    if rec_trees.is_empty() {
        return String::new();
    }

    let first = rec_trees[0];
    let estimated_size = rec_trees
        .iter()
        .map(|rt| rt.gene_tree.nodes.len() * 200)
        .sum::<usize>()
        + 1000;
    let mut xml = String::with_capacity(estimated_size);

    push_header(&mut xml);

    // Species tree (shared, from first RecTree)
    xml.push_str("<spTree>\n<phylogeny>\n");
    first.write_species_clade(&mut xml, first.species_tree.root, 0);
    xml.push_str("</phylogeny>\n</spTree>\n");

    // Gene tree sections
    for rt in rec_trees {
        xml.push_str("<recGeneTree>\n<phylogeny rooted=\"true\">\n");
        rt.write_gene_clade(&mut xml, rt.gene_tree.root, 0);
        xml.push_str("</phylogeny>\n</recGeneTree>\n");
    }

    xml.push_str("</recPhylo>\n");
    xml
}

// ============================================================================
// RecTree XML serialization
// ============================================================================

impl RecTree {
    /// Exports the reconciled tree to RecPhyloXML format with branch lengths.
    #[must_use]
    pub fn to_xml(&self) -> String {
        let estimated_size = self.gene_tree.nodes.len() * 200 + 1000;
        let mut xml = String::with_capacity(estimated_size);

        push_header(&mut xml);

        // Species tree section
        xml.push_str("<spTree>\n<phylogeny>\n");
        self.write_species_clade(&mut xml, self.species_tree.root, 0);
        xml.push_str("</phylogeny>\n</spTree>\n");

        // Gene tree section
        xml.push_str("<recGeneTree>\n<phylogeny rooted=\"true\">\n");
        self.write_gene_clade(&mut xml, self.gene_tree.root, 0);
        xml.push_str("</phylogeny>\n</recGeneTree>\n");

        xml.push_str("</recPhylo>\n");
        xml
    }

    /// Writes the species subtree rooted at `node_idx`, starting at `indent`.
    pub(crate) fn write_species_clade(&self, xml: &mut String, node_idx: usize, indent: usize) {
        let tree: &FlatTree = &self.species_tree;
        if node_idx >= tree.nodes.len() {
            return;
        }

        let mut budget = DescentBudget::new(tree.nodes.len());
        let mut stack = vec![Step::Descend {
            index: node_idx,
            depth: indent,
        }];

        while let Some(step) = stack.pop() {
            match step {
                Step::Descend { index, depth } => {
                    if index >= tree.nodes.len() || !budget.take() {
                        continue;
                    }
                    let node = &tree.nodes[index];
                    let pad = indent_for(depth);

                    xml.push_str(pad);
                    xml.push_str("<clade>\n");
                    xml.push_str(pad);
                    xml.push_str("\t<name>");
                    if node.name.is_empty() {
                        xml.push_str("root");
                    } else {
                        xml.push_str(&node.name);
                    }
                    xml.push_str("</name>\n");
                    xml.push_str(pad);
                    xml.push_str("\t<branchLength>");
                    push_length(xml, node.length);
                    xml.push_str("</branchLength>\n");

                    push_children(&mut stack, tree, index, depth);
                }
                Step::Close { depth } => {
                    xml.push_str(indent_for(depth));
                    xml.push_str("</clade>\n");
                }
            }
        }
    }

    /// Writes the reconciled gene subtree rooted at `node_idx`, with its events.
    pub(crate) fn write_gene_clade(&self, xml: &mut String, node_idx: usize, indent: usize) {
        let tree = &self.gene_tree;
        if node_idx >= tree.nodes.len() {
            return;
        }

        // Fallback species for unmapped nodes (e.g., after pruning): thirdkind
        // requires speciesLocation on every event, so there is always a name.
        let root_name = &self.species_tree.nodes[self.species_tree.root].name;
        let fallback_name = if root_name.is_empty() {
            "root"
        } else {
            root_name.as_str()
        };

        let mut budget = DescentBudget::new(tree.nodes.len());
        let mut stack = vec![Step::Descend {
            index: node_idx,
            depth: indent,
        }];

        while let Some(step) = stack.pop() {
            match step {
                Step::Descend { index, depth } => {
                    if index >= tree.nodes.len() || !budget.take() {
                        continue;
                    }
                    let node = &tree.nodes[index];
                    let species_idx_opt = self.node_mapping[index];
                    let species_name = species_idx_opt
                        .map(|idx| {
                            let name = self.species_tree.nodes[idx].name.as_str();
                            if name.is_empty() {
                                fallback_name
                            } else {
                                name
                            }
                        })
                        .unwrap_or(fallback_name);
                    let event = &self.event_mapping[index];
                    let pad = indent_for(depth);

                    xml.push_str(pad);
                    xml.push_str("<clade>\n");

                    // Node name
                    xml.push_str(pad);
                    xml.push_str("\t<name>");
                    match event {
                        Event::Loss => xml.push_str("loss"),
                        _ => xml.push_str(&node.name),
                    }
                    xml.push_str("</name>\n");

                    xml.push_str(pad);
                    xml.push_str("\t<branchLength>");
                    push_length(xml, node.length);
                    xml.push_str("</branchLength>\n");

                    // Events section
                    xml.push_str(pad);
                    xml.push_str("\t<eventsRec>\n");

                    // A node is a transfer recipient when its parent is the
                    // transfer donor and the two sit in different species.
                    let is_transfer_recipient = node.parent.is_some_and(|parent_idx| {
                        self.event_mapping[parent_idx] == Event::Transfer
                            && matches!(
                                (species_idx_opt, self.node_mapping[parent_idx]),
                                (Some(a), Some(b)) if a != b
                            )
                    });

                    if is_transfer_recipient {
                        xml.push_str(pad);
                        xml.push_str("\t\t<transferBack destinationSpecies=\"");
                        xml.push_str(species_name);
                        xml.push_str("\"/>\n");
                    }

                    // Every event maps to one tag, except a transfer donor with
                    // an incomplete pair of children, which emits none.
                    let event_tag = match event {
                        Event::Speciation => Some("speciation"),
                        Event::Duplication => Some("duplication"),
                        Event::Transfer => (node.left_child.is_some()
                            && node.right_child.is_some())
                        .then_some("branchingOut"),
                        Event::Loss => Some("loss"),
                        Event::Leaf => Some("leaf"),
                    };

                    if let Some(tag) = event_tag {
                        xml.push_str(pad);
                        xml.push_str("\t\t<");
                        xml.push_str(tag);
                        xml.push_str(" speciesLocation=\"");
                        xml.push_str(species_name);
                        xml.push_str("\"/>\n");
                    }

                    xml.push_str(pad);
                    xml.push_str("\t</eventsRec>\n");

                    push_children(&mut stack, tree, index, depth);
                }
                Step::Close { depth } => {
                    xml.push_str(indent_for(depth));
                    xml.push_str("</clade>\n");
                }
            }
        }
    }

    // ========================================================================
    // Parsing constructors
    // ========================================================================

    /// Parse a RecPhyloXML string and create a RecTree.
    pub fn from_xml(xml_content: &str) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_recphyloxml;

        let (species_tree, gene_tree, node_mapping, event_mapping) =
            parse_recphyloxml(xml_content)?;

        Ok(RecTree::new_owned(
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
        ))
    }

    /// Parse a RecPhyloXML file and create a RecTree.
    pub fn from_xml_file(filepath: &str) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_recphyloxml_file;

        let (species_tree, gene_tree, node_mapping, event_mapping) =
            parse_recphyloxml_file(filepath)?;

        Ok(RecTree::new_owned(
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
        ))
    }

    /// Parse gene-tree-only RecPhyloXML with a separate species tree.
    ///
    /// This is useful when the species tree is provided separately (e.g., from a Newick file)
    /// and the XML only contains the reconciled gene tree (no `<spTree>` section).
    pub fn from_gene_tree_xml(
        xml_content: &str,
        species_tree: FlatTree,
    ) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_gene_tree_only;

        let (gene_tree, node_mapping, event_mapping) =
            parse_gene_tree_only(xml_content, &species_tree)?;

        Ok(RecTree::new_owned(
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
        ))
    }

    /// Parse gene-tree-only RecPhyloXML file with a separate species tree.
    pub fn from_gene_tree_xml_file(
        xml_filepath: &str,
        species_tree: FlatTree,
    ) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_gene_tree_only_file;

        let (gene_tree, node_mapping, event_mapping) =
            parse_gene_tree_only_file(xml_filepath, &species_tree)?;

        Ok(RecTree::new_owned(
            species_tree,
            gene_tree,
            node_mapping,
            event_mapping,
        ))
    }

    /// Parse reconciled tree from separate files: Newick species tree + gene tree XML.
    ///
    /// # Example
    /// ```no_run
    /// use rustree::RecTree;
    ///
    /// let rec_tree = RecTree::from_separate_files(
    ///     "species_tree.nwk",
    ///     "gene_tree_rec.xml"
    /// )?;
    /// # Ok::<(), rustree::RustreeError>(())
    /// ```
    pub fn from_separate_files(
        species_newick_path: &str,
        gene_xml_path: &str,
    ) -> Result<Self, RustreeError> {
        use std::fs;

        let species_newick = fs::read_to_string(species_newick_path)?;

        let species_tree = crate::newick::parse_newick_normalized(&species_newick)?;

        Self::from_gene_tree_xml_file(gene_xml_path, species_tree)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::node::FlatNode;

    fn node(name: &str, left: Option<usize>, right: Option<usize>, length: f64) -> FlatNode {
        FlatNode {
            name: name.to_string(),
            left_child: left,
            right_child: right,
            parent: None,
            depth: None,
            length,
            bd_event: None,
        }
    }

    /// A ladder: internal node `2i` carries leaf `2i+1` on the left and the next
    /// rung on the right, so the tree is `rungs` deep with `2 * rungs + 1` nodes.
    fn ladder(rungs: usize) -> FlatTree {
        let mut nodes = Vec::with_capacity(2 * rungs + 1);
        for i in 0..rungs {
            let base = 2 * i;
            nodes.push(node("I", Some(base + 1), Some(base + 2), 1.0));
            nodes.push(node("L", None, None, 1.0));
        }
        nodes.push(node("tip", None, None, 1.0));
        for i in 0..nodes.len() {
            for child in [nodes[i].left_child, nodes[i].right_child]
                .into_iter()
                .flatten()
            {
                nodes[child].parent = Some(i);
            }
        }
        FlatTree::try_new(nodes, 0).unwrap()
    }

    /// Reconciles every gene node onto species node 0, so the shape is free to
    /// be as deep as a test wants.
    fn rec_tree_from(species: FlatTree, gene: FlatTree) -> RecTree {
        let n = gene.nodes.len();
        RecTree::new_owned(species, gene, vec![Some(0); n], vec![Event::Leaf; n])
    }

    #[test]
    fn writes_the_expected_document_for_a_shallow_tree() {
        let input = r#"<recPhylo xmlns="http://www.recg.org">
<spTree><phylogeny><clade><name>Root</name><branchLength>0.0</branchLength>
<clade><name>A</name><branchLength>1.0</branchLength></clade>
<clade><name>B</name><branchLength>1.5</branchLength></clade>
</clade></phylogeny></spTree>
<recGeneTree><phylogeny rooted="true"><clade><name>g0</name><branchLength>0.0</branchLength>
<eventsRec><duplication speciesLocation="Root"/></eventsRec>
<clade><name>g1</name><branchLength>1.0</branchLength><eventsRec><leaf speciesLocation="A"/></eventsRec></clade>
<clade><name>g2</name><branchLength>2.25</branchLength><eventsRec><leaf speciesLocation="B"/></eventsRec></clade>
</clade></phylogeny></recGeneTree></recPhylo>"#;

        // Shallower than MAX_INDENT_DEPTH, so this is exactly what the previous
        // recursive writer emitted, byte for byte.
        let expected = "<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n\
<recPhylo\n\
\txmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"\n\
\txsi:schemaLocation=\"http://www.recg.org ./recGeneTreeXML.xsd\"\n\
\txmlns=\"http://www.recg.org\">\n\
<spTree>\n<phylogeny>\n\
<clade>\n\t<name>Root</name>\n\t<branchLength>0</branchLength>\n\
\t<clade>\n\t\t<name>A</name>\n\t\t<branchLength>1</branchLength>\n\t</clade>\n\
\t<clade>\n\t\t<name>B</name>\n\t\t<branchLength>1.5</branchLength>\n\t</clade>\n\
</clade>\n\
</phylogeny>\n</spTree>\n\
<recGeneTree>\n<phylogeny rooted=\"true\">\n\
<clade>\n\t<name>g0</name>\n\t<branchLength>0</branchLength>\n\
\t<eventsRec>\n\t\t<duplication speciesLocation=\"Root\"/>\n\t</eventsRec>\n\
\t<clade>\n\t\t<name>g1</name>\n\t\t<branchLength>1</branchLength>\n\
\t\t<eventsRec>\n\t\t\t<leaf speciesLocation=\"A\"/>\n\t\t</eventsRec>\n\t</clade>\n\
\t<clade>\n\t\t<name>g2</name>\n\t\t<branchLength>2.25</branchLength>\n\
\t\t<eventsRec>\n\t\t\t<leaf speciesLocation=\"B\"/>\n\t\t</eventsRec>\n\t</clade>\n\
</clade>\n\
</phylogeny>\n</recGeneTree>\n\
</recPhylo>\n";

        let rec_tree = RecTree::from_xml(input).unwrap();
        assert_eq!(rec_tree.to_xml(), expected);
    }

    #[test]
    fn indentation_saturates_instead_of_growing_with_depth() {
        assert_eq!(indent_for(MAX_INDENT_DEPTH).len(), MAX_INDENT_DEPTH);
        assert_eq!(
            indent_for(MAX_INDENT_DEPTH + 1),
            indent_for(MAX_INDENT_DEPTH)
        );
        assert_eq!(indent_for(1_000_000), indent_for(MAX_INDENT_DEPTH));

        // No line in a deep document may carry more tabs than the cap plus the
        // two structural tabs an event line adds.
        let tree = ladder(50);
        let rec_tree = rec_tree_from(tree.clone(), tree);
        let xml = rec_tree.to_xml();
        let widest = xml
            .lines()
            .map(|line| line.len() - line.trim_start_matches('\t').len())
            .max()
            .unwrap();
        assert_eq!(widest, MAX_INDENT_DEPTH + 2);
    }

    #[test]
    fn deep_trees_serialise_without_recursing() {
        // 10_001 nodes; the recursive writer overflowed well before this depth
        // once the indentation blow-up was removed.
        let tree = ladder(5_000);
        let rec_tree = rec_tree_from(tree.clone(), tree);
        let xml = rec_tree.to_xml();

        let nodes = rec_tree.gene_tree.nodes.len();
        assert_eq!(xml.matches("<clade>").count(), 2 * nodes);
        assert_eq!(xml.matches("</clade>").count(), 2 * nodes);
        // Linear in node count: the old writer spent ~depth tabs per line here.
        assert!(
            xml.len() < nodes * 400,
            "{} bytes for {} nodes",
            xml.len(),
            nodes
        );
    }

    #[test]
    fn a_cyclic_arena_terminates_with_balanced_tags() {
        // Node 2's left child points back at the root.
        let nodes = vec![
            node("root", Some(1), Some(2), 0.0),
            node("A", None, None, 1.0),
            node("mid", Some(0), None, 1.0),
        ];
        let species = FlatTree::try_new(nodes, 0).unwrap();
        let gene = FlatTree {
            nodes: vec![node("g", None, None, 0.0)],
            root: 0,
        };
        let rec_tree = rec_tree_from(species, gene);

        let xml = rec_tree.to_xml();
        assert_eq!(
            xml.matches("<clade>").count(),
            xml.matches("</clade>").count()
        );
    }

    #[test]
    fn out_of_range_roots_write_nothing() {
        let tree = ladder(2);
        let rec_tree = rec_tree_from(tree.clone(), tree);
        let mut xml = String::new();
        rec_tree.write_species_clade(&mut xml, 999, 0);
        rec_tree.write_gene_clade(&mut xml, 999, 0);
        assert!(xml.is_empty());
    }

    #[test]
    fn transfer_donors_and_recipients_keep_their_tags() {
        let species = FlatTree {
            nodes: vec![
                node("Root", Some(1), Some(2), 0.0),
                node("A", None, None, 1.0),
                node("B", None, None, 1.0),
            ],
            root: 0,
        };
        let mut gene_nodes = vec![
            node("d", Some(1), Some(2), 0.0),
            node("kept", None, None, 1.0),
            node("moved", None, None, 1.0),
        ];
        gene_nodes[1].parent = Some(0);
        gene_nodes[2].parent = Some(0);
        let gene = FlatTree {
            nodes: gene_nodes,
            root: 0,
        };
        let rec_tree = RecTree::new_owned(
            species,
            gene,
            vec![Some(1), Some(1), Some(2)],
            vec![Event::Transfer, Event::Leaf, Event::Leaf],
        );

        let xml = rec_tree.to_xml();
        assert!(xml.contains("<branchingOut speciesLocation=\"A\"/>"));
        assert!(xml.contains("<transferBack destinationSpecies=\"B\"/>"));
        // The recipient still emits its own event tag after the transferBack.
        assert!(xml.contains("<leaf speciesLocation=\"B\"/>"));
    }

    #[test]
    fn a_transfer_without_two_children_emits_no_event_tag() {
        let species = FlatTree {
            nodes: vec![node("Root", None, None, 0.0)],
            root: 0,
        };
        let gene = FlatTree {
            nodes: vec![node("g", None, None, 0.0)],
            root: 0,
        };
        let rec_tree = RecTree::new_owned(species, gene, vec![Some(0)], vec![Event::Transfer]);
        let xml = rec_tree.to_xml();
        assert!(xml.contains("<eventsRec>\n\t</eventsRec>"), "{xml}");
    }

    #[test]
    fn unmapped_nodes_fall_back_to_the_species_root_name() {
        let species = FlatTree {
            nodes: vec![node("", None, None, 0.0)],
            root: 0,
        };
        let gene = FlatTree {
            nodes: vec![node("g", None, None, 0.0)],
            root: 0,
        };
        let rec_tree = RecTree::new_owned(species, gene, vec![None], vec![Event::Leaf]);
        assert!(rec_tree
            .to_xml()
            .contains("<leaf speciesLocation=\"root\"/>"));
    }

    #[test]
    fn multi_to_xml_shares_one_species_section() {
        let species = FlatTree {
            nodes: vec![node("Root", None, None, 0.0)],
            root: 0,
        };
        let gene = FlatTree {
            nodes: vec![node("g", None, None, 0.0)],
            root: 0,
        };
        let a = rec_tree_from(species.clone(), gene.clone());
        let b = rec_tree_from(species, gene);
        let xml = multi_to_xml(&[&a, &b]);
        assert_eq!(xml.matches("<spTree>").count(), 1);
        assert_eq!(xml.matches("<recGeneTree>").count(), 2);
        assert!(multi_to_xml(&[]).is_empty());
    }
}
