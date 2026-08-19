//! RecPhyloXML parsing functionality for reading reconciled gene trees.
//!
//! This module provides functions to parse RecPhyloXML files (e.g., from ALERax)
//! into the rustree data structures.
//!
//! Like the Newick reader, the walk here is fully iterative: nesting depth lives
//! in an explicit `Vec` of open clade indices, never on the call stack, and
//! `FlatNode`s are pushed straight into the arena as `<clade>` elements open.
//! There is deliberately no intermediate `Vec<Child>` tree — building one would
//! reintroduce depth-proportional recursion twice over, once to convert it and
//! once again to drop it — so a document nested tens of thousands of clades deep
//! parses instead of aborting the process with a stack overflow.
//!
//! Because clades are appended in document order, arena indices come out in
//! pre-order with the root at index 0, which is the same numbering the previous
//! recursive conversion produced.

use crate::node::{rectree::Event, FlatNode, FlatTree};
use quick_xml::events::{BytesEnd, BytesStart, Event as XmlEvent};
use quick_xml::Reader;
use std::collections::HashMap;
use std::fs;

/// Parsed components of a full RecPhyloXML file: (species_tree, gene_tree, node_mapping, event_mapping).
type RecPhyloComponents = (FlatTree, FlatTree, Vec<Option<usize>>, Vec<Event>);
/// Parsed components of a gene-tree-only RecPhyloXML: (gene_tree, node_mapping, event_mapping).
type GeneTreeComponents = (FlatTree, Vec<Option<usize>>, Vec<Event>);

/// Errors that can occur during RecPhyloXML parsing.
#[derive(Debug)]
pub enum ParseError {
    XmlError(quick_xml::Error),
    IoError(std::io::Error),
    MissingSection(String),
    InvalidFormat(String),
    MissingSpecies(String),
    InvalidEvent(String),
}

impl std::fmt::Display for ParseError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            ParseError::XmlError(e) => write!(f, "XML parsing error: {}", e),
            ParseError::IoError(e) => write!(f, "IO error: {}", e),
            ParseError::MissingSection(s) => write!(f, "Missing XML section: {}", s),
            ParseError::InvalidFormat(s) => write!(f, "Invalid format: {}", s),
            ParseError::MissingSpecies(s) => write!(f, "Species not found: {}", s),
            ParseError::InvalidEvent(s) => write!(f, "Invalid event: {}", s),
        }
    }
}

impl std::error::Error for ParseError {}

impl From<quick_xml::Error> for ParseError {
    fn from(err: quick_xml::Error) -> Self {
        ParseError::XmlError(err)
    }
}

impl From<std::io::Error> for ParseError {
    fn from(err: std::io::Error) -> Self {
        ParseError::IoError(err)
    }
}

/// A `<phylogeny>` collected straight into arena form.
///
/// `nodes[i]`, `child_counts[i]`, `species_locations[i]` and `events[i]` all
/// describe the same clade; index 0 is the root because clades are appended as
/// they open. `child_counts` records how many `</clade>` closes were attributed
/// to a node even past the two that fit in a `FlatNode`, so the binary-tree
/// check downstream can report the real arity.
#[derive(Debug, Default)]
struct CladeArena {
    nodes: Vec<FlatNode>,
    child_counts: Vec<usize>,
    species_locations: Vec<String>,
    events: Vec<Event>,
}

impl CladeArena {
    /// Opens a clade: appends it and returns its index.
    fn open(&mut self, parent: Option<usize>) -> usize {
        let index = self.nodes.len();
        self.nodes.push(FlatNode {
            name: String::new(),
            left_child: None,
            right_child: None,
            parent,
            depth: None,
            length: 0.0,
            bd_event: None,
        });
        self.child_counts.push(0);
        self.species_locations.push(String::new());
        self.events.push(Event::Leaf);
        index
    }

    /// Records `child` as the next child of `parent`, patching the child slots.
    ///
    /// Children past the second are counted but not linked; the arity check in
    /// [`CladeArena::check_binary`] turns that into an error afterwards.
    fn attach(&mut self, parent: usize, child: usize) {
        let position = self.child_counts[parent];
        self.child_counts[parent] += 1;
        match position {
            0 => self.nodes[parent].left_child = Some(child),
            1 => self.nodes[parent].right_child = Some(child),
            _ => {}
        }
    }

    /// Rejects non-binary nodes, reporting the first one in pre-order.
    fn check_binary(&self, kind: &str) -> Result<(), ParseError> {
        for (index, &count) in self.child_counts.iter().enumerate() {
            if count > 2 {
                return Err(ParseError::InvalidFormat(format!(
                    "Non-binary node detected: {} node '{}' has {} children. Only binary trees are supported.",
                    kind, self.nodes[index].name, count
                )));
            }
        }
        Ok(())
    }
}

/// Parse a RecPhyloXML string and return the components for creating a RecTree.
///
/// Returns a tuple of (species_tree, gene_tree, node_mapping, event_mapping).
pub fn parse_recphyloxml(xml_content: &str) -> Result<RecPhyloComponents, ParseError> {
    // Parse the species tree
    let (species_tree, species_name_map) = parse_species_tree(xml_content)?;

    // Parse the gene tree
    let (gene_tree, node_mapping, event_mapping) = parse_gene_tree(xml_content, &species_name_map)?;

    Ok((species_tree, gene_tree, node_mapping, event_mapping))
}

/// Parse a RecPhyloXML file and return the components for creating a RecTree.
pub fn parse_recphyloxml_file(filepath: &str) -> Result<RecPhyloComponents, ParseError> {
    let xml_content = fs::read_to_string(filepath)?;
    parse_recphyloxml(&xml_content)
}

/// Which `<phylogeny>` a walk is collecting, and how to name it in messages.
#[derive(Clone, Copy)]
struct Section {
    /// The wrapper element that encloses the phylogeny: `spTree` or `recGeneTree`.
    tag: &'static str,
    /// Human-readable name used in diagnostics ("species", "gene").
    kind: &'static str,
}

const SPECIES_SECTION: Section = Section {
    tag: "spTree",
    kind: "species",
};

const GENE_SECTION: Section = Section {
    tag: "recGeneTree",
    kind: "gene",
};

/// State of one iterative walk over a RecPhyloXML `<phylogeny>`.
///
/// The species and gene sections used to be walked by two copy-pasted loops,
/// which is how the species walker came to ignore self-closing elements that
/// the gene walker handled. They share this one walker instead: the species
/// section simply never contains the `<eventsRec>` tags, so the event fields of
/// the arena stay at their defaults there.
struct CladeWalker {
    section: Section,
    arena: CladeArena,
    /// Indices of the clades whose `</clade>` has not been seen yet.
    open: Vec<usize>,
    in_section: bool,
    in_phylogeny: bool,
    in_name: bool,
    in_branch_length: bool,
    in_events_rec: bool,
    text: String,
    /// Set once the outermost clade closes; the walk stops there, matching the
    /// previous behaviour of returning the first complete top-level clade.
    done: bool,
}

impl CladeWalker {
    fn new(section: Section) -> Self {
        CladeWalker {
            section,
            arena: CladeArena::default(),
            open: Vec::new(),
            in_section: false,
            in_phylogeny: false,
            in_name: false,
            in_branch_length: false,
            in_events_rec: false,
            text: String::new(),
            done: false,
        }
    }

    /// Handles `<tag ...>` and `<tag .../>`; `self_closing` distinguishes them.
    fn open_element(&mut self, element: &BytesStart, self_closing: bool) {
        let name = element.name();
        let tag = String::from_utf8_lossy(name.as_ref());
        let tag = tag.as_ref();

        if tag == self.section.tag {
            self.in_section = !self_closing;
            return;
        }

        match tag {
            "phylogeny" if self.in_section => self.in_phylogeny = !self_closing,
            "clade" if self.in_phylogeny => {
                let parent = self.open.last().copied();
                let index = self.arena.open(parent);
                self.open.push(index);
                if self_closing {
                    // `<clade/>` is a childless clade: open and close it here,
                    // since no `</clade>` will arrive for it.
                    self.close_clade();
                }
            }
            // A self-closing `<name/>` or `<branchLength/>` carries no text, so
            // the node keeps its default empty name / zero length. Entering the
            // text-capturing state for it would leave the flag stuck on, which
            // is what made these elements corrupt the parse before.
            "name" if self.in_phylogeny && !self.open.is_empty() && !self_closing => {
                self.in_name = true;
                self.text.clear();
            }
            "branchLength" if self.in_phylogeny && !self.open.is_empty() && !self_closing => {
                self.in_branch_length = true;
                self.text.clear();
            }
            "eventsRec" if self.in_phylogeny && !self.open.is_empty() && !self_closing => {
                self.in_events_rec = true;
            }
            _ if self.in_events_rec => self.record_event(tag, element),
            _ => {}
        }
    }

    /// Applies one `<eventsRec>` child to the clade currently open.
    fn record_event(&mut self, tag: &str, element: &BytesStart) {
        let Some(&index) = self.open.last() else {
            return;
        };

        let event = match tag {
            "speciation" => Some(Event::Speciation),
            "duplication" => Some(Event::Duplication),
            // `branchingOut` is the RecPhyloXML transfer donor; `T` is Zombi's
            // spelling of the same thing.
            "branchingOut" | "T" => Some(Event::Transfer),
            "loss" => Some(Event::Loss),
            // `P` is the alternative spelling of a present-day gene.
            "leaf" | "P" => Some(Event::Leaf),
            "transferBack" => {
                // The transfer recipient: keep whatever event tag says, but move
                // the clade into the destination species.
                if let Some(destination) = get_attribute(element, b"destinationSpecies") {
                    self.arena.species_locations[index] = destination;
                }
                return;
            }
            _ => None,
        };

        let Some(event) = event else {
            return;
        };
        self.arena.events[index] = event;
        if let Some(location) = get_attribute(element, b"speciesLocation") {
            self.arena.species_locations[index] = location;
        }
    }

    /// Handles `</tag>`.
    fn close_element(&mut self, element: &BytesEnd) -> Result<(), ParseError> {
        let name = element.name();
        let tag = String::from_utf8_lossy(name.as_ref());

        match tag.as_ref() {
            "name" if self.in_name => {
                if let Some(&index) = self.open.last() {
                    self.arena.nodes[index].name = self.text.trim().to_string();
                }
                self.in_name = false;
            }
            "branchLength" if self.in_branch_length => {
                if let Some(&index) = self.open.last() {
                    let trimmed = self.text.trim();
                    self.arena.nodes[index].length = match trimmed.parse() {
                        Ok(value) => value,
                        Err(_) => {
                            log::warn!(
                                "Failed to parse branch length '{}' in {} tree, defaulting to 0.0",
                                trimmed,
                                self.section.kind
                            );
                            0.0
                        }
                    };
                }
                self.in_branch_length = false;
            }
            "eventsRec" if self.in_events_rec => self.in_events_rec = false,
            "clade" if self.in_phylogeny => {
                if self.open.is_empty() {
                    return Err(ParseError::InvalidFormat(format!(
                        "Malformed XML: closing </clade> without matching opening tag in {} tree",
                        self.section.kind
                    )));
                }
                self.close_clade();
            }
            // Resetting these matters: without it an empty `<spTree><phylogeny/>`
            // would leave the walker armed and it would collect the clades of the
            // following `<recGeneTree>` as if they were species.
            "phylogeny" if self.in_phylogeny => self.in_phylogeny = false,
            tag if tag == self.section.tag => self.in_section = false,
            _ => {}
        }
        Ok(())
    }

    /// Pops one open clade and links it into its parent, or ends the walk when
    /// it is the outermost clade.
    fn close_clade(&mut self) {
        let Some(index) = self.open.pop() else {
            return;
        };
        match self.open.last().copied() {
            Some(parent) => self.arena.attach(parent, index),
            None => self.done = true,
        }
    }
}

/// Walk one RecPhyloXML section, collecting its `<phylogeny>` into arena form.
///
/// The traversal is iterative and allocates one `usize` per open clade, so the
/// only limit on nesting depth is the heap.
fn walk_section(xml_content: &str, section: Section) -> Result<CladeArena, ParseError> {
    let mut reader = Reader::from_str(xml_content);
    reader.trim_text(true);

    let mut walker = CladeWalker::new(section);
    let mut buf = Vec::new();

    loop {
        match reader.read_event_into(&mut buf)? {
            XmlEvent::Start(ref e) => walker.open_element(e, false),
            XmlEvent::Empty(ref e) => walker.open_element(e, true),
            XmlEvent::Text(e) if walker.in_name || walker.in_branch_length => {
                let text = e.unescape()?;
                walker.text.push_str(&text);
            }
            XmlEvent::End(ref e) => walker.close_element(e)?,
            XmlEvent::Eof => break,
            _ => {}
        }
        buf.clear();
        if walker.done {
            return Ok(walker.arena);
        }
    }

    Err(ParseError::MissingSection(section.tag.to_string()))
}

/// Parse the species tree section from RecPhyloXML into a `FlatTree` plus a
/// name-to-index map.
fn parse_species_tree(xml_content: &str) -> Result<(FlatTree, HashMap<String, usize>), ParseError> {
    let arena = walk_section(xml_content, SPECIES_SECTION)?;
    arena.check_binary(SPECIES_SECTION.kind)?;

    // First occurrence wins for ambiguous names; pre-order, as the arena is.
    let mut name_map = HashMap::with_capacity(arena.nodes.len());
    for (index, node) in arena.nodes.iter().enumerate() {
        name_map.entry(node.name.clone()).or_insert(index);
    }

    let tree = FlatTree::try_new(arena.nodes, 0)
        .map_err(|error| ParseError::InvalidFormat(error.to_string()))?;

    Ok((tree, name_map))
}

/// Parse the reconciled gene tree section from RecPhyloXML.
///
/// Every clade's `speciesLocation` is resolved against `species_name_map`.
fn parse_gene_tree(
    xml_content: &str,
    species_name_map: &HashMap<String, usize>,
) -> Result<GeneTreeComponents, ParseError> {
    let arena = walk_section(xml_content, GENE_SECTION)?;

    // One pass in index order, which is pre-order: the species lookup and the
    // arity check for a node both happen before either runs for its children,
    // so whichever fault is shallowest is the one reported.
    let mut node_mapping = Vec::with_capacity(arena.nodes.len());
    for index in 0..arena.nodes.len() {
        let location = &arena.species_locations[index];
        let species_idx = species_name_map.get(location).copied().ok_or_else(|| {
            ParseError::MissingSpecies(format!(
                "Species '{}' not found in species tree (gene node: '{}', event: {:?})",
                location, arena.nodes[index].name, arena.events[index]
            ))
        })?;
        node_mapping.push(Some(species_idx));

        if arena.child_counts[index] > 2 {
            return Err(ParseError::InvalidFormat(format!(
                "Non-binary node detected: gene node '{}' has {} children. Only binary trees are supported.",
                arena.nodes[index].name, arena.child_counts[index]
            )));
        }
    }

    let tree = FlatTree::try_new(arena.nodes, 0)
        .map_err(|error| ParseError::InvalidFormat(error.to_string()))?;

    Ok((tree, node_mapping, arena.events))
}

/// Helper function to get an attribute value from an XML element.
fn get_attribute(element: &quick_xml::events::BytesStart, attr_name: &[u8]) -> Option<String> {
    for attr in element.attributes().flatten() {
        if attr.key.as_ref() == attr_name {
            return String::from_utf8(attr.value.to_vec()).ok();
        }
    }
    None
}

/// Build a HashMap mapping species names to their indices in the FlatTree.
///
/// This is used when parsing gene-tree-only XML where the species tree
/// is provided separately (e.g., from a Newick file).
pub fn build_species_name_map(species_tree: &FlatTree) -> HashMap<String, usize> {
    species_tree
        .nodes
        .iter()
        .enumerate()
        .map(|(idx, node)| (node.name.clone(), idx))
        .collect()
}

/// Parse gene-tree-only RecPhyloXML (no `<spTree>` section).
///
/// This function is used when the species tree is provided separately
/// (e.g., from a Newick file) and the XML only contains the reconciled
/// gene tree.
///
/// # Arguments
/// * `xml_content` - XML string containing only `<recGeneTree>` section
/// * `species_tree` - Pre-parsed species tree as FlatTree
///
/// # Returns
/// Tuple of (gene_tree, node_mapping, event_mapping)
pub fn parse_gene_tree_only(
    xml_content: &str,
    species_tree: &FlatTree,
) -> Result<GeneTreeComponents, ParseError> {
    // Build name map from provided species tree
    let species_name_map = build_species_name_map(species_tree);

    // Parse only gene tree section
    parse_gene_tree(xml_content, &species_name_map)
}

/// Parse gene-tree-only RecPhyloXML file (no `<spTree>` section).
///
/// File-based version of `parse_gene_tree_only`.
pub fn parse_gene_tree_only_file(
    xml_filepath: &str,
    species_tree: &FlatTree,
) -> Result<GeneTreeComponents, ParseError> {
    let xml_content = fs::read_to_string(xml_filepath)?;
    parse_gene_tree_only(&xml_content, species_tree)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Wraps species and gene sections in a minimal `<recPhylo>` document.
    fn document(species: &str, gene: &str) -> String {
        format!(
            "<recPhylo xmlns=\"http://www.recg.org\">\n\
             <spTree><phylogeny>{species}</phylogeny></spTree>\n\
             <recGeneTree><phylogeny rooted=\"true\">{gene}</phylogeny></recGeneTree>\n\
             </recPhylo>"
        )
    }

    const CHERRY_SPECIES: &str = "<clade><name>Root</name><branchLength>0.5</branchLength>\
         <clade><name>A</name><branchLength>1.0</branchLength></clade>\
         <clade><name>B</name><branchLength>2.0</branchLength></clade></clade>";

    #[test]
    fn parses_a_cherry_in_pre_order_with_the_root_at_index_zero() {
        let gene = "<clade><name>g0</name><branchLength>0.0</branchLength>\
             <eventsRec><speciation speciesLocation=\"Root\"/></eventsRec>\
             <clade><name>g1</name><eventsRec><leaf speciesLocation=\"A\"/></eventsRec></clade>\
             <clade><name>g2</name><eventsRec><leaf speciesLocation=\"B\"/></eventsRec></clade>\
             </clade>";
        let (species_tree, gene_tree, node_mapping, event_mapping) =
            parse_recphyloxml(&document(CHERRY_SPECIES, gene)).unwrap();

        assert_eq!(species_tree.root, 0);
        let names: Vec<&str> = species_tree.nodes.iter().map(|n| n.name.as_str()).collect();
        assert_eq!(names, ["Root", "A", "B"]);
        assert_eq!(species_tree.nodes[0].left_child, Some(1));
        assert_eq!(species_tree.nodes[0].right_child, Some(2));
        assert_eq!(species_tree.nodes[1].parent, Some(0));
        assert_eq!(species_tree.nodes[0].length, 0.5);
        assert_eq!(species_tree.nodes[2].length, 2.0);

        assert_eq!(gene_tree.root, 0);
        assert_eq!(node_mapping, [Some(0), Some(1), Some(2)]);
        assert_eq!(event_mapping, [Event::Speciation, Event::Leaf, Event::Leaf]);
        // A clade without <branchLength> keeps the default.
        assert_eq!(gene_tree.nodes[1].length, 0.0);
    }

    /// Fix 4: the species walker used to match only `Start`, so a self-closing
    /// element in `<spTree>` was silently dropped.
    #[test]
    fn self_closing_elements_in_the_species_section_are_not_dropped() {
        let species = "<clade><name>Root</name><branchLength>0.0</branchLength>\
             <clade><name/><branchLength>1.0</branchLength></clade>\
             <clade/></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>";
        let (species_tree, ..) = parse_recphyloxml(&document(species, gene)).unwrap();

        // Three clades, not one: the `<name/>` leaves an empty name and the
        // `<clade/>` is a childless clade of its own.
        assert_eq!(species_tree.nodes.len(), 3);
        assert_eq!(species_tree.nodes[0].left_child, Some(1));
        assert_eq!(species_tree.nodes[0].right_child, Some(2));
        assert_eq!(species_tree.nodes[1].name, "");
        assert_eq!(species_tree.nodes[1].length, 1.0);
        assert_eq!(species_tree.nodes[2].name, "");
        assert_eq!(species_tree.nodes[2].left_child, None);
    }

    #[test]
    fn unnamed_singleton_species_tree_is_rejected() {
        let species = "<clade/>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>";
        let error = parse_recphyloxml(&document(species, gene)).unwrap_err();
        assert!(
            matches!(error, ParseError::InvalidFormat(ref message) if message.contains("must have a leaf name")),
            "{error}"
        );
    }

    #[test]
    fn self_closing_clades_in_the_gene_section_are_leaves() {
        let gene = "<clade><name>g0</name>\
             <eventsRec><speciation speciesLocation=\"Root\"/></eventsRec>\
             <clade><name>g1</name><eventsRec><leaf speciesLocation=\"A\"/></eventsRec></clade>\
             <clade/></clade>";
        // The self-closing clade inherits no speciesLocation, so it maps to the
        // species whose name is empty -- there is none here, hence the error.
        let err = parse_recphyloxml(&document(CHERRY_SPECIES, gene)).unwrap_err();
        assert!(
            matches!(err, ParseError::MissingSpecies(_)),
            "expected the empty location to be reported, got {err}"
        );
    }

    #[test]
    fn every_event_spelling_is_recognised() {
        let species = "<clade><name>Root</name>\
             <clade><name>A</name></clade><clade><name>B</name></clade></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><duplication speciesLocation=\"Root\"/></eventsRec>\
             <clade><name>g1</name>\
                 <eventsRec><branchingOut speciesLocation=\"A\"/></eventsRec>\
                 <clade><name>g3</name><eventsRec><P speciesLocation=\"A\"/></eventsRec></clade>\
                 <clade><name>g4</name>\
                     <eventsRec><transferBack destinationSpecies=\"B\"/>\
                     <leaf speciesLocation=\"B\"/></eventsRec></clade>\
             </clade>\
             <clade><name>g2</name><eventsRec><loss speciesLocation=\"B\"/></eventsRec></clade>\
             </clade>";
        let (_, _, node_mapping, event_mapping) =
            parse_recphyloxml(&document(species, gene)).unwrap();

        assert_eq!(
            event_mapping,
            [
                Event::Duplication,
                Event::Transfer,
                Event::Leaf,
                Event::Leaf,
                Event::Loss,
            ]
        );
        // The transfer recipient lands in the destination species.
        assert_eq!(node_mapping[3], Some(2));
    }

    #[test]
    fn zombi_transfer_tags_are_transfers() {
        let species = "<clade><name>Root</name></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><T speciesLocation=\"Root\"/></eventsRec></clade>";
        let (_, _, _, event_mapping) = parse_recphyloxml(&document(species, gene)).unwrap();
        assert_eq!(event_mapping, [Event::Transfer]);
    }

    #[test]
    fn non_binary_nodes_are_rejected_with_their_true_arity() {
        let species = "<clade><name>Root</name>\
             <clade><name>A</name></clade>\
             <clade><name>B</name></clade>\
             <clade><name>C</name></clade></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>";
        let err = parse_recphyloxml(&document(species, gene)).unwrap_err();
        let message = err.to_string();
        assert!(
            message.contains("species node 'Root' has 3 children"),
            "{message}"
        );

        let species = "<clade><name>Root</name></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><duplication speciesLocation=\"Root\"/></eventsRec>\
             <clade><name>a</name><eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>\
             <clade><name>b</name><eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>\
             <clade><name>c</name><eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>\
             </clade>";
        let err = parse_recphyloxml(&document(species, gene)).unwrap_err();
        let message = err.to_string();
        assert!(
            message.contains("gene node 'g0' has 3 children"),
            "{message}"
        );
    }

    #[test]
    fn unparsable_branch_lengths_default_to_zero() {
        let species = "<clade><name>Root</name><branchLength>not-a-number</branchLength></clade>";
        let gene = "<clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade>";
        let (species_tree, ..) = parse_recphyloxml(&document(species, gene)).unwrap();
        assert_eq!(species_tree.nodes[0].length, 0.0);
    }

    #[test]
    fn a_missing_section_is_reported_rather_than_guessed() {
        let gene_only = "<recPhylo xmlns=\"http://www.recg.org\"><recGeneTree><phylogeny>\
             <clade><name>g0</name></clade></phylogeny></recGeneTree></recPhylo>";
        let err = parse_recphyloxml(gene_only).unwrap_err();
        assert!(matches!(err, ParseError::MissingSection(ref s) if s == "spTree"));
    }

    /// An empty `<spTree>` must not leave the walker armed for the clades of the
    /// gene section that follows it.
    #[test]
    fn an_empty_species_phylogeny_does_not_swallow_the_gene_tree() {
        let xml = "<recPhylo xmlns=\"http://www.recg.org\">\
             <spTree><phylogeny></phylogeny></spTree>\
             <recGeneTree><phylogeny><clade><name>g0</name></clade></phylogeny></recGeneTree>\
             </recPhylo>";
        let err = parse_recphyloxml(xml).unwrap_err();
        assert!(matches!(err, ParseError::MissingSection(ref s) if s == "spTree"));
    }

    #[test]
    fn gene_tree_only_resolves_against_a_supplied_species_tree() {
        let species = FlatTree {
            nodes: vec![FlatNode {
                name: "Root".to_string(),
                left_child: None,
                right_child: None,
                parent: None,
                depth: None,
                length: 0.0,
                bd_event: None,
            }],
            root: 0,
        };
        let xml = "<recGeneTree><phylogeny><clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"Root\"/></eventsRec></clade></phylogeny></recGeneTree>";
        let (gene_tree, node_mapping, _) = parse_gene_tree_only(xml, &species).unwrap();
        assert_eq!(gene_tree.nodes.len(), 1);
        assert_eq!(node_mapping, [Some(0)]);
    }

    /// Fix 1: this used to abort the process with a stack overflow rather than
    /// return, because both the walk and the drop of the intermediate tree
    /// recursed on nesting depth.
    #[test]
    fn deeply_nested_clades_parse_without_touching_the_call_stack() {
        let depth = 60_000;
        let mut species = String::with_capacity(depth * 40);
        for i in 0..depth {
            species.push_str("<clade><name>s");
            species.push_str(&i.to_string());
            species.push_str("</name>");
        }
        species.push_str(&"</clade>".repeat(depth));

        let gene = "<clade><name>g0</name>\
             <eventsRec><leaf speciesLocation=\"s0\"/></eventsRec></clade>";
        let (species_tree, ..) = parse_recphyloxml(&document(&species, gene)).unwrap();
        assert_eq!(species_tree.nodes.len(), depth);
        assert_eq!(
            species_tree.nodes[depth - 1].name,
            format!("s{}", depth - 1)
        );
        assert_eq!(species_tree.nodes[depth - 1].left_child, None);
        // Dropping the arena is iterative too: a `Vec<FlatNode>` has no nesting.
        drop(species_tree);
    }
}
