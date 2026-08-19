//! Regression tests for deeply nested RecPhyloXML, on both the read and the
//! write side.
//!
//! Both directions used to recurse on nesting depth. Reading a 3.8 MB document
//! of 60,000 nested `<clade>` elements aborted the process with
//! `fatal runtime error: stack overflow` — a SIGABRT no caller could catch —
//! and writing a deep tree emitted one tab per level per line, which turned a
//! 60,000-node ladder into 9.9 GB of mostly indentation.
//!
//! Every fixture here is built in linear time: nesting a `format!` per level
//! would make the test itself quadratic and hide what it is measuring.

use rustree::{Event, FlatNode, FlatTree, RecTree};

/// How deep the fixtures nest. Well past any thread's call stack.
const DEPTH: usize = 60_000;

fn flat_node(name: &str, left: Option<usize>, right: Option<usize>) -> FlatNode {
    FlatNode {
        name: name.to_string(),
        left_child: left,
        right_child: right,
        parent: None,
        depth: None,
        length: 1.0,
        bd_event: None,
    }
}

/// A chain of `depth` nested `<clade>` elements, named `s0 .. s{depth-1}`.
///
/// Built by appending, never by wrapping, so the cost is linear in `depth`.
fn nested_species_clades(depth: usize) -> String {
    let mut xml = String::with_capacity(depth * 48);
    for i in 0..depth {
        xml.push_str("<clade><name>s");
        xml.push_str(&i.to_string());
        xml.push_str("</name><branchLength>1.0</branchLength>");
    }
    for _ in 0..depth {
        xml.push_str("</clade>");
    }
    xml
}

/// A ladder arena: node `2i` has leaf `2i+1` on the left and the next rung on
/// the right, so the tree is `rungs` deep and holds `2 * rungs + 1` nodes.
fn ladder(rungs: usize) -> FlatTree {
    let mut nodes = Vec::with_capacity(2 * rungs + 1);
    for i in 0..rungs {
        let base = 2 * i;
        nodes.push(flat_node("internal", Some(base + 1), Some(base + 2)));
        nodes.push(flat_node("leaf", None, None));
    }
    nodes.push(flat_node("tip", None, None));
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

/// Every gene node sits in species 0, which frees the shapes to be arbitrary.
fn rec_tree(species: FlatTree, gene: FlatTree) -> RecTree {
    let n = gene.nodes().len();
    RecTree::new_owned(species, gene, vec![Some(0); n], vec![Event::Leaf; n])
}

#[test]
fn parses_sixty_thousand_nested_clades_without_overflowing() {
    let xml = format!(
        "<recPhylo xmlns=\"http://www.recg.org\">\
         <spTree><phylogeny>{}</phylogeny></spTree>\
         <recGeneTree><phylogeny rooted=\"true\">\
         <clade><name>g0</name><branchLength>1.0</branchLength>\
         <eventsRec><leaf speciesLocation=\"s0\"/></eventsRec></clade>\
         </phylogeny></recGeneTree></recPhylo>",
        nested_species_clades(DEPTH)
    );

    let parsed = RecTree::from_xml(&xml).expect("a deep document must parse, not abort");
    assert_eq!(parsed.species_tree.nodes().len(), DEPTH);
    assert_eq!(parsed.species_tree.root(), 0);
    assert_eq!(parsed.species_tree.nodes()[0].name, "s0");
    assert_eq!(
        parsed.species_tree.nodes()[DEPTH - 1].name,
        format!("s{}", DEPTH - 1)
    );
    // The chain is linked parent-to-child all the way down.
    assert_eq!(parsed.species_tree.nodes()[0].left_child, Some(1));
    assert_eq!(parsed.species_tree.nodes()[DEPTH - 1].left_child, None);
    assert_eq!(
        parsed.species_tree.nodes()[DEPTH - 1].parent,
        Some(DEPTH - 2)
    );
}

#[test]
fn a_deep_gene_tree_nested_in_the_gene_section_also_parses() {
    let mut gene = String::with_capacity(DEPTH * 80);
    for i in 0..DEPTH {
        gene.push_str("<clade><name>g");
        gene.push_str(&i.to_string());
        gene.push_str("</name><branchLength>1.0</branchLength>");
        gene.push_str("<eventsRec><speciation speciesLocation=\"only\"/></eventsRec>");
    }
    for _ in 0..DEPTH {
        gene.push_str("</clade>");
    }

    let xml = format!(
        "<recPhylo xmlns=\"http://www.recg.org\">\
         <spTree><phylogeny><clade><name>only</name>\
         <branchLength>1.0</branchLength></clade></phylogeny></spTree>\
         <recGeneTree><phylogeny rooted=\"true\">{gene}</phylogeny></recGeneTree></recPhylo>"
    );

    let parsed = RecTree::from_xml(&xml).expect("a deep gene tree must parse, not abort");
    assert_eq!(parsed.gene_tree.nodes().len(), DEPTH);
    assert_eq!(parsed.event_mapping.len(), DEPTH);
    assert!(parsed.node_mapping.iter().all(|m| *m == Some(0)));
}

#[test]
fn serialising_a_deep_tree_stays_linear_in_node_count() {
    // 60_001 nodes. The old writer emitted `depth` tabs on every line of every
    // clade, so this same tree produced 9.9 GB.
    let tree = ladder(DEPTH / 2);
    let nodes = tree.nodes().len();
    let rec = rec_tree(tree.clone(), tree);

    let xml = rec.to_xml();

    // Both sections are written, so there are two clades of output per node.
    assert_eq!(xml.matches("<clade>").count(), 2 * nodes);
    assert_eq!(xml.matches("</clade>").count(), 2 * nodes);
    assert!(
        xml.len() < nodes * 400,
        "expected linear-ish output, got {} bytes for {} nodes ({} per node)",
        xml.len(),
        nodes,
        xml.len() / nodes
    );
}

#[test]
fn a_deep_tree_round_trips_through_xml() {
    let tree = ladder(20_000);
    let nodes = tree.nodes().len();
    let rec = rec_tree(tree.clone(), tree);

    let reparsed = RecTree::from_xml(&rec.to_xml()).expect("deep output must parse back");
    assert_eq!(reparsed.gene_tree.nodes().len(), nodes);
    assert_eq!(reparsed.species_tree.nodes().len(), nodes);
    assert_eq!(reparsed.event_mapping.len(), nodes);
}
