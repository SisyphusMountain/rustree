//! XML serialization and parsing for reconciled trees (RecTree).

use crate::error::RustreeError;
use crate::node::rectree::Event;
use crate::node::view::{GeneView, TreeView};
use crate::node::{FlatTree, RecTree};
use std::fmt::Write;

/// Generate RecPhyloXML with multiple gene trees sharing one species tree.
///
/// The species tree is taken from the first RecTree. All gene trees are written
/// as separate `<recGeneTree>` sections, which thirdkind renders overlaid.
pub fn multi_to_xml(rec_trees: &[&RecTree]) -> String {
    write_trees(rec_trees)
}

pub(crate) fn write_trees(rec_trees: &[&impl GeneView]) -> String {
    if rec_trees.is_empty() {
        return String::new();
    }

    let first = rec_trees[0];
    let estimated_size = rec_trees
        .iter()
        // Seven indented lines per gene. Allow another two levels per
        // doubling of the tree to avoid copying large serialized clades.
        .map(|rt| {
            let n = rt.genes().len();
            n * (176 + 14 * n.max(1).ilog2() as usize)
        })
        .sum::<usize>()
        + first.species().nodes.len() * 128
        + 512;
    let mut xml = String::with_capacity(estimated_size);
    let mut indent = String::with_capacity(64);

    // Header
    xml.push_str("<?xml version=\"1.0\" encoding=\"UTF-8\"?>\n");
    xml.push_str("<recPhylo\n");
    xml.push_str("\txmlns:xsi=\"http://www.w3.org/2001/XMLSchema-instance\"\n");
    xml.push_str("\txsi:schemaLocation=\"http://www.recg.org ./recGeneTreeXML.xsd\"\n");
    xml.push_str("\txmlns=\"http://www.recg.org\">\n");

    // Species tree (shared, from first RecTree)
    xml.push_str("<spTree>\n<phylogeny>\n");
    write_species_clade(first.species(), &mut xml, first.species().root, &mut indent);
    xml.push_str("</phylogeny>\n</spTree>\n");

    // Gene tree sections
    for rt in rec_trees {
        xml.push_str("<recGeneTree>\n<phylogeny rooted=\"true\">\n");
        write_gene_clade(*rt, &mut xml, rt.genes().root(), None, &mut indent);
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
        multi_to_xml(&[self])
    }
}

/// Preserve the exact decimal spelling of Rust's Display, including its
/// rounding of halfway cases. On [1e-4, 2^16), a shortest decimal has at
/// most 20 fractional digits. If any low 12 bits are set, the reduced
/// binary denominator is at least 2^26, so the value cannot be an integer
/// or halfway between two such decimals (denominator at most 2^21).
#[inline]
fn append_length(xml: &mut String, length: f64) {
    if (1e-4..65536.0).contains(&length) && length.to_bits() & 0xfff != 0 {
        let mut buffer = zmij::Buffer::new();
        let printed = buffer.format_finite(length);
        if !printed.contains('e') {
            xml.push_str(printed);
            return;
        }
    }
    write!(xml, "{length}").expect("writing to a String cannot fail");
}

/// Helper function to write a species tree clade to XML.
fn write_species_clade(species: &FlatTree, xml: &mut String, node_idx: usize, indent: &mut String) {
    let node = &species.nodes[node_idx];

    xml.push_str(indent);
    xml.push_str("<clade>\n");
    xml.push_str(indent);
    xml.push_str("\t<name>");
    if node.name.is_empty() {
        xml.push_str("root");
    } else {
        xml.push_str(&node.name);
    }
    xml.push_str("</name>\n");
    xml.push_str(indent);
    xml.push_str("\t<branchLength>");
    append_length(xml, node.length);
    xml.push_str("</branchLength>\n");

    if node.left_child.is_some() || node.right_child.is_some() {
        indent.push('\t');
        if let Some(left_idx) = node.left_child {
            write_species_clade(species, xml, left_idx, indent);
        }
        if let Some(right_idx) = node.right_child {
            write_species_clade(species, xml, right_idx, indent);
        }

        indent.pop();
    }
    xml.push_str(indent);
    xml.push_str("</clade>\n");
}

/// Helper function to write a gene tree clade to XML with reconciliation events.
fn write_gene_clade(
    tree: &impl GeneView,
    xml: &mut String,
    node_idx: usize,
    parent: Option<usize>,
    indent: &mut String,
) {
    let genes = tree.genes();
    let (left, right) = genes.children(node_idx);
    let species_idx_opt = tree.location(node_idx);
    // Fallback to root species for unmapped nodes (e.g., after pruning).
    // Thirdkind requires speciesLocation on every event.
    let root_name = &tree.species().nodes[tree.species().root].name;
    let fallback_name = if root_name.is_empty() {
        "root"
    } else {
        root_name.as_str()
    };
    let species_name = species_idx_opt
        .map(|idx| tree.species().nodes[idx].name.as_str())
        .filter(|name| !name.is_empty())
        .unwrap_or(fallback_name);
    let event = tree.event(node_idx);

    xml.push_str(indent);
    xml.push_str("<clade>\n");

    // Node name
    xml.push_str(indent);
    xml.push_str("\t<name>");
    match event {
        Event::Loss => xml.push_str("loss"),
        _ => genes.label(node_idx).append(xml),
    }
    xml.push_str("</name>\n");

    xml.push_str(indent);
    xml.push_str("\t<branchLength>");
    append_length(xml, genes.length(node_idx));
    xml.push_str("</branchLength>\n");

    // Events section
    xml.push_str(indent);
    xml.push_str("\t<eventsRec>\n");

    let recipient = parent.is_some_and(|parent| {
        *tree.event(parent) == Event::Transfer
            && matches!((species_idx_opt, tree.location(parent)), (Some(a), Some(b)) if a != b)
    });
    if recipient {
        xml.push_str(indent);
        xml.push_str("\t\t<transferBack destinationSpecies=\"");
        xml.push_str(species_name);
        xml.push_str("\"/>\n");
    }

    let tag = match event {
        Event::Speciation => Some("\t\t<speciation speciesLocation=\""),
        Event::Duplication => Some("\t\t<duplication speciesLocation=\""),
        Event::Transfer if left.is_some() && right.is_some() => {
            Some("\t\t<branchingOut speciesLocation=\"")
        }
        Event::Transfer => None,
        Event::Loss => Some("\t\t<loss speciesLocation=\""),
        Event::Leaf => Some("\t\t<leaf speciesLocation=\""),
    };
    if let Some(tag) = tag {
        xml.push_str(indent);
        xml.push_str(tag);
        xml.push_str(species_name);
        xml.push_str("\"/>\n");
    }

    xml.push_str(indent);
    xml.push_str("\t</eventsRec>\n");

    if left.is_some() || right.is_some() {
        indent.push('\t');
        if let Some(left_idx) = left {
            write_gene_clade(tree, xml, left_idx, Some(node_idx), indent);
        }
        if let Some(right_idx) = right {
            write_gene_clade(tree, xml, right_idx, Some(node_idx), indent);
        }

        indent.pop();
    }
    xml.push_str(indent);
    xml.push_str("</clade>\n");
}

impl RecTree {
    // ========================================================================
    // Parsing constructors
    // ========================================================================

    /// Parse a RecPhyloXML string and create a RecTree.
    pub fn from_xml(xml_content: &str) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_recphyloxml;

        let (species_tree, gene_tree, node_mapping, event_mapping) =
            parse_recphyloxml(xml_content)?;

        Ok(
            RecTree::new_owned(species_tree, gene_tree, node_mapping, event_mapping)
                .with_best_effort_dtl_events(),
        )
    }

    /// Parse a RecPhyloXML file and create a RecTree.
    pub fn from_xml_file(filepath: &str) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_recphyloxml_file;

        let (species_tree, gene_tree, node_mapping, event_mapping) =
            parse_recphyloxml_file(filepath)?;

        Ok(
            RecTree::new_owned(species_tree, gene_tree, node_mapping, event_mapping)
                .with_best_effort_dtl_events(),
        )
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

        Ok(
            RecTree::new_owned(species_tree, gene_tree, node_mapping, event_mapping)
                .with_best_effort_dtl_events(),
        )
    }

    /// Parse gene-tree-only RecPhyloXML file with a separate species tree.
    pub fn from_gene_tree_xml_file(
        xml_filepath: &str,
        species_tree: FlatTree,
    ) -> Result<Self, RustreeError> {
        use super::recphyloxml::parse_gene_tree_only_file;

        let (gene_tree, node_mapping, event_mapping) =
            parse_gene_tree_only_file(xml_filepath, &species_tree)?;

        Ok(
            RecTree::new_owned(species_tree, gene_tree, node_mapping, event_mapping)
                .with_best_effort_dtl_events(),
        )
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
        use crate::newick::parse_newick;
        use std::fs;

        let species_newick = fs::read_to_string(species_newick_path)?;

        let mut species_nodes = parse_newick(&species_newick)?;

        let species_root = species_nodes.pop().ok_or_else(|| {
            RustreeError::Parse("No tree found in species Newick file".to_string())
        })?;

        let mut species_tree = species_root.to_flat_tree();
        species_tree.assign_depths();

        Self::from_gene_tree_xml_file(gene_xml_path, species_tree)
    }
}

#[cfg(test)]
mod tests {
    use super::append_length;
    use rand::{rngs::StdRng, Rng, SeedableRng};

    #[test]
    fn xml_lengths_match_display_including_rounding_boundaries() {
        let mut xml = String::new();
        let mut check = |x: f64| {
            xml.clear();
            append_length(&mut xml, x);
            assert_eq!(xml, x.to_string(), "length {x:?}");
        };
        for x in [
            -0.0,
            0.0,
            1e-4,
            0.1,
            0.5,
            1.,
            65536.,
            f64::MAX,
            f64::INFINITY,
            f64::NEG_INFINITY,
            f64::NAN,
        ] {
            check(x);
            check(x.next_down());
            check(x.next_up());
        }
        let mut rng = StdRng::seed_from_u64(498);
        for exponent in -14..16 {
            let base = ((1023 + exponent) as u64) << 52;
            for _ in 0..500 {
                let x = base | (rng.gen::<u64>() >> 12);
                check(f64::from_bits(x));
                check(f64::from_bits(x & !0xfff));
            }
        }
        for _ in 0..2000 {
            check(f64::from_bits(rng.gen()));
        }
    }
}
