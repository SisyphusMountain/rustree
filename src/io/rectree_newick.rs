//! Build a [`RecTree`] from a pair of Newick strings plus per-node
//! reconciliation annotations.
//!
//! This is the Newick counterpart of [`RecTree::from_xml_file`](crate::node::RecTree::from_xml_file)
//! in [`rectree_xml`](crate::io::rectree_xml): where that reads a RecPhyloXML
//! document, this takes the species tree and gene tree as Newick text and the
//! reconciliation as two name-keyed maps (gene node -> species node, gene node
//! -> event code). It exists so callers that already hold an event trace — a
//! Zombi events TSV, a model prediction, a hand-written fixture — can assemble
//! a fully annotated reconciled tree without first serialising it to XML.
//!
//! Like [`recphyloxml`](crate::io::recphyloxml), this module carries its own
//! error type, [`ReconciliationError`], convertible into
//! [`RustreeError`](crate::RustreeError).

use std::collections::HashMap;
use std::fmt;

use crate::error::RustreeError;
use crate::newick::parse_newick;
use crate::node::{Event, RecTree};

/// Errors produced while building a [`RecTree`] from Newick plus annotations.
///
/// The `Display` messages are the user-facing contract: the Python binding
/// (`rustree.from_reconciliation`) surfaces them verbatim as `ValueError`
/// payloads, so changing the wording is a breaking change.
#[derive(Debug)]
pub enum ReconciliationError {
    /// The species Newick string could not be parsed.
    SpeciesNewick(String),
    /// The species Newick parsed but contained no tree.
    EmptySpeciesNewick,
    /// The gene Newick string could not be parsed.
    GeneNewick(String),
    /// The gene Newick parsed but contained no tree.
    EmptyGeneNewick,
    /// A gene node is mapped to a species name absent from the species tree.
    UnknownSpecies {
        /// The species name that could not be resolved.
        species: String,
        /// The gene node carrying the unresolvable mapping.
        gene_node: String,
    },
    /// A gene node carries an event code outside 0..=4.
    InvalidEventCode {
        /// The rejected code.
        code: i32,
        /// The gene node carrying it.
        gene_node: String,
    },
    /// The assembled mappings were rejected by [`RecTree::try_new_owned`].
    ///
    /// Unreachable for input built by this module (every species index comes
    /// from the species tree itself and both mapping vectors are sized from the
    /// gene tree), but propagated rather than unwrapped so a future change to
    /// the construction cannot turn into a panic inside a Python interpreter.
    InvalidMappings(RustreeError),
}

impl fmt::Display for ReconciliationError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            ReconciliationError::SpeciesNewick(msg) => {
                write!(f, "Failed to parse species Newick: {msg}")
            }
            ReconciliationError::EmptySpeciesNewick => {
                write!(f, "No tree found in species Newick")
            }
            ReconciliationError::GeneNewick(msg) => {
                write!(f, "Failed to parse gene Newick: {msg}")
            }
            ReconciliationError::EmptyGeneNewick => write!(f, "No tree found in gene Newick"),
            ReconciliationError::UnknownSpecies { species, gene_node } => write!(
                f,
                "Species '{species}' (mapped from gene node '{gene_node}') not found in species tree"
            ),
            ReconciliationError::InvalidEventCode { code, gene_node } => write!(
                f,
                "Invalid event code {code} for gene node '{gene_node}'. Expected one of 0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss"
            ),
            ReconciliationError::InvalidMappings(err) => write!(f, "{err}"),
        }
    }
}

impl std::error::Error for ReconciliationError {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        match self {
            ReconciliationError::InvalidMappings(err) => Some(err),
            _ => None,
        }
    }
}

impl From<ReconciliationError> for RustreeError {
    fn from(err: ReconciliationError) -> Self {
        match err {
            ReconciliationError::SpeciesNewick(_)
            | ReconciliationError::EmptySpeciesNewick
            | ReconciliationError::GeneNewick(_)
            | ReconciliationError::EmptyGeneNewick => RustreeError::Parse(err.to_string()),
            ReconciliationError::UnknownSpecies { .. }
            | ReconciliationError::InvalidEventCode { .. } => {
                RustreeError::Validation(err.to_string())
            }
            ReconciliationError::InvalidMappings(inner) => inner,
        }
    }
}

/// Translate an integer event code into an [`Event`].
///
/// The codes are the ones used by the Python binding and by the RecPhyloXML
/// event vocabulary: 0=Speciation, 1=Duplication, 2=Transfer, 3=Leaf, 4=Loss.
fn event_from_code(code: i32) -> Option<Event> {
    match code {
        0 => Some(Event::Speciation),
        1 => Some(Event::Duplication),
        2 => Some(Event::Transfer),
        3 => Some(Event::Leaf),
        4 => Some(Event::Loss),
        _ => None,
    }
}

impl RecTree {
    /// Build a reconciled tree from Newick strings and per-node annotations.
    ///
    /// Both trees are parsed from Newick *text* (not file paths) and have
    /// depths assigned. The two maps are keyed by gene node name:
    ///
    /// * `node_species` — gene node name -> species node name. A gene node
    ///   absent from the map keeps an unknown (`None`) species mapping; a gene
    ///   node mapped to a name the species tree does not contain is an error.
    /// * `node_events` — gene node name -> event code (0=Speciation,
    ///   1=Duplication, 2=Transfer, 3=Leaf, 4=Loss). A gene node absent from
    ///   the map defaults to `Leaf` when it has no children and `Speciation`
    ///   otherwise. Any other code is an error.
    ///
    /// Keys present in either map that do not name a gene tree node are
    /// ignored, which lets callers pass a single annotation map covering a
    /// superset of the nodes actually retained in the tree.
    ///
    /// The result is deterministic: every output vector is filled by walking
    /// `gene_tree.nodes` in index order and the maps are only ever probed by
    /// key, so no hash iteration order reaches the output. Calling this twice
    /// with equal input yields byte-identical trees and mappings.
    ///
    /// # Errors
    /// Returns a [`ReconciliationError`] if either Newick string fails to parse
    /// or is empty, if a gene node maps to an unknown species, or if an event
    /// code is outside 0..=4.
    pub fn from_newick_annotations(
        sp_newick: &str,
        g_newick: &str,
        node_species: &HashMap<String, String>,
        node_events: &HashMap<String, i32>,
    ) -> Result<Self, ReconciliationError> {
        // Parse species tree
        let mut sp_nodes = parse_newick(sp_newick)
            .map_err(|e| ReconciliationError::SpeciesNewick(e.to_string()))?;
        let sp_root = sp_nodes
            .pop()
            .ok_or(ReconciliationError::EmptySpeciesNewick)?;
        let mut sp_tree = sp_root.to_flat_tree();
        sp_tree.assign_depths();

        // Build species name -> index map
        let sp_name_to_idx: HashMap<&str, usize> = sp_tree
            .nodes
            .iter()
            .enumerate()
            .map(|(idx, node)| (node.name.as_str(), idx))
            .collect();

        // Parse gene tree
        let mut g_nodes =
            parse_newick(g_newick).map_err(|e| ReconciliationError::GeneNewick(e.to_string()))?;
        let g_root = g_nodes.pop().ok_or(ReconciliationError::EmptyGeneNewick)?;
        let mut g_tree = g_root.to_flat_tree();
        g_tree.assign_depths();

        let n_gene_nodes = g_tree.nodes.len();

        // Build node_mapping and event_mapping
        let mut node_mapping: Vec<Option<usize>> = vec![None; n_gene_nodes];
        let mut event_mapping: Vec<Event> = vec![Event::Speciation; n_gene_nodes];

        for (idx, node) in g_tree.nodes.iter().enumerate() {
            let name = &node.name;

            // Species mapping. Absent from the map => stays None (unknown).
            if let Some(sp_name) = node_species.get(name.as_str()) {
                let sp_idx = sp_name_to_idx
                    .get(sp_name.as_str())
                    .copied()
                    .ok_or_else(|| ReconciliationError::UnknownSpecies {
                        species: sp_name.clone(),
                        gene_node: name.clone(),
                    })?;
                node_mapping[idx] = Some(sp_idx);
            }

            // Event mapping
            event_mapping[idx] = match node_events.get(name.as_str()) {
                Some(&code) => {
                    event_from_code(code).ok_or(ReconciliationError::InvalidEventCode {
                        code,
                        gene_node: name.clone(),
                    })?
                }
                // Default: leaf if no children, speciation otherwise.
                None => {
                    if node.left_child.is_none() && node.right_child.is_none() {
                        Event::Leaf
                    } else {
                        Event::Speciation
                    }
                }
            };
        }

        RecTree::try_new_owned(sp_tree, g_tree, node_mapping, event_mapping)
            .map_err(ReconciliationError::InvalidMappings)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    // A balanced 4-leaf species tree and a gene tree matching it exactly.
    const SP_NEWICK: &str = "((A:1,B:1)AB:1,(C:1,D:1)CD:1)root:0;";
    const G_NEWICK: &str = "((a1:1,b1:1)n1:1,(c1:1,d1:1)n2:1)groot:0;";

    fn node_species() -> HashMap<String, String> {
        [
            ("a1", "A"),
            ("b1", "B"),
            ("c1", "C"),
            ("d1", "D"),
            ("n1", "AB"),
            ("n2", "CD"),
            ("groot", "root"),
        ]
        .into_iter()
        .map(|(g, s)| (g.to_string(), s.to_string()))
        .collect()
    }

    fn node_events() -> HashMap<String, i32> {
        [
            ("a1", 3),
            ("b1", 3),
            ("c1", 3),
            ("d1", 3),
            ("n1", 0),
            ("n2", 0),
            ("groot", 0),
        ]
        .into_iter()
        .map(|(g, e)| (g.to_string(), e))
        .collect()
    }

    fn build() -> RecTree {
        RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &node_events())
            .expect("fixture should build")
    }

    /// Gene node name -> (species name, event) for the whole tree.
    fn annotations(rt: &RecTree) -> Vec<(String, Option<String>, Event)> {
        rt.gene_tree
            .nodes
            .iter()
            .enumerate()
            .map(|(i, n)| {
                (
                    n.name.clone(),
                    rt.node_mapping[i].map(|s| rt.species_tree.nodes[s].name.clone()),
                    rt.event_mapping[i].clone(),
                )
            })
            .collect()
    }

    #[test]
    fn builds_tree_with_requested_annotations() {
        let rt = build();

        assert_eq!(rt.gene_tree.nodes.len(), 7);
        assert_eq!(rt.species_tree.nodes.len(), 7);

        let mut got = annotations(&rt);
        got.sort_by(|a, b| a.0.cmp(&b.0));
        assert_eq!(
            got,
            vec![
                ("a1".into(), Some("A".into()), Event::Leaf),
                ("b1".into(), Some("B".into()), Event::Leaf),
                ("c1".into(), Some("C".into()), Event::Leaf),
                ("d1".into(), Some("D".into()), Event::Leaf),
                ("groot".into(), Some("root".into()), Event::Speciation),
                ("n1".into(), Some("AB".into()), Event::Speciation),
                ("n2".into(), Some("CD".into()), Event::Speciation),
            ]
        );
    }

    #[test]
    fn assigns_depths_to_both_trees() {
        let rt = build();
        assert!(rt.gene_tree.nodes.iter().all(|n| n.depth.is_some()));
        assert!(rt.species_tree.nodes.iter().all(|n| n.depth.is_some()));
    }

    #[test]
    fn missing_events_default_to_leaf_or_speciation() {
        let rt =
            RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &HashMap::new())
                .expect("empty event map is legal");

        for (i, node) in rt.gene_tree.nodes.iter().enumerate() {
            let is_leaf = node.left_child.is_none() && node.right_child.is_none();
            let expected = if is_leaf {
                Event::Leaf
            } else {
                Event::Speciation
            };
            assert_eq!(rt.event_mapping[i], expected, "node '{}'", node.name);
        }
    }

    #[test]
    fn accepts_every_documented_event_code() {
        for (code, expected) in [
            (0, Event::Speciation),
            (1, Event::Duplication),
            (2, Event::Transfer),
            (3, Event::Leaf),
            (4, Event::Loss),
        ] {
            let mut events = node_events();
            events.insert("n1".to_string(), code);
            let rt =
                RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &events)
                    .unwrap_or_else(|e| panic!("code {code} should be accepted: {e}"));

            let n1 = rt
                .gene_tree
                .nodes
                .iter()
                .position(|n| n.name == "n1")
                .expect("n1 present");
            assert_eq!(rt.event_mapping[n1], expected);
        }
    }

    #[test]
    fn rejects_invalid_event_code_with_exact_message() {
        let mut events = node_events();
        events.insert("n1".to_string(), 99);
        let err = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &events)
            .unwrap_err();

        assert!(matches!(
            err,
            ReconciliationError::InvalidEventCode { code: 99, .. }
        ));
        assert_eq!(
            err.to_string(),
            "Invalid event code 99 for gene node 'n1'. Expected one of 0=Speciation, \
             1=Duplication, 2=Transfer, 3=Leaf, 4=Loss"
        );
    }

    #[test]
    fn rejects_negative_event_code() {
        let mut events = node_events();
        events.insert("a1".to_string(), -1);
        let err = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &events)
            .unwrap_err();
        assert!(matches!(
            err,
            ReconciliationError::InvalidEventCode { code: -1, .. }
        ));
    }

    #[test]
    fn rejects_unknown_species_with_exact_message() {
        let mut species = node_species();
        species.insert("a1".to_string(), "NOT_A_SPECIES".to_string());
        let err = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &species, &node_events())
            .unwrap_err();

        assert!(matches!(err, ReconciliationError::UnknownSpecies { .. }));
        assert_eq!(
            err.to_string(),
            "Species 'NOT_A_SPECIES' (mapped from gene node 'a1') not found in species tree"
        );
    }

    #[test]
    fn leaves_unmapped_gene_nodes_as_none() {
        let mut species = node_species();
        species.remove("a1");
        let rt = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &species, &node_events())
            .expect("a partial species map is legal");

        let a1 = rt
            .gene_tree
            .nodes
            .iter()
            .position(|n| n.name == "a1")
            .expect("a1 present");
        assert_eq!(rt.node_mapping[a1], None);
        // Every other node is still mapped.
        assert!(rt
            .node_mapping
            .iter()
            .enumerate()
            .all(|(i, m)| i == a1 || m.is_some()));
    }

    #[test]
    fn ignores_annotation_keys_absent_from_the_gene_tree() {
        let mut species = node_species();
        species.insert("ghost".to_string(), "NOT_A_SPECIES".to_string());
        let mut events = node_events();
        events.insert("ghost".to_string(), 99);

        // The bogus species and the invalid code both hang off a gene node that
        // does not exist, so neither is ever consulted.
        let rt = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &species, &events)
            .expect("unused annotation keys must not be validated");
        assert_eq!(rt.gene_tree.nodes.len(), 7);
    }

    #[test]
    fn rejects_unparseable_species_newick() {
        let err =
            RecTree::from_newick_annotations("(((", G_NEWICK, &node_species(), &node_events())
                .unwrap_err();
        assert!(matches!(err, ReconciliationError::SpeciesNewick(_)));
        assert!(err
            .to_string()
            .starts_with("Failed to parse species Newick"));
    }

    #[test]
    fn rejects_unparseable_gene_newick() {
        let err =
            RecTree::from_newick_annotations(SP_NEWICK, "(((", &node_species(), &node_events())
                .unwrap_err();
        assert!(matches!(err, ReconciliationError::GeneNewick(_)));
        assert!(err.to_string().starts_with("Failed to parse gene Newick"));
    }

    #[test]
    fn species_newick_is_validated_before_gene_newick() {
        let err = RecTree::from_newick_annotations("(((", "(((", &node_species(), &node_events())
            .unwrap_err();
        assert!(matches!(err, ReconciliationError::SpeciesNewick(_)));
    }

    #[test]
    fn builds_a_single_leaf_gene_tree() {
        let species: HashMap<String, String> =
            [("g1".to_string(), "A".to_string())].into_iter().collect();
        let rt = RecTree::from_newick_annotations(SP_NEWICK, "g1:1;", &species, &HashMap::new())
            .expect("a one-node gene tree is legal");

        assert_eq!(rt.gene_tree.nodes.len(), 1);
        assert_eq!(rt.event_mapping[0], Event::Leaf);
        assert_eq!(
            rt.node_mapping[0].map(|i| rt.species_tree.nodes[i].name.clone()),
            Some("A".to_string())
        );
    }

    /// The output must not depend on `HashMap` iteration order: two calls with
    /// equal input produce byte-identical Newick and identical mappings.
    #[test]
    fn is_deterministic_across_repeated_calls() {
        let first = build();
        for _ in 0..8 {
            let again = build();
            assert_eq!(
                first.gene_tree.to_newick().unwrap(),
                again.gene_tree.to_newick().unwrap()
            );
            assert_eq!(
                first.species_tree.to_newick().unwrap(),
                again.species_tree.to_newick().unwrap()
            );
            assert_eq!(first.node_mapping, again.node_mapping);
            assert_eq!(first.event_mapping, again.event_mapping);
            assert_eq!(first.to_csv_string(), again.to_csv_string());
        }
    }

    /// Same annotations, differently-ordered source maps: iteration order of the
    /// inputs must not change the result either.
    #[test]
    fn is_independent_of_annotation_map_insertion_order() {
        let forward =
            RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &node_events())
                .unwrap();

        let mut reversed_species: HashMap<String, String> = HashMap::new();
        for (k, v) in node_species()
            .into_iter()
            .collect::<Vec<_>>()
            .into_iter()
            .rev()
        {
            reversed_species.insert(k, v);
        }
        let mut reversed_events: HashMap<String, i32> = HashMap::new();
        for (k, v) in node_events()
            .into_iter()
            .collect::<Vec<_>>()
            .into_iter()
            .rev()
        {
            reversed_events.insert(k, v);
        }

        let reversed = RecTree::from_newick_annotations(
            SP_NEWICK,
            G_NEWICK,
            &reversed_species,
            &reversed_events,
        )
        .unwrap();

        assert_eq!(forward.node_mapping, reversed.node_mapping);
        assert_eq!(forward.event_mapping, reversed.event_mapping);
        assert_eq!(forward.to_csv_string(), reversed.to_csv_string());
    }

    #[test]
    fn error_converts_into_rustree_error() {
        let mut events = node_events();
        events.insert("n1".to_string(), 7);
        let err = RecTree::from_newick_annotations(SP_NEWICK, G_NEWICK, &node_species(), &events)
            .unwrap_err();
        let converted: RustreeError = err.into();
        assert!(matches!(converted, RustreeError::Validation(_)));
        assert!(converted.to_string().contains("Invalid event code 7"));
    }
}
