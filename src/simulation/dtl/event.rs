//! DTL Event type definition, and functions to export to CSV

use crate::io::csv::csv_field;
use crate::node::{Event, FlatTree};

/// Represents a DTL event during gene tree simulation
#[derive(Clone, Debug)]
pub enum DTLEvent {
    /// Speciation: gene follows both descendant species
    Speciation {
        time: f64,
        gene_id: usize,
        species_id: usize,
        left_child: usize,
        right_child: usize,
    },
    /// Duplication: gene duplicates within a species
    Duplication {
        time: f64,
        gene_id: usize,
        species_id: usize,
        child1: usize,
        child2: usize,
    },
    /// Transfer: gene transfers from one species to another
    Transfer {
        time: f64,
        gene_id: usize,
        species_id: usize,
        from_species: usize, // redundant with species_id, but included for clarity
        to_species: usize,
        donor_child: usize,
        recipient_child: usize,
        vertical_recipient_parent: Option<usize>,
    },
    /// Loss: gene is lost (lineage terminates)
    Loss {
        time: f64,
        gene_id: usize,
        species_id: usize,
    },
    /// Leaf: gene survives to present in extant species
    Leaf {
        time: f64,
        gene_id: usize,
        species_id: usize,
    },
}

/// Fields used by tree and table exporters. Child IDs and information
/// about replaced copies are needed only by the public chronological log.
#[derive(Debug, PartialEq)]
pub(crate) struct NodeEvent {
    pub gene_id: usize,
    pub time: f64,
    pub kind: Event,
    pub species_id: usize,
    pub recipient: Option<usize>,
}

impl NodeEvent {
    /// Species of both children, if this event splits a lineage.
    #[inline]
    pub(crate) fn children(&self, species: &FlatTree) -> Option<[usize; 2]> {
        let id = self.species_id;
        match self.kind {
            Event::Leaf | Event::Loss => None,
            Event::Duplication => Some([id, id]),
            Event::Transfer => Some([id, self.recipient?]),
            Event::Speciation => {
                let sp = &species.nodes[id];
                Some([sp.left_child?, sp.right_child?])
            }
        }
    }
}

impl DTLEvent {
    /// Finished gene node, end time, event and species. Reading these
    /// annotations doesn't require following a split into the species tree.
    #[inline]
    pub(crate) fn node(&self) -> NodeEvent {
        let (kind, recipient) = match *self {
            Self::Speciation { .. } => (Event::Speciation, None),
            Self::Duplication { .. } => (Event::Duplication, None),
            Self::Transfer { to_species, .. } => (Event::Transfer, Some(to_species)),
            Self::Leaf { .. } => (Event::Leaf, None),
            Self::Loss { .. } => (Event::Loss, None),
        };
        match *self {
            Self::Speciation {
                gene_id,
                time,
                species_id,
                ..
            }
            | Self::Duplication {
                gene_id,
                time,
                species_id,
                ..
            }
            | Self::Transfer {
                gene_id,
                time,
                species_id,
                ..
            }
            | Self::Leaf {
                gene_id,
                time,
                species_id,
            }
            | Self::Loss {
                gene_id,
                time,
                species_id,
            } => NodeEvent {
                gene_id,
                time,
                kind,
                species_id,
                recipient,
            },
        }
    }

    /// Convert event to CSV row format, resolving names from trees
    ///
    /// # Arguments
    /// * `species_tree` - The species tree to resolve species names
    /// * `gene_tree` - The gene tree to resolve gene node names
    pub fn to_csv_row(&self, species_tree: &FlatTree, gene_tree: &FlatTree) -> String {
        match self {
            DTLEvent::Speciation {
                time,
                gene_id,
                species_id,
                left_child,
                right_child,
            } => {
                format!(
                    "{},{},Speciation,{},,,{},{},",
                    time,
                    csv_field(&gene_tree.nodes[*gene_id].name),
                    csv_field(&species_tree.nodes[*species_id].name),
                    csv_field(&gene_tree.nodes[*left_child].name),
                    csv_field(&gene_tree.nodes[*right_child].name)
                )
            }
            DTLEvent::Duplication {
                time,
                gene_id,
                species_id,
                child1,
                child2,
            } => {
                format!(
                    "{},{},Duplication,{},,,{},{},",
                    time,
                    csv_field(&gene_tree.nodes[*gene_id].name),
                    csv_field(&species_tree.nodes[*species_id].name),
                    csv_field(&gene_tree.nodes[*child1].name),
                    csv_field(&gene_tree.nodes[*child2].name)
                )
            }
            DTLEvent::Transfer {
                time,
                gene_id,
                species_id,
                from_species,
                to_species,
                donor_child,
                recipient_child,
                vertical_recipient_parent,
            } => {
                let vertical_parent = vertical_recipient_parent
                    .map(|idx| csv_field(&gene_tree.nodes[idx].name))
                    .unwrap_or_default();
                format!(
                    "{},{},Transfer,{},{},{},{},{},{}",
                    time,
                    csv_field(&gene_tree.nodes[*gene_id].name),
                    csv_field(&species_tree.nodes[*species_id].name),
                    csv_field(&species_tree.nodes[*from_species].name), // from_species is the same as species_id, but we include it for clarity in the output
                    csv_field(&species_tree.nodes[*to_species].name),
                    csv_field(&gene_tree.nodes[*donor_child].name),
                    csv_field(&gene_tree.nodes[*recipient_child].name),
                    vertical_parent
                )
            }
            DTLEvent::Loss {
                time,
                gene_id,
                species_id,
            } => {
                format!(
                    "{},{},Loss,{},,,,,",
                    time,
                    csv_field(&gene_tree.nodes[*gene_id].name),
                    csv_field(&species_tree.nodes[*species_id].name)
                )
            }
            DTLEvent::Leaf {
                time,
                gene_id,
                species_id,
            } => {
                format!(
                    "{},{},Leaf,{},,,,,",
                    time,
                    csv_field(&gene_tree.nodes[*gene_id].name),
                    csv_field(&species_tree.nodes[*species_id].name)
                )
            }
        }
    }

    /// CSV header for event data
    // time: time of event
    // gene_node_name: name of the gene node involved in the event
    // event_type: type of event (Speciation, Duplication, Transfer, Loss, Leaf)
    // species_node: name of the species node where the event occurs
    // donor_species: for Transfer events, the **name** of the species from which the gene is transferred
    // recipient_species: for Transfer events, the **name** of the species to which the gene is transferred
    // child1_name: name of the first child gene node involved in the event (if applicable)
    // child2_name: name of the second child gene node involved in the event (if applicable)
    // vertical_recipient_parent_name: for replacement Transfer events, the replaced recipient lineage
    pub fn csv_header() -> &'static str {
        "time,gene_node_name,event_type,species_node,donor_species,recipient_species,child1_name,child2_name,vertical_recipient_parent_name"
    }
}
