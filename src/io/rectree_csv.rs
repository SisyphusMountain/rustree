//! CSV export for reconciled trees (RecTree/RecTreeColumns).

use crate::node::rectree::Event;
use crate::node::RecTree;
use std::fmt;
use std::fs::File;
use std::io::{self, Write};

mod rows;
#[cfg(feature = "python")]
pub(crate) use rows::{rows, Cell};
pub(crate) use rows::{save_table, TableView};

// ============================================================================
// RecTreeColumns — structured column data for CSV/DataFrame export
// ============================================================================

/// Structured column data from a reconciled tree, for CSV export and DataFrame creation.
///
/// Contains one vector per column. All vectors have the same length (number of gene tree nodes).
/// The public conversion owns its strings. Exporters can borrow names
/// and event labels directly while the source tree is alive.
pub struct RecTreeColumns<S = String> {
    pub node_id: Vec<usize>,
    pub name: Vec<S>,
    pub parent: Vec<String>,
    pub left_child: Vec<String>,
    pub left_child_name: Vec<S>,
    pub right_child: Vec<String>,
    pub right_child_name: Vec<S>,
    pub length: Vec<f64>,
    /// Time from the species tree's origin, at full precision; `None` when the node has no depth.
    pub depth: Vec<Option<f64>>,
    pub species_node: Vec<S>,
    pub species_node_left: Vec<S>,
    pub species_node_right: Vec<S>,
    pub event: Vec<S>,
    /// A transfer's recipient species node (`RecTree::transfer_recipient`); empty for the other events.
    pub recipient: Vec<S>,
}

impl<S: fmt::Display> RecTreeColumns<S> {
    /// Convert to a full CSV string (header + rows).
    #[must_use]
    pub fn to_csv_string(&self) -> String {
        let mut bytes = Vec::with_capacity(self.node_id.len() * 100 + 200);
        self.write_csv(&mut bytes)
            .expect("writing to a Vec cannot fail");
        String::from_utf8(bytes).expect("CSV fields are UTF-8")
    }

    /// Write to a CSV file.
    pub fn save_csv(&self, filepath: &str) -> io::Result<()> {
        self.write_csv(&mut File::create(filepath)?)
    }

    fn write_csv(&self, writer: &mut impl Write) -> io::Result<()> {
        let rows = (0..self.node_id.len()).map(|i| rows::Row::<&dyn fmt::Display> {
            id: self.node_id[i],
            length: self.length[i],
            depth: self.depth[i],
            text: [
                &self.name[i],
                &self.parent[i],
                &self.left_child[i],
                &self.left_child_name[i],
                &self.right_child[i],
                &self.right_child_name[i],
                &self.species_node[i],
                &self.species_node_left[i],
                &self.species_node_right[i],
                &self.event[i],
                &self.recipient[i],
            ],
        });
        rows::write_rows(writer, rows, true, |out, field| write!(out, "{field}"))
    }
}

impl RecTreeColumns {
    /// CSV header line.
    pub fn csv_header() -> &'static str {
        "node_id,name,parent,left_child,left_child_name,right_child,right_child_name,length,depth,species_node,species_node_left,species_node_right,event,recipient"
    }

    /// Filter to only keep rows matching the given event string.
    pub fn filter_by_event(&self, event_name: &str) -> RecTreeColumns {
        let indices: Vec<usize> = self
            .event
            .iter()
            .enumerate()
            .filter(|(_, e)| e.as_str() == event_name)
            .map(|(i, _)| i)
            .collect();

        let strings = |values: &[String]| indices.iter().map(|&i| values[i].clone()).collect();
        RecTreeColumns {
            node_id: indices.iter().map(|&i| self.node_id[i]).collect(),
            name: strings(&self.name),
            parent: strings(&self.parent),
            left_child: strings(&self.left_child),
            left_child_name: strings(&self.left_child_name),
            right_child: strings(&self.right_child),
            right_child_name: strings(&self.right_child_name),
            length: indices.iter().map(|&i| self.length[i]).collect(),
            depth: indices.iter().map(|&i| self.depth[i]).collect(),
            species_node: strings(&self.species_node),
            species_node_left: strings(&self.species_node_left),
            species_node_right: strings(&self.species_node_right),
            event: strings(&self.event),
            recipient: strings(&self.recipient),
        }
    }
}

impl RecTree {
    /// Extract structured column data for CSV export and DataFrame creation.
    pub fn to_columns(&self) -> RecTreeColumns {
        let n = self.gene_tree.nodes.len();
        let mut cols = RecTreeColumns {
            node_id: Vec::with_capacity(n),
            name: Vec::with_capacity(n),
            parent: Vec::with_capacity(n),
            left_child: Vec::with_capacity(n),
            left_child_name: Vec::with_capacity(n),
            right_child: Vec::with_capacity(n),
            right_child_name: Vec::with_capacity(n),
            length: Vec::with_capacity(n),
            depth: Vec::with_capacity(n),
            species_node: Vec::with_capacity(n),
            species_node_left: Vec::with_capacity(n),
            species_node_right: Vec::with_capacity(n),
            event: Vec::with_capacity(n),
            recipient: Vec::with_capacity(n),
        };

        for row in rows::rows(self, None) {
            let [name, parent, left, left_name, right, right_name, species, species_left, species_right, event, recipient] =
                row.text
                    .map(|cell| cell.label(self, &mut itoa::Buffer::new()).into_string());
            cols.node_id.push(row.id);
            cols.name.push(name);
            cols.parent.push(parent);
            cols.left_child.push(left);
            cols.left_child_name.push(left_name);
            cols.right_child.push(right);
            cols.right_child_name.push(right_name);
            cols.length.push(row.length);
            cols.depth.push(row.depth);
            cols.species_node.push(species);
            cols.species_node_left.push(species_left);
            cols.species_node_right.push(species_right);
            cols.event.push(event);
            cols.recipient.push(recipient);
        }

        cols
    }

    /// Export reconciled tree to CSV string (header + rows).
    #[must_use]
    pub fn to_csv_string(&self) -> String {
        rows::table_string(self)
    }

    /// Save reconciled tree to a CSV file.
    pub fn save_csv(&self, filepath: &str) -> io::Result<()> {
        save_table(self, filepath)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bd::simulate_bd_tree, dtl::simulate_dtl_iter};
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn streaming_a_history_matches_the_full_table_across_buffer_flushes() {
        let mut rng = StdRng::seed_from_u64(79);
        let mut species = simulate_bd_tree(600, 1., 0.3, &mut rng).unwrap();
        species.nodes[species.root].name = "long_name_δ_鱼,\"root\"".into();
        let mut iter = simulate_dtl_iter(
            &species,
            species.root,
            0.1,
            0.3,
            0.1,
            None,
            Some(0.5),
            1,
            true,
            &mut rng,
        )
        .unwrap();
        let history = iter.next_history().unwrap().unwrap();
        let file = tempfile::NamedTempFile::new().unwrap();
        let path = file.path().to_str().unwrap();
        history.save_csv(path).unwrap();
        let tree = history.into_tree();
        let expected = tree.to_columns().to_csv_string();
        assert!(expected.len() > 64 * 1024);
        assert_eq!(std::fs::read_to_string(path).unwrap(), expected);
        assert_eq!(tree.to_csv_string(), expected);
        tree.save_csv(path).unwrap();
        assert_eq!(std::fs::read_to_string(path).unwrap(), expected);
    }

    #[test]
    fn streamed_rows_match_owned_columns_before_and_after_filtering() {
        let mut rng = StdRng::seed_from_u64(42);
        let species = simulate_bd_tree(31, 1., 0.3, &mut rng).unwrap();
        let mut iter = simulate_dtl_iter(
            &species,
            species.root,
            0.25,
            0.4,
            0.2,
            None,
            Some(0.5),
            1,
            true,
            &mut rng,
        )
        .unwrap();
        let mut tree = iter.next_history().unwrap().unwrap().into_tree();
        tree.gene_tree.nodes[0].name = "a,\"b\"\r\nc".into();
        for (node, value) in tree.gene_tree.nodes.iter_mut().zip([
            -0.0,
            -0.25,
            0.0000005,
            1.2345675,
            9.9999999,
            10.1,
            1e-23,
            1e10,
            f64::INFINITY,
            f64::NAN,
        ]) {
            node.length = value;
            node.depth = Some(value);
        }
        tree.gene_tree.nodes[0].depth = None;
        tree.node_mapping[0] = None;
        let owned = tree.to_columns();
        assert_eq!(owned.to_csv_string(), tree.to_csv_string());
        assert!(tree.to_csv_string().contains("\"a,\"\"b\"\"\r\nc\""));
        for event in [
            Event::Transfer,
            Event::Loss,
            Event::Speciation,
            Event::Duplication,
            Event::Leaf,
        ] {
            let expected = owned.filter_by_event(event.as_str());
            let actual: Vec<_> = rows::rows(&tree, Some(&event)).map(|row| row.id).collect();
            assert_eq!(actual, expected.node_id);
        }
    }
}
