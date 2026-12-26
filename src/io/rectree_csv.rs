//! CSV export for reconciled trees (RecTree/RecTreeColumns).

use crate::node::rectree::Event;
use crate::node::RecTree;
use std::fmt;
use std::fs::File;
use std::io::{self, BufWriter, Write};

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

// Write full precision directly into the CSV stream, leaving missing depths blank.
struct Depth(Option<f64>);

impl fmt::Display for Depth {
    fn fmt(&self, out: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.0 {
            Some(depth) => fmt::Display::fmt(&depth, out),
            None => Ok(()),
        }
    }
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
        let mut writer = BufWriter::new(File::create(filepath)?);
        self.write_csv(&mut writer)?;
        writer.flush()
    }

    fn write_csv(&self, writer: &mut impl Write) -> io::Result<()> {
        writeln!(writer, "{}", RecTreeColumns::csv_header())?;
        for i in 0..self.node_id.len() {
            writeln!(
                writer,
                "{},{},{},{},{},{},{},{:.6},{},{},{},{},{},{}",
                self.node_id[i],
                self.name[i],
                self.parent[i],
                self.left_child[i],
                self.left_child_name[i],
                self.right_child[i],
                self.right_child_name[i],
                self.length[i],
                Depth(self.depth[i]),
                self.species_node[i],
                self.species_node_left[i],
                self.species_node_right[i],
                self.event[i],
                self.recipient[i],
            )?;
        }
        Ok(())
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

        RecTreeColumns {
            node_id: indices.iter().map(|&i| self.node_id[i]).collect(),
            name: indices.iter().map(|&i| self.name[i].clone()).collect(),
            parent: indices.iter().map(|&i| self.parent[i].clone()).collect(),
            left_child: indices
                .iter()
                .map(|&i| self.left_child[i].clone())
                .collect(),
            left_child_name: indices
                .iter()
                .map(|&i| self.left_child_name[i].clone())
                .collect(),
            right_child: indices
                .iter()
                .map(|&i| self.right_child[i].clone())
                .collect(),
            right_child_name: indices
                .iter()
                .map(|&i| self.right_child_name[i].clone())
                .collect(),
            length: indices.iter().map(|&i| self.length[i]).collect(),
            depth: indices.iter().map(|&i| self.depth[i]).collect(),
            species_node: indices
                .iter()
                .map(|&i| self.species_node[i].clone())
                .collect(),
            species_node_left: indices
                .iter()
                .map(|&i| self.species_node_left[i].clone())
                .collect(),
            species_node_right: indices
                .iter()
                .map(|&i| self.species_node_right[i].clone())
                .collect(),
            event: indices.iter().map(|&i| self.event[i].clone()).collect(),
            recipient: indices.iter().map(|&i| self.recipient[i].clone()).collect(),
        }
    }
}

impl RecTree {
    /// Extract structured column data for CSV export and DataFrame creation.
    pub fn to_columns(&self) -> RecTreeColumns {
        self.collect_columns(None, str::to_owned)
    }

    pub(crate) fn borrowed_columns(&self, filter: Option<Event>) -> RecTreeColumns<&str> {
        self.collect_columns(filter, |text| text)
    }

    fn collect_columns<'a, S>(
        &'a self,
        filter: Option<Event>,
        text: impl Fn(&'a str) -> S,
    ) -> RecTreeColumns<S> {
        let nodes = &self.gene_tree.nodes;
        let n = match &filter {
            Some(kind) => self
                .event_mapping
                .iter()
                .filter(|event| *event == kind)
                .count(),
            None => nodes.len(),
        };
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

        let species_name = |index: Option<usize>| {
            text(index.map_or("", |s| self.species_tree.nodes[s].name.as_str()))
        };
        let gene_name = |index: Option<usize>| text(index.map_or("", |i| nodes[i].name.as_str()));
        let index = |id: Option<usize>| id.map_or_else(String::new, |i| i.to_string());
        for (i, kind) in self.event_mapping.iter().enumerate() {
            if filter.as_ref().is_some_and(|wanted| wanted != kind) {
                continue;
            }
            let node = &nodes[i];
            cols.node_id.push(i);
            cols.name.push(text(&node.name));
            cols.parent.push(index(node.parent));
            cols.left_child.push(index(node.left_child));
            cols.left_child_name.push(gene_name(node.left_child));
            cols.right_child.push(index(node.right_child));
            cols.right_child_name.push(gene_name(node.right_child));
            cols.length.push(node.length);
            cols.depth.push(node.depth);
            cols.species_node.push(species_name(self.node_mapping[i]));
            cols.species_node_left.push(species_name(
                node.left_child.and_then(|c| self.node_mapping[c]),
            ));
            cols.species_node_right.push(species_name(
                node.right_child.and_then(|c| self.node_mapping[c]),
            ));
            cols.event.push(text(kind.as_str()));
            cols.recipient
                .push(species_name(self.transfer_recipient[i]));
        }

        cols
    }

    /// Export reconciled tree to CSV string (header + rows).
    #[must_use]
    pub fn to_csv_string(&self) -> String {
        self.borrowed_columns(None).to_csv_string()
    }

    /// Save reconciled tree to a CSV file.
    pub fn save_csv(&self, filepath: &str) -> io::Result<()> {
        self.borrowed_columns(None).save_csv(filepath)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bd::simulate_bd_tree, dtl::simulate_dtl_iter};
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn borrowed_columns_match_owned_rows_before_and_after_filtering() {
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
        tree.gene_tree.nodes[0].depth = None;
        tree.node_mapping[0] = None;
        let owned = tree.to_columns();
        assert_eq!(owned.to_csv_string(), tree.to_csv_string());
        for event in [
            Event::Transfer,
            Event::Loss,
            Event::Speciation,
            Event::Duplication,
            Event::Leaf,
        ] {
            let expected = owned.filter_by_event(event.as_str()).to_csv_string();
            assert_eq!(tree.borrowed_columns(Some(event)).to_csv_string(), expected);
        }
    }
}
