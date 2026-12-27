//! CSV file writing utilities for tree events.

use crate::bd::TreeEvent;
use crate::dtl::DTLEvent;
use crate::metric_functions::{DistanceType, PairwiseDistance};
use crate::node::FlatTree;
use std::borrow::Cow;
use std::fs::File;
use std::io::{self, BufWriter, Write};

/// Save birth-death events to a CSV file.
///
/// # Arguments
/// * `events` - Vector of TreeEvent to save
/// * `tree` - The species tree to resolve node names from indices
/// * `filename` - Path to the output CSV file
///
/// # Returns
/// Result indicating success or error
pub fn save_bd_events_to_csv(
    events: &[TreeEvent],
    tree: &FlatTree,
    filename: &str,
) -> io::Result<()> {
    let file = File::create(filename)?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{}", TreeEvent::csv_header())?;
    for event in events {
        writeln!(
            writer,
            "{}",
            event
                .to_csv_row(tree)
                .map_err(|e| std::io::Error::new(std::io::ErrorKind::InvalidData, e))?
        )?;
    }
    writer.flush()?;
    Ok(())
}

/// Save DTL events to a CSV file.
///
/// # Arguments
/// * `events` - Vector of DTLEvent to save
/// * `species_tree` - The species tree to resolve species names from indices
/// * `gene_tree` - The gene tree to resolve gene node names from indices
/// * `filename` - Path to the output CSV file
///
/// # Returns
/// Result indicating success or IO error
pub fn save_dtl_events_to_csv(
    events: &[DTLEvent],
    species_tree: &FlatTree,
    gene_tree: &FlatTree,
    filename: &str,
) -> io::Result<()> {
    let file = File::create(filename)?;
    let mut writer = BufWriter::new(file);
    writeln!(writer, "{}", DTLEvent::csv_header())?;
    for event in events {
        writeln!(writer, "{}", event.to_csv_row(species_tree, gene_tree))?;
    }
    writer.flush()?;
    Ok(())
}

impl FlatTree {
    /// Stream one row per unordered pair, in the same order as
    /// [Self::pairwise_distances]. The lookup table is shared across
    /// all pairs. Only a small output buffer is kept in memory.
    pub fn save_pairwise_distances_csv(
        &self,
        path: impl AsRef<std::path::Path>,
        kind: DistanceType,
        leaves: bool,
    ) -> io::Result<()> {
        let rows = self
            .distance_rows(kind, leaves)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
        let names: Vec<_> = self
            .nodes
            .iter()
            .map(|node| csv_field(&node.name))
            .collect();
        let mut file = File::create(path)?;
        let mut bytes = Vec::with_capacity(66 * 1024);
        bytes.extend_from_slice(PairwiseDistance::csv_header().as_bytes());
        bytes.push(b'\n');
        let mut decimals = zmij::Buffer::new();
        for (i, j, d) in rows {
            bytes.extend_from_slice(names[i].as_bytes());
            bytes.push(b',');
            bytes.extend_from_slice(names[j].as_bytes());
            bytes.push(b',');
            if kind == DistanceType::Topological {
                bytes.extend_from_slice(itoa::Buffer::new().format(d as usize).as_bytes());
            } else if let Some(s) = crate::io::numbers::shortest(&mut decimals, d) {
                bytes.extend_from_slice(s.as_bytes());
            } else {
                write!(bytes, "{d}")?;
            }
            bytes.push(b'\n');
            if bytes.len() >= 64 * 1024 {
                file.write_all(&bytes)?;
                bytes.clear();
            }
        }
        file.write_all(&bytes)
    }
}

pub(crate) fn csv_field(value: &str) -> Cow<'_, str> {
    if value.contains([',', '"', '\n', '\r']) {
        Cow::Owned(format!("\"{}\"", value.replace('"', "\"\"")))
    } else {
        Cow::Borrowed(value)
    }
}

#[cfg(test)]
mod tests {
    use super::csv_field;

    #[test]
    fn csv_field_escapes_special_characters() {
        assert_eq!(csv_field("plain"), "plain");
        assert_eq!(csv_field("A,B"), "\"A,B\"");
        assert_eq!(csv_field("A\"B"), "\"A\"\"B\"");
        assert_eq!(csv_field("A\nB"), "\"A\nB\"");
    }
}
