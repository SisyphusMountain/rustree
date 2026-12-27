//! Columnar exports. Only the selected columns are allocated. All tree and
//! history traversal finishes before we touch Python objects or their buffers.

mod buffers;
mod dataframe;
mod nodes;

use super::shared_tree::SharedTree;
use super::{PyDtlSimIter, PyGeneForest};
use crate::node::view::Label;
use crate::{FlatTree, RustreeError};
pub(super) use buffers::Format;
use buffers::{Column, Text};
pub(super) use dataframe::{dataframe, save_csv};
use nodes::Nodes;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

// Keep the first five codes compatible with from_reconciliation.
pub(super) const EVENT_NAMES: [&str; 6] = [
    "Speciation",
    "Duplication",
    "Transfer",
    "Leaf",
    "Loss",
    "Extinction",
];

const TREE: &[&str] = &[
    "node_id",
    "parent",
    "left_child",
    "right_child",
    "length",
    "depth",
    "event",
];
const GENE: &[&str] = &["species_node", "recipient"];
const FAMILY: &[&str] = &["family_id", "draw_id"];
const SUMMARY: &[&str] = &[
    "family_id",
    "draw_id",
    "node_offset",
    "num_nodes",
    "num_extant",
    "speciations",
    "duplications",
    "transfers",
    "losses",
    "leaves",
];

pub(super) enum Source<'a> {
    Species(&'a FlatTree),
    Gene(&'a SharedTree),
    Forest(Batch<'a>),
    Summary(Batch<'a>),
}

pub(super) enum Batch<'a> {
    Retained(&'a PyGeneForest),
    Stream(&'a mut PyDtlSimIter, usize),
}

type Table = Vec<(&'static str, Column)>;

impl<'a> Source<'a> {
    pub fn forest(forest: &'a PyGeneForest, level: &str) -> PyResult<Self> {
        Self::batch(Batch::Retained(forest), level)
    }

    pub fn stream(
        stream: &'a mut PyDtlSimIter,
        level: &str,
        limit: Option<usize>,
    ) -> PyResult<Self> {
        if limit == Some(0) {
            return Err(PyValueError::new_err("limit must be positive"));
        }
        let remaining = stream.n_simulations.saturating_sub(stream.completed);
        let n = remaining.min(limit.unwrap_or(remaining));
        Self::batch(Batch::Stream(stream, n), level)
    }

    fn batch(batch: Batch<'a>, level: &str) -> PyResult<Self> {
        match level {
            "node" => Ok(Self::Forest(batch)),
            "family" => Ok(Self::Summary(batch)),
            _ => Err(PyValueError::new_err("level must be 'node' or 'family'")),
        }
    }

    fn select(&self, columns: Option<Vec<String>>) -> PyResult<Vec<&'static str>> {
        let mut available = Vec::with_capacity(13);
        let forest = matches!(self, Self::Forest(_) | Self::Summary(_));
        if matches!(self, Self::Summary(_)) {
            available.extend_from_slice(SUMMARY);
        } else {
            if forest {
                available.extend_from_slice(FAMILY);
            }
            available.extend_from_slice(TREE);
            if !matches!(self, Self::Species(_)) {
                available.extend_from_slice(GENE);
            }
        }
        let Some(columns) = columns else {
            return Ok(available);
        };
        if columns.is_empty() {
            return Err(PyValueError::new_err("select at least one column"));
        }
        if !matches!(self, Self::Summary(_)) {
            available.push("name");
        }
        if forest {
            available.push("family_name");
        }
        let mut selected = Vec::with_capacity(columns.len());
        for column in columns {
            let Some(&field) = available.iter().find(|&&name| name == column) else {
                return Err(PyValueError::new_err(format!(
                    "unknown column '{column}'. Available columns: {}",
                    available.join(", ")
                )));
            };
            if selected.contains(&field) {
                return Err(PyValueError::new_err(format!("duplicate column '{field}'")));
            }
            selected.push(field);
        }
        Ok(selected)
    }

    pub fn export(
        self,
        py: Python<'_>,
        columns: Option<Vec<String>>,
        format: Format,
    ) -> PyResult<Py<PyAny>> {
        let fields = self.select(columns)?;
        let output = format.prepare(py)?;
        let table = py
            .detach(|| self.collect(&fields))
            .map_err(|e| PyValueError::new_err(e.to_string()))?;
        output.finish(table)
    }

    fn collect(self, fields: &[&'static str]) -> Result<Table, RustreeError> {
        match self {
            Self::Species(tree) => {
                let mut nodes = Nodes::new(fields, tree.nodes.len());
                nodes.flat(tree, None, 0);
                nodes.finish(fields)
            }
            Self::Gene(tree) => {
                let mut nodes = Nodes::new(fields, tree.num_nodes());
                nodes.gene(tree, 0);
                nodes.finish(fields)
            }
            Self::Forest(batch) => {
                let n = match &batch {
                    Batch::Retained(f) => {
                        Some(f.forest.gene_trees.iter().map(SharedTree::num_nodes).sum())
                    }
                    Batch::Stream(..) => None,
                };
                let mut nodes = Nodes::new(fields, n.unwrap_or(0));
                let mut offset = 0;
                batch.visit(|id, draw, name, tree| {
                    let end = offset + tree.num_nodes();
                    if n.is_none() {
                        nodes.resize(fields, end);
                    }
                    nodes.family(offset..end, id, draw, name);
                    nodes.gene(tree, offset);
                    offset = end;
                })?;
                nodes.finish(fields)
            }
            Self::Summary(batch) => batch.summary(fields),
        }
    }
}

impl Batch<'_> {
    /// Visit retained trees by reference or consume one simulated draw at a
    /// time. No Python objects or accumulated histories are needed for a stream.
    fn visit(
        self,
        mut append: impl FnMut(usize, usize, Label<'_>, &SharedTree),
    ) -> Result<(), RustreeError> {
        match self {
            Self::Retained(forest) => {
                // Skipped draws leave holes in draw IDs but family IDs remain dense.
                let mut skipped = forest.abandoned_draws.iter().copied().peekable();
                let mut draw = 0;
                for (id, tree) in forest.forest.gene_trees.iter().enumerate() {
                    while skipped.next_if_eq(&draw).is_some() {
                        draw += 1;
                    }
                    append(
                        id,
                        draw,
                        Label::Stored(&forest.forest.family_names[id]),
                        tree,
                    );
                    draw += 1;
                }
            }
            Self::Stream(stream, n) => {
                for id in 0..n {
                    let draw = stream.completed;
                    let Some(tree) = stream.next_simulation() else {
                        break;
                    };
                    let tree = tree?;
                    append(id, draw, Label::Simulated("family", draw), &tree);
                }
            }
        }
        Ok(())
    }

    fn summary(self, fields: &[&'static str]) -> Result<Table, RustreeError> {
        let n = match &self {
            Self::Retained(forest) => forest.forest.gene_trees.len(),
            Self::Stream(_, n) => *n,
        };
        // Map projected fields to row positions once, outside the family loop.
        let mut names = fields
            .iter()
            .position(|&s| s == "family_name")
            .map(|index| (index, Text::new(n)));
        let mut columns: Vec<_> = fields
            .iter()
            .filter_map(|field| SUMMARY.iter().position(|s| s == field))
            .map(|index| (index, Vec::with_capacity(n)))
            .collect();
        let extant = fields.contains(&"num_extant");
        let counts = fields.iter().any(|field| SUMMARY[5..].contains(field));
        let mut offset = 0;
        let mut append =
            |id, draw, name: Label<'_>, nodes, survivors, [s, d, t, l, leaves]: [usize; 5]| {
                let row = [id, draw, offset, nodes, survivors, s, d, t, l, leaves];
                for (index, values) in &mut columns {
                    values.push(row[*index] as i64);
                }
                if let Some((_, labels)) = &mut names {
                    labels.push(&name);
                }
                offset += nodes;
            };
        match self {
            Self::Stream(stream, limit) => {
                for id in 0..limit {
                    let draw = stream.completed;
                    let Some(summary) = stream.next_summary()? else {
                        break;
                    };
                    append(
                        id,
                        draw,
                        Label::Simulated("family", draw),
                        summary.nodes,
                        summary.extant,
                        summary.events,
                    );
                }
            }
            Self::Retained(_) => self.visit(|id, draw, name, tree| {
                // Scan parsed trees only for projections that need counts.
                let (s, d, t, l, leaves) = if counts {
                    tree.count_events()
                } else {
                    Default::default()
                };
                let survivors = if extant { tree.num_extant() } else { 0 };
                append(
                    id,
                    draw,
                    name,
                    tree.num_nodes(),
                    survivors,
                    [s, d, t, l, leaves],
                );
            })?,
        }
        let mut table: Table = columns
            .into_iter()
            .map(|(index, values)| (SUMMARY[index], Column::Int(values)))
            .collect();
        if let Some((index, names)) = names {
            table.insert(index, ("family_name", Column::Text(names)));
        }
        Ok(table)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{bd::simulate_bd_tree, dtl::simulate_dtl_iter};
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn bulk_exports_leave_the_history_available() {
        let mut rng = StdRng::seed_from_u64(42);
        let sp = simulate_bd_tree(50, 1., 0.3, &mut rng).unwrap();
        let mut iter =
            simulate_dtl_iter(&sp, sp.root, 0.2, 0.3, 0.2, None, None, 1, true, &mut rng).unwrap();
        let tree = SharedTree::simulated(iter.next_history().unwrap().unwrap());
        let expected = tree.to_newick().unwrap();
        let mut fields = Source::Gene(&tree).select(None).unwrap();
        fields.push("name");
        Source::Gene(&tree).collect(&fields).unwrap();
        let forest = PyGeneForest::from_trees(tree.species().clone(), vec![tree.clone()], vec![]);
        for level in ["node", "family"] {
            let source = Source::forest(&forest, level).unwrap();
            let fields = source.select(None).unwrap();
            source.collect(&fields).unwrap();
        }
        assert_eq!(tree.with_history(|h| h.num_nodes()), Some(tree.num_nodes()));
        assert_eq!(tree.to_newick().unwrap(), expected);
    }
}
