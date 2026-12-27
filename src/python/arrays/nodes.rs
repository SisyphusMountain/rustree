use super::{Column, SharedTree, Table, Text};
use crate::bd::BDEvent;
use crate::dtl::DtlHistory;
use crate::node::view::Label;
use crate::{Event, FlatTree, RecTree, RustreeError};
use std::mem::take;
use std::ops::Range;

fn index(id: Option<usize>) -> i64 {
    id.map_or(-1, |id| id as i64)
}

pub(super) fn event_code(event: &Event) -> i8 {
    event.code() as i8
}

fn species_event(event: Option<BDEvent>) -> i8 {
    match event {
        Some(BDEvent::Speciation) => 0,
        Some(BDEvent::Leaf) => 3,
        Some(BDEvent::Extinction) => 5,
        None => -1,
    }
}

/// Histories finish nodes in time order, so write directly to their final
/// positions. Unselected columns have no allocation. IDs and labels are
/// already in row order and can be appended without initializing them twice.
#[derive(Default)]
pub(super) struct Nodes {
    node_id: Option<Vec<i64>>,
    parent: Vec<i64>,
    left_child: Vec<i64>,
    right_child: Vec<i64>,
    length: Vec<f64>,
    depth: Vec<f64>,
    event: Vec<i8>,
    species_node: Vec<i64>,
    recipient: Vec<i64>,
    family_id: Option<Vec<i64>>,
    draw_id: Option<Vec<i64>>,
    name: Option<Text>,
    family_name: Option<Text>,
    read_nodes: bool,
    annotations_only: bool,
}

impl Nodes {
    pub fn new(fields: &[&str], n: usize) -> Self {
        let ids = |field| fields.contains(&field).then(|| Vec::with_capacity(n));
        let mut nodes = Self {
            node_id: ids("node_id"),
            family_id: ids("family_id"),
            draw_id: ids("draw_id"),
            name: fields.contains(&"name").then(|| Text::new(n)),
            family_name: fields.contains(&"family_name").then(|| Text::new(n)),
            read_nodes: fields
                .iter()
                .any(|&f| !matches!(f, "node_id" | "family_id" | "draw_id" | "family_name")),
            annotations_only: !fields.iter().any(|&f| {
                matches!(
                    f,
                    "parent" | "left_child" | "right_child" | "length" | "name"
                )
            }),
            ..Self::default()
        };
        nodes.resize(fields, n);
        nodes
    }

    /// Once for an existing tree or forest. A stream grows the output as
    /// each draw determines its own size.
    pub fn resize(&mut self, fields: &[&str], n: usize) {
        for &field in fields {
            match field {
                "parent" => self.parent.resize(n, -1),
                "left_child" => self.left_child.resize(n, -1),
                "right_child" => self.right_child.resize(n, -1),
                "length" => self.length.resize(n, 0.),
                "depth" => self.depth.resize(n, 0.),
                "event" => self.event.resize(n, 0),
                "species_node" => self.species_node.resize(n, 0),
                "recipient" => self.recipient.resize(n, -1),
                // IDs and labels are appended in row order.
                _ => (),
            }
        }
    }

    pub fn family(&mut self, rows: Range<usize>, id: usize, draw: usize, name: Label<'_>) {
        if let Some(ids) = &mut self.family_id {
            ids.resize(rows.end, id as i64);
        }
        if let Some(ids) = &mut self.draw_id {
            ids.resize(rows.end, draw as i64);
        }
        if let Some(text) = &mut self.family_name {
            for _ in rows {
                text.push(&name);
            }
        }
    }

    fn ids(&mut self, n: usize) {
        if let Some(ids) = &mut self.node_id {
            ids.extend(0..n as i64);
        }
    }

    pub fn gene(&mut self, tree: &SharedTree, offset: usize) {
        if !self.read_nodes {
            self.ids(tree.num_nodes());
        } else if tree.with_history(|h| self.history(h, offset)).is_none() {
            self.flat(&tree.gene_tree, Some(tree), offset);
        }
    }

    pub fn flat(&mut self, tree: &FlatTree, rec: Option<&RecTree>, offset: usize) {
        self.ids(tree.nodes.len());
        if !self.read_nodes {
            return;
        }
        // A reconciled tree already has contiguous annotation columns. Read
        // each selected array directly, without loading every named node.
        if let Some(rec) = rec {
            let rows = offset..offset + tree.nodes.len();
            if let Some(out) = self.event.get_mut(rows.clone()) {
                for (slot, kind) in out.iter_mut().zip(&rec.event_mapping) {
                    *slot = event_code(kind);
                }
            }
            if let Some(out) = self.species_node.get_mut(rows.clone()) {
                for (slot, &sp) in out.iter_mut().zip(&rec.node_mapping) {
                    *slot = index(sp);
                }
            }
            if let Some(out) = self.recipient.get_mut(rows) {
                for (slot, &sp) in out.iter_mut().zip(&rec.transfer_recipient) {
                    *slot = index(sp);
                }
            }
            if self.annotations_only && self.depth.is_empty() {
                return;
            }
        }
        for (id, node) in tree.nodes.iter().enumerate() {
            let i = offset + id;
            if let Some(slot) = self.parent.get_mut(i) {
                *slot = index(node.parent);
            }
            if let Some(slot) = self.left_child.get_mut(i) {
                *slot = index(node.left_child);
            }
            if let Some(slot) = self.right_child.get_mut(i) {
                *slot = index(node.right_child);
            }
            if let Some(slot) = self.length.get_mut(i) {
                *slot = node.length;
            }
            if let Some(slot) = self.depth.get_mut(i) {
                *slot = node.depth.unwrap_or(f64::NAN);
            }
            if rec.is_none() {
                if let Some(slot) = self.event.get_mut(i) {
                    *slot = species_event(node.bd_event);
                }
            }
            if let Some(text) = &mut self.name {
                text.push(&Label::Stored(&node.name));
            }
        }
    }

    fn history(&mut self, history: &DtlHistory, offset: usize) {
        self.ids(history.num_nodes());
        if self.annotations_only {
            if !self.event.is_empty()
                && self.depth.is_empty()
                && self.species_node.is_empty()
                && self.recipient.is_empty()
            {
                history.write_event_codes(&mut self.event[offset..offset + history.num_nodes()]);
            } else {
                self.fill_history::<false, false>(history, offset);
            }
        } else if self.name.is_some() {
            self.fill_history::<true, true>(history, offset);
        } else {
            self.fill_history::<true, false>(history, offset);
        }
    }

    // Only labels need child species IDs in allocation order. All numeric
    // columns can be filled from the finished genes in chronological order.
    fn fill_history<const LINKS: bool, const NAMES: bool>(
        &mut self,
        history: &DtlHistory,
        offset: usize,
    ) {
        let species = history.species_tree();
        let (origin, start) = history.root_edge();
        if NAMES {
            if let Some(text) = &mut self.name {
                text.push(&Label::Simulated(&species.nodes[origin].name, 0));
            }
        }
        // The length column stores each edge's start until the edge ends.
        // Use the simulator's end time for depth to avoid rounding changes.
        if LINKS {
            if let Some(slot) = self.length.get_mut(offset) {
                *slot = start;
            }
        }
        let mut next = 1;
        history.visit_events(|event| {
            let i = offset + event.gene_id;
            if let Some(slot) = self.event.get_mut(i) {
                *slot = event_code(&event.kind);
            }
            if let Some(slot) = self.depth.get_mut(i) {
                *slot = event.time;
            }
            if let Some(slot) = self.species_node.get_mut(i) {
                *slot = event.species_id as i64;
            }
            if let Some(recipient) = event.recipient {
                if let Some(slot) = self.recipient.get_mut(i) {
                    *slot = recipient as i64;
                }
            }
            if !LINKS {
                return;
            }
            if let Some(slot) = self.length.get_mut(i) {
                *slot = event.time - *slot;
            }
            if matches!(event.kind, Event::Loss | Event::Leaf) {
                return;
            }
            if let Some(slot) = self.left_child.get_mut(i) {
                *slot = next as i64;
            }
            if let Some(slot) = self.right_child.get_mut(i) {
                *slot = (next + 1) as i64;
            }
            let rows = offset + next..offset + next + 2;
            if let Some(parents) = self.parent.get_mut(rows.clone()) {
                parents.fill(event.gene_id as i64);
            }
            if let Some(lengths) = self.length.get_mut(rows) {
                lengths.fill(event.time);
            }
            if NAMES {
                if let (Some(text), Some([a, b])) = (&mut self.name, event.children(species)) {
                    text.push(&Label::Simulated(&species.nodes[a].name, next));
                    text.push(&Label::Simulated(&species.nodes[b].name, next + 1));
                }
            }
            next += 2;
        });
        debug_assert!(!LINKS || next == history.num_nodes());
    }

    pub fn finish(mut self, fields: &[&'static str]) -> Result<Table, RustreeError> {
        fields
            .iter()
            .map(|&field| {
                let missing = || RustreeError::Validation(format!("missing column '{field}'"));
                let column = match field {
                    "family_id" => Column::Int(self.family_id.take().ok_or_else(missing)?),
                    "draw_id" => Column::Int(self.draw_id.take().ok_or_else(missing)?),
                    "node_id" => Column::Int(self.node_id.take().ok_or_else(missing)?),
                    "parent" => Column::Nullable(take(&mut self.parent)),
                    "left_child" => Column::Nullable(take(&mut self.left_child)),
                    "right_child" => Column::Nullable(take(&mut self.right_child)),
                    "length" => Column::Length(take(&mut self.length)),
                    "depth" => Column::Depth(take(&mut self.depth)),
                    "event" => Column::Event(take(&mut self.event)),
                    "species_node" => Column::Nullable(take(&mut self.species_node)),
                    "recipient" => Column::Nullable(take(&mut self.recipient)),
                    "name" => Column::Text(self.name.take().ok_or_else(missing)?),
                    "family_name" => Column::Text(self.family_name.take().ok_or_else(missing)?),
                    _ => return Err(missing()),
                };
                Ok((field, column))
            })
            .collect()
    }
}
