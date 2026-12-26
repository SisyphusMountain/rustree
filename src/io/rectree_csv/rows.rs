//! Visit either stored nodes or the temporary simulation topology. A row
//! borrows labels and formats indices on the stack, so writing a file does
//! not require a set of columns or a String allocation for each link.

use super::{Event, File, RecTree, RecTreeColumns};
use crate::io::numbers::{fixed6, shortest};
use crate::node::view::{GeneView, Label, TreeView};
use std::io::{self, Write};

pub(crate) trait TableView: GeneView {
    fn parent(&self, id: usize) -> Option<usize>;
    fn depth(&self, id: usize) -> Option<f64>;
}

impl TableView for RecTree {
    fn parent(&self, id: usize) -> Option<usize> {
        self.gene_tree.nodes[id].parent
    }

    fn depth(&self, id: usize) -> Option<f64> {
        self.gene_tree.nodes[id].depth
    }
}

// Retain the indices until a particular output needs text. Python can
// then share a single immutable string for all uses of the same label.
#[derive(Clone, Copy)]
pub(crate) enum Cell<'a> {
    Gene(usize),
    Index(usize),
    Species(usize),
    Event(&'a Event),
    Empty,
}

impl Cell<'_> {
    #[inline]
    pub fn label<'a>(self, tree: &'a impl TableView, buffer: &'a mut itoa::Buffer) -> Label<'a> {
        match self {
            Self::Gene(i) => tree.genes().label(i),
            Self::Index(i) => Label::Stored(buffer.format(i)),
            Self::Species(i) => Label::Stored(&tree.species().nodes[i].name),
            Self::Event(event) => Label::Stored(event.as_str()),
            Self::Empty => Label::Stored(""),
        }
    }
}

pub(crate) struct Row<T> {
    pub id: usize,
    pub length: f64,
    pub depth: Option<f64>,
    // Text fields in header order. Length and depth follow the first six.
    pub text: [T; 11],
}

#[inline]
pub(crate) fn rows<'a>(
    tree: &'a impl TableView,
    filter: Option<&'a Event>,
) -> impl Iterator<Item = Row<Cell<'a>>> + 'a {
    use Cell::{Empty, Gene, Index, Species};
    let genes = tree.genes();
    (0..genes.len()).filter_map(move |id| {
        let event = tree.event(id);
        if filter.is_some_and(|wanted| wanted != event) {
            return None;
        }
        let (left, right) = genes.children(id);
        Some(Row {
            id,
            length: genes.length(id),
            depth: tree.depth(id),
            text: [
                Gene(id),
                tree.parent(id).map_or(Empty, Index),
                left.map_or(Empty, Index),
                left.map_or(Empty, Gene),
                right.map_or(Empty, Index),
                right.map_or(Empty, Gene),
                tree.location(id).map_or(Empty, Species),
                left.and_then(|i| tree.location(i)).map_or(Empty, Species),
                right.and_then(|i| tree.location(i)).map_or(Empty, Species),
                Cell::Event(event),
                tree.recipient(id).map_or(Empty, Species),
            ],
        })
    })
}

#[inline]
fn needs_quotes(bytes: &[u8]) -> bool {
    bytes
        .iter()
        .any(|b| matches!(b, b',' | b'"' | b'\r' | b'\n'))
}

// Ordinary names take the allocation-free path. Quoted labels can come
// from Newick, RecPhyloXML or a user's own reconciliation.
#[cold]
fn quote(out: &mut Vec<u8>, start: usize) {
    let field = out.split_off(start);
    out.push(b'"');
    for b in field {
        if b == b'"' {
            out.push(b'"');
        }
        out.push(b);
    }
    out.push(b'"');
}

impl<T: Copy> Row<T> {
    #[inline]
    fn append(
        &self,
        out: &mut Vec<u8>,
        check_quotes: bool,
        field: &impl Fn(&mut Vec<u8>, T) -> io::Result<()>,
    ) -> io::Result<()> {
        let text = |out: &mut Vec<u8>, value| {
            out.push(b',');
            let start = out.len();
            field(out, value)?;
            if check_quotes && needs_quotes(&out[start..]) {
                quote(out, start);
            }
            Ok::<_, io::Error>(())
        };
        out.extend_from_slice(itoa::Buffer::new().format(self.id).as_bytes());
        for &value in &self.text[..6] {
            text(out, value)?;
        }
        // CSV historically preserves the sign of a negative zero.
        if self.length.to_bits() == (-0.0_f64).to_bits() {
            out.extend_from_slice(b",-0.000000");
        } else {
            fixed6(out, b',', self.length)?;
        }
        out.push(b',');
        if let Some(depth) = self.depth {
            if let Some(printed) = shortest(&mut zmij::Buffer::new(), depth) {
                out.extend_from_slice(printed.as_bytes());
            } else {
                write!(out, "{depth}")?;
            }
        }
        for &value in &self.text[6..] {
            text(out, value)?;
        }
        out.push(b'\n');
        Ok(())
    }
}

const CHUNK: usize = 64 * 1024;

pub(super) fn write_rows<T: Copy>(
    writer: &mut impl Write,
    mut rows: impl Iterator<Item = Row<T>>,
    check_quotes: bool,
    field: impl Fn(&mut Vec<u8>, T) -> io::Result<()>,
) -> io::Result<()> {
    let mut bytes = Vec::with_capacity(CHUNK + 512);
    bytes.extend_from_slice(RecTreeColumns::csv_header().as_bytes());
    bytes.push(b'\n');
    rows.try_for_each(|row| {
        row.append(&mut bytes, check_quotes, &field)?;
        if bytes.len() >= CHUNK {
            writer.write_all(&bytes)?;
            bytes.clear();
        }
        Ok::<_, io::Error>(())
    })?;
    writer.write_all(&bytes)
}

fn write_table(tree: &impl TableView, writer: &mut impl Write) -> io::Result<()> {
    // Check source labels once, before duplicating them across columns.
    // Simulated names only add an underscore and digits to a species name.
    // For small families on large trees, just check the fields we write.
    let species = &tree.species().nodes;
    let genes = tree.genes();
    let check_quotes = species.len() > genes.len()
        || species.iter().any(|s| needs_quotes(s.name.as_bytes()))
        || (0..genes.len()).any(|i| match genes.label(i) {
            Label::Stored(s) => needs_quotes(s.as_bytes()),
            Label::Simulated(..) => false,
        });
    write_rows(writer, rows(tree, None), check_quotes, |out, cell| {
        cell.label(tree, &mut itoa::Buffer::new()).append_bytes(out);
        Ok(())
    })
}

pub(crate) fn save_table(tree: &impl TableView, path: &str) -> io::Result<()> {
    write_table(tree, &mut File::create(path)?)
}

pub(super) fn table_string(tree: &impl TableView) -> String {
    let mut bytes = Vec::with_capacity(tree.genes().len() * 100 + 200);
    write_table(tree, &mut bytes).expect("writing to a Vec cannot fail");
    String::from_utf8(bytes).expect("CSV fields are UTF-8")
}
