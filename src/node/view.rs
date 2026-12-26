//! Operations shared by a full tree and the temporary topology reconstructed
//! from a simulation log. Labels are formatted only when an output uses them.

use super::{Event, FlatTree, RecTree};
use crate::bd::BDEvent;

pub(crate) enum Label<'a> {
    Stored(&'a str),
    Simulated(&'a str, usize),
}

impl Label<'_> {
    #[inline]
    pub fn append(&self, out: &mut String) {
        match *self {
            Self::Stored(s) => out.push_str(s),
            Self::Simulated(prefix, id) => {
                out.push_str(prefix);
                out.push('_');
                out.push_str(itoa::Buffer::new().format(id));
            }
        }
    }

    #[inline]
    pub fn append_bytes(&self, out: &mut Vec<u8>) {
        match *self {
            Self::Stored(s) => out.extend_from_slice(s.as_bytes()),
            Self::Simulated(prefix, id) => {
                out.extend_from_slice(prefix.as_bytes());
                out.push(b'_');
                out.extend_from_slice(itoa::Buffer::new().format(id).as_bytes());
            }
        }
    }

    #[inline]
    pub fn into_string(self) -> String {
        match self {
            Self::Stored(s) => s.to_owned(),
            Self::Simulated(prefix, id) => {
                let mut buffer = itoa::Buffer::new();
                let suffix = buffer.format(id);
                let mut name = String::with_capacity(prefix.len() + 1 + suffix.len());
                name.push_str(prefix);
                name.push('_');
                name.push_str(suffix);
                name
            }
        }
    }
}

pub(crate) trait TreeView {
    fn len(&self) -> usize;
    fn root(&self) -> usize;
    fn children(&self, i: usize) -> (Option<usize>, Option<usize>);
    fn length(&self, i: usize) -> f64;
    fn label(&self, i: usize) -> Label<'_>;
    fn bd_event(&self, _i: usize) -> Option<BDEvent> {
        None
    }
}

pub(crate) trait GeneView {
    type Tree: TreeView;
    fn genes(&self) -> &Self::Tree;
    fn species(&self) -> &FlatTree;
    fn location(&self, i: usize) -> Option<usize>;
    fn event(&self, i: usize) -> &Event;
    fn recipient(&self, i: usize) -> Option<usize>;
}

impl TreeView for FlatTree {
    fn len(&self) -> usize {
        self.nodes.len()
    }
    fn root(&self) -> usize {
        self.root
    }
    fn children(&self, i: usize) -> (Option<usize>, Option<usize>) {
        let n = &self.nodes[i];
        (n.left_child, n.right_child)
    }
    fn length(&self, i: usize) -> f64 {
        self.nodes[i].length
    }
    fn label(&self, i: usize) -> Label<'_> {
        Label::Stored(&self.nodes[i].name)
    }
    fn bd_event(&self, i: usize) -> Option<BDEvent> {
        self.nodes[i].bd_event
    }
}

impl GeneView for RecTree {
    type Tree = FlatTree;
    fn genes(&self) -> &FlatTree {
        &self.gene_tree
    }
    fn species(&self) -> &FlatTree {
        &self.species_tree
    }
    fn location(&self, i: usize) -> Option<usize> {
        self.node_mapping[i]
    }
    fn event(&self, i: usize) -> &Event {
        &self.event_mapping[i]
    }
    fn recipient(&self, i: usize) -> Option<usize> {
        self.transfer_recipient[i]
    }
}
