#![allow(clippy::type_complexity)]
//! R ↔ Rust conversion helpers for tree and event data structures.

use extendr_api::prelude::*;
use std::str::FromStr;

use crate::bd::{BDEvent, TreeEvent};
use crate::dtl::{DTLEvent, DtlHistory};
use crate::node::view::{Label, TreeView};
use crate::node::{Event, FlatNode, FlatTree};
use std::borrow::Cow;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum ApeOrder {
    Cladewise,
    Postorder,
}

impl ApeOrder {
    fn parse(order: &str) -> Result<Self> {
        match order {
            "cladewise" => Ok(Self::Cladewise),
            "postorder" | "pruningwise" => Ok(Self::Postorder),
            other => Err(Error::Other(format!(
                "Unsupported ape edge order '{}'. Expected 'cladewise' or 'postorder'.",
                other
            ))),
        }
    }

    fn as_str(self) -> &'static str {
        match self {
            Self::Cladewise => "cladewise",
            Self::Postorder => "postorder",
        }
    }
}

pub(crate) fn flattree_to_ape_phylo(
    tree: &FlatTree,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    to_ape_phylo(
        tree,
        order,
        use_node_labels,
        include_root_edge,
        |idx, expected| {
            let node = &tree.nodes[idx];
            if node.parent != expected {
                return Err(Error::Other(format!(
                "parent and child links are inconsistent at node {} ('{}'): parent={:?}, child-derived parent={:?}",
                idx, node.name, node.parent, expected
            )));
            }
            Ok(())
        },
    )
}

pub(crate) fn history_to_ape_phylo(
    history: &DtlHistory,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj> {
    // The compact topology only stores children. Derive parents in preorder.
    to_ape_phylo(
        &history.gene_topology(),
        order,
        use_node_labels,
        include_root_edge,
        |_, _| Ok(()),
    )
}

fn to_ape_phylo(
    tree: &impl TreeView,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
    check_parent: impl Fn(usize, Option<usize>) -> Result<()>,
) -> Result<Robj> {
    let order = ApeOrder::parse(order)?;
    let n = tree.len();
    if n == 0 {
        return Err(Error::Other(
            "tree must contain at least one node".to_string(),
        ));
    }
    if tree.root() >= n {
        return Err(Error::Other(format!(
            "tree root index {} is outside the valid node range 0..{}",
            tree.root(),
            n - 1
        )));
    }
    if n > i32::MAX as usize {
        return Err(Error::Other(format!(
            "ape phylo objects use 32-bit R integer node IDs; tree has {} nodes",
            n
        )));
    }

    // In a binary tree the first ceil(n/2) ape IDs are tips. Assign IDs
    // and record parents in one traversal. A zero ID marks an unseen node.
    let tips = n.div_ceil(2);
    let mut ids = vec![0_i32; n];
    let mut tip_nodes = Vec::with_capacity(tips);
    let mut internal_nodes = Vec::with_capacity(n - tips);
    let mut parents = vec![0_i32; n];
    let mut edge_order = Vec::with_capacity(n - 1);
    let mut stack = vec![(tree.root(), None)];
    while let Some((idx, parent)) = stack.pop() {
        if idx >= n {
            return Err(Error::Other(format!(
                "tree contains child index {} outside the valid node range 0..{}",
                idx,
                n - 1
            )));
        }
        if ids[idx] != 0 {
            return Err(Error::Other(
                "tree contains a cycle or a node with multiple parents".to_string(),
            ));
        }
        check_parent(idx, parent)?;
        if let Some(p) = parent {
            parents[idx] = ids[p];
            if order == ApeOrder::Cladewise {
                edge_order.push(idx);
            }
        }
        match tree.children(idx) {
            (None, None) => {
                tip_nodes.push(idx);
                ids[idx] = tip_nodes.len() as i32;
            }
            (Some(left), Some(right)) => {
                internal_nodes.push(idx);
                ids[idx] = (tips + internal_nodes.len()) as i32;
                stack.push((right, Some(idx)));
                stack.push((left, Some(idx)));
            }
            _ => {
                return Err(Error::Other(format!(
                    "ape conversion expects binary or leaf nodes; node {} ('{}') has exactly one child",
                    idx, tree.label(idx).into_string()
                )));
            }
        }
    }
    if tip_nodes.len() + internal_nodes.len() != n {
        return Err(Error::Other(
            "tree contains nodes that are not reachable from the root".to_string(),
        ));
    }
    if order == ApeOrder::Postorder {
        for &idx in internal_nodes.iter().rev() {
            let (left, right) = tree.children(idx);
            edge_order.extend([left, right].into_iter().flatten());
        }
    }

    let edge = Robj::from(RMatrix::<i32>::new_matrix(n - 1, 2, |row, col| {
        let idx = edge_order[row];
        if col == 0 {
            parents[idx]
        } else {
            ids[idx]
        }
    }));
    let edge_lengths = edge_order
        .iter()
        .map(|&idx| tree.length(idx))
        .collect_robj();
    let labels = |indices: &[usize]| {
        Strings::from_values(indices.iter().map(|&idx| match tree.label(idx) {
            Label::Stored(name) => Cow::Borrowed(name),
            generated => Cow::Owned(generated.into_string()),
        }))
    };

    let mut names = vec!["edge", "edge.length", "tip.label", "Nnode"];
    let mut values = vec![
        edge,
        edge_lengths,
        Robj::from(labels(&tip_nodes)),
        Robj::from(internal_nodes.len() as i32),
    ];
    if use_node_labels
        && internal_nodes
            .iter()
            .any(|&i| !matches!(tree.label(i), Label::Stored("")))
    {
        names.push("node.label");
        values.push(Robj::from(labels(&internal_nodes)));
    }
    let root_length = tree.length(tree.root());
    if include_root_edge && root_length.is_finite() {
        names.push("root.edge");
        values.push(Robj::from(root_length));
    }

    let phylo = List::from_names_and_values(names, values)?;
    let phylo = Robj::from(phylo).set_class(["phylo"])?;
    phylo.set_attrib(Symbol::from_string("order"), order.as_str())
}

pub(crate) fn flattrees_to_ape_multiphylo<'a, I>(
    trees: I,
    order: &str,
    use_node_labels: bool,
    include_root_edge: bool,
) -> Result<Robj>
where
    I: IntoIterator<Item = &'a FlatTree>,
{
    let phylo_values: Vec<Robj> = trees
        .into_iter()
        .map(|tree| flattree_to_ape_phylo(tree, order, use_node_labels, include_root_edge))
        .collect::<Result<Vec<_>>>()?;

    Robj::from(List::from_values(phylo_values)).set_class(["multiPhylo"])
}

// ============================================================================
// FlatTree ↔ R list
// ============================================================================

fn r_index(id: Option<usize>) -> Rint {
    id.map_or_else(Rint::na, |i| Rint::from(i as i32))
}

// Exact-size iterators let extendr fill the R vectors directly. The same
// columns occur in both a species tree and a reconciled gene tree.
struct NodeColumns {
    names: Robj,
    parents: Robj,
    left: Robj,
    right: Robj,
    lengths: Robj,
    depths: Robj,
}

impl NodeColumns {
    fn new(tree: &FlatTree) -> Self {
        let nodes = &tree.nodes;
        Self {
            names: nodes.iter().map(|n| n.name.as_str()).collect_robj(),
            parents: nodes.iter().map(|n| r_index(n.parent)).collect_robj(),
            left: nodes.iter().map(|n| r_index(n.left_child)).collect_robj(),
            right: nodes.iter().map(|n| r_index(n.right_child)).collect_robj(),
            lengths: nodes.iter().map(|n| n.length).collect_robj(),
            depths: nodes
                .iter()
                .map(|n| n.depth.map_or_else(Rfloat::na, Rfloat::from))
                .collect_robj(),
        }
    }
}

pub(crate) fn flattree_to_rlist(tree: &FlatTree) -> List {
    let columns = NodeColumns::new(tree);
    let bd_events = tree
        .nodes
        .iter()
        .map(|n| n.bd_event.map_or_else(<&str>::na, |e| e.as_str()))
        .collect_robj();
    list!(
        name = columns.names,
        parent = columns.parents,
        left_child = columns.left,
        right_child = columns.right,
        length = columns.lengths,
        depth = columns.depths,
        root = tree.root as i32,
        bd_event = bd_events
    )
}

fn derive_missing_depth(idx: usize, nodes: &mut [FlatNode], visiting: &mut [bool]) -> Result<f64> {
    if idx >= nodes.len() {
        return Err(Error::Other(format!(
            "node index {} is outside the valid node range 0..{}",
            idx,
            nodes.len().saturating_sub(1)
        )));
    }
    if let Some(depth) = nodes[idx].depth {
        return Ok(depth);
    }
    if visiting[idx] {
        return Err(Error::Other(
            "tree parent links contain a cycle while deriving node depths".to_string(),
        ));
    }

    visiting[idx] = true;
    let parent = nodes[idx].parent;
    let length = nodes[idx].length;
    let depth = match parent {
        Some(parent) => derive_missing_depth(parent, nodes, visiting)? + length,
        None => 0.0,
    };
    nodes[idx].depth = Some(depth);
    visiting[idx] = false;

    Ok(depth)
}

pub(crate) fn rlist_to_flattree(list: &List) -> Result<FlatTree> {
    let mut names: Vec<String> = list
        .dollar("name")?
        .as_str_vector()
        .ok_or("Failed to get name column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let parents: Vec<i32> = list
        .dollar("parent")?
        .as_integer_vector()
        .ok_or("Failed to get parent column")?;
    let left_children: Vec<i32> = list
        .dollar("left_child")?
        .as_integer_vector()
        .ok_or("Failed to get left_child column")?;
    let right_children: Vec<i32> = list
        .dollar("right_child")?
        .as_integer_vector()
        .ok_or("Failed to get right_child column")?;
    let lengths: Vec<f64> = list
        .dollar("length")?
        .as_real_vector()
        .ok_or("Failed to get length column")?;
    let depths: Option<Vec<f64>> = match list.dollar("depth") {
        Ok(depths) if depths.is_null() => None,
        Ok(depths) => Some(
            depths
                .as_real_vector()
                .ok_or("Failed to get depth column")?,
        ),
        Err(_) => None,
    };
    let root: i32 = list
        .dollar("root")?
        .as_integer()
        .ok_or("Failed to get root")?;

    // Try to get bd_event (optional, for backward compatibility)
    // Use Rstr to properly handle NA values
    let bd_events_robj = list.dollar("bd_event").ok();

    let mut nodes: Vec<FlatNode> = (0..names.len())
        .map(|i| {
            let bd_event = bd_events_robj.as_ref().and_then(|robj| {
                // Get the i-th element as Rstr to check for NA
                if let Some(str_iter) = robj.as_str_iter() {
                    let strs: Vec<&str> = str_iter.collect();
                    if i < strs.len() {
                        let s = strs[i];
                        // Check if it's NA (empty or "NA" string indicates NA from R)
                        if s.is_empty() || s == "NA" {
                            return None;
                        }
                        return BDEvent::from_str(s).ok();
                    }
                }
                None
            });
            FlatNode {
                name: std::mem::take(&mut names[i]),
                parent: if parents[i].is_na() {
                    None
                } else {
                    Some(parents[i] as usize)
                },
                left_child: if left_children[i].is_na() {
                    None
                } else {
                    Some(left_children[i] as usize)
                },
                right_child: if right_children[i].is_na() {
                    None
                } else {
                    Some(right_children[i] as usize)
                },
                length: lengths[i],
                depth: depths
                    .as_ref()
                    .and_then(|values| values.get(i))
                    .and_then(|depth| if depth.is_na() { None } else { Some(*depth) }),
                bd_event,
            }
        })
        .collect();

    if nodes.iter().any(|node| node.depth.is_none()) {
        let mut visiting = vec![false; nodes.len()];
        for idx in 0..nodes.len() {
            derive_missing_depth(idx, &mut nodes, &mut visiting)?;
        }
    }

    Ok(FlatTree {
        nodes,
        root: root as usize,
    })
}

// ============================================================================
// BD events ↔ R list
// ============================================================================

pub(crate) fn bd_events_to_rlist(events: &[TreeEvent]) -> List {
    let times = events.iter().map(|e| e.time).collect_robj();
    let node_ids = events.iter().map(|e| e.node_id as i32).collect_robj();
    let event_types = events.iter().map(|e| e.event_type.as_str()).collect_robj();
    let child1s = events.iter().map(|e| r_index(e.child1)).collect_robj();
    let child2s = events.iter().map(|e| r_index(e.child2)).collect_robj();

    list!(
        time = times,
        node_id = node_ids,
        event_type = event_types,
        child1 = child1s,
        child2 = child2s
    )
}

pub(crate) fn rlist_to_bd_events(list: &List) -> Result<Vec<TreeEvent>> {
    let times: Vec<f64> = list
        .dollar("time")?
        .as_real_vector()
        .ok_or("Failed to get time column")?;
    let node_ids: Vec<i32> = list
        .dollar("node_id")?
        .as_integer_vector()
        .ok_or("Failed to get node_id column")?;
    let event_types: Vec<String> = list
        .dollar("event_type")?
        .as_str_vector()
        .ok_or("Failed to get event_type column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let child1s: Vec<i32> = list
        .dollar("child1")?
        .as_integer_vector()
        .ok_or("Failed to get child1 column")?;
    let child2s: Vec<i32> = list
        .dollar("child2")?
        .as_integer_vector()
        .ok_or("Failed to get child2 column")?;

    let events: Vec<TreeEvent> = (0..times.len())
        .map(|i| {
            let event_type =
                BDEvent::from_str(&event_types[i]).map_err(|e| format!("At index {}: {}", i, e))?;
            Ok(TreeEvent {
                time: times[i],
                node_id: node_ids[i] as usize,
                event_type,
                child1: if child1s[i].is_na() {
                    None
                } else {
                    Some(child1s[i] as usize)
                },
                child2: if child2s[i].is_na() {
                    None
                } else {
                    Some(child2s[i] as usize)
                },
            })
        })
        .collect::<std::result::Result<Vec<TreeEvent>, String>>()
        .map_err(extendr_api::Error::Other)?;

    Ok(events)
}

// ============================================================================
// RecTree (gene tree + reconciliation) ↔ R list
// ============================================================================

pub(crate) fn rectree_to_rlist(
    species_tree: &FlatTree,
    gene_tree: &FlatTree,
    node_mapping: &[Option<usize>],
    event_mapping: &[Event],
) -> Result<List> {
    rectree_to_rlist_with_species(
        species_tree,
        gene_tree,
        node_mapping,
        event_mapping,
        flattree_to_rlist(species_tree),
    )
}

pub(crate) fn rectree_to_rlist_with_species(
    species_tree: &FlatTree,
    gene_tree: &FlatTree,
    node_mapping: &[Option<usize>],
    event_mapping: &[Event],
    species_tree_list: List,
) -> Result<List> {
    // Validate all node_mapping indices before using them
    for (gene_idx, opt_idx) in node_mapping.iter().enumerate() {
        if let Some(idx) = opt_idx {
            if *idx >= species_tree.nodes.len() {
                return Err(Error::Other(format!(
                    "Invalid species node index {} in node_mapping at gene node {}. Species tree has {} nodes.",
                    idx, gene_idx, species_tree.nodes.len()
                )));
            }
        }
    }

    let columns = NodeColumns::new(gene_tree);
    let species_nodes = node_mapping
        .iter()
        .map(|idx| idx.map_or("NA", |i| species_tree.nodes[i].name.as_str()))
        .collect_robj();
    let events = event_mapping.iter().map(Event::as_str).collect_robj();

    Ok(list!(
        name = columns.names,
        parent = columns.parents,
        left_child = columns.left,
        right_child = columns.right,
        length = columns.lengths,
        depth = columns.depths,
        species_node = species_nodes,
        event = events,
        root = gene_tree.root as i32,
        species_tree = species_tree_list
    ))
}

pub(crate) fn rlist_to_genetree(
    list: &List,
) -> Result<(FlatTree, FlatTree, Vec<Option<usize>>, Vec<Event>)> {
    // Get gene tree data
    let mut names: Vec<String> = list
        .dollar("name")?
        .as_str_vector()
        .ok_or("Failed to get name column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let parents: Vec<i32> = list
        .dollar("parent")?
        .as_integer_vector()
        .ok_or("Failed to get parent column")?;
    let left_children: Vec<i32> = list
        .dollar("left_child")?
        .as_integer_vector()
        .ok_or("Failed to get left_child column")?;
    let right_children: Vec<i32> = list
        .dollar("right_child")?
        .as_integer_vector()
        .ok_or("Failed to get right_child column")?;
    let lengths: Vec<f64> = list
        .dollar("length")?
        .as_real_vector()
        .ok_or("Failed to get length column")?;
    let depths: Vec<f64> = list
        .dollar("depth")?
        .as_real_vector()
        .ok_or("Failed to get depth column")?;
    let species_node_names: Vec<String> = list
        .dollar("species_node")?
        .as_str_vector()
        .ok_or("Failed to get species_node column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let event_strs: Vec<String> = list
        .dollar("event")?
        .as_str_vector()
        .ok_or("Failed to get event column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let root: i32 = list
        .dollar("root")?
        .as_integer()
        .ok_or("Failed to get root")?;

    // Get species tree
    let species_tree_list: List = list
        .dollar("species_tree")?
        .try_into()
        .map_err(|_| "Failed to get species_tree")?;
    let species_tree = rlist_to_flattree(&species_tree_list)?;

    // Build gene tree
    let gene_nodes: Vec<FlatNode> = (0..names.len())
        .map(|i| FlatNode {
            name: std::mem::take(&mut names[i]),
            parent: if parents[i].is_na() {
                None
            } else {
                Some(parents[i] as usize)
            },
            left_child: if left_children[i].is_na() {
                None
            } else {
                Some(left_children[i] as usize)
            },
            right_child: if right_children[i].is_na() {
                None
            } else {
                Some(right_children[i] as usize)
            },
            length: lengths[i],
            depth: if depths[i].is_na() {
                None
            } else {
                Some(depths[i])
            },
            bd_event: None,
        })
        .collect();

    let gene_tree = FlatTree {
        nodes: gene_nodes,
        root: root as usize,
    };

    // Build node mapping (find species node index by name)
    let node_mapping: Vec<Option<usize>> = species_node_names
        .iter()
        .enumerate()
        .map(|(i, name)| {
            if name == "NA" || name.is_empty() {
                Ok(None)
            } else {
                species_tree
                    .nodes
                    .iter()
                    .position(|n| &n.name == name)
                    .map(Some)
                    .ok_or_else(|| {
                        format!(
                        "Species node name '{}' (at gene node index {}) not found in species tree",
                        name, i
                    )
                    })
            }
        })
        .collect::<std::result::Result<Vec<Option<usize>>, String>>()
        .map_err(extendr_api::Error::Other)?;

    // Build event mapping
    let event_mapping: Vec<Event> = event_strs.iter()
        .enumerate()
        .map(|(i, s)| match s.as_str() {
            "Speciation" => Ok(Event::Speciation),
            "Duplication" => Ok(Event::Duplication),
            "Transfer" => Ok(Event::Transfer),
            "Loss" => Ok(Event::Loss),
            "Leaf" => Ok(Event::Leaf),
            unknown => Err(format!(
                "Unknown reconciliation event type '{}' at index {}. Expected one of: Speciation, Duplication, Transfer, Loss, Leaf",
                unknown, i
            )),
        })
        .collect::<std::result::Result<Vec<Event>, String>>()
        .map_err(extendr_api::Error::Other)?;

    Ok((gene_tree, species_tree, node_mapping, event_mapping))
}

// ============================================================================
// DTL events ↔ R list
// ============================================================================

/// Serialize a Vec<DTLEvent> to an R list (data-frame-like columns).
pub(crate) fn dtl_events_to_rlist(events: &[DTLEvent], species_tree: &FlatTree) -> List {
    let n = events.len();
    let mut event_types: Vec<&str> = Vec::with_capacity(n);
    let mut times: Vec<f64> = Vec::with_capacity(n);
    let mut gene_ids: Vec<i32> = Vec::with_capacity(n);
    let mut species = Vec::with_capacity(n);
    for event in events {
        let (kind, time, gene_id, species_id) = match *event {
            DTLEvent::Speciation {
                time,
                gene_id,
                species_id,
                ..
            } => ("Speciation", time, gene_id, species_id),
            DTLEvent::Duplication {
                time,
                gene_id,
                species_id,
                ..
            } => ("Duplication", time, gene_id, species_id),
            DTLEvent::Transfer {
                time,
                gene_id,
                species_id,
                ..
            } => ("Transfer", time, gene_id, species_id),
            DTLEvent::Loss {
                time,
                gene_id,
                species_id,
            } => ("Loss", time, gene_id, species_id),
            DTLEvent::Leaf {
                time,
                gene_id,
                species_id,
            } => ("Leaf", time, gene_id, species_id),
        };
        event_types.push(kind);
        times.push(time);
        gene_ids.push(gene_id as i32);
        species.push(species_id);
    }

    // Converting an Rstr per cell protects each scalar separately, then
    // converts it back to text. Fill each character vector once. R's NA
    // string is distinct from a species whose literal name is "NA".
    let name = |idx: usize| match species_tree.nodes.get(idx) {
        Some(node) => Cow::Borrowed(node.name.as_str()),
        None => Cow::Owned(format!("node_{idx}")),
    };
    let species_names = Strings::from_values(species.into_iter().map(name));
    let from_species = Strings::from_values(events.iter().map(|event| match *event {
        DTLEvent::Transfer { from_species, .. } => name(from_species),
        _ => Cow::Borrowed(<&str>::na()),
    }));
    let to_species = Strings::from_values(events.iter().map(|event| match *event {
        DTLEvent::Transfer { to_species, .. } => name(to_species),
        _ => Cow::Borrowed(<&str>::na()),
    }));

    list!(
        event_type = event_types,
        time = times,
        gene_id = gene_ids,
        species = species_names,
        from_species = from_species,
        to_species = to_species
    )
}

/// Deserialize an R DTL events list back to Vec<DTLEvent>.
pub(crate) fn rlist_to_dtl_events(
    events_list: &List,
    species_tree: &FlatTree,
) -> Result<Vec<DTLEvent>> {
    let event_types: Vec<String> = events_list
        .dollar("event_type")?
        .as_str_vector()
        .ok_or("Failed to get event_type column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let times: Vec<f64> = events_list
        .dollar("time")?
        .as_real_vector()
        .ok_or("Failed to get time column")?;
    let gene_ids: Vec<i32> = events_list
        .dollar("gene_id")?
        .as_integer_vector()
        .ok_or("Failed to get gene_id column")?;
    let species_names: Vec<String> = events_list
        .dollar("species")?
        .as_str_vector()
        .ok_or("Failed to get species column")?
        .iter()
        .map(|s| s.to_string())
        .collect();

    // from_species and to_species may contain NAs
    let from_species_robj = events_list.dollar("from_species")?;
    let to_species_robj = events_list.dollar("to_species")?;
    let from_species_strs: Vec<String> = from_species_robj
        .as_str_vector()
        .ok_or("Failed to get from_species column")?
        .iter()
        .map(|s| s.to_string())
        .collect();
    let to_species_strs: Vec<String> = to_species_robj
        .as_str_vector()
        .ok_or("Failed to get to_species column")?
        .iter()
        .map(|s| s.to_string())
        .collect();

    // Build name→index map
    let name_to_idx: std::collections::HashMap<&str, usize> = species_tree
        .nodes
        .iter()
        .enumerate()
        .map(|(i, n)| (n.name.as_str(), i))
        .collect();

    let resolve = |name: &str| -> Result<usize> {
        name_to_idx
            .get(name)
            .copied()
            .ok_or_else(|| Error::Other(format!("Species '{}' not found in tree", name)))
    };

    let n = event_types.len();
    let mut dtl_events = Vec::with_capacity(n);

    for i in 0..n {
        let sp_idx = resolve(&species_names[i])?;
        let event = match event_types[i].as_str() {
            "Speciation" => DTLEvent::Speciation {
                time: times[i],
                gene_id: gene_ids[i] as usize,
                species_id: sp_idx,
                left_child: 0,
                right_child: 0,
            },
            "Duplication" => DTLEvent::Duplication {
                time: times[i],
                gene_id: gene_ids[i] as usize,
                species_id: sp_idx,
                child1: 0,
                child2: 0,
            },
            "Transfer" => {
                let from_idx = resolve(&from_species_strs[i])?;
                let to_idx = resolve(&to_species_strs[i])?;
                DTLEvent::Transfer {
                    time: times[i],
                    gene_id: gene_ids[i] as usize,
                    species_id: sp_idx,
                    from_species: from_idx,
                    to_species: to_idx,
                    donor_child: 0,
                    recipient_child: 0,
                    vertical_recipient_parent: None,
                }
            }
            "Loss" => DTLEvent::Loss {
                time: times[i],
                gene_id: gene_ids[i] as usize,
                species_id: sp_idx,
            },
            "Leaf" => DTLEvent::Leaf {
                time: times[i],
                gene_id: gene_ids[i] as usize,
                species_id: sp_idx,
            },
            other => return Err(Error::Other(format!("Unknown event type: {}", other))),
        };
        dtl_events.push(event);
    }

    Ok(dtl_events)
}
