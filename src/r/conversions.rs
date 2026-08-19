#![allow(clippy::type_complexity)]
//! R ↔ Rust conversion helpers for tree and event data structures.

use extendr_api::prelude::*;
use std::str::FromStr;

use crate::bd::{BDEvent, TreeEvent};
use crate::dtl::DTLEvent;
use crate::node::{Event, FlatNode, FlatTree};

mod ape;
mod schema;
pub(crate) use ape::{flattree_to_ape_phylo, flattrees_to_ape_multiphylo};
use schema::{
    check_index, RBdEventColumns, RDtlEventColumns, RFlatTreeColumns, RReconciliationColumns,
};

// ============================================================================
// FlatTree ↔ R list
// ============================================================================

pub(crate) fn flattree_to_rlist(tree: &FlatTree) -> List {
    let names: Vec<String> = tree.nodes.iter().map(|n| n.name.clone()).collect();
    let parents: Vec<Rint> = tree
        .nodes
        .iter()
        .map(|n| n.parent.map(|p| Rint::from(p as i32)).unwrap_or(Rint::na()))
        .collect();
    let left_children: Vec<Rint> = tree
        .nodes
        .iter()
        .map(|n| {
            n.left_child
                .map(|c| Rint::from(c as i32))
                .unwrap_or(Rint::na())
        })
        .collect();
    let right_children: Vec<Rint> = tree
        .nodes
        .iter()
        .map(|n| {
            n.right_child
                .map(|c| Rint::from(c as i32))
                .unwrap_or(Rint::na())
        })
        .collect();
    let lengths: Vec<f64> = tree.nodes.iter().map(|n| n.length).collect();
    let depths: Vec<Rfloat> = tree
        .nodes
        .iter()
        .map(|n| n.depth.map(Rfloat::from).unwrap_or(Rfloat::na()))
        .collect();
    // bd_event: convert Option<BDEvent> to Rstr for proper NA handling in R
    let bd_events: Vec<Rstr> = tree
        .nodes
        .iter()
        .map(|n| match n.bd_event {
            Some(e) => Rstr::from(e.as_str()),
            None => Rstr::na(),
        })
        .collect();

    list!(
        name = names,
        parent = parents,
        left_child = left_children,
        right_child = right_children,
        length = lengths,
        depth = depths,
        root = tree.root as i32,
        bd_event = bd_events
    )
}

/// Fill in `nodes[idx].depth` (and every missing ancestor depth) from branch
/// lengths.
///
/// Walks up the parent chain with an explicit stack rather than recursing, so
/// a pathologically deep or degenerate (caterpillar) tree from R cannot blow
/// the native stack. `visiting` marks the nodes currently on the stack and is
/// how a cycle in the parent links is detected.
fn derive_missing_depth(idx: usize, nodes: &mut [FlatNode], visiting: &mut [bool]) -> Result<f64> {
    // Nodes on the path from `idx` up to the nearest ancestor whose depth is
    // already known; their depths are filled in on the way back down.
    let mut chain: Vec<usize> = Vec::new();
    let mut cur = idx;

    // Helper to unwind `visiting` before bailing out.
    macro_rules! bail {
        ($err:expr) => {{
            for &node_idx in &chain {
                visiting[node_idx] = false;
            }
            return Err($err);
        }};
    }

    let mut depth = loop {
        if cur >= nodes.len() {
            bail!(Error::Other(format!(
                "node index {} is outside the valid node range 0..{}",
                cur,
                nodes.len().saturating_sub(1)
            )));
        }
        if let Some(depth) = nodes[cur].depth {
            break depth;
        }
        if visiting[cur] {
            bail!(Error::Other(
                "tree parent links contain a cycle while deriving node depths".to_string(),
            ));
        }

        visiting[cur] = true;
        chain.push(cur);

        match nodes[cur].parent {
            Some(parent) => cur = parent,
            None => {
                // A node without a parent is the top of the tree: depth 0.
                nodes[cur].depth = Some(0.0);
                visiting[cur] = false;
                chain.pop();
                break 0.0;
            }
        }
    };

    while let Some(node_idx) = chain.pop() {
        depth += nodes[node_idx].length;
        nodes[node_idx].depth = Some(depth);
        visiting[node_idx] = false;
    }

    Ok(nodes[idx].depth.unwrap_or(depth))
}

pub(crate) fn rlist_to_flattree(list: &List) -> Result<FlatTree> {
    let columns = RFlatTreeColumns::from_list(list)?;
    let node_count = columns.len();
    let mut nodes: Vec<FlatNode> = (0..node_count)
        .map(|i| -> Result<FlatNode> {
            Ok(FlatNode {
                name: columns.names[i].clone(),
                parent: check_index("parent", columns.parents[i], i, node_count)?,
                left_child: check_index("left_child", columns.left_children[i], i, node_count)?,
                right_child: check_index("right_child", columns.right_children[i], i, node_count)?,
                length: columns.lengths[i],
                depth: columns
                    .depths
                    .as_ref()
                    .and_then(|values| values.get(i))
                    .and_then(|depth| if depth.is_na() { None } else { Some(*depth) }),
                bd_event: columns.bd_events[i],
            })
        })
        .collect::<Result<Vec<_>>>()?;

    if nodes.iter().any(|node| node.depth.is_none()) {
        let mut visiting = vec![false; nodes.len()];
        for idx in 0..nodes.len() {
            derive_missing_depth(idx, &mut nodes, &mut visiting)?;
        }
    }

    FlatTree::try_new(nodes, columns.root).map_err(|error| Error::Other(error.to_string()))
}

// ============================================================================
// BD events ↔ R list
// ============================================================================

pub(crate) fn bd_events_to_rlist(events: &[TreeEvent]) -> List {
    let times: Vec<f64> = events.iter().map(|e| e.time).collect();
    let node_ids: Vec<i32> = events.iter().map(|e| e.node_id as i32).collect();
    let event_types: Vec<String> = events
        .iter()
        .map(|e| e.event_type.as_str().to_string())
        .collect();
    let child1s: Vec<Rint> = events
        .iter()
        .map(|e| e.child1.map(|c| Rint::from(c as i32)).unwrap_or(Rint::na()))
        .collect();
    let child2s: Vec<Rint> = events
        .iter()
        .map(|e| e.child2.map(|c| Rint::from(c as i32)).unwrap_or(Rint::na()))
        .collect();

    list!(
        time = times,
        node_id = node_ids,
        event_type = event_types,
        child1 = child1s,
        child2 = child2s
    )
}

pub(crate) fn rlist_to_bd_events(list: &List) -> Result<Vec<TreeEvent>> {
    let columns = RBdEventColumns::from_list(list)?;
    let events: Vec<TreeEvent> = (0..columns.times.len())
        .map(|i| {
            let event_type = BDEvent::from_str(&columns.event_names[i])
                .map_err(|e| format!("At index {}: {}", i, e))?;
            Ok(TreeEvent {
                time: columns.times[i],
                node_id: columns.node_ids[i] as usize,
                event_type,
                child1: if columns.child1[i].is_na() {
                    None
                } else {
                    Some(columns.child1[i] as usize)
                },
                child2: if columns.child2[i].is_na() {
                    None
                } else {
                    Some(columns.child2[i] as usize)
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
    let names: Vec<String> = gene_tree.nodes.iter().map(|n| n.name.clone()).collect();
    let parents: Vec<Rint> = gene_tree
        .nodes
        .iter()
        .map(|n| n.parent.map(|p| Rint::from(p as i32)).unwrap_or(Rint::na()))
        .collect();
    let left_children: Vec<Rint> = gene_tree
        .nodes
        .iter()
        .map(|n| {
            n.left_child
                .map(|c| Rint::from(c as i32))
                .unwrap_or(Rint::na())
        })
        .collect();
    let right_children: Vec<Rint> = gene_tree
        .nodes
        .iter()
        .map(|n| {
            n.right_child
                .map(|c| Rint::from(c as i32))
                .unwrap_or(Rint::na())
        })
        .collect();
    let lengths: Vec<f64> = gene_tree.nodes.iter().map(|n| n.length).collect();
    let depths: Vec<Rfloat> = gene_tree
        .nodes
        .iter()
        .map(|n| n.depth.map(Rfloat::from).unwrap_or(Rfloat::na()))
        .collect();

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

    let species_nodes: Vec<String> = node_mapping
        .iter()
        .map(|opt_idx| match opt_idx {
            Some(idx) => species_tree.nodes[*idx].name.clone(),
            None => "NA".to_string(),
        })
        .collect();

    let events: Vec<String> = event_mapping
        .iter()
        .map(|e| match e {
            Event::Speciation => "Speciation".to_string(),
            Event::Duplication => "Duplication".to_string(),
            Event::Transfer => "Transfer".to_string(),
            Event::Loss => "Loss".to_string(),
            Event::Leaf => "Leaf".to_string(),
        })
        .collect();

    // Also store the species tree for later use
    let species_tree_list = flattree_to_rlist(species_tree);

    Ok(list!(
        name = names,
        parent = parents,
        left_child = left_children,
        right_child = right_children,
        length = lengths,
        depth = depths,
        species_node = species_nodes,
        event = events,
        root = gene_tree.root as i32,
        species_tree = species_tree_list
    ))
}

pub(crate) fn rlist_to_genetree(
    list: &List,
) -> Result<(FlatTree, FlatTree, Vec<Option<usize>>, Vec<Event>)> {
    let columns = RReconciliationColumns::from_list(list)?;
    let species_tree = rlist_to_flattree(&columns.species_tree)?;
    let tree = &columns.tree;
    let depths = tree
        .depths
        .as_ref()
        .expect("RReconciliationColumns requires depths");

    // Build gene tree
    let node_count = tree.len();
    let gene_nodes: Vec<FlatNode> = (0..node_count)
        .map(|i| -> Result<FlatNode> {
            Ok(FlatNode {
                name: tree.names[i].clone(),
                parent: check_index("parent", tree.parents[i], i, node_count)?,
                left_child: check_index("left_child", tree.left_children[i], i, node_count)?,
                right_child: check_index("right_child", tree.right_children[i], i, node_count)?,
                length: tree.lengths[i],
                depth: if depths[i].is_na() {
                    None
                } else {
                    Some(depths[i])
                },
                bd_event: None,
            })
        })
        .collect::<Result<Vec<_>>>()?;

    let gene_tree = FlatTree::try_new(gene_nodes, tree.root)
        .map_err(|error| Error::Other(error.to_string()))?;

    // Build node mapping (find species node index by name)
    let node_mapping: Vec<Option<usize>> = columns
        .species_node_names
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
    let event_mapping: Vec<Event> = columns.event_names.iter()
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
    let mut event_types: Vec<String> = Vec::with_capacity(n);
    let mut times: Vec<f64> = Vec::with_capacity(n);
    let mut gene_ids: Vec<i32> = Vec::with_capacity(n);
    let mut species_names: Vec<String> = Vec::with_capacity(n);
    let mut from_species: Vec<Rstr> = Vec::with_capacity(n);
    let mut to_species: Vec<Rstr> = Vec::with_capacity(n);

    let sp_name = |idx: usize| -> String {
        if idx < species_tree.nodes.len() {
            species_tree.nodes[idx].name.clone()
        } else {
            format!("node_{}", idx)
        }
    };

    for event in events {
        match event {
            DTLEvent::Speciation {
                time,
                gene_id,
                species_id,
                ..
            } => {
                event_types.push("Speciation".to_string());
                times.push(*time);
                gene_ids.push(*gene_id as i32);
                species_names.push(sp_name(*species_id));
                from_species.push(Rstr::na());
                to_species.push(Rstr::na());
            }
            DTLEvent::Duplication {
                time,
                gene_id,
                species_id,
                ..
            } => {
                event_types.push("Duplication".to_string());
                times.push(*time);
                gene_ids.push(*gene_id as i32);
                species_names.push(sp_name(*species_id));
                from_species.push(Rstr::na());
                to_species.push(Rstr::na());
            }
            DTLEvent::Transfer {
                time,
                gene_id,
                species_id,
                from_species: from_sp,
                to_species: to_sp,
                ..
            } => {
                event_types.push("Transfer".to_string());
                times.push(*time);
                gene_ids.push(*gene_id as i32);
                species_names.push(sp_name(*species_id));
                from_species.push(Rstr::from(sp_name(*from_sp)));
                to_species.push(Rstr::from(sp_name(*to_sp)));
            }
            DTLEvent::Loss {
                time,
                gene_id,
                species_id,
            } => {
                event_types.push("Loss".to_string());
                times.push(*time);
                gene_ids.push(*gene_id as i32);
                species_names.push(sp_name(*species_id));
                from_species.push(Rstr::na());
                to_species.push(Rstr::na());
            }
            DTLEvent::Leaf {
                time,
                gene_id,
                species_id,
            } => {
                event_types.push("Leaf".to_string());
                times.push(*time);
                gene_ids.push(*gene_id as i32);
                species_names.push(sp_name(*species_id));
                from_species.push(Rstr::na());
                to_species.push(Rstr::na());
            }
        }
    }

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
    let columns = RDtlEventColumns::from_list(events_list)?;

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

    let mut dtl_events = Vec::with_capacity(columns.len());

    for i in 0..columns.len() {
        let sp_idx = resolve(&columns.species_names[i])?;
        let event = match columns.event_names[i].as_str() {
            "Speciation" => DTLEvent::Speciation {
                time: columns.times[i],
                gene_id: columns.gene_ids[i] as usize,
                species_id: sp_idx,
                left_child: 0,
                right_child: 0,
            },
            "Duplication" => DTLEvent::Duplication {
                time: columns.times[i],
                gene_id: columns.gene_ids[i] as usize,
                species_id: sp_idx,
                child1: 0,
                child2: 0,
            },
            "Transfer" => {
                let from_idx = resolve(&columns.from_species[i])?;
                let to_idx = resolve(&columns.to_species[i])?;
                DTLEvent::Transfer {
                    time: columns.times[i],
                    gene_id: columns.gene_ids[i] as usize,
                    species_id: sp_idx,
                    from_species: from_idx,
                    to_species: to_idx,
                    donor_child: 0,
                    recipient_child: 0,
                    vertical_recipient_parent: None,
                }
            }
            "Loss" => DTLEvent::Loss {
                time: columns.times[i],
                gene_id: columns.gene_ids[i] as usize,
                species_id: sp_idx,
            },
            "Leaf" => DTLEvent::Leaf {
                time: columns.times[i],
                gene_id: columns.gene_ids[i] as usize,
                species_id: sp_idx,
            },
            other => return Err(Error::Other(format!("Unknown event type: {}", other))),
        };
        dtl_events.push(event);
    }

    Ok(dtl_events)
}
