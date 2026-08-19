//! Typed extraction and shape validation for R list-based interchange values.
//!
//! Domain conversion code should not know how columns are fetched from an
//! `Robj`. These schemas guarantee aligned column lengths and validated tree
//! roots before callers begin indexing by row.

use extendr_api::prelude::*;
use std::str::FromStr;

use crate::bd::BDEvent;

pub(super) fn check_len(field: &str, got: usize, want: usize) -> Result<()> {
    if got != want {
        return Err(Error::Other(format!(
            "column '{field}' has {got} entries but {want} were expected (all columns must have the same length)"
        )));
    }
    Ok(())
}

pub(super) fn check_index(
    field: &str,
    value: i32,
    row: usize,
    node_count: usize,
) -> Result<Option<usize>> {
    if value.is_na() {
        return Ok(None);
    }
    if value < 0 {
        return Err(Error::Other(format!(
            "column '{field}' row {row} is {value}; expected NA or a value in 0..{}",
            node_count.saturating_sub(1)
        )));
    }
    let index = value as usize;
    if index >= node_count {
        return Err(Error::Other(format!(
            "column '{field}' row {row} references node {index}, outside the valid range 0..{}",
            node_count.saturating_sub(1)
        )));
    }
    Ok(Some(index))
}

pub(super) fn check_root(root: i32, node_count: usize) -> Result<usize> {
    if root < 0 {
        return Err(Error::Other(format!(
            "root index {root} is negative; expected a value in 0..{}",
            node_count.saturating_sub(1)
        )));
    }
    let root = root as usize;
    if root >= node_count {
        return Err(Error::Other(format!(
            "root index {root} is outside the valid node range 0..{}",
            node_count.saturating_sub(1)
        )));
    }
    Ok(root)
}

fn strings(list: &List, field: &str) -> Result<Vec<String>> {
    list.dollar(field)?
        .as_str_vector()
        .ok_or_else(|| Error::Other(format!("Failed to get {field} column")))
        .map(|values| values.into_iter().map(str::to_owned).collect())
}

fn integers(list: &List, field: &str) -> Result<Vec<i32>> {
    list.dollar(field)?
        .as_integer_vector()
        .ok_or_else(|| Error::Other(format!("Failed to get {field} column")))
}

fn reals(list: &List, field: &str) -> Result<Vec<f64>> {
    list.dollar(field)?
        .as_real_vector()
        .ok_or_else(|| Error::Other(format!("Failed to get {field} column")))
}

pub(super) struct RFlatTreeColumns {
    pub names: Vec<String>,
    pub parents: Vec<i32>,
    pub left_children: Vec<i32>,
    pub right_children: Vec<i32>,
    pub lengths: Vec<f64>,
    pub depths: Option<Vec<f64>>,
    pub root: usize,
    pub bd_events: Vec<Option<BDEvent>>,
}

impl RFlatTreeColumns {
    pub fn from_list(list: &List) -> Result<Self> {
        let names = strings(list, "name")?;
        let parents = integers(list, "parent")?;
        let left_children = integers(list, "left_child")?;
        let right_children = integers(list, "right_child")?;
        let lengths = reals(list, "length")?;
        let depths = match list.dollar("depth") {
            Ok(value) if value.is_null() => None,
            Ok(value) => Some(value.as_real_vector().ok_or("Failed to get depth column")?),
            Err(_) => None,
        };

        let node_count = names.len();
        check_len("parent", parents.len(), node_count)?;
        check_len("left_child", left_children.len(), node_count)?;
        check_len("right_child", right_children.len(), node_count)?;
        check_len("length", lengths.len(), node_count)?;
        if let Some(depths) = depths.as_ref() {
            check_len("depth", depths.len(), node_count)?;
        }

        let root = list
            .dollar("root")?
            .as_integer()
            .ok_or("Failed to get root")?;
        let root = check_root(root, node_count)?;

        let bd_events = match list.dollar("bd_event") {
            Ok(value) => match value.as_str_iter() {
                Some(values) => {
                    let events: Vec<Option<BDEvent>> = values
                        .map(|value| {
                            (!value.is_empty() && value != "NA")
                                .then(|| BDEvent::from_str(value).ok())
                                .flatten()
                        })
                        .collect();
                    check_len("bd_event", events.len(), node_count)?;
                    events
                }
                None => vec![None; node_count],
            },
            Err(_) => vec![None; node_count],
        };

        Ok(Self {
            names,
            parents,
            left_children,
            right_children,
            lengths,
            depths,
            root,
            bd_events,
        })
    }

    pub fn len(&self) -> usize {
        self.names.len()
    }
}

pub(super) struct RReconciliationColumns {
    pub tree: RFlatTreeColumns,
    pub species_node_names: Vec<String>,
    pub event_names: Vec<String>,
    pub species_tree: List,
}

impl RReconciliationColumns {
    pub fn from_list(list: &List) -> Result<Self> {
        let tree = RFlatTreeColumns::from_list(list)?;
        if tree.depths.is_none() {
            return Err("Failed to get depth column".into());
        }
        let species_node_names = strings(list, "species_node")?;
        let event_names = strings(list, "event")?;
        check_len("species_node", species_node_names.len(), tree.len())?;
        check_len("event", event_names.len(), tree.len())?;
        let species_tree = list
            .dollar("species_tree")?
            .try_into()
            .map_err(|_| "Failed to get species_tree")?;

        Ok(Self {
            tree,
            species_node_names,
            event_names,
            species_tree,
        })
    }
}

pub(super) struct RBdEventColumns {
    pub times: Vec<f64>,
    pub node_ids: Vec<i32>,
    pub event_names: Vec<String>,
    pub child1: Vec<i32>,
    pub child2: Vec<i32>,
}

impl RBdEventColumns {
    pub fn from_list(list: &List) -> Result<Self> {
        let times = reals(list, "time")?;
        let node_ids = integers(list, "node_id")?;
        let event_names = strings(list, "event_type")?;
        let child1 = integers(list, "child1")?;
        let child2 = integers(list, "child2")?;
        let count = times.len();
        check_len("node_id", node_ids.len(), count)?;
        check_len("event_type", event_names.len(), count)?;
        check_len("child1", child1.len(), count)?;
        check_len("child2", child2.len(), count)?;
        Ok(Self {
            times,
            node_ids,
            event_names,
            child1,
            child2,
        })
    }
}

pub(super) struct RDtlEventColumns {
    pub event_names: Vec<String>,
    pub times: Vec<f64>,
    pub gene_ids: Vec<i32>,
    pub species_names: Vec<String>,
    pub from_species: Vec<String>,
    pub to_species: Vec<String>,
}

impl RDtlEventColumns {
    pub fn from_list(list: &List) -> Result<Self> {
        let event_names = strings(list, "event_type")?;
        let times = reals(list, "time")?;
        let gene_ids = integers(list, "gene_id")?;
        let species_names = strings(list, "species")?;
        let from_species = strings(list, "from_species")?;
        let to_species = strings(list, "to_species")?;
        let count = event_names.len();
        check_len("time", times.len(), count)?;
        check_len("gene_id", gene_ids.len(), count)?;
        check_len("species", species_names.len(), count)?;
        check_len("from_species", from_species.len(), count)?;
        check_len("to_species", to_species.len(), count)?;
        Ok(Self {
            event_names,
            times,
            gene_ids,
            species_names,
            from_species,
            to_species,
        })
    }

    pub fn len(&self) -> usize {
        self.event_names.len()
    }
}
