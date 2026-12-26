//! Utility functions for DTL simulation

use crate::bd::{generate_events_from_tree, BDEvent, TreeEvent};
use crate::error::RustreeError;
use crate::node::{Event, FlatNode, FlatTree, RecTree};
use std::sync::Arc;

use super::gillespie::DTLMode;
use super::timeline::Timeline;
use super::DTLConfig;

/// Shared precomputed state used by DTL iterators.
pub(crate) struct PreparedDtlSimulation {
    pub species_tree: Arc<FlatTree>,
    pub origin_species: usize,
    pub species_events: Vec<TreeEvent>,
    pub(super) timeline: Timeline,
    pub runtime: PreparedDtlRuntime,
}

/// Precomputed data used by repeated Gillespie simulations.
pub(crate) struct PreparedDtlRuntime {
    default_origin_start_time: f64,
    branch_start_times: Option<Vec<f64>>,
    pub(super) branch_total_rates: Option<Vec<f64>>,
    pub(super) per_species_interval_total_rates: Option<Vec<f64>>,
}

impl PreparedDtlRuntime {
    fn from_parts(
        default_origin_start_time: f64,
        branch_start_times: Option<Vec<f64>>,
        config: &DTLConfig,
        timeline: &Timeline,
        mode: DTLMode,
    ) -> Self {
        let branch_total_rates = config.branch_rates.as_ref().map(|rates| {
            (0..rates.lambda_d.len())
                .map(|species| rates.total_rate(species))
                .collect::<Vec<_>>()
        });

        let per_species_interval_total_rates = match mode {
            DTLMode::PerGene => None,
            DTLMode::PerSpecies => branch_total_rates
                .as_deref()
                .map(|rates| timeline.interval_rates(rates)),
        };

        Self {
            default_origin_start_time,
            branch_start_times,
            branch_total_rates,
            per_species_interval_total_rates,
        }
    }

    #[inline]
    pub(super) fn origin_start_time(&self, origin_species: usize) -> f64 {
        self.branch_start_times
            .as_ref()
            .map_or(self.default_origin_start_time, |starts| {
                starts[origin_species]
            })
    }
}

/// Prepare shared, reusable DTL simulation state.
pub(crate) fn prepare_simulation(
    mode: DTLMode,
    species_tree: &FlatTree,
    origin_species: usize,
    config: &DTLConfig,
) -> Result<Arc<PreparedDtlSimulation>, RustreeError> {
    prepare_shared(mode, Arc::new(species_tree.clone()), origin_species, config)
}

/// Bindings already own the immutable species tree behind an Arc.
pub(crate) fn prepare_shared(
    mode: DTLMode,
    species_tree: Arc<FlatTree>,
    origin_species: usize,
    config: &DTLConfig,
) -> Result<Arc<PreparedDtlSimulation>, RustreeError> {
    const OPERATION: &str = "prepare_dtl_simulation";

    config.validate_for_tree(species_tree.nodes.len())?;

    let species_events = generate_events_from_tree(&species_tree)?;

    // Include possible origin start times in depths so stem periods are covered
    // by contemporaneity (make_subdivision only has node depths, not branch starts).
    let origin_start_time = branch_start_time(&species_tree, origin_species, OPERATION)?;
    let branch_start_times = if config.uses_branch_rates() {
        Some(precompute_branch_start_times(&species_tree, OPERATION)?)
    } else {
        None
    };

    let mut depths: Vec<_> = species_events.iter().map(|ev| ev.time).collect();
    if let Some(starts) = branch_start_times.as_ref() {
        depths.extend(starts.iter().copied());
    } else {
        depths.push(origin_start_time);
    }
    depths.sort_by(|a, b| a.total_cmp(b));
    depths.dedup();

    let timeline = Timeline::new(&species_tree, depths);
    let runtime = PreparedDtlRuntime::from_parts(
        origin_start_time,
        branch_start_times,
        config,
        &timeline,
        mode,
    );

    Ok(Arc::new(PreparedDtlSimulation {
        species_tree,
        origin_species,
        species_events,
        timeline,
        runtime,
    }))
}

fn branch_start_time(
    species_tree: &FlatTree,
    species_idx: usize,
    operation: &'static str,
) -> Result<f64, RustreeError> {
    let node = species_tree.nodes.get(species_idx).ok_or_else(|| {
        RustreeError::Index(format!(
            "origin_species {species_idx} is out of bounds (species tree has {} nodes)",
            species_tree.nodes.len()
        ))
    })?;

    let depth = node
        .depth
        .ok_or_else(|| RustreeError::missing_depth(operation, species_idx, &node.name))?;
    if !depth.is_finite() {
        return Err(RustreeError::invalid_depth(
            operation,
            species_idx,
            &node.name,
            depth,
        ));
    }
    if !node.length.is_finite() {
        return Err(RustreeError::invalid_length(
            operation,
            species_idx,
            &node.name,
            node.length,
        ));
    }

    let start = depth - node.length;
    if !start.is_finite() {
        return Err(RustreeError::InvalidDepth {
            operation,
            node_index: species_idx,
            node_name: node.name.clone(),
            depth: start,
        });
    }

    Ok(start)
}

fn precompute_branch_start_times(
    species_tree: &FlatTree,
    operation: &'static str,
) -> Result<Vec<f64>, RustreeError> {
    (0..species_tree.nodes.len())
        .map(|idx| branch_start_time(species_tree, idx, operation))
        .collect()
}

/// Finalizes simulation by finding the root and handling edge cases.
pub(crate) fn finalize_simulation(
    species_tree: Arc<FlatTree>,
    gene_nodes: Vec<FlatNode>,
    node_mapping: Vec<Option<usize>>,
    mut event_mapping: Vec<Event>,
    origin_species: usize,
    origin_depth: f64,
) -> Result<RecTree, RustreeError> {
    let mut final_gene_nodes = gene_nodes;
    let mut final_node_mapping = node_mapping;

    // Handle edge case: gene lost before any events
    // Node name format: {species_name}_{gene_idx}
    if final_gene_nodes.is_empty() {
        let sp_name = &species_tree.nodes[origin_species].name;
        final_gene_nodes.push(FlatNode {
            name: format!("{}_0", sp_name),
            left_child: None,
            right_child: None,
            parent: None,
            depth: Some(origin_depth),
            length: 0.0,
            bd_event: None,
        });
        final_node_mapping.push(Some(origin_species));
        event_mapping.push(Event::Loss);
    }

    let root_idx = final_gene_nodes
        .iter()
        .position(|n| n.parent.is_none())
        .ok_or_else(|| {
            RustreeError::Simulation("gene tree must have at least one root node".to_string())
        })?;

    let gene_tree = FlatTree {
        nodes: final_gene_nodes,
        root: root_idx,
    };

    RecTree::try_new(species_tree, gene_tree, final_node_mapping, event_mapping)
}

/// Counts the number of extant genes (gene leaves mapped to extant species leaves).
///
/// A gene is considered extant if:
/// 1. It is a gene leaf (event_mapping is Event::Leaf)
/// 2. It is mapped to an extant species leaf:
///    - If bd_event is set: must be BDEvent::Leaf (not Extinction)
///    - If bd_event is None (e.g., tree from Newick): falls back to checking if species node is a leaf (no children)
///
/// This excludes gene leaves that are mapped to extinct species (extinction events).
pub fn count_extant_genes(rec_tree: &RecTree) -> usize {
    rec_tree
        .gene_tree
        .nodes
        .iter()
        .enumerate()
        .filter(|(i, _node)| {
            // Check if this gene node is a Leaf event
            if rec_tree.event_mapping[*i] != Event::Leaf {
                return false;
            }
            // Check if the corresponding species node is an extant leaf (not an extinction)
            let species_idx = match rec_tree.node_mapping[*i] {
                Some(idx) => idx,
                None => return false, // unmapped node cannot be extant
            };
            let species_node = &rec_tree.species_tree.nodes[species_idx];

            // If bd_event is set, check for Leaf (not Extinction)
            // If bd_event is None (tree from Newick), fall back to checking no children
            match species_node.bd_event {
                Some(BDEvent::Leaf) => true,
                Some(BDEvent::Extinction) => false,
                Some(BDEvent::Speciation) => false, // Internal nodes aren't leaves
                None => {
                    // Fallback for trees without bd_event: check if node has no children
                    species_node.left_child.is_none() && species_node.right_child.is_none()
                }
            }
        })
        .count()
}

/// Counts events by type in a RecTree
pub fn count_events(rec_tree: &RecTree) -> (usize, usize, usize, usize, usize) {
    let mut speciations = 0;
    let mut duplications = 0;
    let mut transfers = 0;
    let mut losses = 0;
    let mut leaves = 0;

    for event in &rec_tree.event_mapping {
        match event {
            Event::Speciation => speciations += 1,
            Event::Duplication => duplications += 1,
            Event::Transfer => transfers += 1,
            Event::Loss => losses += 1,
            Event::Leaf => leaves += 1,
        }
    }

    (speciations, duplications, transfers, losses, leaves)
}
