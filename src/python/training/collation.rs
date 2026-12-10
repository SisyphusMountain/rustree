//! Batch-level operations: collation, GCN normalization, and inference batch construction.
//!
//! Contains CollatedTask struct, gcn_norm_internal, compute_varlen_metadata,
//! collate_task_tensors, and the build_otf_batch / compute_gcn_norm / build_inference_batch pyfunctions.

use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;
use rand::rngs::StdRng;
use rand::SeedableRng;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::Arc;

use crate::bd::simulate_bd_tree_bwd;
use crate::dtl::simulate_dtl_per_species;
use crate::node::{remap_gene_tree_indices, remap_transfer_recipients, Event, RecTree};
use crate::sampling::extract_extant_subtree;
use crate::sampling::extract_induced_subtree;

use crate::python::validate_dtl_rates;

use super::extraction::{extract_base_sample_internal, parse_base_sample_dict, RustBaseSample};
use super::tensors::{build_task_tensors_internal, TaskTensors};

/// GCN normalization: add self-loops, compute D^{-1/2} A D^{-1/2} edge weights.
///
/// Matches PyG's `gcn_norm(edge_index, None, num_nodes, improved=False,
/// add_self_loops=True, flow="source_to_target")`.
///
/// Returns (new_src, new_dst, edge_weights) with self-loops included.
pub(super) fn gcn_norm_internal(
    src: &[i32],
    dst: &[i32],
    num_nodes: usize,
) -> (Vec<i32>, Vec<i32>, Vec<f32>) {
    let n_orig = src.len();
    let n_total = n_orig + num_nodes; // original edges + self-loops

    let mut new_src = Vec::with_capacity(n_total);
    let mut new_dst = Vec::with_capacity(n_total);
    new_src.extend_from_slice(src);
    new_dst.extend_from_slice(dst);
    for i in 0..num_nodes {
        new_src.push(i as i32);
        new_dst.push(i as i32);
    }

    // Degree = number of edges targeting each node (flow="source_to_target")
    let mut deg = vec![0u32; num_nodes];
    for &d in &new_dst {
        deg[d as usize] += 1;
    }

    // D^{-1/2}
    let inv_sqrt: Vec<f32> = deg
        .iter()
        .map(|&d| {
            if d == 0 {
                0.0f32
            } else {
                (d as f32).powf(-0.5)
            }
        })
        .collect();

    // Edge weights: inv_sqrt[src] * inv_sqrt[dst]
    let weights: Vec<f32> = new_src
        .iter()
        .zip(new_dst.iter())
        .map(|(&s, &d)| inv_sqrt[s as usize] * inv_sqrt[d as usize])
        .collect();

    (new_src, new_dst, weights)
}

/// Compute varlen attention metadata from sizes array.
/// Returns (prefix_sums_with_leading_zero, max_size).
fn compute_varlen_metadata(sizes: &[i32]) -> (Vec<i32>, i32) {
    let mut cu = Vec::with_capacity(sizes.len() + 1);
    cu.push(0);
    let mut cumsum: i32 = 0;
    let mut max_val: i32 = 0;
    for &s in sizes {
        cumsum += s;
        cu.push(cumsum);
        if s > max_val {
            max_val = s;
        }
    }
    (cu, max_val)
}

/// Collated tensors for one task across a full batch.
struct CollatedTask {
    gene_x: Vec<i32>,
    gene_y: Vec<i32>,
    event: Vec<i32>,
    event_true: Vec<i32>,
    frontier_mask: Vec<u8>,
    is_leaf: Vec<u8>,
    mask_label_node: Vec<u8>,
    // GCN-normalized gene edges (includes self-loops)
    gene_ei_src: Vec<i32>,
    gene_ei_dst: Vec<i32>,
    gene_ew: Vec<f32>,
    g_dir_src: Vec<i32>,
    g_dir_dst: Vec<i32>,
    true_root_index: Vec<i32>,
    g_sizes: Vec<i32>,
    g_ptr: Vec<i32>,
    g_batch: Vec<i32>,
    root_edges_ptr: Vec<i32>,
    // Varlen attention metadata
    cu_g: Vec<i32>,
    max_g: i32,
}

/// The one species tree, replicated once per gene tree in the batch.
///
/// Every sample in a batch shares the same species tree, so its node features
/// and normalized edges are computed once and then copied `b` times with each
/// copy's node indices shifted by its offset.
struct ReplicatedSpeciesTensors {
    sp_x: Vec<i32>,
    sp_child_src: Vec<i32>,
    sp_child_dst: Vec<i32>,
    sp_child_ew: Vec<f32>,
    sp_parent_src: Vec<i32>,
    sp_parent_dst: Vec<i32>,
    sp_parent_ew: Vec<f32>,
    sp_batch: Vec<i32>,
    sp_sizes: Vec<i32>,
    sp_ptr: Vec<i32>,
}

/// Replicate one species tree's tensors across `b` samples.
///
/// Was written out twice, identically, in build_otf_batch and
/// build_inference_batch.
#[allow(clippy::too_many_arguments)]
fn replicate_species_tensors(
    b: usize,
    n_sp_nodes: usize,
    x_sp_single: &[i32],
    sp_child_norm_src_s: &[i32],
    sp_child_norm_dst_s: &[i32],
    sp_child_ew_s: &[f32],
    sp_parent_norm_src_s: &[i32],
    sp_parent_norm_dst_s: &[i32],
    sp_parent_ew_s: &[f32],
) -> ReplicatedSpeciesTensors {
    let n_sp_child_e = sp_child_norm_src_s.len(); // includes self-loops
    let n_sp_parent_e = sp_parent_norm_src_s.len();
    let mut t = ReplicatedSpeciesTensors {
        sp_x: Vec::with_capacity(b * n_sp_nodes),
        sp_child_src: Vec::with_capacity(b * n_sp_child_e),
        sp_child_dst: Vec::with_capacity(b * n_sp_child_e),
        sp_child_ew: Vec::with_capacity(b * n_sp_child_e),
        sp_parent_src: Vec::with_capacity(b * n_sp_parent_e),
        sp_parent_dst: Vec::with_capacity(b * n_sp_parent_e),
        sp_parent_ew: Vec::with_capacity(b * n_sp_parent_e),
        sp_batch: Vec::with_capacity(b * n_sp_nodes),
        sp_sizes: Vec::with_capacity(b),
        sp_ptr: Vec::with_capacity(b + 1),
    };
    t.sp_ptr.push(0);

    for s_idx in 0..b {
        let offset = (s_idx * n_sp_nodes) as i32;
        t.sp_x.extend_from_slice(x_sp_single);
        for (&s, &d) in sp_child_norm_src_s.iter().zip(sp_child_norm_dst_s.iter()) {
            t.sp_child_src.push(s + offset);
            t.sp_child_dst.push(d + offset);
        }
        t.sp_child_ew.extend_from_slice(sp_child_ew_s);
        for (&s, &d) in sp_parent_norm_src_s.iter().zip(sp_parent_norm_dst_s.iter()) {
            t.sp_parent_src.push(s + offset);
            t.sp_parent_dst.push(d + offset);
        }
        t.sp_parent_ew.extend_from_slice(sp_parent_ew_s);
        for _ in 0..n_sp_nodes {
            t.sp_batch.push(s_idx as i32);
        }
        t.sp_sizes.push(n_sp_nodes as i32);
        t.sp_ptr.push((s_idx + 1) as i32 * n_sp_nodes as i32);
    }
    t
}

/// Collate per-sample task tensors into a single batch.
///
/// Also applies GCN normalization to gene edges and computes varlen attention metadata.
fn collate_task_tensors(tensors: &[TaskTensors]) -> CollatedTask {
    let mut gene_x = Vec::new();
    let mut gene_y = Vec::new();
    let mut event = Vec::new();
    let mut event_true = Vec::new();
    let mut frontier_mask = Vec::new();
    let mut is_leaf = Vec::new();
    let mut mask_label_node = Vec::new();
    let mut g_edge_src_raw = Vec::new();
    let mut g_edge_dst_raw = Vec::new();
    let mut g_dir_src = Vec::new();
    let mut g_dir_dst = Vec::new();
    let mut true_root_index = Vec::new();
    let mut g_sizes: Vec<i32> = Vec::new();
    let mut g_ptr: Vec<i32> = vec![0];
    let mut g_batch: Vec<i32> = Vec::new();
    let mut root_edges_ptr: Vec<i32> = vec![0];

    let mut cum_g: i32 = 0;
    let mut cum_re: i32 = 0;

    for (s_idx, t) in tensors.iter().enumerate() {
        let ng = t.x_gene.len() as i32;
        let ndir = t.g_dir_src.len() as i32;

        gene_x.extend_from_slice(&t.x_gene);
        gene_y.extend(t.g_true_sp.iter().map(|&v| v - 1));
        event.extend_from_slice(&t.event_input);
        event_true.extend_from_slice(&t.event_true);
        frontier_mask.extend_from_slice(&t.frontier_mask);
        is_leaf.extend_from_slice(&t.is_leaf);
        mask_label_node.extend_from_slice(&t.mask_label_node);

        for &s in &t.g_edge_src {
            g_edge_src_raw.push(s + cum_g);
        }
        for &d in &t.g_edge_dst {
            g_edge_dst_raw.push(d + cum_g);
        }
        for &s in &t.g_dir_src {
            g_dir_src.push(s + cum_g);
        }
        for &d in &t.g_dir_dst {
            g_dir_dst.push(d + cum_g);
        }

        true_root_index.push(t.root_edge_target);
        g_sizes.push(ng);
        for _ in 0..ng {
            g_batch.push(s_idx as i32);
        }
        cum_g += ng;
        g_ptr.push(cum_g);
        cum_re += ndir;
        root_edges_ptr.push(cum_re);
    }

    // Apply GCN normalization to gene edges
    let total_gene_nodes = cum_g as usize;
    let (gene_ei_src, gene_ei_dst, gene_ew) =
        gcn_norm_internal(&g_edge_src_raw, &g_edge_dst_raw, total_gene_nodes);

    // Compute varlen attention metadata
    let (cu_g, max_g) = compute_varlen_metadata(&g_sizes);

    CollatedTask {
        gene_x,
        gene_y,
        event,
        event_true,
        frontier_mask,
        is_leaf,
        mask_label_node,
        gene_ei_src,
        gene_ei_dst,
        gene_ew,
        g_dir_src,
        g_dir_dst,
        true_root_index,
        g_sizes,
        g_ptr,
        g_batch,
        root_edges_ptr,
        cu_g,
        max_g,
    }
}

/// Build a complete batched dict of numpy arrays for on-the-fly training.
///
/// Simulates one species tree and n_gene_trees gene trees, builds all three
/// task tensors (map / evt / root), collates them, and returns flat numpy arrays
/// ready to be passed to batch_to_heterodata() in Python.
///
/// Parameters
/// ----------
/// n_sp : int          Target number of extant species.
/// lambda_birth : float  Speciation rate (must be > mu_death).
/// mu_death : float    Extinction rate (must be >= 0).
/// sp_seed : int       Seed for species tree simulation.
/// n_gene_trees : int  Number of gene trees per batch.
/// gt_seeds : list\[int\]  Per-gene-tree simulation seeds (length n_gene_trees).
/// lambda_d/t/l : list\[float\]  Per-gene-tree DTL rates (each of length n_gene_trees):
///                 slot i is simulated with (lambda_d\[i\], lambda_t\[i\], lambda_l\[i\]).
/// enable_event : bool   Include evt_* keys in returned dict.
/// enable_root : bool    Include root_* keys in returned dict.
/// sample_order : str    "random" or "bottom_up".
/// map/evt/root_coloring_seeds : list\[int\]  Per-sample RNG seeds for tensor construction.
/// min_gene_leaves : int   Minimum extant gene leaves required.
/// max_gene_nodes : int    Maximum total gene nodes (0 = no limit).
/// max_retries : int       Retry attempts per gene tree slot on simulation failure.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (n_sp, lambda_birth, mu_death, sp_seed, n_gene_trees, gt_seeds, lambda_d, lambda_t, lambda_l, enable_event, enable_root, sample_order, map_coloring_seeds, evt_coloring_seeds, root_coloring_seeds, min_gene_leaves, max_gene_nodes, max_retries))]
#[allow(clippy::too_many_arguments)]
pub fn build_otf_batch(
    py: Python,
    n_sp: usize,
    lambda_birth: f64,
    mu_death: f64,
    sp_seed: u64,
    n_gene_trees: usize,
    gt_seeds: Vec<u64>,
    lambda_d: Vec<f64>,
    lambda_t: Vec<f64>,
    lambda_l: Vec<f64>,
    enable_event: bool,
    enable_root: bool,
    sample_order: &str,
    map_coloring_seeds: Vec<u64>,
    evt_coloring_seeds: Vec<u64>,
    root_coloring_seeds: Vec<u64>,
    min_gene_leaves: usize,
    max_gene_nodes: usize,
    max_retries: usize,
) -> PyResult<PyObject> {
    use crate::node::TraversalOrder;

    // Validate
    if gt_seeds.len() != n_gene_trees {
        return Err(PyValueError::new_err(format!(
            "gt_seeds length {} != n_gene_trees {}",
            gt_seeds.len(),
            n_gene_trees
        )));
    }
    if map_coloring_seeds.len() != n_gene_trees {
        return Err(PyValueError::new_err(format!(
            "map_coloring_seeds length {} != n_gene_trees {}",
            map_coloring_seeds.len(),
            n_gene_trees
        )));
    }
    if enable_event && evt_coloring_seeds.len() != n_gene_trees {
        return Err(PyValueError::new_err(format!(
            "evt_coloring_seeds length {} != n_gene_trees {}",
            evt_coloring_seeds.len(),
            n_gene_trees
        )));
    }
    if enable_root && root_coloring_seeds.len() != n_gene_trees {
        return Err(PyValueError::new_err(format!(
            "root_coloring_seeds length {} != n_gene_trees {}",
            root_coloring_seeds.len(),
            n_gene_trees
        )));
    }
    for (name, rates) in [("lambda_d", &lambda_d), ("lambda_t", &lambda_t), ("lambda_l", &lambda_l)] {
        if rates.len() != n_gene_trees {
            return Err(PyValueError::new_err(format!(
                "{} length {} != n_gene_trees {}",
                name,
                rates.len(),
                n_gene_trees
            )));
        }
    }
    for i in 0..n_gene_trees {
        validate_dtl_rates(lambda_d[i], lambda_t[i], lambda_l[i])?;
    }

    // ---- GIL-free section ------------------------------------------------
    // All simulation, tensor building, and collation is pure Rust with no
    // Python object interaction.  Releasing the GIL here lets other Python
    // threads (prefetcher producers, GPU transfer thread) run concurrently.
    let sample_order_owned = sample_order.to_owned();
    let result_or_err = py.allow_threads(move || -> Result<_, String> {
        let sample_order: &str = &sample_order_owned;

        // 1. Simulate species tree
        let mut sp_rng = StdRng::seed_from_u64(sp_seed);
        let (mut sp_tree_raw, _) = simulate_bd_tree_bwd(n_sp, lambda_birth, mu_death, &mut sp_rng)?;
        sp_tree_raw.assign_depths();
        let sp_tree_raw_arc = Arc::new(sp_tree_raw);
        let (extant_sp, _) = extract_extant_subtree(&sp_tree_raw_arc).ok_or_else(|| {
            "build_otf_batch: failed to extract extant species subtree".to_string()
        })?;
        let extant_sp_arc = Arc::new(extant_sp);
        let n_sp_nodes = extant_sp_arc.nodes.len();

        // 2. Simulate and filter gene trees (one per slot, individual seeds)
        //    Parallelised with rayon: each slot is independent (own seed, own RNG).
        let species_identity: Vec<Option<usize>> = (0..n_sp_nodes).map(Some).collect();

        let valid_gene_trees: Vec<RecTree> = (0..n_gene_trees)
            .into_par_iter()
            .map(|i| {
                for attempt in 0..=(max_retries as u64) {
                    let gt_seed = gt_seeds[i].wrapping_add(attempt);
                    let mut gt_rng = StdRng::seed_from_u64(gt_seed);

                    let (mut rec_tree, events) = match simulate_dtl_per_species(
                        &extant_sp_arc,
                        extant_sp_arc.root,
                        lambda_d[i],
                        lambda_t[i],
                        lambda_l[i],
                        None,
                        None,
                        false,
                        &mut gt_rng,
                    ) {
                        Ok(r) => r,
                        Err(_) => continue,
                    };
                    rec_tree.species_tree = Arc::clone(&extant_sp_arc);
                    rec_tree.set_dtl_events(events);

                    // Extract extant gene leaves
                    let extant_gene_indices: std::collections::HashSet<usize> = rec_tree
                        .gene_tree
                        .nodes
                        .iter()
                        .enumerate()
                        .filter(|(idx, n)| {
                            n.left_child.is_none()
                                && n.right_child.is_none()
                                && rec_tree.event_mapping[*idx] == Event::Leaf
                        })
                        .map(|(idx, _)| idx)
                        .collect();

                    if extant_gene_indices.is_empty() {
                        continue;
                    }
                    if extant_gene_indices.len() < min_gene_leaves {
                        continue;
                    }

                    let (extant_gene_tree, gene_old_to_new) =
                        match extract_induced_subtree(&rec_tree.gene_tree, &extant_gene_indices) {
                            Some(r) => r,
                            None => continue,
                        };

                    if max_gene_nodes > 0 && extant_gene_tree.nodes.len() > max_gene_nodes {
                        continue;
                    }

                    let (new_node_mapping, new_event_mapping) = match remap_gene_tree_indices(
                        &extant_gene_tree,
                        &gene_old_to_new,
                        &rec_tree.node_mapping,
                        &rec_tree.event_mapping,
                        &species_identity,
                    ) {
                        Ok(r) => r,
                        Err(_) => continue,
                    };

                    let recipients = remap_transfer_recipients(
                        &gene_old_to_new,
                        &rec_tree.transfer_recipient,
                        &species_identity,
                        extant_gene_tree.nodes.len(),
                    );
                    return Ok(RecTree::new(
                        Arc::clone(&extant_sp_arc),
                        extant_gene_tree,
                        new_node_mapping,
                        new_event_mapping,
                    )
                    .with_transfer_recipient(recipients));
                }
                Err(format!(
                    "build_otf_batch: gene tree slot {} failed after {} retries",
                    i, max_retries
                ))
            })
            .collect::<Result<Vec<_>, _>>()?;

        // 3. Species names in pre-order and the single-copy species edges
        let sp_preorder: Vec<usize> = extant_sp_arc
            .iter_indices(TraversalOrder::PreOrder)
            .collect();
        let species_names: Vec<String> = sp_preorder
            .iter()
            .map(|&i| extant_sp_arc.nodes[i].name.clone())
            .collect();
        let mut sp_name_to_idx_map: HashMap<String, usize> = HashMap::new();
        for (i, name) in species_names.iter().enumerate() {
            sp_name_to_idx_map.insert(name.clone(), i);
        }
        let mut edges = SpeciesEdges::default();
        for &idx in &sp_preorder {
            let node = &extant_sp_arc.nodes[idx];
            let pi = sp_name_to_idx_map[&node.name] as i32;
            for child in [node.left_child, node.right_child].into_iter().flatten() {
                let ci = sp_name_to_idx_map[&extant_sp_arc.nodes[child].name] as i32;
                edges.push(pi, ci);
            }
        }

        // 4. Extract base samples from gene trees (parallel)
        let base_samples: Vec<RustBaseSample> = valid_gene_trees
            .par_iter()
            .map(extract_base_sample_internal)
            .collect::<Result<Vec<_>, _>>()?;

        assemble_batch(
            &species_names,
            &edges,
            &base_samples,
            &map_coloring_seeds,
            &evt_coloring_seeds,
            &root_coloring_seeds,
            enable_event,
            enable_root,
            sample_order,
        )
    });
    // ---- End GIL-free section --------------------------------------------

    let batch = result_or_err.map_err(PyValueError::new_err)?;
    batch_to_py_dict(py, &batch)
}

/// Build a training batch from given base samples, in exactly the format of `build_otf_batch`.
///
/// For gene trees simulated elsewhere (e.g. by another simulator): each base sample is the
/// dict `create_training_sample_from_sim` returns for one reconciled gene tree. Everything
/// `build_otf_batch` does after its simulation is shared: task tensors with the given
/// per-sample seeds, species tensors replicated once per sample, GCN normalization, varlen
/// metadata. So a batch built from the samples `build_otf_batch` simulated, with the same
/// seeds, equals its own batch array by array.
///
/// Parameters
/// ----------
/// base_samples : list\[dict\]   One base sample per gene tree, all on the same species tree
///                 (same `species_names` in the same order, same `sp_children`).
/// enable_event : bool   Include evt_* keys in returned dict.
/// enable_root : bool    Include root_* keys in returned dict.
/// sample_order : str    "random" or "bottom_up".
/// map/evt/root_coloring_seeds : list\[int\]  Per-sample RNG seeds for tensor construction
///                 (evt only read with enable_event, root only with enable_root).
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (base_samples, enable_event, enable_root, sample_order, map_coloring_seeds, evt_coloring_seeds, root_coloring_seeds))]
#[allow(clippy::too_many_arguments)]
pub fn build_batch_from_samples(
    py: Python,
    base_samples: Vec<Bound<'_, pyo3::types::PyDict>>,
    enable_event: bool,
    enable_root: bool,
    sample_order: &str,
    map_coloring_seeds: Vec<u64>,
    evt_coloring_seeds: Vec<u64>,
    root_coloring_seeds: Vec<u64>,
) -> PyResult<PyObject> {
    let n = base_samples.len();
    if n == 0 {
        return Err(PyValueError::new_err("build_batch_from_samples: no base samples"));
    }
    for (name, seeds, used) in [
        ("map_coloring_seeds", &map_coloring_seeds, true),
        ("evt_coloring_seeds", &evt_coloring_seeds, enable_event),
        ("root_coloring_seeds", &root_coloring_seeds, enable_root),
    ] {
        if used && seeds.len() != n {
            return Err(PyValueError::new_err(format!(
                "{} length {} != number of base samples {}",
                name,
                seeds.len(),
                n
            )));
        }
    }
    let parsed: Vec<RustBaseSample> = base_samples
        .iter()
        .map(parse_base_sample_dict)
        .collect::<PyResult<Vec<_>>>()?;
    let species_names = parsed[0].species_names.clone();
    let sp_children = &parsed[0].sp_children;
    for (i, s) in parsed.iter().enumerate().skip(1) {
        if s.species_names != species_names || &s.sp_children != sp_children {
            return Err(PyValueError::new_err(format!(
                "build_batch_from_samples: base sample {} is on another species tree than sample 0",
                i
            )));
        }
    }
    let mut sp_name_to_idx: HashMap<&str, usize> = HashMap::new();
    for (i, name) in species_names.iter().enumerate() {
        if sp_name_to_idx.insert(name.as_str(), i).is_some() {
            return Err(PyValueError::new_err(format!(
                "build_batch_from_samples: species name '{}' appears twice",
                name
            )));
        }
    }
    // Same edge order as build_otf_batch: parents in pre-order, each parent's children in order.
    let mut edges = SpeciesEdges::default();
    for name in &species_names {
        if let Some(children) = sp_children.get(name) {
            for child in children {
                let ci = *sp_name_to_idx.get(child.as_str()).ok_or_else(|| {
                    PyValueError::new_err(format!(
                        "build_batch_from_samples: child '{}' of species '{}' is not a species node",
                        child, name
                    ))
                })?;
                edges.push(sp_name_to_idx[name.as_str()] as i32, ci as i32);
            }
        }
    }
    if edges.child_src.len() + 1 != species_names.len() {
        return Err(PyValueError::new_err(format!(
            "build_batch_from_samples: {} species edges for {} species nodes (a tree has one fewer)",
            edges.child_src.len(),
            species_names.len()
        )));
    }
    let sample_order_owned = sample_order.to_owned();
    let result_or_err = py.allow_threads(move || {
        assemble_batch(
            &species_names,
            &edges,
            &parsed,
            &map_coloring_seeds,
            &evt_coloring_seeds,
            &root_coloring_seeds,
            enable_event,
            enable_root,
            &sample_order_owned,
        )
    });
    let batch = result_or_err.map_err(PyValueError::new_err)?;
    batch_to_py_dict(py, &batch)
}

/// The single-copy edges of the species tree: child edges (parent -> child) and
/// parent edges (child -> parent), in the order they are pushed.
#[derive(Default)]
struct SpeciesEdges {
    child_src: Vec<i32>,
    child_dst: Vec<i32>,
    parent_src: Vec<i32>,
    parent_dst: Vec<i32>,
}

impl SpeciesEdges {
    fn push(&mut self, parent: i32, child: i32) {
        self.child_src.push(parent);
        self.child_dst.push(child);
        self.parent_src.push(child);
        self.parent_dst.push(parent);
    }
}

/// A whole training batch (species tensors replicated once per gene tree, and the
/// collated tensors of each task), before it is written to a Python dict.
struct AssembledBatch {
    sp_x: Vec<i32>,
    sp_child_src: Vec<i32>,
    sp_child_dst: Vec<i32>,
    sp_child_ew: Vec<f32>,
    sp_parent_src: Vec<i32>,
    sp_parent_dst: Vec<i32>,
    sp_parent_ew: Vec<f32>,
    sp_ptr: Vec<i32>,
    sp_sizes: Vec<i32>,
    sp_batch: Vec<i32>,
    cu_sp: Vec<i32>,
    max_sp: i32,
    map_c: CollatedTask,
    evt_c: Option<CollatedTask>,
    root_c: Option<CollatedTask>,
}

/// Build the task tensors of every base sample and collate them with the species
/// tensors into one batch: the part of `build_otf_batch` after its simulation,
/// shared with `build_batch_from_samples`. `species_names` are the species nodes in
/// pre-order (species id = position + 1); `edges` the single-copy species edges.
/// Pure Rust: call it with the GIL released.
#[allow(clippy::too_many_arguments)]
fn assemble_batch(
    species_names: &[String],
    edges: &SpeciesEdges,
    base_samples: &[RustBaseSample],
    map_coloring_seeds: &[u64],
    evt_coloring_seeds: &[u64],
    root_coloring_seeds: &[u64],
    enable_event: bool,
    enable_root: bool,
    sample_order: &str,
) -> Result<AssembledBatch, String> {
    let n_sp_nodes = species_names.len();
    let n_gene_trees = base_samples.len();
    let mut sp_name_to_id: HashMap<String, i32> = HashMap::new();
    for (i, name) in species_names.iter().enumerate() {
        sp_name_to_id.insert(name.clone(), (i + 1) as i32);
    }
    let x_sp_single: Vec<i32> = species_names
        .iter()
        .map(|name| sp_name_to_id[name])
        .collect();
    let sp_child_src_s = &edges.child_src;
    let sp_child_dst_s = &edges.child_dst;
    let sp_parent_src_s = &edges.parent_src;
    let sp_parent_dst_s = &edges.parent_dst;

    // 5. Build task tensors (parallel -- each sample has its own seed/RNG)
    let map_tensors: Vec<TaskTensors> = base_samples
        .par_iter()
        .enumerate()
        .map(|(i, s)| {
            let mut rng = StdRng::seed_from_u64(map_coloring_seeds[i]);
            build_task_tensors_internal(s, &sp_name_to_id, &mut rng, false, false, sample_order)
        })
        .collect::<Result<Vec<_>, _>>()?;

    let evt_tensors: Vec<TaskTensors> = if enable_event {
        base_samples
            .par_iter()
            .enumerate()
            .map(|(i, s)| {
                let mut rng = StdRng::seed_from_u64(evt_coloring_seeds[i]);
                build_task_tensors_internal(
                    s,
                    &sp_name_to_id,
                    &mut rng,
                    true,
                    false,
                    sample_order,
                )
            })
            .collect::<Result<Vec<_>, _>>()?
    } else {
        Vec::new()
    };

    let root_tensors: Vec<TaskTensors> = if enable_root {
        base_samples
            .par_iter()
            .enumerate()
            .map(|(i, s)| {
                let mut rng = StdRng::seed_from_u64(root_coloring_seeds[i]);
                build_task_tensors_internal(
                    s,
                    &sp_name_to_id,
                    &mut rng,
                    false,
                    true,
                    sample_order,
                )
            })
            .collect::<Result<Vec<_>, _>>()?
    } else {
        Vec::new()
    };

    // 6. Compute species GCN norm once on single-tree edges, then replicate B times
    let (sp_child_norm_src_s, sp_child_norm_dst_s, sp_child_ew_s) =
        gcn_norm_internal(&sp_child_src_s, &sp_child_dst_s, n_sp_nodes);
    let (sp_parent_norm_src_s, sp_parent_norm_dst_s, sp_parent_ew_s) =
        gcn_norm_internal(&sp_parent_src_s, &sp_parent_dst_s, n_sp_nodes);

    let b = n_gene_trees;
    let ReplicatedSpeciesTensors {
        sp_x,
        sp_child_src,
        sp_child_dst,
        sp_child_ew,
        sp_parent_src,
        sp_parent_dst,
        sp_parent_ew,
        sp_batch,
        sp_sizes,
        sp_ptr,
    } = replicate_species_tensors(
        b,
        n_sp_nodes,
        &x_sp_single,
        &sp_child_norm_src_s,
        &sp_child_norm_dst_s,
        &sp_child_ew_s,
        &sp_parent_norm_src_s,
        &sp_parent_norm_dst_s,
        &sp_parent_ew_s,
    );

    // Compute species varlen attention metadata
    let (cu_sp, max_sp) = compute_varlen_metadata(&sp_sizes);

    // 7. Collate task tensors (includes gene GCN norm + varlen metadata)
    let map_c = collate_task_tensors(&map_tensors);
    let evt_c = if enable_event {
        Some(collate_task_tensors(&evt_tensors))
    } else {
        None
    };
    let root_c = if enable_root {
        Some(collate_task_tensors(&root_tensors))
    } else {
        None
    };

    Ok(AssembledBatch {
        sp_x,
        sp_child_src,
        sp_child_dst,
        sp_child_ew,
        sp_parent_src,
        sp_parent_dst,
        sp_parent_ew,
        sp_ptr,
        sp_sizes,
        sp_batch,
        cu_sp,
        max_sp,
        map_c,
        evt_c,
        root_c,
    })
}

/// Write an assembled batch as the flat dict of numpy arrays `build_otf_batch` returns.
#[cfg(feature = "python")]
fn batch_to_py_dict(py: Python, batch: &AssembledBatch) -> PyResult<PyObject> {
    use numpy::PyArray1;
    use pyo3::types::PyDict;
    let AssembledBatch {
        sp_x,
        sp_child_src,
        sp_child_dst,
        sp_child_ew,
        sp_parent_src,
        sp_parent_dst,
        sp_parent_ew,
        sp_ptr,
        sp_sizes,
        sp_batch,
        cu_sp,
        max_sp,
        map_c,
        evt_c,
        root_c,
    } = batch;

    let result = PyDict::new(py);

    let edge_2d = |src: &[i32], dst: &[i32], name: &str| -> PyResult<PyObject> {
        use numpy::ndarray::Array2;
        use numpy::ToPyArray;
        let n = src.len();
        let mut flat = Vec::with_capacity(2 * n);
        flat.extend_from_slice(src);
        flat.extend_from_slice(dst);
        let arr = Array2::from_shape_vec([2, n], flat)
            .map_err(|e| PyValueError::new_err(format!("{}: {}", name, e)))?;
        Ok(arr.to_pyarray(py).into_any().unbind())
    };

    // Species (GCN-normalized edges with self-loops)
    result.set_item("sp_x", PyArray1::from_slice(py, &sp_x))?;
    result.set_item(
        "sp_child_ei",
        edge_2d(&sp_child_src, &sp_child_dst, "sp_child_ei")?,
    )?;
    result.set_item("sp_child_ew", PyArray1::from_slice(py, &sp_child_ew))?;
    result.set_item(
        "sp_parent_ei",
        edge_2d(&sp_parent_src, &sp_parent_dst, "sp_parent_ei")?,
    )?;
    result.set_item("sp_parent_ew", PyArray1::from_slice(py, &sp_parent_ew))?;
    result.set_item("sp_ptr", PyArray1::from_slice(py, &sp_ptr))?;
    result.set_item("sp_sizes", PyArray1::from_slice(py, &sp_sizes))?;
    result.set_item("sp_batch", PyArray1::from_slice(py, &sp_batch))?;
    result.set_item("cu_sp", PyArray1::from_slice(py, &cu_sp))?;
    result.set_item("max_sp", *max_sp)?;

    // Helper: write one collated task into result dict under a given prefix
    let write_task = |c: &CollatedTask, prefix: &str| -> PyResult<()> {
        result.set_item(
            format!("{}_gene_x", prefix),
            PyArray1::from_slice(py, &c.gene_x),
        )?;
        result.set_item(
            format!("{}_gene_y", prefix),
            PyArray1::from_slice(py, &c.gene_y),
        )?;
        result.set_item(
            format!("{}_event", prefix),
            PyArray1::from_slice(py, &c.event),
        )?;
        result.set_item(
            format!("{}_event_true", prefix),
            PyArray1::from_slice(py, &c.event_true),
        )?;
        result.set_item(
            format!("{}_is_leaf", prefix),
            PyArray1::from_slice(py, &c.is_leaf),
        )?;
        result.set_item(
            format!("{}_frontier_mask", prefix),
            PyArray1::from_slice(py, &c.frontier_mask),
        )?;
        result.set_item(
            format!("{}_mask_label_node", prefix),
            PyArray1::from_slice(py, &c.mask_label_node),
        )?;
        result.set_item(
            format!("{}_gene_ei", prefix),
            edge_2d(
                &c.gene_ei_src,
                &c.gene_ei_dst,
                &format!("{}_gene_ei", prefix),
            )?,
        )?;
        result.set_item(
            format!("{}_gene_ew", prefix),
            PyArray1::from_slice(py, &c.gene_ew),
        )?;
        result.set_item(
            format!("{}_g_dir_edge", prefix),
            edge_2d(
                &c.g_dir_src,
                &c.g_dir_dst,
                &format!("{}_g_dir_edge", prefix),
            )?,
        )?;
        result.set_item(
            format!("{}_true_root_index", prefix),
            PyArray1::from_slice(py, &c.true_root_index),
        )?;
        result.set_item(
            format!("{}_g_ptr", prefix),
            PyArray1::from_slice(py, &c.g_ptr),
        )?;
        result.set_item(
            format!("{}_g_sizes", prefix),
            PyArray1::from_slice(py, &c.g_sizes),
        )?;
        result.set_item(
            format!("{}_g_batch", prefix),
            PyArray1::from_slice(py, &c.g_batch),
        )?;
        result.set_item(
            format!("{}_root_edges_ptr", prefix),
            PyArray1::from_slice(py, &c.root_edges_ptr),
        )?;
        result.set_item(
            format!("{}_cu_g", prefix),
            PyArray1::from_slice(py, &c.cu_g),
        )?;
        result.set_item(format!("{}_max_g", prefix), c.max_g)?;
        Ok(())
    };

    write_task(map_c, "map")?;
    if let Some(c) = evt_c.as_ref() {
        write_task(c, "evt")?;
    }
    if let Some(c) = root_c.as_ref() {
        write_task(c, "root")?;
    }

    Ok(result.into())
}

/// Compute GCN normalization on edge indices.
///
/// Adds self-loops and computes D^{-1/2} A D^{-1/2} edge weights.
/// Matches PyG's `gcn_norm(edge_index, None, num_nodes, improved=False,
/// add_self_loops=True, flow="source_to_target")`.
///
/// Parameters
/// ----------
/// edge_index : numpy array of shape (2, E), int32
/// num_nodes : int
///
/// Returns (edge_index_with_self_loops, edge_weights) as numpy arrays.
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (edge_index, num_nodes))]
pub fn compute_gcn_norm(
    py: Python,
    edge_index: &Bound<'_, numpy::PyArray2<i32>>,
    num_nodes: usize,
) -> PyResult<(PyObject, PyObject)> {
    use numpy::ndarray::Array2;
    use numpy::ToPyArray;
    use numpy::{PyArray1, PyArrayMethods, PyUntypedArrayMethods};

    let shape = edge_index.shape();
    if shape[0] != 2 {
        return Err(PyValueError::new_err(format!(
            "compute_gcn_norm: edge_index must have shape (2, E), got ({}, {})",
            shape[0], shape[1]
        )));
    }

    let ei = unsafe { edge_index.as_array() };
    let src: Vec<i32> = ei.row(0).to_vec();
    let dst: Vec<i32> = ei.row(1).to_vec();

    for (&s, &d) in src.iter().zip(dst.iter()) {
        if s < 0 || d < 0 || s as usize >= num_nodes || d as usize >= num_nodes {
            return Err(PyValueError::new_err(format!(
                "compute_gcn_norm: edge indices must be in [0, {}), got ({}, {})",
                num_nodes, s, d
            )));
        }
    }

    let (new_src, new_dst, weights) = gcn_norm_internal(&src, &dst, num_nodes);

    let n = new_src.len();
    let mut flat = Vec::with_capacity(2 * n);
    flat.extend_from_slice(&new_src);
    flat.extend_from_slice(&new_dst);
    let arr = Array2::from_shape_vec([2, n], flat)
        .map_err(|e| PyValueError::new_err(format!("compute_gcn_norm: {}", e)))?;

    let ei_out = arr.to_pyarray(py).into_any().unbind();
    let ew_out = PyArray1::from_slice(py, &weights).into_any().unbind();
    Ok((ei_out, ew_out))
}

/// Build a batched dict of numpy arrays for inference from a base_sample dict.
///
/// Replaces the Python get_sample() + collate() path. Builds task tensors,
/// collates n_copies, applies GCN norm and computes varlen metadata.
/// Returns a flat numpy dict in the same format as build_otf_batch().
///
/// Only mapping task tensors are returned (inference doesn't need separate evt/root batches).
#[cfg(feature = "python")]
#[pyfunction]
#[pyo3(signature = (base_sample, n_copies, seed, sample_order))]
pub fn build_inference_batch(
    py: Python,
    base_sample: &Bound<'_, pyo3::types::PyDict>,
    n_copies: usize,
    seed: u64,
    sample_order: &str,
) -> PyResult<PyObject> {
    use numpy::PyArray1;
    use pyo3::types::PyDict;

    // Parse the base_sample dict into RustBaseSample
    let base = parse_base_sample_dict(base_sample)?;

    // Build species name -> 1-based ID mapping
    let mut sp_name_to_id: HashMap<String, i32> = HashMap::new();
    for (i, name) in base.species_names.iter().enumerate() {
        sp_name_to_id.insert(name.clone(), (i + 1) as i32);
    }

    let n_sp_nodes = base.species_names.len();
    let sample_order_owned = sample_order.to_owned();

    let result_or_err = py.allow_threads(move || -> Result<_, String> {
        let sample_order: &str = &sample_order_owned;

        // Build species tensors (single copy)
        let x_sp_single: Vec<i32> = base
            .species_names
            .iter()
            .map(|name| sp_name_to_id[name])
            .collect();

        let mut sp_child_src_s: Vec<i32> = Vec::new();
        let mut sp_child_dst_s: Vec<i32> = Vec::new();
        let mut sp_parent_src_s: Vec<i32> = Vec::new();
        let mut sp_parent_dst_s: Vec<i32> = Vec::new();

        // Build species name to index mapping
        let mut sp_name_to_idx: HashMap<String, usize> = HashMap::new();
        for (i, name) in base.species_names.iter().enumerate() {
            sp_name_to_idx.insert(name.clone(), i);
        }

        for (parent_name, children) in &base.sp_children {
            if let Some(&pi) = sp_name_to_idx.get(parent_name) {
                for child_name in children {
                    if let Some(&ci) = sp_name_to_idx.get(child_name) {
                        sp_child_src_s.push(pi as i32);
                        sp_child_dst_s.push(ci as i32);
                        sp_parent_src_s.push(ci as i32);
                        sp_parent_dst_s.push(pi as i32);
                    }
                }
            }
        }

        // GCN norm on species edges (single copy)
        let (sp_child_norm_src_s, sp_child_norm_dst_s, sp_child_ew_s) =
            gcn_norm_internal(&sp_child_src_s, &sp_child_dst_s, n_sp_nodes);
        let (sp_parent_norm_src_s, sp_parent_norm_dst_s, sp_parent_ew_s) =
            gcn_norm_internal(&sp_parent_src_s, &sp_parent_dst_s, n_sp_nodes);

        // Build mapping task tensors for each copy
        let mut map_tensors: Vec<TaskTensors> = Vec::with_capacity(n_copies);
        for copy_idx in 0..n_copies {
            let copy_seed = seed.wrapping_add(copy_idx as u64 * 1000003);
            let mut rng = StdRng::seed_from_u64(copy_seed);
            // Inference must always operate on the full reconstructed tree
            // (unrooted, all internal nodes present). Using the training-time
            // partial-coloring path here creates variable-size copies, which
            // breaks batched inference reshapes on the Python side.
            let t = build_task_tensors_internal(
                &base,
                &sp_name_to_id,
                &mut rng,
                false,
                true,
                sample_order,
            )?;
            map_tensors.push(t);
        }

        // Collate
        let map_c = collate_task_tensors(&map_tensors);

        // Replicate species B times
        let b = n_copies;
        let ReplicatedSpeciesTensors {
            sp_x,
            sp_child_src,
            sp_child_dst,
            sp_child_ew,
            sp_parent_src,
            sp_parent_dst,
            sp_parent_ew,
            sp_batch,
            sp_sizes,
            sp_ptr,
        } = replicate_species_tensors(
            b,
            n_sp_nodes,
            &x_sp_single,
            &sp_child_norm_src_s,
            &sp_child_norm_dst_s,
            &sp_child_ew_s,
            &sp_parent_norm_src_s,
            &sp_parent_norm_dst_s,
            &sp_parent_ew_s,
        );

        let (cu_sp, max_sp) = compute_varlen_metadata(&sp_sizes);

        Ok((
            sp_x,
            sp_child_src,
            sp_child_dst,
            sp_child_ew,
            sp_parent_src,
            sp_parent_dst,
            sp_parent_ew,
            sp_ptr,
            sp_sizes,
            sp_batch,
            cu_sp,
            max_sp,
            map_c,
        ))
    });

    let (
        sp_x,
        sp_child_src,
        sp_child_dst,
        sp_child_ew,
        sp_parent_src,
        sp_parent_dst,
        sp_parent_ew,
        sp_ptr,
        sp_sizes,
        sp_batch,
        cu_sp,
        max_sp,
        map_c,
    ) = result_or_err.map_err(PyValueError::new_err)?;

    let result = PyDict::new(py);

    let edge_2d = |src: &[i32], dst: &[i32], name: &str| -> PyResult<PyObject> {
        use numpy::ndarray::Array2;
        use numpy::ToPyArray;
        let n = src.len();
        let mut flat = Vec::with_capacity(2 * n);
        flat.extend_from_slice(src);
        flat.extend_from_slice(dst);
        let arr = Array2::from_shape_vec([2, n], flat)
            .map_err(|e| PyValueError::new_err(format!("{}: {}", name, e)))?;
        Ok(arr.to_pyarray(py).into_any().unbind())
    };

    // Species
    result.set_item("sp_x", PyArray1::from_slice(py, &sp_x))?;
    result.set_item(
        "sp_child_ei",
        edge_2d(&sp_child_src, &sp_child_dst, "sp_child_ei")?,
    )?;
    result.set_item("sp_child_ew", PyArray1::from_slice(py, &sp_child_ew))?;
    result.set_item(
        "sp_parent_ei",
        edge_2d(&sp_parent_src, &sp_parent_dst, "sp_parent_ei")?,
    )?;
    result.set_item("sp_parent_ew", PyArray1::from_slice(py, &sp_parent_ew))?;
    result.set_item("sp_ptr", PyArray1::from_slice(py, &sp_ptr))?;
    result.set_item("sp_sizes", PyArray1::from_slice(py, &sp_sizes))?;
    result.set_item("sp_batch", PyArray1::from_slice(py, &sp_batch))?;
    result.set_item("cu_sp", PyArray1::from_slice(py, &cu_sp))?;
    result.set_item("max_sp", max_sp)?;

    // Mapping task (only task needed for inference)
    let c = &map_c;
    result.set_item("map_gene_x", PyArray1::from_slice(py, &c.gene_x))?;
    result.set_item("map_gene_y", PyArray1::from_slice(py, &c.gene_y))?;
    result.set_item("map_event", PyArray1::from_slice(py, &c.event))?;
    result.set_item("map_event_true", PyArray1::from_slice(py, &c.event_true))?;
    result.set_item("map_is_leaf", PyArray1::from_slice(py, &c.is_leaf))?;
    result.set_item(
        "map_frontier_mask",
        PyArray1::from_slice(py, &c.frontier_mask),
    )?;
    result.set_item(
        "map_mask_label_node",
        PyArray1::from_slice(py, &c.mask_label_node),
    )?;
    result.set_item(
        "map_gene_ei",
        edge_2d(&c.gene_ei_src, &c.gene_ei_dst, "map_gene_ei")?,
    )?;
    result.set_item("map_gene_ew", PyArray1::from_slice(py, &c.gene_ew))?;
    result.set_item(
        "map_g_dir_edge",
        edge_2d(&c.g_dir_src, &c.g_dir_dst, "map_g_dir_edge")?,
    )?;
    result.set_item(
        "map_true_root_index",
        PyArray1::from_slice(py, &c.true_root_index),
    )?;
    result.set_item("map_g_ptr", PyArray1::from_slice(py, &c.g_ptr))?;
    result.set_item("map_g_sizes", PyArray1::from_slice(py, &c.g_sizes))?;
    result.set_item("map_g_batch", PyArray1::from_slice(py, &c.g_batch))?;
    result.set_item(
        "map_root_edges_ptr",
        PyArray1::from_slice(py, &c.root_edges_ptr),
    )?;
    result.set_item("map_cu_g", PyArray1::from_slice(py, &c.cu_g))?;
    result.set_item("map_max_g", c.max_g)?;

    Ok(result.into())
}
