//! birth-death simulation functions

use crate::node::{FlatNode, FlatTree};
use crate::simulation::utils::draw_waiting_time;
use rand::Rng;

use super::types::{BDEvent, TreeEvent};

/// Handle extinction event (backward in time: a new lineage appears that will go extinct
/// forward in time).
fn handle_d_bwd<const RECORD: bool>(
    nodes: &mut Vec<FlatNode>,
    active_lineages: &mut Vec<usize>,
    events: &mut Vec<TreeEvent>,
    time: f64,
) {
    let extinct_idx = nodes.len();
    nodes.push(FlatNode {
        name: itoa::Buffer::new().format(extinct_idx).to_owned(),
        left_child: None,
        right_child: None,
        parent: None,
        depth: Some(time),
        length: 0.0,
        bd_event: Some(BDEvent::Extinction),
    });
    active_lineages.push(extinct_idx);

    if RECORD {
        events.push(TreeEvent {
            time,
            node_id: extinct_idx,
            event_type: BDEvent::Extinction,
            child1: None,
            child2: None,
        });
    }
}

/// Handle speciation/coalescence event (backward in time: two lineages merge into one parent).
/// Returns the parent node index.
fn handle_b_bwd<const RECORD: bool, R: Rng>(
    nodes: &mut Vec<FlatNode>,
    active_lineages: &mut Vec<usize>,
    events: &mut Vec<TreeEvent>,
    time: f64,
    rng: &mut R,
) -> usize {
    // Pick two random lineages uniformly and coalesce them
    // Use swap_remove instead of remove for O(1) performance
    let idx1 = rng.gen_range(0..active_lineages.len());
    let child1_idx = active_lineages.swap_remove(idx1);

    let idx2 = rng.gen_range(0..active_lineages.len());
    let child2_idx = active_lineages.swap_remove(idx2);

    // Create parent node (the speciation event)
    let parent_idx = nodes.len();
    nodes.push(FlatNode {
        name: itoa::Buffer::new().format(parent_idx).to_owned(),
        left_child: Some(child1_idx),
        right_child: Some(child2_idx),
        parent: None,
        depth: Some(time),
        length: 0.0, // Will be set when we add its parent
        bd_event: Some(BDEvent::Speciation),
    });

    // Update children to point to parent and set branch lengths
    nodes[child1_idx].parent = Some(parent_idx);
    nodes[child1_idx].length = time - nodes[child1_idx].depth.expect("active lineage has an age");

    nodes[child2_idx].parent = Some(parent_idx);
    nodes[child2_idx].length = time - nodes[child2_idx].depth.expect("active lineage has an age");

    // Parent becomes an active lineage
    active_lineages.push(parent_idx);

    // Record speciation event
    if RECORD {
        events.push(TreeEvent {
            time,
            node_id: parent_idx,
            event_type: BDEvent::Speciation,
            child1: Some(child1_idx),
            child2: Some(child2_idx),
        });
    }

    parent_idx
}

/// Create `n` extant species as leaf nodes at present time (depth = 0).
/// Populates `nodes` and `events`.
fn handle_initial_nodes<const RECORD: bool>(
    n: usize,
    nodes: &mut Vec<FlatNode>,
    events: &mut Vec<TreeEvent>,
) {
    for i in 0..n {
        nodes.push(FlatNode {
            name: itoa::Buffer::new().format(i).to_owned(),
            left_child: None,
            right_child: None,
            parent: None,
            depth: Some(0.0),
            length: 0.0, // Will be set when we add the parent
            bd_event: Some(BDEvent::Leaf),
        });

        if RECORD {
            events.push(TreeEvent {
                time: 0.0,
                node_id: i,
                event_type: BDEvent::Leaf,
                child1: None,
                child2: None,
            });
        }
    }
}

/// Simulates a tree with a fixed number of extant species using the
/// constant rate birth-death backward process (Stadler 2011)
///
/// This implements the EBDP backward algorithm for the simple case of
/// constant rates (no mass extinctions or rate shifts).
///
/// # Arguments
/// * `n` - Number of extant species (must be > 0)
/// * `lambda` - Speciation/birth rate (must be > 0)
/// * `mu` - Extinction/death rate (must be >= 0 and < lambda)
/// * `rng` - Random number generator
///
/// # Returns
/// A tuple containing:
/// - `FlatTree` with `n` extant species simulated under the birth-death process
/// - `Vec<TreeEvent>` list of events that occurred during the simulation
///
/// Node names are integers: 0 to n-1 are extant species, n onwards are other nodes
///
/// # The returned tree needs `assign_depths()`
///
/// This simulation runs backwards from the present, so the returned tree carries
/// *ages before present* in its `depth` field: every present-day leaf is 0.0 and
/// the root holds the largest value. That is the opposite of what the rest of the
/// library means by depth, which is distance from the root.
///
/// Call `assign_depths()` on the returned tree before reading depths or branch
/// lengths, or before handing it to anything that does. Both bindings do this
/// immediately; a caller using this function directly must do it too.
///
/// # Errors
/// Returns an error if:
/// - `n` is 0
/// - `lambda` is not finite or not positive
/// - `mu` is not finite or negative
/// - `lambda <= mu`
///
/// # References
/// Stadler, T. (2011). Simulating trees with a fixed number of extant species.
/// Systematic Biology, 60(5), 676-684.
pub fn simulate_bd_tree_bwd<R: Rng>(
    n: usize,
    lambda: f64,
    mu: f64,
    rng: &mut R,
) -> Result<(FlatTree, Vec<TreeEvent>), String> {
    simulate::<true, _>(n, lambda, mu, rng)
}

/// Simulate a birth-death tree with root-relative depths, without allocating an
/// event log. This gives the same tree and random stream as
/// [`simulate_bd_tree_bwd`] followed by [`FlatTree::assign_depths`].
///
/// Returns an error for the same invalid species counts or rates as
/// [`simulate_bd_tree_bwd`].
pub fn simulate_bd_tree<R: Rng>(
    n: usize,
    lambda: f64,
    mu: f64,
    rng: &mut R,
) -> Result<FlatTree, String> {
    let (mut tree, _) = simulate::<false, _>(n, lambda, mu, rng)?;
    // Backward construction appends each parent after both children. Walking
    // backwards visits parents first, even when some lengths are zero.
    for i in (0..tree.nodes.len()).rev() {
        let parent_depth = tree.nodes[i]
            .parent
            .and_then(|p| tree.nodes[p].depth)
            .unwrap_or(0.0);
        tree.nodes[i].depth = Some(parent_depth + tree.nodes[i].length);
    }
    Ok(tree)
}

fn simulate<const RECORD: bool, R: Rng>(
    n: usize,
    lambda: f64,
    mu: f64,
    rng: &mut R,
) -> Result<(FlatTree, Vec<TreeEvent>), String> {
    if n == 0 {
        return Err("Number of species must be positive".to_string());
    }
    if !lambda.is_finite() || lambda <= 0.0 {
        return Err(format!(
            "Speciation rate must be finite and positive, got {}",
            lambda
        ));
    }
    if !mu.is_finite() || mu < 0.0 {
        return Err(format!(
            "Extinction rate must be finite and non-negative, got {}",
            mu
        ));
    }
    if lambda <= mu {
        return Err(format!(
            "Speciation rate ({}) must be strictly greater than extinction rate ({})",
            lambda, mu
        ));
    }

    // Start at present (time = 0) with n isolated vertices
    let mut time = 0.0;

    // Each extinction adds two nodes. The backward lineage count is a
    // biased random walk from n to zero. Reserve its mean hitting time
    // plus two standard deviations, capped near criticality. The final
    // step creates the stem, so the node count is one less.
    let expected_nodes = if mu == 0.0 {
        2 * n - 1
    } else {
        let r = mu / lambda;
        let drift = 1.0 - r;
        let mean_nodes = 2.0 * n as f64 / drift - 1.0;
        let std_dev = 2.0 * (n as f64 * r * (1.0 + r) / drift.powi(3)).sqrt();
        (mean_nodes + 2.0 * std_dev).min(20.0 * n as f64) as usize
    };

    // The start time is already stored as the backward depth of each node.
    // Allow a few extinctions before the first coalescence.
    let mut active_lineages = Vec::with_capacity(n + if mu > 0.0 { 4 } else { 0 });
    active_lineages.extend(0..n);

    // Build the tree nodes
    let mut nodes: Vec<FlatNode> = Vec::with_capacity(expected_nodes);

    // Track events
    let mut events: Vec<TreeEvent> = Vec::with_capacity(if RECORD { expected_nodes } else { 0 });

    // Create n extant species (leaf nodes) at present
    handle_initial_nodes::<RECORD>(n, &mut nodes, &mut events);

    // Pre-compute constant ratios
    let total_rate = lambda + mu;
    let extinction_prob = mu / total_rate;

    // Simulate backwards in time until we reach the origin
    let root_idx = loop {
        let rate = total_rate * (active_lineages.len() as f64);
        let waiting_time = draw_waiting_time(rate, rng);
        time += waiting_time;

        if rng.gen_bool(extinction_prob) {
            handle_d_bwd::<RECORD>(&mut nodes, &mut active_lineages, &mut events, time);
        } else if active_lineages.len() == 1 {
            // Reached the origin (root of the tree)
            let final_root = active_lineages[0];
            nodes[final_root].length =
                time - nodes[final_root].depth.expect("active lineage has an age");
            break final_root;
        } else {
            handle_b_bwd::<RECORD, _>(&mut nodes, &mut active_lineages, &mut events, time, rng);
        }
    };

    let tree = FlatTree {
        nodes,
        root: root_idx,
    };

    Ok((tree, events))
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    #[test]
    fn tree_only_matches_full_simulation() {
        for (n, mu) in [(1, 0.0), (12, 0.0), (100, 0.3), (35, 0.9)] {
            let mut rng = StdRng::seed_from_u64(42);
            let mut reference = rng.clone();
            let tree = simulate_bd_tree(n, 1.0, mu, &mut rng).unwrap();
            let (mut expected, events) = simulate_bd_tree_bwd(n, 1.0, mu, &mut reference).unwrap();
            expected.assign_depths();
            assert_eq!(rng.next_u64(), reference.next_u64());
            assert_eq!(tree.root, expected.root);
            assert_eq!(tree.nodes.len(), events.len());
            for (a, b) in tree.nodes.iter().zip(&expected.nodes) {
                assert_eq!(a.name, b.name);
                assert_eq!(a.parent, b.parent);
                assert_eq!((a.left_child, a.right_child), (b.left_child, b.right_child));
                assert_eq!(a.bd_event, b.bd_event);
                assert_eq!(a.length.to_bits(), b.length.to_bits());
                assert_eq!(a.depth.map(f64::to_bits), b.depth.map(f64::to_bits));
            }
        }
    }
}
