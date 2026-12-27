//! Measurements on trees: node depths, branch lengths, time slices, lowest
//! common ancestors, and pairwise distances between nodes.

use crate::node::{FlatTree, Node, TraversalOrder};
use std::str::FromStr;

/// Type of distance to compute between nodes.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DistanceType {
    /// Topological distance: number of edges between two nodes
    Topological,
    /// Metric distance: sum of branch lengths along the path
    Metric,
}

impl FromStr for DistanceType {
    type Err = String;

    fn from_str(s: &str) -> Result<Self, Self::Err> {
        match s {
            "topological" => Ok(DistanceType::Topological),
            "metric" => Ok(DistanceType::Metric),
            _ => Err(format!(
                "Unknown distance type '{}'. Valid values: topological, metric",
                s
            )),
        }
    }
}

/// A single pairwise distance entry between two nodes.
#[derive(Clone, Debug)]
pub struct PairwiseDistance<'a> {
    /// Name of the first node
    pub node1: &'a str,
    /// Name of the second node
    pub node2: &'a str,
    /// Distance between the two nodes
    pub distance: f64,
}

impl<'a> PairwiseDistance<'a> {
    /// Convert to CSV row format
    pub fn to_csv_row(&self) -> String {
        use crate::io::csv::csv_field;
        format!(
            "{},{},{}",
            csv_field(self.node1),
            csv_field(self.node2),
            self.distance
        )
    }

    /// CSV header for pairwise distance data
    pub fn csv_header() -> &'static str {
        "node1,node2,distance"
    }
}

/// Row-major upper triangle. Keeping the cursor here also makes skipping
/// rows with Iterator::nth advance the two node indices together.
struct DistanceRows<'a> {
    tree: &'a FlatTree,
    ids: Vec<usize>,
    levels: Vec<usize>,
    ancestors: Option<LcaTable>,
    kind: DistanceType,
    row: usize,
    column: usize,
    remaining: usize,
}

impl Iterator for DistanceRows<'_> {
    type Item = (usize, usize, f64);

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        if self.remaining == 0 {
            return None;
        }
        let (i, j) = (self.ids[self.row], self.ids[self.column]);
        let lca = self.ancestors.as_ref()?.lca(i, j);
        let distance = match self.kind {
            DistanceType::Topological => {
                (self.levels[i] + self.levels[j] - 2 * self.levels[lca]) as f64
            }
            DistanceType::Metric => self.tree.metric_via(i, j, lca),
        };
        self.remaining -= 1;
        self.column += 1;
        if self.column == self.ids.len() {
            self.row += 1;
            self.column = self.row + 1;
        }
        Some((i, j, distance))
    }

    fn size_hint(&self) -> (usize, Option<usize>) {
        (self.remaining, Some(self.remaining))
    }
}

impl ExactSizeIterator for DistanceRows<'_> {}

/// Precomputed structure for O(1) Lowest Common Ancestor (LCA) queries.
///
/// Uses an Euler tour of the tree combined with a sparse table for
/// range minimum queries (RMQ). Preprocessing takes O(n log n) time and space,
/// and each LCA query takes O(1) time.
///
/// This is much faster than the naive `find_lca` method for bulk queries
/// (e.g., `precompute_lca_depths` which performs O(n^2) LCA queries).
pub struct LcaTable {
    /// Euler tour: sequence of node indices visited during DFS
    euler: Vec<usize>,
    /// First visit of each node in the tour.
    first: Vec<usize>,
    /// Minimum first visit in each block of 2^k consecutive tour positions.
    sparse: Vec<Vec<usize>>,
}

impl LcaTable {
    /// Build an LCA lookup table for the given tree.
    ///
    /// Preprocessing is O(n log n) in time and space where n is the number of nodes.
    ///
    /// # Panics
    ///
    /// Panics if the tree has no nodes.
    pub fn new(tree: &FlatTree) -> Self {
        let n = tree.nodes.len();
        assert!(n > 0, "Cannot build LCA table for empty tree");

        let (euler, first) = Self::euler_tour(tree);

        // Between the first visits to u and v, the tour visits their LCA
        // and stays within its subtree. The LCA was discovered before every
        // descendant, so a plain minimum of discovery positions suffices.
        let mut sparse: Vec<Vec<usize>> = vec![euler.iter().map(|&v| first[v]).collect()];
        let mut half = 1;
        while 2 * half <= euler.len() {
            let previous = sparse.last().unwrap();
            let row = previous
                .iter()
                .zip(&previous[half..])
                .map(|(&left, &right)| left.min(right))
                .collect();
            sparse.push(row);
            half *= 2;
        }
        Self {
            euler,
            first,
            sparse,
        }
    }

    /// Find the lowest common ancestor of two nodes in O(1).
    ///
    /// # Panics
    ///
    /// Panics if `u` or `v` are not valid node indices for the tree this table was built from.
    #[inline]
    pub fn lca(&self, u: usize, v: usize) -> usize {
        let (a, b) = (self.first[u], self.first[v]);
        let (start, end) = (a.min(b), a.max(b) + 1);
        // Two possibly overlapping blocks cover [start, end).
        let level = (end - start).ilog2() as usize;
        let row = &self.sparse[level];
        self.euler[row[start].min(row[end - (1 << level)])]
    }

    /// A valid tree visits each edge twice, once in each direction.
    fn euler_tour(tree: &FlatTree) -> (Vec<usize>, Vec<usize>) {
        let n = tree.nodes.len();
        let mut euler = Vec::with_capacity(2 * n - 1);
        let mut first = vec![0; n];
        let mut stack = vec![(tree.root, true)];
        while let Some((idx, entering)) = stack.pop() {
            if entering {
                first[idx] = euler.len();
                let node = &tree.nodes[idx];
                // LIFO order visits the left child first and records the
                // parent again on returning from each child.
                if let Some(right) = node.right_child {
                    stack.push((idx, false));
                    stack.push((right, true));
                }
                if let Some(left) = node.left_child {
                    stack.push((idx, false));
                    stack.push((left, true));
                }
            }
            euler.push(idx);
        }
        (euler, first)
    }
}

impl Node {
    pub fn total_length(&self) -> f64 {
        let mut total_length = 0.0;
        // if add_root_length is False, we want to exclude the first node so we make this False temporarily
        for node in self.iter(TraversalOrder::PreOrder) {
            total_length += node.length;
        }
        total_length
    }
    pub fn zero_root_length(&mut self) {
        self.length = 0.0;
    }
    /// Assigns depths to each node in the tree starting from the current node.
    /// Each node's depth includes its own stem length plus all ancestral stem lengths.
    ///
    /// # Arguments
    /// * `current_depth` - The depth at the parent node (usually 0.0 at the root's parent).
    pub fn assign_depths(&mut self, current_depth: f64) {
        // Include this node's stem length in its depth
        let node_depth = current_depth + self.length;
        self.depth = Some(node_depth);

        if let Some(ref mut left_child) = self.left_child {
            left_child.assign_depths(node_depth);
        }

        if let Some(ref mut right_child) = self.right_child {
            right_child.assign_depths(node_depth);
        }
    }
    /// Updates the lengths of the nodes in a tree based on their depths.
    ///
    /// # Arguments
    /// * `node` - The root node of the tree.
    /// * `parent_depth` - The depth of the parent node.
    ///
    /// # Panics
    ///
    /// Panics if depths have not been assigned (via [`assign_depths`](Self::assign_depths)).
    pub fn depths_to_lengths(&mut self, parent_depth: f64) {
        let depth = self.depth.expect("depths must be assigned before calling depths_to_lengths() - call assign_depths() first");
        self.length = depth - parent_depth;

        if let Some(left_child) = &mut self.left_child {
            left_child.depths_to_lengths(depth);
        }
        if let Some(right_child) = &mut self.right_child {
            right_child.depths_to_lengths(depth);
        }
    }
}

impl FlatTree {
    pub fn total_length(&self) -> f64 {
        let mut total_length = 0.0;
        // if add_root_length is False, we want to exclude the first node so we make this False temporarily
        for node in &self.nodes {
            total_length += node.length;
        }
        total_length
    }
    pub fn zero_root_length(&mut self) {
        self.nodes[self.root].length = 0.0;
    }
    /// Assigns depths to each node in the tree.
    /// Each node's depth includes its own stem length plus all ancestral stem lengths.
    pub fn assign_depths(&mut self) {
        let root_index = self.root;
        // Root depth includes its own stem length
        let root_length = self.nodes[root_index].length;
        self.nodes[root_index].depth = Some(root_length);

        let mut stack = vec![root_index];

        while let Some(node_index) = stack.pop() {
            let current_depth = self.nodes[node_index].depth.expect(
                "depths must be assigned before calling this function - call assign_depths() first",
            );

            // Process left child
            if let Some(left_index) = self.nodes[node_index].left_child {
                let left_length = self.nodes[left_index].length;
                let left_depth = current_depth + left_length;
                self.nodes[left_index].depth = Some(left_depth);
                stack.push(left_index);
            }

            // Process right child
            if let Some(right_index) = self.nodes[node_index].right_child {
                let right_length = self.nodes[right_index].length;
                let right_depth = current_depth + right_length;
                self.nodes[right_index].depth = Some(right_depth);
                stack.push(right_index);
            }
        }
    }
    /// Computes the sorted, deduplicated vector of all node depths in the tree.
    ///
    /// This forms the time subdivision used by [`find_contemporaneity`](Self::find_contemporaneity):
    /// each unique depth value becomes a boundary point between consecutive time intervals.
    ///
    /// # Prerequisites
    ///
    /// Depths must be assigned before calling this method (via [`assign_depths`](Self::assign_depths)).
    ///
    /// # Returns
    ///
    /// A sorted `Vec<f64>` of unique depth values. The first element is always `0.0`
    /// (the root depth), and subsequent elements correspond to speciation, extinction, or
    /// leaf events in increasing order of depth.
    ///
    /// # Example
    ///
    /// For the Newick tree `((A:1,B:2)C:1,D:5)R:0`, after assigning depths the node
    /// depths are `{R:0, C:1, A:2, B:3, D:5}`, so this returns `[0, 1, 2, 3, 5]`.
    pub fn make_subdivision(&self) -> Vec<f64> {
        let mut depths: Vec<f64> = self.nodes.iter().filter_map(|node| node.depth).collect();
        depths.sort_by(|a, b| a.total_cmp(b));
        depths.dedup();
        depths
    }
    /// Computes the vector of time interval durations from the tree's depth subdivision.
    ///
    /// Each entry `intervals[i]` is the duration of the `i`-th time interval, defined as
    /// `depths[i] - depths[i-1]`. A leading zero is prepended so that `intervals` has
    /// the same length as the subdivision vector returned by
    /// [`make_subdivision`](Self::make_subdivision).
    ///
    /// # Returns
    ///
    /// A `Vec<f64>` where:
    /// - `intervals[0]` is always `0.0` (there is no interval before the first depth point).
    /// - `intervals[i]` for `i >= 1` equals `depths[i] - depths[i-1]`.
    ///
    /// # Panics
    ///
    /// Panics (unsigned underflow) if the tree has no assigned depths, because the
    /// subdivision will be empty. Call [`assign_depths`](Self::assign_depths) first.
    ///
    /// # Example
    ///
    /// If the depths are `[0, 1, 2, 3, 5]`, the returned intervals are `[0, 1, 1, 1, 2]`.
    pub fn make_intervals(&self) -> Vec<f64> {
        let depths = self.make_subdivision();
        let mut intervals: Vec<f64> = Vec::with_capacity(depths.len());
        intervals.push(0.0);
        for i in 0..depths.len() - 1 {
            intervals.push(depths[i + 1] - depths[i]);
        }
        intervals
    }
    /// Finds the index in `depths` whose value is closest to `value`.
    ///
    /// Uses binary search for efficiency. When `value` falls exactly between two
    /// depth entries, the earlier (lower) index is preferred. If `value` is outside
    /// the range of `depths`, the nearest boundary index is returned.
    ///
    /// # Arguments
    ///
    /// * `depths` - A sorted slice of depth values (as returned by
    ///   [`make_subdivision`](Self::make_subdivision)).
    /// * `value`  - The depth value to look up.
    ///
    /// # Returns
    ///
    /// The index `i` in `depths` such that `depths[i]` is closest to `value`.
    pub(crate) fn find_closest_index(&self, depths: &[f64], value: f64) -> usize {
        match depths.binary_search_by(|probe| probe.total_cmp(&value)) {
            Ok(idx) => idx,
            Err(idx) => {
                if idx == 0 {
                    0
                } else if idx == depths.len() {
                    depths.len() - 1
                } else {
                    // Determine which of depths[idx - 1] or depths[idx] is closer to the value
                    if (value - depths[idx - 1]).abs() < (value - depths[idx]).abs() {
                        idx - 1
                    } else {
                        idx
                    }
                }
            }
        }
    }

    /// Builds a vector of species lists per time interval, describing which lineages
    /// (branches) are alive during each interval of the tree's time subdivision.
    ///
    /// The time subdivision is the sorted, deduplicated vector of node depths returned
    /// by [`make_subdivision`](Self::make_subdivision). Each consecutive pair of depths
    /// defines an interval: `contemporaneity[j]` contains the node indices of branches
    /// alive during the half-open interval `(depths[j-1], depths[j]]`.
    ///
    /// # Interval convention
    ///
    /// A branch (node) with parent depth `p` and own depth `d` is considered alive in
    /// the slots `(start_index + 1)..=end_index`, where `start_index` and `end_index`
    /// are the closest subdivision indices to `p` and `d` respectively. In other words,
    /// the branch is alive **strictly after** its parent's speciation event up to and
    /// **including** its own event time.
    ///
    /// # Important edge cases
    ///
    /// - **`contemporaneity[0]` is always empty**: there are no events before the root
    ///   depth, so no branch can be alive in the first slot.
    /// - **The root node produces an empty range**: since the root's branch length is
    ///   typically `0.0`, its start and end indices coincide, making
    ///   `(start_index + 1)..=end_index` empty. This is intentional --- the root is a
    ///   speciation point, not a lineage that persists over time.
    /// - **Very short branches**: if a branch is so short that its start and end depths
    ///   round to the same subdivision slot, the range `(start_index + 1)..=end_index`
    ///   is empty and that branch appears in zero intervals.
    ///
    /// # Prerequisites
    ///
    /// Depths must be assigned before calling this method (via
    /// [`assign_depths`](Self::assign_depths)).
    ///
    /// # Arguments
    ///
    /// * `depths` - A sorted slice of time points (depths) representing the subdivision,
    ///   as returned by [`make_subdivision`](Self::make_subdivision).
    ///
    /// # Panics
    ///
    /// Panics if depths have not been assigned (via [`assign_depths`](Self::assign_depths)).
    ///
    /// # Returns
    ///
    /// A `Vec<Vec<usize>>` of the same length as `depths`, where `contemporaneity[j]`
    /// contains the indices of nodes whose branches span the interval ending at
    /// `depths[j]`.
    pub fn find_contemporaneity(&self, depths: &[f64]) -> Vec<Vec<usize>> {
        let mut contemporaneity: Vec<Vec<usize>> = vec![Vec::new(); depths.len()];
        for (i, node) in self.nodes.iter().enumerate() {
            let node_depth = node.depth.expect("depths must be assigned before calling find_contemporaneity() - call assign_depths() first");
            let start_time = node_depth - node.length;
            let end_time = node_depth;

            // Find the indices in the subdivision closest to the node's start and end times.
            let start_index = self.find_closest_index(depths, start_time);
            let end_index = self.find_closest_index(depths, end_time);

            // We don't count the start index because the node is not alive on the interval that ends at the start index.
            for slot in &mut contemporaneity[(start_index + 1)..=end_index] {
                slot.push(i);
            }
        }
        contemporaneity
    }

    /// Finds the lowest common ancestor (LCA) of two nodes.
    ///
    /// # Arguments
    /// * `node_a` - Index of the first node.
    /// * `node_b` - Index of the second node.
    ///
    /// # Returns
    /// The index of the lowest common ancestor.
    pub fn find_lca(&self, node_a: usize, node_b: usize) -> Result<usize, String> {
        let n = self.nodes.len();
        if node_a >= n {
            return Err(format!(
                "node_a index {} is out of bounds (tree has {} nodes)",
                node_a, n
            ));
        }
        if node_b >= n {
            return Err(format!(
                "node_b index {} is out of bounds (tree has {} nodes)",
                node_b, n
            ));
        }

        // Collect ancestors of node_a (including itself)
        let mut ancestors_a = std::collections::HashSet::new();
        let mut current = Some(node_a);
        while let Some(idx) = current {
            ancestors_a.insert(idx);
            current = self.nodes[idx].parent;
        }

        // Walk up from node_b until we find a common ancestor
        let mut current = Some(node_b);
        while let Some(idx) = current {
            if ancestors_a.contains(&idx) {
                return Ok(idx);
            }
            current = self.nodes[idx].parent;
        }

        Err(format!(
            "No common ancestor found for nodes {} and {}",
            node_a, node_b
        ))
    }

    /// Precomputes a matrix of LCA depths for all node pairs.
    ///
    /// Uses an Euler tour + sparse table for O(n log n) preprocessing and O(1) per
    /// LCA query, giving O(n^2) total instead of the naive O(n^2 * h) approach.
    ///
    /// This is used for efficient distance computation during assortative transfer selection.
    /// The distance between two nodes A and B at time t is: `2 * (t - lca_depth[A][B])`
    ///
    /// # Panics
    ///
    /// Panics if the tree has no nodes (via [`LcaTable::new`]).
    ///
    /// # Returns
    /// A symmetric matrix where `result[i][j]` = depth of LCA(i, j).
    pub fn precompute_lca_depths(&self) -> Result<Vec<Vec<f64>>, String> {
        let n = self.nodes.len();
        let lca_table = LcaTable::new(self);
        let mut lca_depths = vec![vec![0.0; n]; n];

        for (i, row) in lca_depths.iter_mut().enumerate() {
            for (j, cell) in row.iter_mut().enumerate().skip(i) {
                let lca = lca_table.lca(i, j);
                let depth = self.nodes[lca].depth.ok_or_else(|| {
                    format!(
                        "Node {} has no assigned depth. Call assign_depths() before computing distances.",
                        lca
                    )
                })?;
                *cell = depth;
            }
        }
        // Fill symmetric lower triangle
        #[allow(clippy::needless_range_loop)]
        for i in 1..n {
            for j in 0..i {
                let val = lca_depths[j][i];
                lca_depths[i][j] = val;
            }
        }

        Ok(lca_depths)
    }

    /// Computes the path from a node to its ancestor.
    ///
    /// # Arguments
    /// * `node_idx` - Index of the starting node
    /// * `ancestor_idx` - Index of the ancestor (must be an ancestor of node_idx)
    ///
    /// # Returns
    /// A vector of node indices representing the path from node to ancestor (inclusive)
    fn path_to_ancestor(&self, node_idx: usize, ancestor_idx: usize) -> Vec<usize> {
        let mut path = vec![node_idx];
        let mut current = node_idx;
        while current != ancestor_idx {
            current = self.nodes[current]
                .parent
                .expect("Node should have parent on path to ancestor");
            path.push(current);
        }
        path
    }

    /// Computes the distance between two nodes.
    ///
    /// # Arguments
    /// * `node_a` - Index of the first node
    /// * `node_b` - Index of the second node
    /// * `distance_type` - Type of distance to compute (Topological or Metric)
    ///
    /// # Panics
    ///
    /// Panics if the parent chain from either node to their LCA is broken (i.e., a node
    /// on the path has no parent). This should not happen on a well-formed tree.
    ///
    /// # Returns
    /// The distance between the two nodes.
    pub fn distance_between(
        &self,
        node_a: usize,
        node_b: usize,
        distance_type: DistanceType,
    ) -> Result<f64, String> {
        if node_a == node_b {
            return Ok(0.0);
        }

        let lca = self.find_lca(node_a, node_b)?;

        match distance_type {
            DistanceType::Topological => {
                // Count edges from node_a to LCA and from node_b to LCA
                let path_a = self.path_to_ancestor(node_a, lca);
                let path_b = self.path_to_ancestor(node_b, lca);
                // Subtract 1 from each because path includes the endpoint
                // Total edges = (nodes_a - 1) + (nodes_b - 1)
                Ok(((path_a.len() - 1) + (path_b.len() - 1)) as f64)
            }
            DistanceType::Metric => Ok(self.metric_via(node_a, node_b, lca)),
        }
    }

    /// Keep the original addition order. Subtracting root distances can
    /// lose precision on short branches below a long stem.
    #[inline]
    fn metric_via(&self, a: usize, b: usize, ancestor: usize) -> f64 {
        let mut distance = 0.0;
        for mut node in [a, b] {
            while node != ancestor {
                distance += self.nodes[node].length;
                node = self.nodes[node]
                    .parent
                    .expect("ancestor lies on the parent chain");
            }
        }
        distance
    }

    /// One LCA index per call, then visit the upper triangle in node order.
    /// The iterator owns the lookup tables, never all pairs.
    pub(crate) fn distance_rows(
        &self,
        kind: DistanceType,
        leaves_only: bool,
    ) -> Result<impl ExactSizeIterator<Item = (usize, usize, f64)> + '_, String> {
        let ids: Vec<_> = self
            .nodes
            .iter()
            .enumerate()
            .filter(|(_, node)| {
                !leaves_only || (node.left_child.is_none() && node.right_child.is_none())
            })
            .map(|(i, _)| i)
            .collect();
        let n = ids.len();
        let pairs = n.checked_mul(n.saturating_sub(1)).ok_or("too many pairs")? / 2;
        let mut levels = vec![usize::MAX; self.nodes.len()];
        // The index follows children and metric summation follows parents.
        // Confirm both traversals describe one tree before combining them.
        if pairs > 0 {
            *levels.get_mut(self.root).ok_or("invalid root")? = 0;
            if self.nodes[self.root].parent.is_some() {
                return Err("root has a parent".into());
            }
            let mut stack = vec![self.root];
            while let Some(i) = stack.pop() {
                let node = &self.nodes[i];
                for child in [node.left_child, node.right_child].into_iter().flatten() {
                    if self.nodes.get(child).and_then(|n| n.parent) != Some(i)
                        || levels[child] != usize::MAX
                    {
                        return Err("invalid parent or child link".into());
                    }
                    levels[child] = levels[i] + 1;
                    stack.push(child);
                }
            }
            if levels.contains(&usize::MAX) {
                return Err("disconnected tree".into());
            }
        }
        Ok(DistanceRows {
            tree: self,
            ids,
            levels,
            ancestors: (pairs != 0).then(|| LcaTable::new(self)),
            kind,
            row: 0,
            column: 1,
            remaining: pairs,
        })
    }

    /// Computes all pairwise distances between nodes in the tree.
    ///
    /// # Arguments
    /// * `distance_type` - Type of distance to compute (Topological or Metric)
    /// * `leaves_only` - If true, only compute distances between leaf nodes
    ///
    /// # Errors
    ///
    /// Returns an error if the requested pairs cannot be counted or the
    /// parent and child links fail to describe a single tree.
    ///
    /// # Returns
    /// One entry for each pair of distinct nodes in increasing index order.
    /// Use [Self::save_pairwise_distances_csv] to stream these rows to disk.
    ///
    /// # Example
    /// ```ignore
    /// let tree = parse_newick("((A:1,B:1):1,C:2):0;").unwrap().to_flat_tree();
    /// let distances = tree.pairwise_distances(DistanceType::Metric, true);
    /// // Returns distances for: (A,B), (A,C), (B,C)  — upper triangle only
    /// ```
    pub fn pairwise_distances(
        &self,
        distance_type: DistanceType,
        leaves_only: bool,
    ) -> Result<Vec<PairwiseDistance<'_>>, String> {
        Ok(self
            .distance_rows(distance_type, leaves_only)?
            .map(|(i, j, distance)| PairwiseDistance {
                node1: &self.nodes[i].name,
                node2: &self.nodes[j].name,
                distance,
            })
            .collect())
    }
}

#[cfg(test)]
mod tests {
    use crate::newick::parse_newick;
    use crate::node::FlatTree;

    /// Helper: parse a Newick string and return a FlatTree with depths assigned.
    fn make_tree(newick: &str) -> FlatTree {
        let mut nodes = parse_newick(newick).unwrap();
        let mut tree = nodes.pop().unwrap().to_flat_tree();
        tree.assign_depths();
        tree
    }

    #[test]
    fn pairwise_rows_preserve_order_and_path_length_rounding() {
        use super::DistanceType::{Metric, Topological};
        for input in [
            "A:0;",
            "((A:1,B:2)X:100000000000000000,C:3)R:0;",
            "((A:0.1,B:0.2)Y:0.3,(C:0.4,D:0.5)X:0.6)R:0;",
        ] {
            let tree = make_tree(input);
            for kind in [Metric, Topological] {
                for leaves in [false, true] {
                    let mut rows = tree.distance_rows(kind, leaves).unwrap();
                    for (i, a) in tree.nodes.iter().enumerate() {
                        for (j, b) in tree.nodes.iter().enumerate().skip(i + 1) {
                            if leaves
                                && [a, b]
                                    .iter()
                                    .any(|n| n.left_child.is_some() || n.right_child.is_some())
                            {
                                continue;
                            }
                            let d = tree.distance_between(i, j, kind).unwrap();
                            assert_eq!(rows.next(), Some((i, j, d)));
                        }
                    }
                    assert_eq!(rows.next(), None);
                }
            }
        }
    }

    #[test]
    fn pairwise_rows_support_skipping_and_check_links_before_writing() {
        use super::DistanceType::Topological;
        let mut tree = make_tree("((A:1,B:1)Y:1,Z:2)X:0;");
        let mut rows = tree.distance_rows(Topological, true).unwrap();
        assert_eq!(rows.len(), 3);
        assert_eq!(rows.nth(1), Some((2, 4, 3.0)));
        assert_eq!(rows.len(), 1);
        assert_eq!(rows.next(), Some((3, 4, 3.0)));
        drop(rows);

        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("distances.csv");
        std::fs::write(&path, "original").unwrap();
        tree.nodes[1].parent = None;
        assert!(tree
            .save_pairwise_distances_csv(&path, Topological, true)
            .is_err());
        assert_eq!(std::fs::read_to_string(path).unwrap(), "original");
        tree.nodes[tree.root].left_child = Some(usize::MAX);
        assert!(tree.distance_rows(Topological, true).is_err());
    }

    #[test]
    fn streamed_distances_escape_each_label() {
        use super::DistanceType::Metric;
        let tree = make_tree("('x,y':1,'a\"b':2)R:0;");
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("pairs.csv");
        tree.save_pairwise_distances_csv(&path, Metric, true)
            .unwrap();
        let bytes = std::fs::read_to_string(path).unwrap();
        let row = tree.pairwise_distances(Metric, true).unwrap()[0].to_csv_row();
        assert_eq!(bytes, format!("node1,node2,distance\n{row}\n"));
        assert!(bytes.contains("\"x,y\""));
        assert!(bytes.contains("\"a\"\"b\""));
    }

    // ----------------------------------------------------------------
    // Test 1: 3-leaf ultrametric tree
    //
    //         R (depth=0, len=0)       index 0
    //        / \
    //       I   C (depth=2, len=2)     I = index 1, C = index 4
    //      / \
    //     A   B (depth=2, len=1)       A = index 2, B = index 3
    //
    // Subdivision (unique depths): [0, 1, 2]
    //
    // Expected contemporaneity:
    //   slot 0 -> []          (no branch is alive at time 0)
    //   slot 1 -> [1, 4]     (I and C alive in (0, 1])
    //   slot 2 -> [2, 3, 4]  (A, B, and C alive in (1, 2])
    // ----------------------------------------------------------------
    #[test]
    fn test_contemporaneity_ultrametric() {
        let tree = make_tree("((A:1,B:1):1,C:2):0;");

        let depths = tree.make_subdivision();
        assert_eq!(depths, vec![0.0, 1.0, 2.0]);

        let contemp = tree.find_contemporaneity(&depths);
        assert_eq!(contemp.len(), 3);

        // Slot 0 is always empty
        assert!(contemp[0].is_empty(), "contemporaneity[0] should be empty");

        // Slot 1: internal node I (index 1) and C (index 4)
        assert_eq!(contemp[1], vec![1, 4]);

        // Slot 2: leaves A (2), B (3), and C (4)
        assert_eq!(contemp[2], vec![2, 3, 4]);
    }

    // ----------------------------------------------------------------
    // Test 2: 3-leaf non-ultrametric tree
    //
    //         R (depth=0, len=0)       index 0
    //        / \
    //       I   C (depth=5, len=5)     I = index 1 (depth=1, len=1), C = index 4
    //      / \
    //     A   B                        A = index 2 (depth=2, len=1)
    //                                  B = index 3 (depth=3, len=2)
    //
    // Subdivision: [0, 1, 2, 3, 5]
    //
    // Expected contemporaneity:
    //   slot 0 -> []              (empty, always)
    //   slot 1 -> [1, 4]         (I and C alive in (0, 1])
    //   slot 2 -> [2, 3, 4]      (A, B, C alive in (1, 2])
    //   slot 3 -> [3, 4]         (B and C alive in (2, 3])
    //   slot 4 -> [4]            (only C alive in (3, 5])
    // ----------------------------------------------------------------
    #[test]
    fn test_contemporaneity_non_ultrametric() {
        let tree = make_tree("((A:1,B:2):1,C:5):0;");

        let depths = tree.make_subdivision();
        assert_eq!(depths, vec![0.0, 1.0, 2.0, 3.0, 5.0]);

        let contemp = tree.find_contemporaneity(&depths);
        assert_eq!(contemp.len(), 5);

        assert!(contemp[0].is_empty(), "contemporaneity[0] should be empty");
        assert_eq!(contemp[1], vec![1, 4]);
        assert_eq!(contemp[2], vec![2, 3, 4]);
        assert_eq!(contemp[3], vec![3, 4]);
        assert_eq!(contemp[4], vec![4]);
    }

    // ----------------------------------------------------------------
    // Test 3: Edge cases — root in no intervals, contemporaneity[0] empty
    //
    // Uses a minimal 2-leaf tree: (A:3,B:3):0;
    //
    //         R (depth=0, len=0)       index 0
    //        / \
    //       A   B (depth=3, len=3)     A = index 1, B = index 2
    //
    // Subdivision: [0, 3]
    //
    // Expected contemporaneity:
    //   slot 0 -> []       (always empty)
    //   slot 1 -> [1, 2]   (A and B alive in (0, 3])
    //
    // Root (index 0) must NOT appear in any slot because its branch
    // length is 0, producing an empty range.
    // ----------------------------------------------------------------
    #[test]
    fn test_contemporaneity_edge_cases() {
        let tree = make_tree("(A:3,B:3):0;");

        let depths = tree.make_subdivision();
        assert_eq!(depths, vec![0.0, 3.0]);

        let contemp = tree.find_contemporaneity(&depths);
        assert_eq!(contemp.len(), 2);

        // contemporaneity[0] is always empty
        assert!(
            contemp[0].is_empty(),
            "contemporaneity[0] should always be empty"
        );

        // Root (index 0) should not appear anywhere
        for (j, slot) in contemp.iter().enumerate() {
            assert!(
                !slot.contains(&tree.root),
                "root should not appear in any interval, but found in slot {}",
                j,
            );
        }

        // The two leaves should be alive in slot 1
        assert_eq!(contemp[1], vec![1, 2]);
    }

    // ----------------------------------------------------------------
    // Supplementary: verify make_intervals consistency
    // ----------------------------------------------------------------
    #[test]
    fn test_make_intervals() {
        let tree = make_tree("((A:1,B:2):1,C:5):0;");
        let intervals = tree.make_intervals();
        assert_eq!(intervals, vec![0.0, 1.0, 1.0, 1.0, 2.0]);
    }

    // ================================================================
    // LcaTable parity tests: compare O(1) LCA vs naive find_lca
    // ================================================================

    use super::LcaTable;

    /// Helper: assert that LcaTable.lca(i, j) == find_lca(i, j) for all node pairs.
    fn assert_lca_parity(tree: &FlatTree) {
        let lca_table = LcaTable::new(tree);
        let n = tree.nodes.len();

        for i in 0..n {
            for j in 0..n {
                let old_lca = tree.find_lca(i, j).unwrap();
                let new_lca = lca_table.lca(i, j);
                assert_eq!(
                    old_lca, new_lca,
                    "LCA mismatch for nodes ({}, {}): naive={}, sparse_table={}",
                    i, j, old_lca, new_lca
                );
            }
        }
    }

    #[test]
    fn test_lca_table_parity_ultrametric() {
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_parity_non_ultrametric() {
        let tree = make_tree("((A:1,B:2):1,C:5):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_parity_caterpillar() {
        // Highly unbalanced (caterpillar) tree
        let tree = make_tree("(A:1,(B:1,(C:1,D:1):1):1):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_parity_large_balanced() {
        // 8-leaf balanced tree
        let tree = make_tree("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_single_node() {
        let tree = make_tree("A:0;");
        let lca_table = LcaTable::new(&tree);
        assert_eq!(lca_table.lca(0, 0), 0);
    }

    #[test]
    fn test_lca_table_two_leaves() {
        let tree = make_tree("(A:1,B:1):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_deep_caterpillar() {
        // Deeply unbalanced: ((((A:1,B:1):1,C:1):1,D:1):1,E:1):0;
        let tree = make_tree("((((A:1,B:1):1,C:1):1,D:1):1,E:1):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_lca_table_varied_branch_lengths() {
        // Non-uniform branch lengths
        let tree = make_tree("((A:0.5,B:3.7):2.1,(C:0.1,D:10.0):0.3):0;");
        assert_lca_parity(&tree);
    }

    #[test]
    fn test_precompute_lca_depths_parity() {
        // Verify that precompute_lca_depths (now using LcaTable) matches
        // individual find_lca calls on a non-trivial tree
        let tree = make_tree("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):0;");

        let lca_depths = tree.precompute_lca_depths().unwrap();

        for (i, row) in lca_depths.iter().enumerate().take(tree.nodes.len()) {
            for (j, lca_depth) in row.iter().enumerate().take(tree.nodes.len()) {
                let lca = tree.find_lca(i, j).unwrap();
                let expected_depth = tree.nodes[lca].depth.unwrap();
                assert!(
                    (*lca_depth - expected_depth).abs() < 1e-10,
                    "LCA depth mismatch for ({}, {}): matrix={}, find_lca={}",
                    i,
                    j,
                    lca_depth,
                    expected_depth
                );
            }
        }
    }

    #[test]
    fn test_precompute_lca_depths_parity_non_ultrametric() {
        let tree = make_tree("((A:0.5,B:3.7):2.1,(C:0.1,D:10.0):0.3):0;");

        let lca_depths = tree.precompute_lca_depths().unwrap();

        for (i, row) in lca_depths.iter().enumerate().take(tree.nodes.len()) {
            for (j, lca_depth) in row.iter().enumerate().take(tree.nodes.len()) {
                let lca = tree.find_lca(i, j).unwrap();
                let expected_depth = tree.nodes[lca].depth.unwrap();
                assert!(
                    (*lca_depth - expected_depth).abs() < 1e-10,
                    "LCA depth mismatch for ({}, {}): matrix={}, find_lca={}",
                    i,
                    j,
                    lca_depth,
                    expected_depth
                );
            }
        }
    }

    #[test]
    fn test_euler_tour_length() {
        // For n nodes, Euler tour should have exactly 2n-1 entries
        let tree = make_tree("(((A:1,B:1):1,(C:1,D:1):1):1,((E:1,F:1):1,(G:1,H:1):1):1):0;");
        let lca_table = LcaTable::new(&tree);
        let n = tree.nodes.len();
        assert_eq!(
            lca_table.euler.len(),
            2 * n - 1,
            "Euler tour length should be 2n-1 = {}, got {}",
            2 * n - 1,
            lca_table.euler.len()
        );
    }

    #[test]
    fn test_euler_tour_first_occurrence() {
        // Every node should appear in the tour at least once,
        // and first[node] should point to that node in the tour
        let tree = make_tree("((A:1,B:1):1,C:2):0;");
        let lca_table = LcaTable::new(&tree);

        for node_idx in 0..tree.nodes.len() {
            assert_eq!(
                lca_table.euler[lca_table.first[node_idx]], node_idx,
                "first[{}] should point to {} in euler tour",
                node_idx, node_idx
            );
        }
    }
}
