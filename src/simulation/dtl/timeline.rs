//! Species alive during each time interval. Each branch enters and leaves
//! once. Store these changes rather than an entire list for every interval.

use super::copies::Ranks;
use super::weights::WeightTree;
use crate::metric_functions::LcaTable;
use crate::node::FlatTree;
use rand::Rng;
use std::sync::OnceLock;

pub(super) struct Timeline {
    depths: Vec<f64>,
    // Crossing depths[i] toggles changes[offsets[i]..offsets[i+1]].
    offsets: Vec<usize>,
    changes: Vec<usize>,
    words: usize,
    clades: OnceLock<Clades>,
}

impl Timeline {
    pub fn new(tree: &FlatTree, depths: Vec<f64>) -> Self {
        let mut offsets = vec![0; depths.len() + 1];
        let mut spans = Vec::with_capacity(tree.nodes.len());
        for (species, node) in tree.nodes.iter().enumerate() {
            let end = node.depth.expect("validated by generate_events_from_tree");
            // Match find_contemporaneity even when subtracting the branch
            // length differs from the parent's depth by a rounding error.
            let i = tree.find_closest_index(&depths, end - node.length);
            let j = tree.find_closest_index(&depths, end);
            if i < j {
                spans.push((species, i, j));
                offsets[i + 1] += 1;
                offsets[j + 1] += 1;
            }
        }
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        let mut changes = vec![0; 2 * spans.len()];
        let mut next = offsets.clone();
        for (species, i, j) in spans {
            for at in [i, j] {
                changes[next[at]] = species;
                next[at] += 1;
            }
        }
        Self {
            depths,
            offsets,
            changes,
            words: tree.nodes.len().div_ceil(64),
            clades: OnceLock::new(),
        }
    }

    pub fn cursor(&self) -> Cursor<'_> {
        Cursor {
            timeline: self,
            interval: 0,
            bits: vec![0; self.words],
            count: 0,
            // On small trees a short scan beats maintaining a second index.
            ranks: (self.words > 64).then(|| Ranks::new(self.words)),
            branch_index: None,
        }
    }

    /// Per-species branch rates are added in species order to preserve exact
    /// floating-point sums. Uniform rates and the per-gene model skip this.
    pub fn interval_rates(&self, rates: &[f64]) -> Vec<f64> {
        // Equal totals are common even when event proportions vary by
        // branch. Sum each prefix once, in exactly the same order as the
        // general path. Multiplication by the count would round differently.
        if let Some(&rate) = rates.first().filter(|&&r| rates.iter().all(|&x| x == r)) {
            let mut cursor = self.cursor();
            let mut prefix = vec![0.0];
            return self
                .depths
                .iter()
                .map(|&time| {
                    cursor.advance(time);
                    while prefix.len() <= cursor.count {
                        prefix.push(prefix[prefix.len() - 1] + rate);
                    }
                    prefix[cursor.count]
                })
                .collect();
        }
        // A lane is one time interval. Most species are either present
        // or absent for the entire block. Visit each species just once per
        // block while retaining the scalar addition order in every lane.
        const LANES: usize = u32::BITS as usize;
        let mut masks = vec![0_u32; rates.len()];
        let mut occupied = vec![0_u64; self.words];
        let mut rates_by_interval = Vec::with_capacity(self.depths.len());
        for start in (0..self.depths.len()).step_by(LANES) {
            let end = (start + LANES).min(self.depths.len());
            // At depth i the boundary at i - 1 has just been crossed.
            for i in start.max(1)..end {
                for &sp in &self.changes[self.offsets[i - 1]..self.offsets[i]] {
                    masks[sp] ^= u32::MAX << (i - start);
                    occupied[sp / 64] |= 1 << (sp % 64);
                }
            }
            // Match the identity used by Iterator::sum for f64.
            let mut sums = [-0.0; LANES];
            for (word, &active) in occupied.iter().enumerate() {
                let mut bits = active;
                while bits != 0 {
                    let sp = word * 64 + bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let mask = masks[sp];
                    let rate = rates[sp];
                    if mask == u32::MAX {
                        for sum in &mut sums {
                            *sum += rate;
                        }
                    } else {
                        for (lane, sum) in sums.iter_mut().enumerate() {
                            if mask & (1 << lane) != 0 {
                                *sum += rate;
                            }
                        }
                    }
                }
            }
            rates_by_interval.extend_from_slice(&sums[..end - start]);
            // Carry the last lane into the next block. Only changed
            // species need updating. Multiple toggles are harmless here.
            for &sp in &self.changes[self.offsets[start.saturating_sub(1)]..self.offsets[end - 1]] {
                if masks[sp] & (1 << (LANES - 1)) == 0 {
                    masks[sp] = 0;
                    occupied[sp / 64] &= !(1 << (sp % 64));
                } else {
                    masks[sp] = u32::MAX;
                }
            }
        }
        rates_by_interval
    }
}

pub(super) struct Cursor<'a> {
    timeline: &'a Timeline,
    pub interval: usize,
    bits: Vec<u64>,
    pub count: usize,
    ranks: Option<Ranks>,
    branch_index: Option<(usize, WeightTree)>,
}

impl Cursor<'_> {
    /// Time increases monotonically. An event exactly on a boundary still
    /// belongs to the preceding interval, including at the final depth.
    pub fn advance(&mut self, time: f64) {
        let t = self.timeline;
        while self.interval + 1 < t.depths.len() && t.depths[self.interval].total_cmp(&time).is_lt()
        {
            for &sp in &t.changes[t.offsets[self.interval]..t.offsets[self.interval + 1]] {
                let i = sp / 64;
                let bit = 1 << (sp % 64);
                self.bits[i] ^= bit;
                if self.bits[i] & bit != 0 {
                    self.count += 1;
                    if let Some(ranks) = &mut self.ranks {
                        ranks.add(i, 1);
                    }
                } else {
                    self.count -= 1;
                    if let Some(ranks) = &mut self.ranks {
                        ranks.subtract(i, 1);
                    }
                }
            }
            self.interval += 1;
        }
    }

    pub fn species(&self) -> impl Iterator<Item = usize> + '_ {
        self.bits.iter().enumerate().flat_map(|(i, &word)| {
            let mut bits = word;
            std::iter::from_fn(move || {
                if bits == 0 {
                    return None;
                }
                let sp = i * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                Some(sp)
            })
        })
    }

    /// Catch up with changes since the last per-species branch draw. The
    /// per-gene model and scalar rates never maintain this extra index.
    pub fn weighted_species(&mut self, rates: &[f64], mut threshold: f64) -> Option<usize> {
        if self.branch_index.is_none() {
            self.branch_index = WeightTree::for_size(rates.len()).map(|tree| (0, tree));
        }
        if let Some((previous, tree)) = &mut self.branch_index {
            let t = self.timeline;
            for &sp in &t.changes[t.offsets[*previous]..t.offsets[self.interval]] {
                let active = self.bits[sp / 64] & (1 << (sp % 64)) != 0;
                tree.set(sp, if active { rates[sp] } else { 0.0 });
            }
            *previous = self.interval;
            if let Some((species, _, _)) = tree.locate(threshold) {
                return Some(species);
            }
        }
        let mut last = None;
        for species in self.species() {
            last = Some(species);
            let rate = rates[species];
            if rate <= 0.0 {
                continue;
            }
            if threshold < rate {
                break;
            }
            threshold -= rate;
        }
        last
    }

    /// Draw the same rank as filtering a list sorted by species index. The
    /// donor can be absent, for example on a zero-length boundary.
    pub fn uniform(&self, donor: Option<usize>, rng: &mut impl Rng) -> Option<usize> {
        self.choose_by_rank(donor, |count| rng.gen_range(0..count))
    }

    fn choose_by_rank(
        &self,
        donor: Option<usize>,
        draw: impl FnOnce(usize) -> usize,
    ) -> Option<usize> {
        let skip = donor.filter(|&sp| self.bits[sp / 64] & (1 << (sp % 64)) != 0);
        let count = self.count - usize::from(skip.is_some());
        if count == 0 {
            return None;
        }
        let mut rank = draw(count);
        if let Some(ranks) = &self.ranks {
            if let Some(sp) = skip {
                let before = self.bits[sp / 64] & ((1 << (sp % 64)) - 1);
                let donor_rank = ranks.prefix(sp / 64) + before.count_ones() as usize;
                rank += usize::from(rank >= donor_rank);
            }
            let (block, slot) = ranks.select(rank);
            return Some(block * 64 + select_bit(self.bits[block], slot));
        }
        for (i, &word) in self.bits.iter().enumerate() {
            let mut bits = word;
            if let Some(sp) = skip {
                if sp / 64 == i {
                    bits &= !(1 << (sp % 64));
                }
            }
            let n = bits.count_ones() as usize;
            if rank < n {
                return Some(i * 64 + select_bit(bits, rank));
            }
            rank -= n;
        }
        unreachable!("rank is smaller than the number of eligible species")
    }
}

fn select_bit(mut bits: u64, rank: usize) -> usize {
    for _ in 0..rank {
        bits &= bits - 1;
    }
    bits.trailing_zeros() as usize
}

/// Each clade is one contiguous range in preorder. Derive parents from
/// the same child links as the LCA table, including on user-built trees.
#[derive(Clone, Default)]
struct Clade {
    range: std::ops::Range<usize>,
    parent: usize,
    level: usize,
}

struct Clades {
    branches: Vec<Clade>,
    species: Vec<usize>,
    sparse: OnceLock<LcaTable>,
}

impl Clades {
    fn new(tree: &FlatTree) -> Self {
        let n = tree.nodes.len();
        let mut branches = vec![Clade::default(); n];
        let mut species = Vec::with_capacity(n);
        let mut stack = vec![(tree.root, tree.root, 0, true)];
        while let Some((id, parent, level, entering)) = stack.pop() {
            if entering {
                branches[id].range.start = species.len();
                branches[id].parent = parent;
                branches[id].level = level;
                species.push(id);
                stack.push((id, parent, level, false));
                let node = &tree.nodes[id];
                for child in [node.right_child, node.left_child].into_iter().flatten() {
                    stack.push((child, id, level + 1, true));
                }
            } else {
                branches[id].range.end = species.len();
            }
        }
        Self {
            branches,
            species,
            sparse: OnceLock::new(),
        }
    }

    /// Ascend from the donor, assigning a weight index to each newly
    /// covered part of its ancestors' clades. Write each position once.
    fn fill(
        &self,
        donor: usize,
        weight: impl Fn(usize) -> f64,
        positions: &mut [u8],
        levels: &mut [f64],
    ) {
        let mut node = donor;
        let mut covered = &self.branches[donor].range;
        let mut slot = self.branches[donor].level + 1;
        levels[slot] = weight(donor);
        positions[covered.clone()].fill(slot as u8);
        while self.branches[node].parent != node {
            node = self.branches[node].parent;
            let range = &self.branches[node].range;
            slot -= 1;
            levels[slot] = weight(node);
            positions[range.start..covered.start].fill(slot as u8);
            positions[covered.end..range.end].fill(slot as u8);
            covered = range;
        }
    }
}

/// Scratch space for distance-weighted transfers.
#[derive(Default)]
pub(super) struct TransferWeights {
    by_position: Vec<u8>,
    levels: Option<Box<[f64; 256]>>,
    interval: usize,
    candidates: Vec<(usize, f64)>,
}

impl TransferWeights {
    pub fn recipient(
        &mut self,
        alive: &Cursor<'_>,
        tree: &FlatTree,
        time: f64,
        donor: usize,
        alpha: f64,
        rng: &mut impl Rng,
    ) -> Option<usize> {
        // With alpha zero every weight is one. Preserve the weighted
        // sampler's floating draw and its inclusive upper bound. Extremely
        // large branch lengths can overflow the distance calculation, so
        // leave those to the original floating-point path.
        if alpha == 0.0
            && time.abs() <= f64::MAX / 4.0
            && alive.timeline.depths[0] >= -f64::MAX / 4.0
            && *alive.timeline.depths.last().unwrap() <= f64::MAX / 4.0
        {
            return alive.choose_by_rank(Some(donor), |count| {
                let threshold = rng.gen::<f64>() * count as f64;
                (threshold.ceil() as usize).saturating_sub(1)
            });
        }
        if alive.count == 0
            || (alive.count == 1 && alive.bits[donor / 64] & (1 << (donor % 64)) != 0)
        {
            return None;
        }
        let clades = alive.timeline.clades.get_or_init(|| Clades::new(tree));
        // A transfer can only change the gene population. Until the
        // next species boundary the candidate list stays in the same order.
        if self.interval != alive.interval {
            self.interval = alive.interval;
            self.candidates.clear();
            self.candidates.reserve(alive.count);
            self.candidates.extend(
                alive
                    .species()
                    .map(|sp| (clades.branches[sp].range.start, 0.0)),
            );
        }
        let source = &clades.branches[donor];
        let donor_pos = source.range.start;
        let weight = |id: usize| {
            let depth = tree.nodes[id]
                .depth
                .expect("validated by generate_events_from_tree");
            (-alpha * (2.0 * (time - depth))).exp()
        };

        // For very sparse calendars or long paths on unbalanced trees,
        // visit only live recipients. Both paths accumulate by species ID.
        let mut total = 0.0;
        if source.level >= u8::MAX as usize
            || source.level > 2 * alive.count.max(16)
            || (tree.nodes.len() >= 4096 && alive.count < tree.nodes.len() / 64)
        {
            let lca = clades.sparse.get_or_init(|| LcaTable::new(tree));
            for (pos, mass) in &mut self.candidates {
                if *pos != donor_pos {
                    total += weight(lca.lca(donor, clades.species[*pos]));
                }
                *mass = total;
            }
        } else {
            // Only ancestors of this donor can be LCAs. Store their
            // indices in a byte per position. Slot zero excludes the donor.
            let levels = self.levels.get_or_insert_with(|| Box::new([0.0; 256]));
            self.by_position.resize(tree.nodes.len(), 0);
            clades.fill(donor, weight, &mut self.by_position, &mut levels[..]);
            self.by_position[donor_pos] = 0;
            for (pos, mass) in &mut self.candidates {
                total += levels[self.by_position[*pos] as usize];
                *mass = total;
            }
        }
        if total <= 0.0 {
            return None;
        }
        let threshold = rng.gen::<f64>() * total;
        // The donor adds no mass. At threshold zero take the first
        // non-donor even if its own weight has underflowed to zero.
        let i = if threshold == 0.0 {
            usize::from(self.candidates[0].0 == donor_pos)
        } else if threshold.is_nan() {
            // An infinite weight and a zero draw select the last candidate.
            let last = self.candidates.len() - 1;
            last - usize::from(self.candidates[last].0 == donor_pos)
        } else {
            self.candidates
                .partition_point(|&(_, mass)| mass < threshold)
        };
        Some(clades.species[self.candidates[i].0])
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bd::simulate_bd_tree;
    use rand::{rngs::StdRng, RngCore, SeedableRng};

    fn find_time_index(depths: &[f64], time: f64) -> usize {
        let timeline = Timeline {
            depths: depths.to_vec(),
            offsets: vec![0; depths.len() + 1],
            changes: Vec::new(),
            words: 0,
            clades: OnceLock::new(),
        };
        let mut cursor = timeline.cursor();
        cursor.advance(time);
        cursor.interval
    }

    /// Helper: standard subdivision used across all find_time_index tests.
    fn test_depths() -> Vec<f64> {
        vec![0.0, 1.0, 2.0, 3.0, 5.0]
    }

    // ---------------------------------------------------------------
    // find_time_index: exact matches
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_exact_match_at_interior_point() {
        let depths = test_depths();
        // time == depths[2] => should return 2
        assert_eq!(find_time_index(&depths, 2.0), 2);
    }

    #[test]
    fn find_time_index_exact_match_at_each_depth() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, 0.0), 0);
        assert_eq!(find_time_index(&depths, 1.0), 1);
        assert_eq!(find_time_index(&depths, 2.0), 2);
        assert_eq!(find_time_index(&depths, 3.0), 3);
        assert_eq!(find_time_index(&depths, 5.0), 4);
    }

    // ---------------------------------------------------------------
    // find_time_index: between points (higher-index / ceiling behavior)
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_between_points_returns_higher_index() {
        let depths = test_depths();
        // 1.5 is between depths[1]=1.0 and depths[2]=2.0 => should return 2
        assert_eq!(find_time_index(&depths, 1.5), 2);
    }

    #[test]
    fn find_time_index_between_various_points() {
        let depths = test_depths();
        // Between depths[0]=0.0 and depths[1]=1.0
        assert_eq!(find_time_index(&depths, 0.5), 1);
        // Between depths[2]=2.0 and depths[3]=3.0
        assert_eq!(find_time_index(&depths, 2.5), 3);
        // Between depths[3]=3.0 and depths[4]=5.0
        assert_eq!(find_time_index(&depths, 4.0), 4);
    }

    // ---------------------------------------------------------------
    // find_time_index: boundary clamping
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_before_first_depth_returns_zero() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, -0.5), 0);
    }

    #[test]
    fn find_time_index_well_before_first_depth() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, -100.0), 0);
    }

    #[test]
    fn find_time_index_after_last_depth_returns_last_index() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, 10.0), 4);
    }

    #[test]
    fn find_time_index_well_after_last_depth() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, 1_000.0), 4);
    }

    // ---------------------------------------------------------------
    // find_time_index: first and last boundary exact matches
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_at_first_boundary() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, 0.0), 0);
    }

    #[test]
    fn find_time_index_at_last_boundary() {
        let depths = test_depths();
        assert_eq!(find_time_index(&depths, 5.0), 4);
    }

    // ---------------------------------------------------------------
    // find_time_index: edge cases with small arrays
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_single_element() {
        let depths = vec![3.0];
        assert_eq!(find_time_index(&depths, 3.0), 0);
        assert_eq!(find_time_index(&depths, 1.0), 0);
        assert_eq!(find_time_index(&depths, 5.0), 0);
    }

    #[test]
    fn find_time_index_two_elements() {
        let depths = vec![1.0, 4.0];
        assert_eq!(find_time_index(&depths, 1.0), 0);
        assert_eq!(find_time_index(&depths, 4.0), 1);
        assert_eq!(find_time_index(&depths, 2.5), 1);
        assert_eq!(find_time_index(&depths, 0.0), 0);
        assert_eq!(find_time_index(&depths, 5.0), 1);
    }

    // ---------------------------------------------------------------
    // find_time_index: values very close to boundaries
    // ---------------------------------------------------------------

    #[test]
    fn find_time_index_just_above_depth() {
        let depths = test_depths();
        // Just above depths[1]=1.0 should return index 2
        assert_eq!(find_time_index(&depths, 1.0 + 1e-15), 2);
    }

    #[test]
    fn find_time_index_just_below_depth() {
        let depths = test_depths();
        // Just below depths[2]=2.0 should return index 2 (ceiling behavior)
        assert_eq!(find_time_index(&depths, 2.0 - 1e-15), 2);
    }

    #[test]
    fn cursor_matches_explicit_lists_and_uniform_draws() {
        let mut rng = StdRng::seed_from_u64(7);
        for n in [1, 21, 100, 2100] {
            let mut tree = simulate_bd_tree(n, 1.0, 0.3, &mut rng).unwrap();
            if n == 2100 {
                // Exercise the block index without making a quadratic test fixture.
                for (i, node) in tree.nodes.iter_mut().enumerate() {
                    node.depth = Some((i % 8 + 1) as f64);
                    node.length = (i % 3) as f64;
                }
            }
            let mut depths = tree.make_subdivision();
            depths.push(0.);
            depths.sort_by(f64::total_cmp);
            depths.dedup();
            let lists = tree.find_contemporaneity(&depths);
            let timeline = Timeline::new(&tree, depths.clone());
            let mut cursor = timeline.cursor();
            let mut reference = rng.clone();
            for (j, &time) in depths.iter().enumerate() {
                for (t, index) in [(time, j), (time.next_up(), (j + 1).min(depths.len() - 1))] {
                    cursor.advance(t);
                    let live = &lists[index];
                    assert_eq!(cursor.interval, index);
                    assert_eq!(cursor.count, live.len());
                    assert!(cursor.species().eq(live.iter().copied()));
                    for donor in [
                        None,
                        Some(0),
                        live.first().copied(),
                        live.last().copied(),
                        live.get(live.len() / 2).copied(),
                    ] {
                        let eligible: Vec<_> = live
                            .iter()
                            .copied()
                            .filter(|&sp| Some(sp) != donor)
                            .collect();
                        let expected = (!eligible.is_empty())
                            .then(|| eligible[reference.gen_range(0..eligible.len())]);
                        assert_eq!(cursor.uniform(donor, &mut rng), expected);
                    }
                }
            }
            assert_eq!(rng.next_u64(), reference.next_u64());
        }
    }

    #[test]
    fn indexed_species_selection_matches_ordered_scan_after_skipping_intervals() {
        let mut rng = StdRng::seed_from_u64(42);
        let tree = simulate_bd_tree(333, 1., 0.3, &mut rng).unwrap();
        let depths = tree.make_subdivision();
        let rates: Vec<_> = (0..tree.nodes.len())
            .map(|i| (i % 7) as f64 / 10.)
            .collect();
        let timeline = Timeline::new(&tree, depths.clone());
        let mut cursor = timeline.cursor();
        for &time in depths.iter().step_by(7) {
            cursor.advance(time);
            let active: Vec<_> = cursor.species().collect();
            let total: f64 = active.iter().map(|&sp| rates[sp]).sum();
            if total == 0.0 {
                continue;
            }
            for u in [0., rng.gen::<f64>(), 0.5, 1.0f64.next_down()] {
                let mut threshold = u * total;
                let expected = active
                    .iter()
                    .copied()
                    .find(|&sp| {
                        if threshold < rates[sp] {
                            return true;
                        }
                        threshold -= rates[sp];
                        false
                    })
                    .or_else(|| active.last().copied());
                assert_eq!(cursor.weighted_species(&rates, u * total), expected);
            }
        }
        assert!(cursor.branch_index.is_some());
    }

    #[test]
    fn interval_blocks_match_ordered_sums_bit_for_bit() {
        let mut rng = StdRng::seed_from_u64(818);
        for n in [2, 8, 63, 615, 1700] {
            let tree = simulate_bd_tree(n, 1., 0.3, &mut rng).unwrap();
            let depths = tree.make_subdivision();
            let timeline = Timeline::new(&tree, depths);
            let rates: Vec<_> = (0..tree.nodes.len())
                .map(|i| match i % 11 {
                    1 => 0.,
                    2 => 1.0e-12,
                    3 => 1.0e12,
                    _ => rng.gen::<f64>(),
                })
                .collect();
            let actual = timeline.interval_rates(&rates);
            assert_eq!(actual.len(), timeline.depths.len());
            let mut cursor = timeline.cursor();
            for (&time, sum) in timeline.depths.iter().zip(actual) {
                cursor.advance(time);
                let expected: f64 = cursor.species().map(|sp| rates[sp]).sum();
                assert_eq!(sum.to_bits(), expected.to_bits(), "size {n}, time {time}");
            }
        }
    }

    #[test]
    fn equal_branch_totals_use_the_same_rounding_as_individual_additions() {
        let mut rng = StdRng::seed_from_u64(117);
        let tree = simulate_bd_tree(155, 1., 0.3, &mut rng).unwrap();
        let depths = tree.make_subdivision();
        let timeline = Timeline::new(&tree, depths.clone());
        let lists = tree.find_contemporaneity(&depths);
        for rate in [0., 0.1, 0.7] {
            let totals = timeline.interval_rates(&vec![rate; tree.nodes.len()]);
            for (i, &total) in totals.iter().enumerate() {
                let expected: f64 = lists[i].iter().map(|_| rate).sum();
                assert_eq!(total, expected);
            }
        }
    }

    #[test]
    fn zero_alpha_keeps_inclusive_weighted_boundaries_without_an_lca_table() {
        use rand::rngs::mock::StepRng;
        let mut rng = StdRng::seed_from_u64(71);
        let tree = simulate_bd_tree(5, 1., 0., &mut rng).unwrap();
        let timeline = Timeline::new(&tree, tree.make_subdivision());
        let mut cursor = timeline.cursor();
        let time = *timeline.depths.last().unwrap();
        cursor.advance(time);
        let mut sampler = TransferWeights::default();
        let species: Vec<_> = cursor.species().collect();
        assert_eq!(species.len(), 5);
        for (draw, expected) in [
            (0, species[0]),
            (1 << 63, species[1]),
            (u64::MAX, species[4]),
        ] {
            let mut rng = StepRng::new(draw, 0);
            assert_eq!(
                sampler.recipient(&cursor, &tree, time, species[2], 0., &mut rng),
                Some(expected)
            );
        }
        assert!(timeline.clades.get().is_none());
    }

    #[test]
    fn weighted_draws_match_pairwise_matrix_with_the_same_random_stream() {
        let mut rng = StdRng::seed_from_u64(17);
        let tree = simulate_bd_tree(55, 1., 0.3, &mut rng).unwrap();
        check_weighted_draws(&tree, false);
    }

    #[test]
    fn deep_donors_with_many_live_recipients_use_the_sparse_index() {
        // A ladder with 261 simultaneous tips. The deepest donor has
        // enough candidates for the dense path but too many ancestors.
        let mut rng = StdRng::seed_from_u64(558);
        let mut tree = simulate_bd_tree(261, 1., 0., &mut rng).unwrap();
        assert_eq!(tree.nodes.len(), 521);
        tree.root = 0;
        for (i, node) in tree.nodes.iter_mut().enumerate() {
            node.parent = if i <= 260 {
                i.checked_sub(1)
            } else {
                Some(i - 261)
            };
            node.left_child = (i < 260).then_some(i + 1);
            node.right_child = (i < 260).then_some(i + 261);
            node.length = if i <= 260 { 1.0 } else { (521 - i) as f64 };
        }
        tree.assign_depths();
        check_weighted_draws(&tree, true);
    }

    #[test]
    fn sparse_intervals_on_a_deep_tree_match_the_pairwise_matrix() {
        let mut input = "tip:1".to_owned();
        for i in 0..50 {
            input = format!("({input},s{i}:1.5):1");
        }
        let mut tree = crate::parse_newick(&format!("{input};")).unwrap()[0].to_flat_tree();
        tree.assign_depths();
        check_weighted_draws(&tree, true);
    }

    fn check_weighted_draws(tree: &FlatTree, sparse: bool) {
        let mut rng = StdRng::seed_from_u64(27);
        let depths = tree.make_subdivision();
        let matrix = tree.precompute_lca_depths().unwrap();
        let timeline = Timeline::new(tree, depths.clone());
        let mut cursor = timeline.cursor();
        let mut sampler = TransferWeights::default();
        let mut reference = rng.clone();
        for time in depths {
            cursor.advance(time);
            for donor in cursor.species().take(3) {
                for alpha in [-1., 0., 0.5, 10., 5000.] {
                    let mut sum = 0.;
                    let mut weights = Vec::new();
                    for sp in cursor.species().filter(|&sp| sp != donor) {
                        sum += (-alpha * (2. * (time - matrix[donor][sp]))).exp();
                        weights.push((sp, sum));
                    }
                    let expected = if sum > 0. {
                        let threshold = reference.gen::<f64>() * sum;
                        weights
                            .iter()
                            .find(|(_, w)| *w >= threshold)
                            .map(|&(sp, _)| sp)
                    } else {
                        None
                    };
                    assert_eq!(
                        sampler.recipient(&cursor, tree, time, donor, alpha, &mut rng),
                        expected
                    );
                }
            }
        }
        assert_eq!(
            timeline.clades.get().unwrap().sparse.get().is_some(),
            sparse
        );
        assert_eq!(rng.next_u64(), reference.next_u64());
    }

    #[test]
    fn cached_recipients_skip_the_donor_at_both_ends_of_the_distribution() {
        use rand::rngs::mock::StepRng;
        let mut tree =
            crate::parse_newick("((a:1,b:1):1,(c:1,d:1):1):1;").unwrap()[0].to_flat_tree();
        tree.assign_depths();
        let timeline = Timeline::new(&tree, tree.make_subdivision());
        let mut cursor = timeline.cursor();
        let time = *timeline.depths.last().unwrap();
        cursor.advance(time);
        let ids: Vec<_> = cursor.species().collect();
        assert_eq!(ids.len(), 4);
        let mut sampler = TransferWeights::default();
        let mut zero = StepRng::new(0, 0);
        assert_eq!(
            sampler.recipient(&cursor, &tree, time, ids[0], 1., &mut zero),
            Some(ids[1])
        );
        // A zero draw times an infinite total gives NaN. The ordered
        // reference sampler falls through to the last eligible recipient.
        assert_eq!(
            sampler.recipient(&cursor, &tree, time, ids[3], -f64::MAX, &mut zero),
            Some(ids[2])
        );
    }
}
