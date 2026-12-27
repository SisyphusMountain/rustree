//! Branch-specific selection with the same random draws as an ordered scan.

#[cfg(test)]
use super::copies::Genes;
use super::copies::Population;
use rand::Rng;

pub(super) struct BranchIndex<'a> {
    occupied: Vec<u64>,
    weights: Option<WeightTree>,
    pub rates: &'a [f64],
    pub total_rate: f64,
}

impl<'a> BranchIndex<'a> {
    pub fn new(rates: &'a [f64]) -> Self {
        Self {
            occupied: vec![0; rates.len().div_ceil(64)],
            weights: WeightTree::for_size(rates.len()),
            rates,
            total_rate: 0.0,
        }
    }

    pub fn set(&mut self, species: usize, copies: usize) {
        if let Some(tree) = &mut self.weights {
            tree.set(species, self.rates[species] * copies as f64);
        }
        let bit = 1 << (species % 64);
        if copies == 0 {
            self.occupied[species / 64] &= !bit;
        } else {
            self.occupied[species / 64] |= bit;
        }
    }

    pub fn draw(&self, genes: &[impl Population], rng: &mut impl Rng) -> Option<(usize, usize)> {
        if self.total_rate <= 0.0 {
            return None;
        }
        self.choose(genes, rng.gen::<f64>() * self.total_rate)
    }

    fn choose(&self, genes: &[impl Population], threshold: f64) -> Option<(usize, usize)> {
        if let Some((sp, rest, error)) = self
            .weights
            .as_ref()
            .and_then(|tree| tree.locate(threshold))
        {
            // The interval must also lie entirely within one gene slot.
            let last = genes[sp].size() - 1;
            let rate = self.rates[sp];
            let lo = (((rest - error) / rate) as usize).min(last);
            let hi = (((rest + error) / rate) as usize).min(last);
            if lo == hi {
                return Some((sp, lo));
            }
        }
        self.scan(genes, threshold)
    }

    /// Small trees and draws too close to a floating-point boundary.
    fn scan(&self, genes: &[impl Population], mut threshold: f64) -> Option<(usize, usize)> {
        let mut last = None;
        for (i, &word) in self.occupied.iter().enumerate() {
            let mut bits = word;
            while bits != 0 {
                let species = i * 64 + bits.trailing_zeros() as usize;
                bits &= bits - 1;
                let rate = self.rates[species];
                if rate <= 0.0 {
                    continue;
                }
                let n = genes[species].size();
                let weight = rate * n as f64;
                if threshold < weight {
                    return Some((species, ((threshold / rate) as usize).min(n - 1)));
                }
                threshold -= weight;
                last = Some((species, n - 1));
            }
        }
        last
    }
}

/// A balanced tree of non-negative branch weights. Recompute the path
/// from the new leaf value so rounding errors never accumulate over time.
/// This is only an index. The waiting time and the random threshold always
/// use the same running total as the ordered scan.
pub(super) struct WeightTree {
    sums: Vec<f64>,
    leaves: usize,
}

impl WeightTree {
    /// On small inputs a short linear scan is faster than maintaining a tree.
    pub fn for_size(n: usize) -> Option<Self> {
        if n < 512 {
            return None;
        }
        let leaves = n.next_power_of_two();
        Some(Self {
            sums: vec![0.0; 2 * leaves],
            leaves,
        })
    }

    pub fn set(&mut self, species: usize, weight: f64) {
        let mut i = self.leaves + species;
        // A branch can both enter and leave before the next draw.
        if self.sums[i] == weight {
            return;
        }
        self.sums[i] = weight;
        while i > 1 {
            i /= 2;
            self.sums[i] = self.sums[2 * i] + self.sums[2 * i + 1];
        }
    }

    /// Accept a result only when the ordered scan would choose the same
    /// species. The two paths add or subtract at most n weights
    /// each, with partial sums bounded by the total mass. For n*eps < 1/8
    /// the usual forward error n*eps/(1-n*eps) is below 2*n*eps. Allow
    /// extra room for both paths, the final comparison and subnormals.
    pub fn locate(&self, mut threshold: f64) -> Option<(usize, f64, f64)> {
        let mass = self.sums[1];
        let error = 16.0 * self.leaves as f64 * f64::EPSILON * mass.max(f64::MIN_POSITIVE);
        if !(threshold >= error && threshold < mass - error) {
            return None;
        }
        let mut i = 1;
        while i < self.leaves {
            i *= 2;
            let remaining = threshold - self.sums[i];
            if remaining.abs() <= error {
                return None;
            }
            if remaining > 0.0 {
                threshold = remaining;
                i += 1;
            }
        }
        (threshold > error && threshold < self.sums[i] - error).then_some((
            i - self.leaves,
            threshold,
            error,
        ))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn weighted_index_agrees_with_ordered_scan_at_boundaries_and_after_updates() {
        let mut rng = StdRng::seed_from_u64(42);
        for scale in [1.0, 1e-310, 1e290] {
            let rates: Vec<_> = (0..523)
                .map(|i| match i % 11 {
                    0 => 0.0,
                    1 => scale * 1e-14,
                    _ => rng.gen::<f64>() * scale,
                })
                .collect();
            let mut index = BranchIndex::new(&rates);
            let mut genes = vec![Genes::new(); rates.len()];
            for _ in 0..2000 {
                let i = rng.gen_range(0..rates.len());
                let count = rng.gen_range(0..8);
                genes[i].resize(count, 0);
                index.set(i, count);
                let total = index.weights.as_ref().unwrap().sums[1];
                let draw = rng.gen::<f64>() * total;
                assert_eq!(index.choose(&genes, draw), index.scan(&genes, draw));
            }
            let mut prefix = 0.0;
            for (items, &rate) in genes.iter().zip(&rates) {
                for slot in 0..=items.len() {
                    let edge = prefix + slot as f64 * rate;
                    for draw in [edge.next_down().max(0.), edge, edge.next_up()] {
                        assert_eq!(index.choose(&genes, draw), index.scan(&genes, draw));
                    }
                }
                prefix += items.len() as f64 * rate;
            }
        }
    }

    #[test]
    fn weighted_lookup_only_accepts_unambiguous_intervals() {
        let mut tree = WeightTree::for_size(513).unwrap();
        tree.set(0, 0.25);
        tree.set(512, 0.75);
        assert_eq!(tree.locate(0.1).unwrap().0, 0);
        assert_eq!(tree.locate(0.9).unwrap().0, 512);
        for edge in [0., 0.25, 0.25f64.next_up(), 1., f64::NAN, f64::INFINITY] {
            assert!(tree.locate(edge).is_none());
        }
    }
}
