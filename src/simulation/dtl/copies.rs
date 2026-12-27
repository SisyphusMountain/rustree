//! Live copies in species-index order. This order, including swap removal
//! within a species, is part of how a seed maps to a simulated history.

use super::gillespie::DTLMode;
use super::weights::BranchIndex;
use rand::Rng;
use smallvec::SmallVec;

// Most species carry only one or two copies. Keep those indices inline.
pub(super) type Genes = SmallVec<[usize; 2]>;

/// A history needs gene identities, a summary needs only a count. Keep
/// selection, replacement and floating-point updates in the same code.
pub(super) trait Population: Default {
    const RECORD: bool;
    fn storage(buffers: &mut CopyBuffers) -> &mut Vec<Self>;
    fn size(&self) -> usize;
    fn ids(&self) -> &[usize];
    fn insert_copy(&mut self, gene: usize);
    fn remove_copy(&mut self, slot: usize) -> usize;
    fn replace_copy(&mut self, slot: usize, new_gene: usize) -> usize;
    fn distribute(self, slots: &mut [Self], left: usize, right: usize, first: usize);
}

impl Population for Genes {
    const RECORD: bool = true;
    fn storage(buffers: &mut CopyBuffers) -> &mut Vec<Self> {
        &mut buffers.genes
    }
    fn size(&self) -> usize {
        self.len()
    }
    fn ids(&self) -> &[usize] {
        self.as_slice()
    }
    fn insert_copy(&mut self, gene: usize) {
        self.push(gene);
    }
    fn remove_copy(&mut self, slot: usize) -> usize {
        self.swap_remove(slot)
    }
    fn replace_copy(&mut self, slot: usize, new_gene: usize) -> usize {
        let last = self.len() - 1;
        let old = self[slot];
        self[slot] = self[last];
        self[last] = new_gene;
        old
    }
    fn distribute(mut self, slots: &mut [Self], left: usize, right: usize, first: usize) {
        let count = self.len();
        if self.spilled() && slots[left].is_empty() {
            self.clear();
            slots[left] = self;
        }
        for (species, start) in [(left, first), (right, first + 1)] {
            slots[species].extend((0..count).map(|i| start + 2 * i));
        }
    }
}

#[cfg(feature = "python")]
#[derive(Default)]
pub(super) struct Count(usize);

#[cfg(feature = "python")]
impl Population for Count {
    const RECORD: bool = false;
    fn storage(buffers: &mut CopyBuffers) -> &mut Vec<Self> {
        &mut buffers.counts
    }
    fn size(&self) -> usize {
        self.0
    }
    fn ids(&self) -> &[usize] {
        &[]
    }
    fn insert_copy(&mut self, _: usize) {
        self.0 += 1;
    }
    // Gene IDs are never read when logging is disabled. Slot draws are
    // still consumed, in the same order as for a complete history.
    fn remove_copy(&mut self, _: usize) -> usize {
        self.0 -= 1;
        0
    }
    fn replace_copy(&mut self, _: usize, _: usize) -> usize {
        0
    }
    fn distribute(self, slots: &mut [Self], left: usize, right: usize, _: usize) {
        slots[left].0 += self.0;
        slots[right].0 += self.0;
    }
}

/// Allocation retained by one iterator or parallel worker. Only complete,
/// empty populations can be reused. Aborted draws drop their live copies.
#[derive(Default)]
pub(crate) struct CopyBuffers {
    genes: Vec<Genes>,
    #[cfg(feature = "python")]
    counts: Vec<Count>,
    ranks: Option<Ranks>,
}

pub(super) struct Copies<'a, G: Population> {
    genes: Vec<G>,
    pub total: usize,
    index: Index<'a>,
}

enum Index<'a> {
    /// Per-species draws choose a species before consulting its copies.
    Species,
    /// Uniform per-copy draws select by rank among all living copies.
    Uniform(Ranks),
    /// Keep the original accumulation order for the Gillespie rate.
    /// A separate sum tree accelerates selection on large species trees.
    Weighted(BranchIndex<'a>),
}

impl<'a, G: Population> Copies<'a, G> {
    pub fn new(
        mode: DTLMode,
        species: usize,
        rates: Option<&'a [f64]>,
        buffers: &mut CopyBuffers,
    ) -> Self {
        let mut genes = std::mem::take(G::storage(buffers));
        if genes.len() != species {
            genes.resize_with(species, G::default);
            buffers.ranks = None;
        }
        let index = match (mode, rates) {
            (DTLMode::PerSpecies, _) => Index::Species,
            (DTLMode::PerGene, None) => {
                Index::Uniform(buffers.ranks.take().unwrap_or_else(|| Ranks::new(species)))
            }
            (DTLMode::PerGene, Some(rates)) => Index::Weighted(BranchIndex::new(rates)),
        };
        Self {
            genes,
            total: 0,
            index,
        }
    }

    pub fn recycle(self, buffers: &mut CopyBuffers) {
        if self.total == 0 {
            debug_assert!(self.genes.iter().all(|s| s.size() == 0));
            *G::storage(buffers) = self.genes;
            if let Index::Uniform(ranks) = self.index {
                debug_assert!(ranks.sums.iter().all(|&x| x == 0));
                buffers.ranks = Some(ranks);
            }
        }
    }

    pub fn push(&mut self, species: usize, gene: usize) {
        self.genes[species].insert_copy(gene);
        self.total += 1;
        match &mut self.index {
            Index::Species => {}
            Index::Uniform(ranks) => ranks.add(species, 1),
            Index::Weighted(index) => {
                index.set(species, self.genes[species].size());
                index.total_rate += index.rates[species];
            }
        }
    }

    fn subtract(&mut self, species: usize, count: usize) {
        self.total -= count;
        match &mut self.index {
            Index::Species => {}
            Index::Uniform(ranks) => ranks.subtract(species, count),
            Index::Weighted(index) => {
                index.set(species, self.genes[species].size());
                if self.total == 0 {
                    index.total_rate = 0.0;
                } else {
                    index.total_rate -= index.rates[species] * count as f64;
                }
            }
        }
    }

    pub fn remove(&mut self, species: usize, slot: usize) -> usize {
        let gene = self.genes[species].remove_copy(slot);
        self.subtract(species, 1);
        gene
    }

    /// A duplication or successful transfer leaves a new copy in the
    /// donor species. Preserve swap-remove order without changing its rank
    /// totals twice. Branch rates retain the original arithmetic order.
    pub fn replace(&mut self, species: usize, slot: usize, new_gene: usize) -> usize {
        if let Index::Weighted(index) = &mut self.index {
            if self.total == 1 {
                index.total_rate = 0.0;
            } else {
                index.total_rate -= index.rates[species];
            }
            index.total_rate += index.rates[species];
        }
        self.genes[species].replace_copy(slot, new_gene)
    }

    /// A speciation creates two consecutive child IDs for each parent.
    /// Update integer ranks once per species, even with many parents.
    pub fn inherit(&mut self, left: usize, right: usize, first: usize, parents: G) {
        let count = parents.size();
        if count == 1 {
            self.push(left, first);
            self.push(right, first + 1);
            return;
        }
        parents.distribute(&mut self.genes, left, right, first);
        self.total += 2 * count;
        if let Index::Weighted(index) = &mut self.index {
            // Alternating additions are significant for seeded reproducibility.
            for _ in 0..count {
                index.total_rate += index.rates[left];
                index.total_rate += index.rates[right];
            }
        }
        for species in [left, right] {
            match &mut self.index {
                Index::Species => {}
                Index::Uniform(ranks) => ranks.add(species, count),
                Index::Weighted(index) => index.set(species, self.genes[species].size()),
            }
        }
    }

    pub fn take(&mut self, species: usize) -> G {
        let genes = std::mem::take(&mut self.genes[species]);
        if genes.size() != 0 {
            self.subtract(species, genes.size());
        }
        genes
    }

    pub fn random_slot(&self, species: usize, rng: &mut impl Rng) -> Option<usize> {
        let len = self.genes[species].size();
        (len != 0).then(|| rng.gen_range(0..len))
    }

    pub fn total_rate(&self, default_rate: f64) -> f64 {
        match self.index {
            Index::Weighted(ref index) => index.total_rate,
            _ => self.total as f64 * default_rate,
        }
    }

    /// Return the species and slot, so removal never needs a second search.
    pub fn draw(&self, rng: &mut impl Rng) -> Option<(usize, usize)> {
        match &self.index {
            Index::Species => unreachable!("per-species draws use random_slot"),
            Index::Uniform(ranks) => Some(ranks.select(rng.gen_range(0..self.total))),
            Index::Weighted(index) => index.draw(&self.genes, rng),
        }
    }
}

/// A Fenwick tree over the copy counts. Updates and rank lookup take
/// O(log species) time, without changing the order of a linear scan.
pub(super) struct Ranks {
    sums: Vec<usize>,
    top: usize,
}

impl Ranks {
    pub fn new(n: usize) -> Self {
        Self {
            sums: vec![0; n + 1],
            top: 1 << n.ilog2(),
        }
    }

    pub fn add(&mut self, species: usize, count: usize) {
        let mut i = species + 1;
        while i < self.sums.len() {
            self.sums[i] += count;
            i += i & i.wrapping_neg();
        }
    }

    pub fn subtract(&mut self, species: usize, count: usize) {
        let mut i = species + 1;
        while i < self.sums.len() {
            self.sums[i] -= count;
            i += i & i.wrapping_neg();
        }
    }

    /// Number of items strictly before a block.
    pub fn prefix(&self, mut i: usize) -> usize {
        let mut count = 0;
        while i != 0 {
            count += self.sums[i];
            i &= i - 1;
        }
        count
    }

    pub fn select(&self, mut rank: usize) -> (usize, usize) {
        // Skip the longest prefix with at most 'rank' copies. The remainder
        // is the slot within the first species outside that prefix.
        let mut i = 0;
        let mut step = self.top;
        while step > 0 {
            let next = i + step;
            if next < self.sums.len() && self.sums[next] <= rank {
                rank -= self.sums[next];
                i = next;
            }
            step >>= 1;
        }
        (i, rank)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use rand::{rngs::StdRng, SeedableRng};

    #[test]
    fn bulk_inheritance_and_replacement_match_individual_updates() {
        let rates = [0.1, 0.3, 0.7, 0.11];
        for branch_rates in [None, Some(rates.as_slice())] {
            let mut actual = Copies::<Genes>::new(
                DTLMode::PerGene,
                rates.len(),
                branch_rates,
                &mut CopyBuffers::default(),
            );
            let mut reference = Copies::<Genes>::new(
                DTLMode::PerGene,
                rates.len(),
                branch_rates,
                &mut CopyBuffers::default(),
            );
            let mut rng = StdRng::seed_from_u64(17);
            let mut reference_rng = rng.clone();
            for count in [1, 2, 4, 17] {
                let first = actual.total;
                actual.inherit(1, 3, first, (0..count).collect());
                for i in 0..count {
                    reference.push(1, first + i * 2);
                    reference.push(3, first + i * 2 + 1);
                }
                for i in 0..count {
                    assert_eq!(actual.replace(3, i, 999), reference.remove(3, i));
                    reference.push(3, 999);
                    assert_eq!(actual.total, reference.total);
                    assert_eq!(actual.total_rate(0.1), reference.total_rate(0.1));
                    assert_eq!(actual.genes, reference.genes);
                    assert_eq!(actual.draw(&mut rng), reference.draw(&mut reference_rng));
                }
            }
        }
    }

    #[test]
    fn every_rank_matches_species_order_after_insertions_and_removals() {
        let mut rng = StdRng::seed_from_u64(42);
        for n in [1, 2, 15, 16, 17, 63, 64, 65, 257] {
            let mut copies =
                Copies::<Genes>::new(DTLMode::PerGene, n, None, &mut CopyBuffers::default());
            let mut reference = vec![Vec::new(); n];
            for gene in 0..500 {
                let sp = rng.gen_range(0..n);
                let genes = &mut reference[sp];
                match rng.gen_range(0..5) {
                    0 => assert_eq!(copies.take(sp).as_slice(), std::mem::take(genes)),
                    1 if !genes.is_empty() => {
                        let slot = rng.gen_range(0..genes.len());
                        assert_eq!(copies.remove(sp, slot), genes.swap_remove(slot));
                    }
                    _ => {
                        copies.push(sp, gene);
                        genes.push(gene);
                    }
                }
                let Index::Uniform(ranks) = &copies.index else {
                    unreachable!()
                };
                let mut rank = 0;
                for (species, genes) in reference.iter().enumerate() {
                    for (slot, &gene) in genes.iter().enumerate() {
                        assert_eq!(ranks.select(rank), (species, slot));
                        assert_eq!(copies.genes[species][slot], gene);
                        rank += 1;
                    }
                }
                assert_eq!(rank, copies.total);
            }
        }
    }
}
