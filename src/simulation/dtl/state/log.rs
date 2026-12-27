//! Chronological simulation records. A split always allocates the next
//! two node IDs. Only transfers need a recipient and a potential victim.

use super::{DTLEvent, Event, FlatNode, NodeEvent};
use std::sync::{OnceLock, PoisonError, RwLock};

#[derive(Debug)]
struct Record {
    time: f64,
    gene_id: usize,
    species_and_kind: usize,
}

impl Record {
    // Species IDs index a Vec<FlatNode>. Even the largest possible such
    // vector leaves room for three tag bits without narrowing any IDs.
    const BITS: usize = 3;

    #[inline]
    fn pack(species: usize, kind: Event) -> usize {
        const { assert!(std::mem::size_of::<FlatNode>() >= 1 << Record::BITS) }
        debug_assert!(species <= usize::MAX >> Self::BITS);
        (species << Self::BITS) | usize::from(kind.code())
    }

    #[inline]
    fn code(&self) -> usize {
        self.species_and_kind & ((1 << Self::BITS) - 1)
    }

    #[inline]
    fn unpack(&self) -> (usize, &Event) {
        (
            self.species_and_kind >> Self::BITS,
            &Event::BY_CODE[self.code()],
        )
    }
}

#[derive(Debug)]
struct Transfer {
    to_species: usize,
    vertical_recipient_parent: Option<usize>,
}

#[derive(Default, Debug)]
struct Records {
    nodes: Vec<Record>,
    transfers: Vec<Transfer>,
}

impl Records {
    fn iter(&self) -> impl ExactSizeIterator<Item = DTLEvent> + '_ {
        let mut next = 1;
        let mut transfer = 0;
        self.nodes.iter().map(move |record| {
            let Record { time, gene_id, .. } = *record;
            let (species_id, kind) = record.unpack();
            let first = next;
            match kind {
                Event::Leaf => DTLEvent::Leaf {
                    time,
                    gene_id,
                    species_id,
                },
                Event::Loss => DTLEvent::Loss {
                    time,
                    gene_id,
                    species_id,
                },
                Event::Duplication => {
                    next += 2;
                    DTLEvent::Duplication {
                        time,
                        gene_id,
                        species_id,
                        child1: first,
                        child2: first + 1,
                    }
                }
                Event::Speciation => {
                    next += 2;
                    DTLEvent::Speciation {
                        time,
                        gene_id,
                        species_id,
                        left_child: first,
                        right_child: first + 1,
                    }
                }
                Event::Transfer => {
                    next += 2;
                    let extra = &self.transfers[transfer];
                    transfer += 1;
                    DTLEvent::Transfer {
                        time,
                        gene_id,
                        species_id,
                        from_species: species_id,
                        to_species: extra.to_species,
                        donor_child: first,
                        recipient_child: first + 1,
                        vertical_recipient_parent: extra.vertical_recipient_parent,
                    }
                }
            }
        })
    }
}

/// Simulations have exclusive access while appending. Shared histories
/// normally use the records directly. If Rust requests an event slice,
/// publish that slice once and release the records under the same lock.
#[derive(Debug)]
pub(super) struct EventLog {
    records: RwLock<Records>,
    expanded: OnceLock<Vec<DTLEvent>>,
}

impl EventLog {
    pub fn with_capacity(capacity: usize) -> Self {
        Self {
            records: RwLock::new(Records {
                nodes: Vec::with_capacity(capacity),
                transfers: Vec::new(),
            }),
            expanded: OnceLock::new(),
        }
    }

    #[inline]
    fn writing(&mut self) -> &mut Records {
        self.records
            .get_mut()
            .unwrap_or_else(PoisonError::into_inner)
    }

    #[inline]
    pub fn extend(&mut self, genes: &[usize], time: f64, species_id: usize, kind: Event) {
        let species_and_kind = Record::pack(species_id, kind);
        self.writing()
            .nodes
            .extend(genes.iter().map(|&gene_id| Record {
                time,
                gene_id,
                species_and_kind,
            }));
    }

    #[inline]
    pub fn push(&mut self, gene_id: usize, time: f64, species_id: usize, kind: Event) {
        self.writing().nodes.push(Record {
            time,
            gene_id,
            species_and_kind: Record::pack(species_id, kind),
        });
    }

    #[inline]
    pub fn transfer(
        &mut self,
        gene_id: usize,
        time: f64,
        species_id: usize,
        to_species: usize,
        vertical_recipient_parent: Option<usize>,
    ) {
        self.push(gene_id, time, species_id, Event::Transfer);
        self.writing().transfers.push(Transfer {
            to_species,
            vertical_recipient_parent,
        });
    }

    pub fn len(&self) -> usize {
        let records = self.records.read().unwrap_or_else(PoisonError::into_inner);
        self.expanded
            .get()
            .map_or_else(|| records.nodes.len(), Vec::len)
    }

    #[cfg(feature = "python")]
    pub fn write_event_codes(&self, out: &mut [i8]) {
        let records = self.records.read().unwrap_or_else(PoisonError::into_inner);
        if let Some(full) = self.expanded.get() {
            drop(records);
            for event in full {
                let node = event.node();
                out[node.gene_id] = node.kind.code() as i8;
            }
        } else {
            for record in &records.nodes {
                out[record.gene_id] = record.code() as i8;
            }
        }
    }

    pub fn visit(&self, mut emit: impl FnMut(NodeEvent)) {
        let records = self.records.read().unwrap_or_else(PoisonError::into_inner);
        if let Some(full) = self.expanded.get() {
            drop(records);
            full.iter().map(DTLEvent::node).for_each(emit);
        } else {
            let mut transfer = 0;
            for record in &records.nodes {
                let (species_id, kind) = record.unpack();
                let recipient = if *kind == Event::Transfer {
                    let extra = &records.transfers[transfer];
                    transfer += 1;
                    Some(extra.to_species)
                } else {
                    None
                };
                emit(NodeEvent {
                    gene_id: record.gene_id,
                    time: record.time,
                    species_id,
                    kind: kind.clone(),
                    recipient,
                });
            }
        }
    }

    pub fn as_slice(&self) -> &[DTLEvent] {
        if let Some(full) = self.expanded.get() {
            return full;
        }
        let mut records = self.records.write().unwrap_or_else(PoisonError::into_inner);
        self.expanded.get_or_init(|| {
            let full = records.iter().collect();
            *records = Records::default();
            full
        })
    }

    pub fn into_vec(self) -> Vec<DTLEvent> {
        self.expanded.into_inner().unwrap_or_else(|| {
            self.records
                .into_inner()
                .unwrap_or_else(PoisonError::into_inner)
                .iter()
                .collect()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn example() -> EventLog {
        let mut log = EventLog::with_capacity(9);
        log.extend(&[0], 0.125, 0, Event::Speciation);
        log.push(1, 0.25, 1, Event::Duplication);
        log.push(2, 0.5, 2, Event::Loss);
        log.transfer(4, 0.5, 1, 2, Some(2));
        log.transfer(3, 0.75, 1, 2, None);
        log.extend(&[6, 8], 1.0, 2, Event::Leaf);
        log.extend(&[5, 7], 1.0, 1, Event::Leaf);
        log
    }

    #[test]
    fn round_trip_including_ties_and_replacement() {
        use DTLEvent::*;
        let expected = vec![
            Speciation {
                time: 0.125,
                gene_id: 0,
                species_id: 0,
                left_child: 1,
                right_child: 2,
            },
            Duplication {
                time: 0.25,
                gene_id: 1,
                species_id: 1,
                child1: 3,
                child2: 4,
            },
            Loss {
                time: 0.5,
                gene_id: 2,
                species_id: 2,
            },
            Transfer {
                time: 0.5,
                gene_id: 4,
                species_id: 1,
                from_species: 1,
                to_species: 2,
                donor_child: 5,
                recipient_child: 6,
                vertical_recipient_parent: Some(2),
            },
            Transfer {
                time: 0.75,
                gene_id: 3,
                species_id: 1,
                from_species: 1,
                to_species: 2,
                donor_child: 7,
                recipient_child: 8,
                vertical_recipient_parent: None,
            },
            Leaf {
                time: 1.0,
                gene_id: 6,
                species_id: 2,
            },
            Leaf {
                time: 1.0,
                gene_id: 8,
                species_id: 2,
            },
            Leaf {
                time: 1.0,
                gene_id: 5,
                species_id: 1,
            },
            Leaf {
                time: 1.0,
                gene_id: 7,
                species_id: 1,
            },
        ];
        let log = example();
        let check = || {
            let mut seen = Vec::new();
            log.visit(|e| seen.push(e));
            assert_eq!(log.len(), expected.len());
            assert_eq!(
                seen,
                expected.iter().map(DTLEvent::node).collect::<Vec<_>>()
            );
            #[cfg(feature = "python")]
            {
                let mut codes = [-1; 9];
                log.write_event_codes(&mut codes);
                assert_eq!(codes, [0, 1, 4, 2, 2, 3, 3, 3, 3]);
            }
        };
        check();
        assert!(log.expanded.get().is_none());
        let first = log.as_slice();
        assert_eq!(format!("{first:?}"), format!("{expected:?}"));
        assert!(std::ptr::eq(first, log.as_slice()));
        check();
        let records = log.records.read().unwrap();
        assert_eq!(records.nodes.capacity(), 0);
        assert_eq!(records.transfers.capacity(), 0);
        drop(records);
        assert_eq!(format!("{:?}", log.into_vec()), format!("{expected:?}"));
        assert_eq!(
            format!("{:?}", example().into_vec()),
            format!("{expected:?}")
        );
    }

    #[test]
    fn simultaneous_readers_see_a_complete_log() {
        let log = example();
        let barrier = std::sync::Barrier::new(4);
        std::thread::scope(|scope| {
            for i in 0..4 {
                let log = &log;
                let barrier = &barrier;
                scope.spawn(move || {
                    barrier.wait();
                    if i % 2 == 0 {
                        assert_eq!(log.as_slice().len(), 9);
                    }
                    let mut count = 0;
                    log.visit(|_| count += 1);
                    assert_eq!(count, 9);
                    assert_eq!(log.len(), 9);
                });
            }
        });
    }
}
