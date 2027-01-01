//! Inverted index of learned conflicts. Each block holds 64 reward
//! sets and the transpose, so dropping a reward can mark all the
//! conflicts it pays for with one OR per block.

const BLOCKS: usize = 64;

struct Block {
    sets: [u64; 64],
    members: [u64; 64],
    used: u64,
}

impl Block {
    const EMPTY: Self = Self {
        sets: [0; 64],
        members: [0; 64],
        used: 0,
    };
}

pub(super) type Paid = [u64; BLOCKS];

pub(super) struct Cuts {
    first: Block,
    more: Vec<Block>,
    pub(super) len: usize,
}

impl Cuts {
    pub(super) fn new() -> Self {
        Self {
            first: Block::EMPTY,
            more: Vec::new(),
            len: 0,
        }
    }

    fn blocks(&self) -> impl Iterator<Item = &Block> {
        std::iter::once(&self.first).chain(&self.more)
    }

    // Every new conflict is contained in the current selection and
    // hence in all its ancestors. Its initially clear bit in every
    // open frame correctly marks it unpaid even after backtracking.
    pub(super) fn insert(&mut self, mut set: u64) -> Option<()> {
        if self.len == BLOCKS * 64 {
            return None;
        }
        let j = self.len % 64;
        let block = if self.len < 64 {
            &mut self.first
        } else {
            if j == 0 {
                self.more.push(Block::EMPTY);
            }
            self.more.last_mut()?
        };
        block.sets[j] = set;
        block.used |= 1 << j;

        while set != 0 {
            block.members[set.trailing_zeros() as usize] |= 1 << j;
            set &= set - 1;
        }

        self.len += 1;
        Some(())
    }

    pub(super) fn remaining<'a>(&'a self, paid: &'a Paid) -> impl Iterator<Item = u64> + 'a {
        self.blocks().zip(paid).flat_map(|(block, &covered)| {
            let mut active = block.used & !covered;
            std::iter::from_fn(move || {
                if active == 0 {
                    return None;
                }
                let set = block.sets[active.trailing_zeros() as usize];
                active &= active - 1;
                Some(set)
            })
        })
    }

    pub(super) fn votes(&self, paid: &Paid, bit: u64) -> u64 {
        let i = bit.trailing_zeros() as usize;
        self.blocks()
            .zip(paid)
            .map(|(b, &seen)| u64::from((b.members[i] & !seen).count_ones()))
            .sum()
    }

    pub(super) fn pay(&self, paid: &Paid, bit: u64, out: &mut Paid) {
        let j = bit.trailing_zeros() as usize;

        for (i, b) in self.blocks().enumerate() {
            out[i] = paid[i] | b.members[j];
        }
    }
}

#[test]
fn payments_and_votes_follow_new_conflicts_across_sibling_branches() {
    let mut draw = crate::pdlp::milp::random_index(183927);
    let mut cuts = Cuts::new();
    let mut sets = Vec::new();
    let root = [0; BLOCKS];
    let mut child = root;
    let mut grandchild = root;

    let check = |cuts: &Cuts, sets: &[u64], paid: &Paid, dropped: u64| {
        let live = sets.iter().copied().filter(|s| s & dropped == 0);
        assert!(cuts.remaining(paid).eq(live.clone()));

        for i in [0, 7, 9, 24, 31, 43, 63] {
            let bit = 1 << i;
            assert_eq!(
                cuts.votes(paid, bit),
                live.clone().filter(|s| s & bit != 0).count() as u64
            );
        }
    };

    let mut dropped = 0;

    for k in 0..BLOCKS * 64 {
        if k % 61 == 0 {
            let bit = 1 << draw(64);
            cuts.pay(&root, bit, &mut child);
            check(&cuts, &sets, &child, bit);

            let second = 1 << draw(64);
            cuts.pay(&child, second, &mut grandchild);
            dropped = bit | second;
        }

        let mut set = 0;

        while set == 0 {
            set = ((1 << draw(64)) | (1 << draw(64)) | (1 << draw(64))) & !dropped;
        }
        cuts.insert(set).unwrap();
        sets.push(set);

        if k % 64 == 0 || k % 64 == 63 {
            check(&cuts, &sets, &grandchild, dropped);
            check(&cuts, &sets, &root, 0);
        }
    }
    assert!(cuts.insert(1).is_none());
}
