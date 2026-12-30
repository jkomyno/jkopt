//! Recover paths through zero-balance junctions. Substituting a
//! redundant variable can move any gate or balance to a different
//! member of a set of equal flows. The set still incurs every fee.

use super::{Column, Problem};

const END: u16 = u16::MAX;

// A connected set of equal columns is also a linked list, headed
// by its representative. A switch belongs to each list member.
struct Lane {
    parent: u16,
    tail: u16,
    next: u16,
    gate: u16,
    edge: u16,
    ports: u8,
}

pub(super) struct Chains(Vec<Lane>);

fn junction(p: &Problem, row: usize) -> Option<(u16, u16)> {
    let b = p.row_bounds();

    if b.lower()[row] != 0. || b.upper()[row] != 0. {
        return None;
    }
    let (cols, values) = p.constraints().row(row);
    let [a, b] = *cols else { return None };
    (values[0].abs() == 1. && values[0] == -values[1]).then_some((a as u16, b as u16))
}

impl Chains {
    fn root(&mut self, mut j: u16) -> usize {
        while self.0[j as usize].parent != j {
            let k = self.0[j as usize].parent;
            let root = self.0[k as usize].parent;
            self.0[j as usize].parent = root;
            j = root;
        }
        j as usize
    }

    pub(super) fn new(p: &Problem, columns: &[Column]) -> Option<Self> {
        let mut pairs = (0..p.num_rows()).filter_map(|i| junction(p, i)).peekable();
        pairs.peek()?;
        // Network::read admits at most 20,000 columns.
        let mut chains = Self(
            (0..p.num_vars() as u16)
                .map(|j| Lane {
                    parent: j,
                    tail: j,
                    next: END,
                    gate: j,
                    edge: j,
                    ports: 0,
                })
                .collect(),
        );

        for (a, b) in pairs {
            let u = chains.root(a);
            let v = chains.root(b);

            if u == v || columns[u].binary || columns[v].binary {
                return None;
            }
            let tail = chains.0[u].tail as usize;
            chains.0[tail].next = v as u16;
            chains.0[u].tail = chains.0[v].tail;
            chains.0[v].parent = u as u16;
        }
        Some(chains)
    }

    // Replace any tree of k-1 identities by a path of k-1
    // identities. Its two external balances go at opposite ends.
    // Exactly the same assignments satisfy both systems, so we
    // can keep the original column costs, limits and result indices.
    pub(super) fn balance(&mut self, p: &Problem, i: usize, j: usize) -> Option<usize> {
        let u = self.root(j as u16);

        if let Some((a, _)) = junction(p, i) {
            if j != a as usize {
                let edge = self.0[u].edge as usize;
                self.0[u].edge = self.0[edge].next;
            }
            let k = self.0[u].edge;
            return (k != END).then_some(k as usize);
        }
        let lane = &mut self.0[u];
        lane.ports += 1;

        match lane.ports {
            1 => Some(u),
            2 => Some(lane.tail as usize),
            _ => None,
        }
    }

    pub(super) fn gate(&mut self, j: usize) -> Option<usize> {
        let u = self.root(j as u16);
        let k = self.0[u].gate as usize;
        self.0[u].gate = self.0.get(k)?.next;
        Some(k)
    }
}
