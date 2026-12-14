//! Search for a primal schedule attaining the shared budgets. A pattern
//! uses a full block. Mixing compatible patterns permits partial loads.
//! Failure here says nothing about feasibility or the dual bound.

use super::{Packing, bits};

fn choose(mask: u128, seed: &mut u32) -> usize {
    *seed = seed.wrapping_mul(1664525).wrapping_add(1013904223);
    let i = ((*seed as u64 * mask.count_ones() as u64) >> 32) as usize;
    bits(mask).nth(i).expect("nonempty mask")
}

fn enumerate(
    graph: &[u128],
    tight: &[u128],
    prefix: u128,
    mut left: u128,
    out: &mut Vec<u128>,
    work: &mut usize,
) -> Option<()> {
    *work = work.checked_sub(1)?;

    if tight.iter().all(|&row| row & prefix != 0) {
        if out.len() == 128 {
            return None;
        }
        out.push(prefix);
    }
    while left != 0 {
        let k = left.trailing_zeros() as usize;
        left &= left - 1;
        enumerate(graph, tight, prefix | 1 << k, left & !graph[k], out, work)?;
    }
    Some(())
}

struct Patterns {
    masks: Vec<u128>,
    covers: Vec<u128>,
    compatible: Vec<u128>,
}

impl Patterns {
    // Select disjoint patterns covering each budget once. Start with
    // the budget having the fewest remaining choices.
    fn cover(&self, left: u128, available: u128, seed: &mut u32, work: &mut usize) -> Option<u128> {
        if left == 0 {
            return Some(0);
        }

        *work = work.checked_sub(1)?;
        let mut options = bits(left)
            .map(|j| self.covers[j] & available)
            .min_by_key(|p| p.count_ones())?;

        while options != 0 {
            let k = choose(options, seed);
            options ^= 1 << k;
            let mask = self.masks[k];
            let next = bits(mask).fold(available, |a, j| a & !self.covers[j]);

            if let Some(rest) = self.cover(left ^ mask, next, seed, work) {
                return Some(rest | 1 << k);
            }
        }
        None
    }

    fn pack(
        &self,
        counts: &mut [usize],
        mut left: u128,
        order: &mut [usize],
        cap: usize,
        seed: &mut u32,
    ) -> bool {
        for block in order.chunks_exact_mut(cap) {
            let mut eligible = left;

            for slot in block {
                if eligible == 0 {
                    return false;
                }

                let mut best = u32::MAX;
                let mut options = 0;

                for k in bits(eligible) {
                    let degree = (left & self.compatible[k]).count_ones();

                    if degree < best {
                        best = degree;
                        options = 0;
                    }
                    if degree == best {
                        options |= 1u128 << k;
                    }
                }
                let k = choose(options, seed);
                *slot = k;
                counts[k] -= 1;

                if counts[k] == 0 {
                    left ^= 1 << k;
                }
                eligible &= left & self.compatible[k];
            }
        }

        left == 0
    }
}

impl Packing<'_> {
    pub(super) fn combine(
        &self,
        lanes: &[Vec<usize>],
        graph: &[u128],
        total: f64,
        cap: f64,
        stop: &impl Fn() -> bool,
    ) -> Option<Vec<f64>> {
        if cap.fract() != 0.
            || total.fract() != 0.
            || !(2. ..=8.).contains(&cap)
            || total > 16.
            || lanes.len() > 64
            || total % cap == 0.
            || graph.len() > 64
            || self.p.constraints().nnz() > 100_000
        {
            return None;
        }
        let first = lanes.first()?;

        if self.p.num_rows() > 32768
            || self
                .p
                .row_bounds()
                .lower()
                .iter()
                .any(|&lo| lo != f64::NEG_INFINITY)
            || lanes.iter().flatten().any(|&j| {
                self.p.objective()[self.switch[j]] != 0.
                    || self.p.sense().sign() * self.p.objective()[j] != -1.
            })
        {
            return None;
        }
        let mut group = vec![0u128; self.p.num_vars()];

        for (i, &j) in first.iter().enumerate() {
            group[j] = 1 << i;
        }

        // At full coverage a repeated local row of this width has
        // zero aggregate slack. Use it to screen proposed patterns.
        let mut tight = Vec::new();

        for &i in &self.units {
            let cols = self.p.constraints().row(i).0;

            if self.p.row_bounds().upper()[i] == cap
                && cols.len() as f64 * total == lanes.len() as f64 * cap
            {
                let mask = cols.iter().fold(0, |a, &j| a | group[j as usize]);

                if mask != 0 {
                    tight.push(mask);
                }
            }
        }

        if tight.is_empty() || tight.len() > 64 {
            return None;
        }

        let full = (1u128 << graph.len()) - 1;
        let mut masks = Vec::new();
        enumerate(graph, &tight, 0, full, &mut masks, &mut 8192)?;

        if masks.is_empty() {
            return None;
        }
        let n = masks.len();

        let mut covers = vec![0u128; graph.len()];

        let mut compatible = vec![0u128; n];
        let mut slack = self.p.row_bounds().upper().to_vec();

        for (i, &a) in masks.iter().enumerate() {
            if stop() {
                return None;
            }

            for g in bits(a) {
                covers[g] |= 1 << i;
            }
            for (j, &b) in masks[..=i].iter().enumerate() {
                let mut ok = true;

                // Undo changes unconditionally. During rollback the switch
                // turns off just before the corresponding load disappears.
                for sign in [1., -1.] {
                    for g in bits(a | b) {
                        let load = if (a & b) & (1 << g) != 0 {
                            cap
                        } else {
                            cap / 2.
                        };

                        let fits = self.adjust(first[g], load, &mut slack, sign);

                        if sign > 0. {
                            ok &= fits;
                        }
                    }
                }
                if ok {
                    compatible[i] |= 1 << j;
                    compatible[j] |= 1 << i;
                }
            }
        }
        let patterns = Patterns {
            masks,
            covers,
            compatible,
        };

        let mut seed = 1;

        let mut order = vec![0; lanes.len() * cap as usize];

        let mut counts = vec![0; n];
        let all = u128::MAX >> (128 - n);

        for _ in 0..2048 {
            if stop() {
                return None;
            }

            let cover = patterns.cover(full, all, &mut seed, &mut 512)?;

            if cover.count_ones() as usize * total as usize != order.len() {
                return None;
            }
            counts.fill(total as usize);

            if !patterns.pack(&mut counts, cover, &mut order, cap as usize, &mut seed) {
                continue;
            }

            let mut x = vec![0.; self.p.num_vars()];
            slack.copy_from_slice(self.p.row_bounds().upper());

            let mut ok = true;

            for (lane, block) in lanes.iter().zip(order.chunks_exact(cap as usize)) {
                for &k in block {
                    for g in bits(patterns.masks[k]) {
                        x[lane[g]] += 1.;
                    }
                }
                for &j in lane {
                    if x[j] > 0. {
                        ok &= self.adjust(j, x[j], &mut slack, 1.);
                        x[self.switch[j]] = 1.;
                    }
                }
            }
            if ok {
                return Some(x);
            }
        }
        None
    }
}
