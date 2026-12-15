//! Exchange prerequisites and their dependents as one move. The
//! multicover price measures how much each missing unit is worth.

use super::super::{Incumbent, Problem, candidate};

enum Target {
    Charge(usize),
    Surplus(usize),
}

struct Walk {
    parent: Vec<Option<usize>>,
    children: Vec<Vec<usize>>,
    covers: Vec<Vec<usize>>,
    cost: Vec<i64>,
    selected: Vec<bool>,
    deficit: Vec<i32>,
    gain: Vec<i32>,
    changed: Vec<usize>,
    missing: Vec<usize>,
    total: i64,
}

impl Walk {
    fn read(p: &Problem, seed: &Incumbent) -> Option<Self> {
        let n = p.num_vars();
        let mut parent = vec![None; n];

        let mut children = vec![Vec::new(); n];

        let mut covers = vec![Vec::new(); n];
        let mut deficit = Vec::new();
        let mut cost = Vec::new();
        let mut total = 0;
        let mut selected = Vec::new();

        for (j, &x) in seed.x.iter().enumerate() {
            let c = p.objective()[j] * p.sense().sign();

            if (x != 0. && x != 1.) || c.abs() > 1e6 || c.fract() != 0. {
                return None;
            }
            selected.push(x == 1.);
            cost.push(c as i64);

            if x == 1. {
                total += c as i64;
            }
        }

        for (i, &l) in p.row_bounds().lower().iter().enumerate() {
            let (cols, v) = p.constraints().row(i);

            if cols.len() > 256
                || cols
                    .iter()
                    .any(|&j| p.var_bounds().lower()[j as usize] != 0.)
            {
                return None;
            }
            if l == 0. {
                let [_, _] = cols else { return None };
                let k = usize::from(v[0] < 0.);
                let a = cols[k] as usize;
                let b = cols[1 - k] as usize;

                if parent[b].replace(a).is_some() {
                    return None;
                }
                children[a].push(b);
                deficit.push(0);
            } else {
                let mut need = l.ceil() as i32;

                for &j in cols {
                    let j = j as usize;
                    covers[j].push(i);
                    need -= i32::from(selected[j]);
                }
                if need > 0 {
                    return None;
                }
                deficit.push(need);
            }
        }

        // Reject cycles and bound the recursive depth of a deletion.
        for j in 0..n {
            let mut node = Some(j);

            for _ in 0..32 {
                let Some(k) = node else { break };
                node = parent[k];
            }
            if node.is_some() {
                return None;
            }
        }

        Some(Self {
            parent,
            children,
            covers,
            cost,
            selected,
            deficit,
            gain: vec![0; p.num_rows()],
            changed: Vec::new(),
            missing: Vec::new(),
            total,
        })
    }

    fn flip(&mut self, j: usize) {
        self.selected[j] = !self.selected[j];
        let delta = if self.selected[j] { 1 } else { -1 };
        self.total += i64::from(delta) * self.cost[j];

        for &i in &self.covers[j] {
            self.deficit[i] -= delta;

            if self.deficit[i] > 0 {
                self.missing.push(i);
            }
        }
    }

    fn remove(&mut self, j: usize) {
        if !self.selected[j] {
            return;
        }
        self.changed.push(j);
        self.flip(j);

        for i in 0..self.children[j].len() {
            self.remove(self.children[j][i]);
        }
    }

    fn score(&mut self, j: usize, removed: usize, unit: f64) -> f64 {
        let mut score = 0.;
        let chain =
            std::iter::successors(Some(j), |&k| self.parent[k]).take_while(|&k| !self.selected[k]);

        for k in chain.clone() {
            score += self.cost[k] as f64;

            // Discourage reversing the deletion. Shared rows earn credit
            // only up to their current deficit along the entire chain.
            if self.changed[..removed].contains(&k) {
                score += 2. * unit;
            }
            for &i in &self.covers[k] {
                if self.gain[i] < self.deficit[i] {
                    score -= 1.5 * unit;
                }
                self.gain[i] += 1;
            }
        }
        for k in chain {
            for &i in &self.covers[k] {
                self.gain[i] = 0;
            }
        }

        score
    }

    fn repair(
        &mut self,
        p: &Problem,
        unit: f64,
        random: &mut impl FnMut(usize) -> usize,
        stop: &impl Fn() -> bool,
    ) -> Option<()> {
        let removed = self.changed.len();

        while !self.missing.is_empty() {
            let pos = random(self.missing.len());
            let i = self.missing[pos];

            if self.deficit[i] <= 0 {
                self.missing.swap_remove(pos);
                continue;
            }

            if stop() {
                return None;
            }

            let mut best = None;
            let mut low = f64::INFINITY;

            for &j in p.constraints().row(i).0 {
                let j = j as usize;

                if !self.selected[j] {
                    let s = self.score(j, removed, unit) + unit * random(1000) as f64 / 1000.;

                    if s < low {
                        low = s;
                        best = Some(j);
                    }
                }
            }
            let mut j = best?;

            while !self.selected[j] {
                self.changed.push(j);
                self.flip(j);
                let Some(k) = self.parent[j] else { break };
                j = k;
            }
        }
        Some(())
    }
}

pub(in crate::pdlp::milp) fn improve(
    p: &Problem,
    ids: &[usize],
    seed: &Incumbent,
    unit: f64,
    bound: f64,
    stop: impl Fn() -> bool,
) -> Option<Incumbent> {
    if stop() || seed.violation != 0. {
        return None;
    }
    let mut walk = Walk::read(p, seed)?;
    let mut state = 71u64;
    let mut random = |n: usize| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % n
    };

    let mut targets = Vec::new();
    let mut best = walk.total;
    let mut solution = None;

    // At equal prices the excess cost is a sum of surpluses and
    // charges above the unit price. Refresh these targets in batches.
    // Keep a separate best point while allowing uphill moves.
    for t in 0..(p.num_vars() * 64).min(1_000_000) {
        if stop() {
            break;
        }

        if t % 128 == 0 {
            targets.clear();

            for (j, &used) in walk.selected.iter().enumerate() {
                if used
                    && walk.cost[j] as f64 > unit * walk.covers[j].len() as f64
                    && p.var_bounds().lower()[j] == 0.
                {
                    targets.push(Target::Charge(j));
                }
            }
            for (i, &need) in walk.deficit.iter().enumerate() {
                if need < 0 {
                    targets.push(Target::Surplus(i));
                }
            }
            if targets.is_empty() {
                break;
            }
        }
        let j = match targets[random(targets.len())] {
            Target::Charge(j) => j,
            Target::Surplus(i) => {
                if walk.deficit[i] >= 0 {
                    continue;
                }
                let cols = p.constraints().row(i).0;
                let mut j = cols[random(cols.len())] as usize;

                for _ in 0..8 {
                    if walk.selected[j] {
                        break;
                    }
                    j = cols[random(cols.len())] as usize;
                }
                j
            }
        };

        if !walk.selected[j] {
            continue;
        }

        let before = walk.total;
        walk.changed.clear();
        walk.remove(j);

        if walk.changed.len() > 128 {
            break;
        }
        if walk.repair(p, unit, &mut random, &stop).is_none() {
            break;
        }
        if walk.total < best {
            best = walk.total;
            solution = Some(walk.selected.clone());

            if best as f64 + p.sense().sign() * p.offset() <= bound {
                break;
            }
        } else if walk.total > before
            && random(1_000_000) as f64 >= 1e6 * ((before - walk.total) as f64 / (0.4 * unit)).exp()
        {
            while let Some(k) = walk.changed.pop() {
                walk.flip(k);
            }
            walk.missing.clear();
        }
    }
    candidate(p, solution?.into_iter().map(f64::from).collect(), ids, 0.)
}
