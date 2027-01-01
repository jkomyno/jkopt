//! Longest paths for inequalities of the form to >= from + lag.
//! A positive cycle is a contradiction. Keep only the endpoints of
//! optional arcs during search and restore all potentials at the end.

use super::{Arc, Choices, Column, MAX, PORTS, SPAN, UNREACHED};

pub(super) struct Distances {
    pub(super) n: usize,
    pub(super) d: Vec<i32>,
}

impl Distances {
    pub(super) fn new(n: usize) -> Self {
        let mut d = vec![UNREACHED; n * n];

        for i in 0..n {
            d[i * n + i] = 0;
        }
        Self { n, d }
    }

    pub(super) fn get(&self, a: u16, b: u16) -> i32 {
        self.d[usize::from(a) * self.n + usize::from(b)]
    }

    pub(super) fn insert(&mut self, e: Arc) {
        let slot = &mut self.d[usize::from(e.from) * self.n + usize::from(e.to)];
        *slot = (*slot).max(e.lag);
    }

    pub(super) fn fixed(&self, a: u16, b: u16) -> bool {
        let w = self.get(a, b);
        w != UNREACHED && -w == self.get(b, a)
    }

    pub(super) fn close(&mut self, stop: &impl Fn() -> bool) -> Option<()> {
        let n = self.n;

        for k in 0..n {
            if k % 16 == 0 && stop() {
                return None;
            }
            let (before, rest) = self.d.split_at_mut(k * n);
            let (mid, after) = rest.split_at_mut(n);

            if mid[k] > 0 {
                return None;
            }

            for row in before.chunks_exact_mut(n).chain(after.chunks_exact_mut(n)) {
                let left = row[k];

                if left == UNREACHED {
                    continue;
                }

                for (value, &right) in row.iter_mut().zip(mid.iter()) {
                    if right != UNREACHED {
                        let through = left + right;

                        if through > *value {
                            if !(-SPAN..=SPAN).contains(&through) {
                                return None;
                            }

                            *value = through;
                        }
                    }
                }
            }
        }

        // Every maximum in a consistent graph can use a simple path.
        if (0..n).any(|i| self.d[i * n + i] > 0) {
            return None;
        }
        Some(())
    }

    // Longest distances from a virtual source with zero arcs to every
    // vertex satisfy all active differences, even in disconnected
    // components. A final translation pins vertex zero.
    pub(super) fn potentials(&self) -> [i32; MAX] {
        let mut values = [0; MAX];

        for row in self.d.chunks_exact(self.n) {
            for (v, &d) in values.iter_mut().zip(row) {
                *v = (*v).max(d);
            }
        }

        values
    }

    // Start from the closed mandatory graph. Each improved switch
    // needs just one row of this closure to propagate its new bound
    // to every reachable clock. A longest simple path uses at most
    // n-1 switches. An improvement on pass n signals a positive cycle.
    pub(super) fn lift(&self, columns: &[Column], stop: &impl Fn() -> bool) -> Option<[i32; MAX]> {
        let mut x = self.potentials();

        for _ in 0..self.n {
            if stop() {
                return None;
            }

            let mut changed = false;

            for &col in columns {
                let Column::Switch {
                    active: true, arc, ..
                } = col
                else {
                    continue;
                };
                let from = usize::from(arc.from);
                let to = usize::from(arc.to);
                let bound = x[from] + arc.lag;

                if bound <= x[to] {
                    continue;
                }
                let row = &self.d[to * self.n..(to + 1) * self.n];

                for (value, &step) in x.iter_mut().zip(row) {
                    if step != UNREACHED && bound + step > *value {
                        if bound + step > SPAN {
                            return None;
                        }

                        *value = bound + step;
                    }
                }

                changed = true;
            }

            if !changed {
                return Some(x);
            }
        }
        None
    }

    // Some arcs can be made equalities without restricting any
    // choice of switches. A cycle using switches alternates between
    // enabled arcs and paths from their heads to their tails. A new
    // reverse arc is safe if all those connecting distances stay put.
    // Test the stronger condition that every changed path starts at
    // the tail-only vertex or ends at the head-only vertex.
    fn tighten(&mut self, head: u16, tail: u16) -> Option<()> {
        let lag = self.get(head, tail);

        if lag == UNREACHED || self.get(tail, head) == -lag {
            return Some(());
        }
        let n = self.n;
        let h = usize::from(head);
        let t = usize::from(tail);

        for i in 0..n {
            if i == t || self.d[i * n + t] == UNREACHED {
                continue;
            }
            let via = self.d[i * n + t] - lag;

            if via <= self.d[i * n + h] {
                continue;
            }
            for j in 0..n {
                let to = self.d[h * n + j];

                if j != h && to != UNREACHED && via + to > self.d[i * n + j] {
                    return Some(());
                }
            }
        }
        // Only row t and column h can have changed. The previous
        // closure guarantees that neither new distance is weaker.
        for i in 0..n {
            let before = self.d[i * n + t];
            let after = self.d[h * n + i];

            if before != UNREACHED {
                if (before - lag).abs() > SPAN {
                    return None;
                }
                self.d[i * n + h] = before - lag;
            }
            if after != UNREACHED {
                if (after - lag).abs() > SPAN {
                    return None;
                }
                self.d[t * n + i] = after - lag;
            }
        }
        Some(())
    }

    pub(super) fn project(
        &mut self,
        choices: &mut Choices,
        stop: &impl Fn() -> bool,
    ) -> Option<Self> {
        let mut use_as = [0_u8; MAX];

        for arm in &choices.options {
            use_as[usize::from(arm.edge.from)] |= 1;
            use_as[usize::from(arm.edge.to)] |= 2;
        }
        // A narrow interval is a useful candidate. Test at most one
        // partner per head, independent of the number of enabled sets.
        for i in 0..self.n {
            if use_as[i] != 2 {
                continue;
            }

            if stop() {
                return None;
            }

            let mut gap = i32::MAX;
            let mut best = None;

            for (j, &role) in use_as[..self.n].iter().enumerate() {
                if role != 1 {
                    continue;
                }

                let a = self.d[i * self.n + j];
                let b = self.d[j * self.n + i];

                if a == UNREACHED || b == UNREACHED {
                    continue;
                }
                let room = -a - b;

                if room < gap {
                    best = Some(j);
                    gap = room;
                }
            }
            if let Some(j) = best {
                self.tighten(i as u16, j as u16)?;
            }
        }

        // Clocks at a fixed offset share a representative. Substitute
        // x[i] = x[rep[i]] + delta[i] in the optional inequalities.
        use_as[0] = 3;
        let mut reps = [0u16; MAX];
        let mut index = [0u16; MAX];
        let mut delta = [0i32; MAX];
        let mut size = 0;

        for i in 0..self.n {
            if use_as[i] == 0 {
                continue;
            }

            if let Some(k) = reps[..size].iter().position(|&v| self.fixed(v, i as u16)) {
                index[i] = k as u16;
                delta[i] = self.get(reps[k], i as u16);
            } else {
                reps[size] = i as u16;
                index[i] = size as u16;
                size += 1;
            }
        }

        if size > PORTS {
            return None;
        }
        let mut grid = Self::new(size);

        for (i, &a) in reps[..size].iter().enumerate() {
            for (j, &b) in reps[..size].iter().enumerate() {
                grid.d[i * size + j] = self.get(a, b);
            }
        }

        for arm in &mut choices.options {
            let a = usize::from(arm.edge.from);
            let b = usize::from(arm.edge.to);
            arm.edge.lag += delta[a] - delta[b];
            arm.edge.from = index[a];
            arm.edge.to = index[b];
        }

        // A path through the origin is a sum of two bounds.
        // Store those bounds once instead of maintaining every pair
        // of unrelated endpoints whenever one bound improves.
        for i in 1..size {
            for j in 1..size {
                let a = grid.d[i * size];
                let b = grid.d[j];

                if i != j && a != UNREACHED && b != UNREACHED && a + b == grid.d[i * size + j] {
                    grid.d[i * size + j] = UNREACHED;
                }
            }
        }
        grid.separate(choices);

        Some(grid)
    }

    // After eliminating paths through zero, a positive cycle must already
    // occur inside one connected component. Join the endpoints of every
    // alternative of a clause, since the clause itself can link components.
    // With a fixed reward set each block then admits its own witness.
    fn separate(&mut self, choices: &mut Choices) {
        let mut label: [u8; PORTS] = std::array::from_fn(|i| i as u8);
        let n = self.n;
        let join = |label: &mut [u8; PORTS], a: u16, b: u16| {
            let from = label[usize::from(a)];
            let to = label[usize::from(b)];

            if from != to {
                for v in &mut label[1..n] {
                    if *v == from {
                        *v = to;
                    }
                }
            }
        };

        for (i, row) in self.d.chunks_exact(self.n).enumerate().skip(1) {
            for (j, &d) in row.iter().enumerate().skip(1) {
                if d != UNREACHED {
                    join(&mut label, i as u16, j as u16);
                }
            }
        }

        self.recenter(&label, choices);

        for i in 0..choices.clauses.len() {
            let mut vertices = choices
                .arms(choices.clauses[i])
                .iter()
                .flat_map(|arm| [arm.edge.from, arm.edge.to])
                .filter(|&v| v != 0);
            let first = vertices.next().unwrap_or(0);

            for v in vertices {
                join(&mut label, first, v);
            }

            choices.clauses[i].block = first as u8;
        }
        for group in &mut choices.clauses {
            group.block = label[usize::from(group.block)];
        }

        choices.clauses.sort_unstable_by_key(|g| (g.block, g.start));
    }

    // A component touched only by internal arcs can be translated
    // freely in the projection. Its closure retains every bound on
    // differences from the old origin. Fixing another vertex to zero
    // therefore preserves feasibility for every subset of its arcs.
    // If all distances factor through one clock, keep only the
    // bounds relative to that clock. Restore the original absolute
    // bounds by closing the full graph with the selected arcs.
    fn recenter(&mut self, label: &[u8; PORTS], choices: &Choices) {
        let n = self.n;
        let mut linked = [false; PORTS];

        for arm in &choices.options {
            let a = label[usize::from(arm.edge.from)];
            let b = label[usize::from(arm.edge.to)];

            if a != b {
                linked[usize::from(a)] = true;
                linked[usize::from(b)] = true;
            }
        }

        let mut members = [0; PORTS];

        for r in 1..n {
            if usize::from(label[r]) != r || linked[r] {
                continue;
            }

            let mut count = 0;

            for (i, &v) in label[..n].iter().enumerate() {
                if usize::from(v) == r {
                    members[count] = i;
                    count += 1;
                }
            }
            if count < 3 {
                continue;
            }
            let group = &members[..count];

            if group
                .iter()
                .any(|&i| group.iter().any(|&j| self.d[i * n + j] == UNREACHED))
            {
                continue;
            }

            // In a star the hub minimizes the sum of round-trip widths.
            let k = *group
                .iter()
                .min_by_key(|&&i| {
                    group
                        .iter()
                        .map(|&j| -i64::from(self.d[i * n + j]) - i64::from(self.d[j * n + i]))
                        .sum::<i64>()
                })
                .expect("nonempty component");

            if group.iter().any(|&i| {
                group
                    .iter()
                    .any(|&j| i != j && self.d[i * n + k] + self.d[k * n + j] != self.d[i * n + j])
            }) {
                continue;
            }
            for &i in group {
                self.d[i * n] = self.d[i * n + k];
                self.d[i] = self.d[k * n + i];
            }
            for &i in group {
                for &j in group {
                    if i != j {
                        self.d[i * n + j] = UNREACHED;
                    }
                }
            }
        }
    }
}
