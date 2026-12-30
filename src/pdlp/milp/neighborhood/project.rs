//! Substitute continuous equalities into variable bounds. Score swaps
//! in the projected rows and leave completion to the original LP.

use super::{Csr, Problem};

mod calendar;
pub(super) mod small;

struct Row {
    variable: usize,
    offset: f64,
    lo: f64,
    hi: f64,
    value: f64,
    weight: f64,
    price: Option<(usize, f64)>,
}

impl Row {
    fn error(&self, x: f64) -> f64 {
        (self.lo - x).max(x - self.hi).max(0.)
    }
}

// A resolved column is either a switch or one row of an affine map.
// Append each new expression in row order. One transpose at the end
// gives the swap loop a contiguous slice for each switch.
// For an exact bound the caller checks integer input magnitudes first.
// Permit only unit divisions and nonnegative projected loads in that mode.
fn project(
    p: &Problem,
    ids: &[usize],
    exact: bool,
    stop: &impl Fn() -> bool,
) -> Option<(Vec<Row>, Csr<f64>)> {
    let n = p.num_vars();
    const SWITCH: usize = usize::MAX;
    let mut forms = vec![None; n];

    for &j in ids {
        forms[j] = Some(SWITCH);
    }

    let b = p.row_bounds();
    let mut rows = Vec::<Row>::new();
    let mut ptr = vec![0u32];
    let mut indices = Vec::<u32>::new();
    let mut values = Vec::<f64>::new();

    let mut scratch = vec![0.; n];
    let mut budget = 2_000_000usize;

    loop {
        let before = rows.len();

        for i in 0..p.num_rows() {
            if i % 32 == 0 && stop() {
                return None;
            }
            if b.lower()[i] != b.upper()[i] {
                continue;
            }
            let (cols, vs) = p.constraints().row(i);
            budget = budget.checked_sub(cols.len() + 1)?;
            let mut free = cols
                .iter()
                .zip(vs)
                .filter(|&(&j, _)| forms[j as usize].is_none());
            let Some((&col, &pivot)) = free.next() else {
                continue;
            };

            if free.next().is_some() || pivot == 0. {
                continue;
            }

            if exact && pivot.abs() != 1. {
                return None;
            }

            let j = col as usize;
            let mut offset = b.lower()[i];

            for (&k, &a) in cols.iter().zip(vs) {
                if k == col {
                    continue;
                }
                let r = forms[k as usize]?;

                if r == SWITCH {
                    scratch[k as usize] -= a;
                } else {
                    offset -= a * rows[r].offset;
                    let range = ptr[r] as usize..ptr[r + 1] as usize;
                    budget = budget.checked_sub(range.len())?;

                    for t in range {
                        scratch[indices[t] as usize] -= a * values[t];
                    }
                }
            }
            offset /= pivot;

            if !offset.is_finite() || (exact && offset.abs() > small::MAX) {
                return None;
            }

            budget = budget.checked_sub(n)?;

            for (k, entry) in scratch.iter_mut().enumerate() {
                let v = std::mem::take(entry) / pivot;

                if exact && !(0. ..=small::MAX).contains(&v) {
                    return None;
                }
                if v != 0. {
                    indices.push(k as u32);
                    values.push(v);
                }
            }
            if values.len() > 200_000 {
                return None;
            }
            ptr.push(values.len() as u32);
            forms[j] = Some(rows.len());
            rows.push(Row {
                variable: j,
                offset,
                lo: p.var_bounds().lower()[j] - offset,
                hi: p.var_bounds().upper()[j] - offset,
                value: 0.,
                weight: 1.,
                price: None,
            });
        }

        if rows.len() == before {
            break;
        }
    }

    if values.is_empty() || stop() {
        return None;
    }
    for i in 0..p.num_rows() {
        if i % 128 == 0 && stop() {
            return None;
        }
        let (cols, vs) = p.constraints().row(i);

        if let ([a, b], [c, d]) = (cols, vs)
            && c.abs() == 1.
            && *c == -*d
        {
            // Recover delay >= start + offset in either row orientation.
            for (sign, offset) in [
                (*c, p.row_bounds().lower()[i]),
                (-*c, -p.row_bounds().upper()[i]),
            ] {
                let (y, start) = if sign > 0. { (*a, *b) } else { (*b, *a) };
                let y = y as usize;

                if offset.is_finite()
                    && p.sense().sign() * p.objective()[y] == 1.
                    && let Some(r) = forms[start as usize]
                    && r != SWITCH
                {
                    rows[r].price = Some((y, rows[r].offset + offset));
                }
            }
        }
    }
    let columns = Csr::from_raw_parts(rows.len(), n, ptr, indices, values)
        .ok()?
        .transpose();
    Some((rows, columns))
}

fn update(columns: &Csr<f64>, rows: &mut [Row], j: usize, sign: f64) {
    let (rs, vs) = columns.row(j);

    for (&i, &a) in rs.iter().zip(vs) {
        rows[i as usize].value += sign * a;
    }
}

// Partition job indices without constructing the dense graph of
// pairwise interactions in a busy time slot.
fn components(groups: &[(usize, Vec<usize>)], columns: &Csr<f64>, m: usize) -> Vec<Vec<usize>> {
    let mut links = super::super::integral::Signs::new(groups.len());

    let mut owner = vec![None; m];

    for (k, (_, ids)) in groups.iter().enumerate() {
        for &j in ids {
            for &i in columns.row(j).0 {
                if let Some(other) = owner[i as usize].replace(k) {
                    links.join(k, other, false);
                }
            }
        }
    }
    let mut parts = vec![Vec::new(); groups.len()];

    for k in 0..groups.len() {
        parts[links.root(k).0].push(k);
    }

    parts.retain(|p| !p.is_empty());

    parts
}

pub(super) struct Assignment {
    columns: Csr<f64>,
    rows: Vec<Row>,
    selected: Vec<usize>,
    // Individual delays can be traded. A shared peak cannot.
    charges: Option<Vec<f64>>,
}

impl Assignment {
    // A chain of exchanges can only involve jobs connected through
    // projected rows. Count all but the last choice in each group.
    pub(super) fn linked_alternatives(&self, groups: &[(usize, Vec<usize>)]) -> u64 {
        components(groups, &self.columns, self.rows.len())
            .iter()
            .map(|part| part.iter().map(|&k| (groups[k].1.len() - 1) as u64).sum())
            .max()
            .unwrap_or(0)
    }

    pub(super) fn point(&self) -> Vec<f64> {
        let mut x = vec![0.; self.columns.nrows()];

        for &j in &self.selected {
            x[j] = 1.;
        }
        x
    }

    fn select(&mut self, k: usize, j: usize) {
        let old = std::mem::replace(&mut self.selected[k], j);
        update(&self.columns, &mut self.rows, old, -1.);
        update(&self.columns, &mut self.rows, j, 1.);
    }

    fn blocked(&self, old: usize, new: usize) -> Option<u32> {
        let (removed, _) = self.columns.row(old);
        let (added, _) = self.columns.row(new);
        removed.iter().chain(added).copied().find(|&i| {
            let r = &self.rows[i as usize];
            r.error(r.value) > 1e-8
        })
    }

    // One job may need to give up a slot before another can move earlier.
    // Only try contributors to the first newly violated row.
    fn make_room(
        &mut self,
        groups: &[(usize, Vec<usize>)],
        cost: &[f64],
        i: u32,
        (old, new): (usize, usize),
        spend: &mut impl FnMut(usize) -> bool,
    ) -> bool {
        let saving = cost[old] - cost[new];
        let row = &self.rows[i as usize];
        let excess = row.value > row.hi;
        let touched = self.columns.row(old).0.len() + self.columns.row(new).0.len();

        for (k, (_, choices)) in groups.iter().enumerate() {
            let active = self.selected[k];
            let (rows, values) = self.columns.row(active);

            let Ok(t) = rows.binary_search(&i) else {
                continue;
            };
            let released = values[t];

            if active == new || (released > 0.) != excess {
                continue;
            }

            if !spend(choices.len()) {
                return false;
            }

            let work = touched + rows.len();

            for &j in choices {
                if active == j || cost[j] - cost[active] >= saving {
                    continue;
                }
                // The replacement must resolve this overload by itself.
                // Reject it before updating every row used by the job.
                let (rs, vs) = self.columns.row(j);
                let added = rs.binary_search(&i).map_or(0., |t| vs[t]);
                let row = &self.rows[i as usize];

                if row.error(row.value - released + added) > 1e-8 {
                    continue;
                }

                if !spend(work + rs.len()) {
                    return false;
                }

                self.select(k, j);

                if self.blocked(old, new).is_none() && self.blocked(active, j).is_none() {
                    return true;
                }
                self.select(k, active);
            }
        }
        false
    }

    fn exchange(
        &mut self,
        groups: &[(usize, Vec<usize>)],
        cost: &[f64],
        stop: &impl Fn() -> bool,
        mut budget: usize,
    ) -> bool {
        let mut spend = |work| {
            budget = budget.saturating_sub(work);
            budget > 0 && !stop()
        };

        let mut changed = false;

        // A later exchange can release a slot needed by an earlier
        // job. Each move strictly lowers delay and shares the original
        // work budget, including rescans of the same choices.
        loop {
            let mut moved = false;

            for (k, (_, choices)) in groups.iter().enumerate() {
                if !spend(choices.len()) {
                    return changed;
                }

                let old = self.selected[k];

                for &j in choices {
                    if cost[j] >= cost[old] {
                        continue;
                    }
                    if !spend(
                        groups.len() + self.columns.row(old).0.len() + self.columns.row(j).0.len(),
                    ) {
                        return changed;
                    }

                    self.select(k, j);

                    if let Some(i) = self.blocked(old, j)
                        && !self.make_room(groups, cost, i, (old, j), &mut spend)
                    {
                        self.select(k, old);
                        continue;
                    }

                    changed = true;
                    moved = true;
                    break;
                }
            }
            if !moved {
                return changed;
            }
        }
    }

    pub(super) fn guide(
        &mut self,
        groups: &[(usize, Vec<usize>)],
        root: &[f64],
        stop: impl Fn() -> bool,
    ) -> bool {
        let mut changed = false;
        let mut budget = 4_000_000usize;

        // Move back toward the LP optimum without reopening a
        // projected violation. Undo each rejected swap immediately.
        for _ in 0..8 {
            let mut moved = false;

            for (k, (_, group)) in groups.iter().enumerate() {
                if stop() {
                    return false;
                }

                let old = self.selected[k];
                update(&self.columns, &mut self.rows, old, -1.);
                let affected = self.columns.row(old).0.len();
                let mut best = old;

                for &j in group {
                    if root[j] <= root[best] {
                        continue;
                    }
                    let work = affected + self.columns.row(j).0.len() + 1;
                    budget = budget.saturating_sub(work);

                    if budget == 0 || stop() {
                        update(&self.columns, &mut self.rows, old, 1.);
                        return false;
                    }

                    update(&self.columns, &mut self.rows, j, 1.);

                    if self.blocked(old, j).is_none() {
                        best = j;
                    }

                    update(&self.columns, &mut self.rows, j, -1.);
                }

                update(&self.columns, &mut self.rows, best, 1.);
                moved |= old != best;
                self.selected[k] = best;
            }

            changed |= moved;

            if !moved {
                break;
            }
        }

        self.charges
            .take()
            .is_some_and(|cost| self.exchange(groups, &cost, &stop, budget))
            || changed
    }
}

// A charge y >= start + offset can be private to one group (total delay)
// or shared by all groups (peak). Scores guide swaps, never tree bounds.
struct Pricing {
    cost: Vec<f64>,
    starts: Vec<usize>,
    peak: bool,
}

impl Pricing {
    // Independent charges add. A shared charge only pays for the peak.
    fn combine(&self, current: f64, next: f64) -> f64 {
        if self.peak {
            current.max(next)
        } else {
            current + next
        }
    }

    fn read(
        p: &Problem,
        groups: &[(usize, Vec<usize>)],
        columns: &Csr<f64>,
        rows: &[Row],
        stop: &impl Fn() -> bool,
    ) -> Option<Self> {
        if groups.len() < 2 || !rows.iter().any(|r| r.price.is_some()) {
            return None;
        }

        let mut starts = Vec::with_capacity(groups.len());

        let mut seen = vec![false; rows.len()];
        let mut charges = Vec::with_capacity(groups.len());

        let mut cost = vec![0.; p.num_vars()];

        for (_, group) in groups {
            let mut start = None;

            for (k, &j) in group.iter().enumerate() {
                if k.is_multiple_of(256) && stop() {
                    return None;
                }

                let (rs, vs) = columns.row(j);

                for (&r, &v) in rs.iter().zip(vs) {
                    let i = r as usize;

                    if rows[i].price.is_some() {
                        if v.fract() != 0. || start.replace(i).is_some_and(|k| k != i) {
                            return None;
                        }
                        cost[j] = v;
                    }
                }
            }

            let i = start?;
            let (y, offset) = rows[i].price?;

            if std::mem::replace(&mut seen[i], true)
                || offset.fract() != 0.
                || p.var_bounds().lower()[y] != 0.
            {
                return None;
            }
            starts.push(i);
            charges.push(y);

            for &j in group {
                cost[j] = (cost[j] + offset).max(0.);

                if !cost[j].is_finite() {
                    return None;
                }
            }
        }

        charges.sort_unstable();
        charges.dedup();
        let peak = charges.len() == 1;

        if !peak && charges.len() != groups.len() {
            return None;
        }

        Some(Self { cost, starts, peak })
    }

    // A lower offset in delay >= start + offset means a later due date.
    // Order those jobs first, keeping starts aligned with their job.
    fn order(&mut self, groups: &mut [(usize, Vec<usize>)], rows: &[Row]) -> Option<()> {
        let mut jobs = Vec::with_capacity(groups.len());

        for (&i, group) in self.starts.iter().zip(groups.iter_mut()) {
            let offset = rows[i].price?.1;
            group
                .1
                .sort_by(|&j, &k| self.cost[j].total_cmp(&self.cost[k]));
            jobs.push((offset, i, std::mem::take(group)));
        }

        jobs.sort_by(|(a, _, (_, x)), (b, _, (_, y))| {
            a.total_cmp(b).then_with(|| y.len().cmp(&x.len()))
        });

        for (k, (_, i, group)) in jobs.into_iter().enumerate() {
            groups[k] = group;
            self.starts[k] = i;
        }
        Some(())
    }
}

fn single_choices(groups: &[(usize, Vec<usize>)], ids: &[usize]) -> bool {
    groups.iter().all(|g| g.0 == 1) && groups.iter().map(|g| g.1.len()).sum::<usize>() == ids.len()
}

pub(super) fn trial(
    p: &Problem,
    ids: &[usize],
    groups: &mut [(usize, Vec<usize>)],
    priced_only: bool,
    stop: impl Fn() -> bool,
) -> Option<Assignment> {
    if !single_choices(groups, ids) {
        return None;
    }
    let (mut rows, columns) = project(p, ids, false, &stop)?;
    let mut prices = Pricing::read(p, groups, &columns, &rows, &stop);
    let mut passes = 1;

    if priced_only {
        let pricing = prices.as_mut()?;

        if !pricing.peak {
            pricing.order(groups, &rows)?;
            passes = 2;
        }
    }

    // Give private delays a second run with twice the penalty for
    // lateness. Share the work limits and reuse the affine projection.
    let limits: Vec<_> = rows.iter().map(|r| r.hi).collect();
    let mut winner = None;
    let mut best = f64::INFINITY;

    for pass in 0..passes {
        if pass != 0 {
            if best == 0. || stop() {
                break;
            }

            for row in &mut rows {
                row.weight = 1.;
                row.value = 0.;
            }
        }
        if let Some((cost, chosen)) = repair(
            &columns,
            &mut rows,
            groups,
            prices.as_ref(),
            passes,
            2. * (pass + 1) as f64,
            &stop,
        ) && cost < best
        {
            best = cost;
            winner = Some(chosen);
        }
    }
    let selected = winner?;

    for (r, hi) in rows.iter_mut().zip(limits) {
        r.value = 0.;
        r.hi = hi;
    }
    for &j in &selected {
        update(&columns, &mut rows, j, 1.);
    }

    Some(Assignment {
        columns,
        rows,
        selected,
        charges: prices.filter(|p| !p.peak).map(|p| p.cost),
    })
}

fn repair(
    columns: &Csr<f64>,
    rows: &mut [Row],
    groups: &[(usize, Vec<usize>)],
    prices: Option<&Pricing>,
    passes: usize,
    bias: f64,
    stop: &impl Fn() -> bool,
) -> Option<(f64, Vec<usize>)> {
    let mut state = 42u64;
    let mut random = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize
    };

    let mut selected = groups
        .iter()
        .map(|(_, g)| g[random() % g.len()])
        .collect::<Vec<_>>();

    for &j in &selected {
        update(columns, rows, j, 1.);
    }

    let mut winner = None;
    let mut best = f64::INFINITY;
    let mut budget = 20_000_000usize / passes;

    'repair: for step in 0..20_000 / passes {
        if stop() || budget == 0 {
            break;
        }

        // Sample a violated row uniformly. Repeated violations get a
        // larger penalty, with decay to forget earlier assignments.
        let mut bad = None;
        let mut count = 0;
        let Some(left) = budget.checked_sub(rows.len() + selected.len()) else {
            break;
        };
        budget = left;

        for (i, r) in rows.iter_mut().enumerate() {
            if step % 100 == 99 {
                r.weight = 0.85 * r.weight + 0.15;
            }
            if r.error(r.value) > 1e-8 {
                count += 1;

                if random().is_multiple_of(count) {
                    bad = Some(i);
                }

                if step % 5 == 0 {
                    r.weight += 1.;
                }
            }
        }

        let i = if let Some(i) = bad {
            i
        } else {
            let Some(prices) = prices else {
                return Some((0., selected));
            };

            let cost = selected
                .iter()
                .fold(0., |cost, &j| prices.combine(cost, prices.cost[j]));

            if cost < best {
                best = cost;
                winner = Some(selected.clone());
            }
            if cost == 0. {
                break;
            }

            if prices.peak {
                for &i in &prices.starts {
                    let (_, offset) = rows[i].price?;
                    rows[i].hi = rows[i].hi.min(cost - 1. - offset);
                }

                prices.starts[selected.iter().position(|&j| prices.cost[j] == cost)?]
            } else {
                let a = random() % selected.len();
                let b = random() % selected.len();
                prices.starts[if prices.cost[selected[a]] > prices.cost[selected[b]] {
                    a
                } else {
                    b
                }]
            }
        };

        // Remove one contributor before comparing alternatives. Every
        // candidate then pays only its own change in weighted violation.
        let mut pick = None;
        let mut choices = 0;
        let positive = bad.is_none() || rows[i].value > rows[i].hi;

        for (k, &j) in selected.iter().enumerate() {
            let (rs, vs) = columns.row(j);

            if let Ok(t) = rs.binary_search(&(i as u32))
                && (vs[t] > 0.) == positive
            {
                choices += 1;

                if random().is_multiple_of(choices) {
                    pick = Some(k);
                }
            }
        }

        let k = pick.unwrap_or_else(|| random() % groups.len());
        let old = selected[k];
        update(columns, rows, old, -1.);

        let mut best = f64::INFINITY;

        for (index, &j) in groups[k].1.iter().enumerate() {
            if index != 0 && index.is_multiple_of(256) && stop() {
                break 'repair;
            }

            if j == old {
                continue;
            }
            let (rs, vs) = columns.row(j);
            let Some(left) = budget.checked_sub(rs.len() + 1) else {
                break 'repair;
            };
            budget = left;
            let mut score = 0.5 * random() as f64 / (u32::MAX as f64 + 1.);

            if let Some(prices) = prices {
                // A shared peak already tightens the projected limits.
                // For private charges the move score carries the full bias.
                score += prices.cost[j] * if prices.peak { 0.1 } else { bias };
            }

            for (&r, &v) in rs.iter().zip(vs) {
                let r = &rows[r as usize];
                score += r.weight * (r.error(r.value + v) - r.error(r.value));
            }
            if score < best {
                best = score;
                selected[k] = j;
            }
        }
        update(columns, rows, selected[k], 1.);
    }

    Some((best, winner?))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn two_jobs(sign: f64, delay: f64) -> Assignment {
        // Jobs A and B have two start choices each. The two cheapest
        // choices (0 and 3) compete for the same unit of capacity.
        Assignment {
            columns: Csr::from_triplets(4, 1, [(0, 0, sign), (3, 0, sign)]).unwrap(),
            rows: vec![Row {
                variable: 0,
                offset: 0.,
                lo: sign.min(0.),
                hi: sign.max(0.),
                value: sign,
                weight: 1.,
                price: None,
            }],
            selected: vec![0, 2],
            charges: Some(vec![0., delay, 3., 0.]),
        }
    }

    #[test]
    fn sorting_individual_delays_keeps_each_jobs_charge_row() {
        let rows = [-7., -4., -7.]
            .into_iter()
            .enumerate()
            .map(|(i, offset)| Row {
                variable: 0,
                offset: 0.,
                lo: 0.,
                hi: 20.,
                value: 0.,
                weight: 1.,
                price: Some((i, offset)),
            })
            .collect::<Vec<_>>();

        let mut pricing = Pricing {
            cost: vec![0., 0., 3., 1., 5., 4., 2.],
            starts: vec![1, 0, 2],
            peak: false,
        };

        let mut groups = [(1, vec![1, 0]), (1, vec![2, 3]), (1, vec![4, 5, 6])];
        pricing.order(&mut groups, &rows).unwrap();

        // Later jobs go first, then the job with more alternatives.
        // Tied delays retain their input order.
        assert_eq!(
            groups,
            [(1, vec![6, 5, 4]), (1, vec![3, 2]), (1, vec![1, 0])]
        );
        assert_eq!(pricing.starts, [2, 0, 1]);
    }

    #[test]
    fn unrelated_time_slots_do_not_extend_an_exchange_chain() {
        let mut jobs = two_jobs(1., 1.);
        let groups = [(1, vec![0, 1]), (1, vec![2, 3]), (1, vec![4, 5, 6])];
        jobs.rows.push(Row {
            variable: 0,
            offset: 0.,
            lo: 0.,
            hi: 1.,
            value: 0.,
            weight: 1.,
            price: None,
        });
        // Only the first two jobs share a slot.
        jobs.columns = Csr::from_triplets(7, 2, [(0, 0, 1.), (3, 0, 1.), (4, 1, 1.)]).unwrap();
        assert_eq!(jobs.linked_alternatives(&groups), 2);

        // A different start for the middle job now links all three.
        jobs.columns =
            Csr::from_triplets(7, 2, [(0, 0, 1.), (2, 1, 1.), (3, 0, 1.), (4, 1, 1.)]).unwrap();
        assert_eq!(jobs.linked_alternatives(&groups), 4);
    }

    #[test]
    fn move_a_job_only_if_the_other_saves_more_delay() {
        let groups = [(1, vec![0, 1]), (1, vec![2, 3])];
        let root = [1., 0., 1., 0.];

        for sign in [1., -1.] {
            let mut jobs = two_jobs(sign, 1.);
            assert!(jobs.guide(&groups, &root, || false));
            assert_eq!(jobs.selected, [1, 3]);
            assert_eq!(jobs.rows[0].value, sign);

            let mut tie = two_jobs(sign, 3.);
            assert!(!tie.guide(&groups, &root, || false));
            assert_eq!(tie.selected, [0, 2]);
            assert_eq!(tie.rows[0].value, sign);
        }
    }

    #[test]
    fn exchanges_skip_replacements_that_still_occupy_the_blocked_slot() {
        let groups = [(1, vec![0, 4, 5, 6, 1]), (1, vec![2, 3])];

        for sign in [1., -1.] {
            let mut jobs = two_jobs(sign, 1.);
            // Only start 1 frees the slot for the cheaper start 3.
            // There is room for one full exchange check.
            jobs.columns = Csr::from_triplets(7, 1, [0, 3, 4, 5, 6].map(|j| (j, 0, sign))).unwrap();
            let costs = [0., 1., 3., 0., 1., 1., 1.];
            assert!(jobs.exchange(&groups, &costs, &|| false, 18));
            assert_eq!(jobs.selected, [1, 3]);
            assert_eq!(jobs.rows[0].value, sign);
        }
    }

    #[test]
    fn a_later_exchange_can_free_a_slot_for_an_earlier_job() {
        // A needs B's slot and B needs C's. The first pass can
        // move B and C together. The next one can then move A.
        let groups = [(1, vec![0, 1]), (1, vec![2, 3]), (1, vec![4, 5])];
        let mut jobs = two_jobs(1., 1.);
        jobs.columns =
            Csr::from_triplets(6, 2, [(1, 0, 1.), (2, 0, 1.), (3, 1, 1.), (4, 1, 1.)]).unwrap();
        jobs.rows.push(Row {
            variable: 0,
            offset: 0.,
            lo: 0.,
            hi: 1.,
            value: 1.,
            weight: 1.,
            price: None,
        });
        jobs.selected = vec![0, 2, 4];
        let cost = [1., 0., 2., 0., 5., 0.];
        assert!(jobs.exchange(&groups, &cost, &|| false, 1000));
        assert_eq!(jobs.selected, [1, 3, 5]);
    }

    #[test]
    fn exhausted_budget_undoes_the_first_half_of_an_exchange() {
        let groups = [(1, vec![0, 1]), (1, vec![2, 3])];
        let mut jobs = two_jobs(1., 1.);
        let cost = jobs.charges.take().unwrap();

        assert!(!jobs.exchange(&groups, &cost, &|| false, 9));
        assert_eq!(jobs.selected, [0, 2]);
        assert_eq!(jobs.rows[0].value, 1.);
    }

    #[test]
    fn cancellation_during_guidance_restores_the_removed_job() {
        let groups = [(1, vec![0, 1]), (1, vec![2, 3])];
        let mut jobs = two_jobs(1., 1.);
        let started = std::cell::Cell::new(false);

        assert!(!jobs.guide(&groups, &[0., 1., 1., 0.], || started.replace(true)));
        assert_eq!(jobs.selected, [0, 2]);
        assert_eq!(jobs.rows[0].value, 1.);
    }

    #[test]
    fn cancellation_keeps_the_checked_assignment() {
        let groups = [(1, vec![0, 1]), (1, vec![2, 3])];
        let mut jobs = two_jobs(1., 1.);
        assert!(!jobs.guide(&groups, &[0.; 4], || true));
        assert_eq!(jobs.selected, [0, 2]);
        assert_eq!(jobs.rows[0].value, 1.);
    }
}
