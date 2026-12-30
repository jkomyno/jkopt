//! Price jobs assigned to nonempty bins with separately charged overloads.
//! The proof permits any number of jobs per bin. A separate pair search
//! supplies a feasible assignment when two slots per bin suffice.

use super::{Incumbent, Problem, candidate, units::quotient};

mod cover;
mod subsets;

const SCALE: f64 = (1 << 20) as f64;

struct Resource {
    slack: usize,
    capacity: f64,
    weight: Vec<f64>,
}

struct Bin {
    column: Vec<usize>,
    resources: Vec<Resource>,
}

fn read(p: &Problem, ids: &[usize]) -> Option<Vec<Bin>> {
    let n = p.num_vars();
    let bounds = p.row_bounds();

    if p.sense() != crate::Sense::Minimize
        || p.offset() != 0.
        || n > 4608
        || p.num_rows() > 640
        || ids.len() < 4
        || n < ids.len() + 2
        || p.num_rows() > 128 + (n - ids.len())
        || p.var_bounds().lower().iter().any(|&v| v < 0.)
        || p.objective().iter().any(|&v| v < 0.)
    {
        return None;
    }

    // One choice row per job, one nonempty row per bin and one
    // private continuous charge per resource. Determine both sizes
    // from a single choice before allocating per-column scratch.
    let width = (0..p.num_rows()).find_map(|i| {
        let v = bounds.lower()[i];

        if v == 0. || v != bounds.upper()[i] {
            return None;
        }
        let (_, values) = p.constraints().row(i);
        values.iter().all(|&a| a == v).then_some(values.len())
    })?;

    if !(2..=64).contains(&width) || !ids.len().is_multiple_of(width) {
        return None;
    }

    let count = ids.len() / width;
    let charges = p.num_rows().checked_sub(count + width)?;

    if !(width..=(2 * width).clamp(subsets::JOBS, 64)).contains(&count)
        || !(width..=(8 * width).min(n - ids.len())).contains(&charges)
    {
        return None;
    }
    let mut job = vec![None; n];
    let mut jobs = 0;
    let mut rows = Vec::with_capacity(width);
    let mut resources = Vec::with_capacity(charges);

    for i in 0..p.num_rows() {
        let (cols, a) = p.constraints().row(i);
        let lo = bounds.lower()[i];
        let hi = bounds.upper()[i];

        let unit = *a.first()?;

        if ((unit > 0. && lo == unit) || (unit < 0. && hi == unit)) && a.iter().all(|&v| v == unit)
        {
            if lo == hi {
                if cols.len() != width {
                    return None;
                }
                for &j in cols {
                    if job[j as usize].replace(jobs).is_some() {
                        return None;
                    }
                }

                jobs += 1;
            } else {
                if cols.len() != count {
                    return None;
                }
                rows.push(cols);
            }
        } else {
            resources.push(i);
        }
    }

    let m = rows.len();

    if m != width
        || jobs != count
        || job.iter().flatten().count() != ids.len()
        || ids.iter().any(|&j| job[j].is_none())
    {
        return None;
    }

    let mut owner = vec![None; n];
    let mut bins = Vec::with_capacity(m);

    for (b, cols) in rows.into_iter().enumerate() {
        let mut column = vec![n; jobs];

        for &j in cols {
            let j = j as usize;
            let k = job[j]?;

            if owner[j].replace(b).is_some() || column[k] != n {
                return None;
            }
            column[k] = j;
        }
        if column.contains(&n) {
            return None;
        }
        bins.push(Bin {
            column,
            resources: Vec::new(),
        });
    }

    let mut charged = vec![false; n];

    for i in resources {
        let (cols, a) = p.constraints().row(i);
        let lo = bounds.lower()[i];
        let hi = bounds.upper()[i];
        // A unit increase in the private overload variable must buy
        // one unit of capacity. Its coefficient fixes the sign and
        // scaling of the whole row.
        let k = cols.iter().position(|&j| job[j as usize].is_none())?;
        let scale = -a[k];
        let capacity = quotient(if scale > 0. { hi } else { lo }, scale)?;

        if !(0. ..=1e5).contains(&capacity) {
            return None;
        }

        let mut bin = None;
        let mut slack = None;

        let mut weight = vec![0.; jobs];

        for (&j, &v) in cols.iter().zip(a) {
            let j = j as usize;
            let v = quotient(v, scale)?;

            if let Some(k) = job[j] {
                let b = owner[j]?;

                if *bin.get_or_insert(b) != b || !(0. ..=1e5).contains(&v) {
                    return None;
                }
                weight[k] = v;
            } else {
                if v != -1. || slack.replace(j).is_some() || charged[j] || p.objective()[j] != 1. {
                    return None;
                }
                charged[j] = true;
            }
        }
        let r = &mut bins[bin?].resources;

        if r.len() >= 8 {
            return None;
        }
        r.push(Resource {
            slack: slack?,
            capacity,
            weight,
        });
    }

    if bins.iter().any(|b| b.resources.is_empty()) {
        return None;
    }

    Some(bins)
}

// The diagonal is a singleton. An additional index represents an
// empty slot during swaps. Round weights down and capacities up.
fn costs(bin: &Bin, ceiling: &mut [i64], cost: &mut [i64]) {
    let n = ceiling.len();
    let mut marginal = [0; 64];
    let mut scaled = [0; 64];
    let w = &mut scaled[..n];
    cost.fill(0);

    for r in &bin.resources {
        let cap = (r.capacity * SCALE).ceil() as i64;

        for (z, v) in w.iter_mut().zip(&r.weight) {
            *z = (v * SCALE) as i64;
        }
        let spare = (cap - 2 * w.iter().min().unwrap()).max(0);

        for (i, &v) in w.iter().enumerate() {
            marginal[i] += (v - spare).max(0);

            for j in 0..=n {
                let charge = (v + if i == j || j == n { 0 } else { w[j] } - cap).max(0);
                cost[i * (n + 1) + j] += charge;

                if j == n {
                    cost[j * (n + 1) + i] += charge;
                }
            }
        }
    }

    for (v, c) in ceiling.iter_mut().zip(marginal) {
        *v = (*v).min(c);
    }
}

// Bins with equal rounded charges have equal discounted prices and
// choose the same minimizing pattern. Keep their original positions
// for the primal solution and compute the marginal cap for every bin.
struct Profile {
    table: Vec<i64>,
    copies: i64,
}

struct Costs {
    profiles: Vec<Profile>,
    owner: Vec<usize>,
}

impl Costs {
    fn build(bins: &[Bin], ceiling: &mut [i64]) -> Self {
        let mut profiles = Vec::<Profile>::new();
        let mut owner = Vec::with_capacity(bins.len());
        let mut table = Vec::new();

        for bin in bins {
            table.resize((ceiling.len() + 1).pow(2), 0);
            costs(bin, ceiling, &mut table);

            if let Some(i) = profiles.iter().position(|p| p.table == table) {
                profiles[i].copies += 1;
                owner.push(i);
            } else {
                owner.push(profiles.len());
                profiles.push(Profile {
                    table: std::mem::take(&mut table),
                    copies: 1,
                });
            }
        }

        Self { profiles, owner }
    }
}

// Discount each placement by its job price, then add all prices back
// once. After two jobs, adding another costs at least its price by the
// marginal cap above. Thus a singleton or pair minimizes each bin even
// when larger sets are permitted. All sums fit in 64 bits for 64 bins,
// 64 jobs, 8 resources and scaled weights below 2^37.
fn lower(
    cost: &Costs,
    ceiling: &[i64],
    mut matched: impl FnMut(i64, &[i64]) -> bool,
    stop: &impl Fn() -> bool,
) -> i64 {
    let n = ceiling.len();
    let price = &mut [0; 64][..n];
    price.copy_from_slice(ceiling);

    let mut best_price = [0; 64];
    let gradient = &mut [0_i64; 64][..n];
    let mut best = 0;
    let scale = *ceiling.iter().max().unwrap() as f64;
    let steps = (320_000_000 / (cost.owner.len() * n * n)).min(12000);
    let mut direction = [0.; 64];
    let mut extra = scale;
    let mut level = 0;
    let mut last = 0;

    for step in 0..steps {
        if stop() {
            break;
        }

        gradient.fill(1);

        let mut value = price.iter().sum::<i64>();

        for &Profile { ref table, copies } in &cost.profiles {
            let mut min = i64::MAX;
            let mut selected = (0, 0);

            for (i, row) in table.chunks_exact(n + 1).take(n).enumerate() {
                for j in 0..=i {
                    let v = row[j] - price[i] - if i == j { 0 } else { price[j] };

                    if v < min {
                        min = v;
                        selected = (i, j);
                    }
                }
            }
            value += copies * min;
            let (i, j) = selected;
            gradient[i] -= copies;

            if i != j {
                gradient[j] -= copies;
            }
        }
        if value > best {
            best = value;
            best_price[..n].copy_from_slice(price);
        }

        // Try the best prices at geometric intervals. Even when
        // the assignment fails, the dual bound remains valid.
        let stationary = gradient.iter().all(|&g| g == 0);
        let done = step + 1;

        if (stationary || done == steps || (done >= 512 && done.is_power_of_two()))
            && matched(best, &best_price[..n])
        {
            break;
        }
        if stationary {
            break;
        }

        // Halve the target improvement after a plateau. Keep at least
        // one tick per job since prices round to integers each step.
        if (best - level) as f64 >= extra * 0.5 {
            level = best;
            last = step;
        } else if step - last >= 128 {
            last = step;
            level = best;
            extra = (extra * 0.5).max(n as f64);
        }

        // Smooth changes in the cheapest pattern, then project the
        // proposed prices back onto the proven marginal bounds.
        let mut length = 0.;

        for i in 0..n {
            direction[i] = gradient[i] as f64 + 0.875 * direction[i];
            length += direction[i] * direction[i];
        }
        let rate = ((best - value) as f64 + extra) / length.max(1.);

        for i in 0..n {
            price[i] = (price[i] + (rate * direction[i]).round() as i64).clamp(0, ceiling[i]);
        }
    }

    best
}

fn pairs(
    cost: &Costs,
    n: usize,
    temperature: f64,
    steps: usize,
    stop: &impl Fn() -> bool,
) -> [usize; 128] {
    let count = cost.owner.len();
    let mut result = [n; 128];

    for (i, s) in result[..count * 2]
        .as_chunks_mut::<2>()
        .0
        .iter_mut()
        .enumerate()
    {
        *s = [i, (i + count).min(n)];
    }
    let slots = &mut [0; 128][..count * 2];
    slots.copy_from_slice(&result[..count * 2]);

    let mut next = super::random_index(123);

    let charge =
        |i: usize, j: usize, k: usize| cost.profiles[cost.owner[i / 2]].table[j * (n + 1) + k];

    let mut value = slots
        .as_chunks::<2>()
        .0
        .iter()
        .enumerate()
        .map(|(i, s)| charge(2 * i, s[0], s[1]))
        .sum::<i64>();

    let mut best = value;

    // Reheat periodically to escape local minima of single swaps.
    for step in 0..steps {
        if step % 256 == 0 && stop() {
            break;
        }

        let i = next(slots.len());
        let j = next(slots.len());
        let (a, b) = (slots[i], slots[j]);
        let (u, v) = (slots[i ^ 1], slots[j ^ 1]);

        if i / 2 == j / 2 || a == b || b == n && u == n || a == n && v == n {
            continue;
        }
        let delta = charge(i, b, u) + charge(j, a, v) - charge(i, a, u) - charge(j, b, v);
        let t = temperature * (1. - (step % 40000) as f64 / 40000.).powi(3);

        if delta <= 0 || (next(1000000) as f64) < 1e6 * (-(delta as f64) / t).exp() {
            value += delta;
            slots.swap(i, j);

            if value < best {
                best = value;
                result[..count * 2].copy_from_slice(slots);
            }
        }
    }
    result
}

// Every assignment has a minimum required overload within error of
// an integer number of hundredths. The positive part is 1-Lipschitz.
// Sum the deviations even for absent jobs to cover every assignment.
// Additional costs, restrictions or slack can only raise the objective.
fn rounded_bound(bins: &[Bin], lower: f64) -> f64 {
    let mut error = 0.;

    for r in bins.iter().flat_map(|b| &b.resources) {
        for &v in r.weight.iter().chain([&r.capacity]) {
            let deviation = v.mul_add(100., -(v * 100.).round()).abs().next_up();
            error = (error + deviation).next_up();

            if error >= 0.5 {
                return lower;
            }
        }
    }

    let units = ((lower * 100.).next_down() - error).next_down().ceil();
    lower.max(((units - error).next_down() / 100.).next_down())
}

pub(super) fn evaluate(
    p: &Problem,
    ids: &[usize],
    stop: impl Fn() -> bool,
) -> Option<(f64, Option<Incumbent>)> {
    if stop() {
        return None;
    }

    let bins = read(p, ids)?;
    let n = bins[0].column.len();

    if n <= subsets::JOBS {
        let (value, assigned) = subsets::solve(&bins, &stop)?;

        let mut x = vec![0.; p.num_vars()];

        for (bin, &mask) in bins.iter().zip(&assigned) {
            for (i, &j) in bin.column.iter().enumerate() {
                x[j] = f64::from((mask >> i) & 1 != 0);
            }

            for r in &bin.resources {
                let terms = r
                    .weight
                    .iter()
                    .zip(&bin.column)
                    .map(|(&w, &j)| [w, x[j]])
                    .chain([[-r.capacity, 1.]]);
                let v = crate::pdlp::rounding::rounded_pairs(terms);

                if v > 0. {
                    x[r.slack] =
                        if r.capacity.fract() == 0. && r.weight.iter().all(|w| w.fract() == 0.) {
                            v
                        } else {
                            v.next_up()
                        };
                }
            }
        }
        let lower = rounded_bound(&bins, value as f64 / SCALE);
        return Some((lower, candidate(p, x, ids, 1e-10)));
    }
    let ceiling = &mut [i64::MAX; 64][..n];
    let cost = Costs::build(&bins, ceiling);
    // All rounded overloads are multiples of this common unit.
    let unit = bins
        .iter()
        .flat_map(|b| &b.resources)
        .fold(0, |g, r| {
            let cap = (r.capacity * SCALE).ceil() as i64;
            r.weight.iter().fold(super::integral::gcd(g, cap), |g, &v| {
                super::integral::gcd(g, (v * SCALE) as i64)
            })
        })
        .max(1);

    let temperature = ceiling.iter().sum::<i64>() as f64 / (10 * n) as f64;
    let candidate_for = |slots: [usize; 128]| {
        let mut x = vec![0.; p.num_vars()];

        for (bin, s) in bins.iter().zip(slots.as_chunks::<2>().0) {
            for &i in s {
                if i < n {
                    x[bin.column[i]] = 1.;
                }
            }

            for r in &bin.resources {
                let mut v = 0.;

                for &i in s {
                    if i < n {
                        v += r.weight[i];
                    }
                }

                // Allow for either summation order in the original row.
                let padding =
                    if r.capacity.fract() == 0. && r.weight.iter().all(|w| w.fract() == 0.) {
                        0.
                    } else {
                        4. * f64::EPSILON * v
                    };
                x[r.slack] = (v - r.capacity + padding).max(0.);
            }
        }

        candidate(p, x, ids, 1e-10)
    };

    // Obtain a quick assignment before pricing. Only run the full
    // exchange search if the dual-guided cover misses the target.
    let steps = (n * 24_000).min(800_000);
    let mut point = candidate_for(pairs(&cost, n, temperature, 4096, &stop));
    let lift = |raw: i64| {
        let rounded = (raw + unit - 1) / unit * unit;
        rounded_bound(&bins, rounded as f64 / SCALE)
    };

    let mut partners = Vec::new();
    let raw = lower(
        &cost,
        ceiling,
        |raw, price| {
            let bound = lift(raw);

            if point.as_ref().is_some_and(|p| p.objective - bound <= 1e-8) {
                return true;
            }

            let room = ((bound * SCALE).ceil() as i64 - raw).max(0);
            let Some(slots) = cover::find(&cost, price, room, &mut partners, &stop) else {
                return false;
            };
            // Release the pattern masks before building another primal
            // vector. Failed searches reuse them at the next checkpoint.
            partners = Vec::new();

            if let Some(matched) = candidate_for(slots)
                && point
                    .as_ref()
                    .is_none_or(|old| matched.objective < old.objective)
            {
                point = Some(matched);
            }

            point.as_ref().is_some_and(|p| p.objective - bound <= 1e-8)
        },
        &stop,
    );
    drop(partners);

    let bound = lift(raw);

    if point.as_ref().is_none_or(|p| p.objective - bound > 1e-8)
        && !stop()
        && let Some(swapped) = candidate_for(pairs(&cost, n, temperature, steps, &stop))
        && point
            .as_ref()
            .is_none_or(|p| swapped.objective < p.objective)
    {
        point = Some(swapped);
    }

    Some((bound, point))
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Bounds, Csr};

    #[test]
    fn decimal_bound_accounts_for_input_rounding_and_partial_units() {
        let mut bins = vec![Bin {
            column: vec![],
            resources: vec![Resource {
                slack: 0,
                capacity: 1.,
                weight: vec![1.23_f64.next_down()],
            }],
        }];
        let bound = rounded_bound(&bins, 0.222);
        assert!(bound > 0.229999 && bound <= bins[0].resources[0].weight[0] - 1.);
        bins[0].resources[0].weight[0] = 1.222;
        assert!(rounded_bound(&bins, 0.221) <= 1.222 - 1.);
    }

    #[test]
    fn priced_pairs_bound_larger_sets_with_unequal_capacities() {
        for seed in 0..24 {
            let bins: Vec<_> = (0..2)
                .map(|b| Bin {
                    column: vec![],
                    resources: (0..2)
                        .map(|r| Resource {
                            slack: 0,
                            capacity: ((seed + 3 * b + 4 * r) % 11) as f64 / 3.,
                            weight: (0..4)
                                .map(|i| ((seed * 7 + 3 * b + 9 * r + 5 * i) % 13) as f64 / 5.)
                                .collect(),
                        })
                        .collect(),
                })
                .collect();

            let mut ceiling = [i64::MAX; 4];
            let tables = Costs::build(&bins, &mut ceiling);
            let bound = lower(&tables, &ceiling, |_, _| false, &|| false) as f64 / SCALE;

            for mask in 1..15 {
                let mut value = 0.;

                for (b, bin) in bins.iter().enumerate() {
                    for r in &bin.resources {
                        let load: f64 = (0..4)
                            .filter(|i| (mask >> i) & 1 == b)
                            .map(|i| r.weight[i])
                            .sum();
                        value += (load - r.capacity).max(0.);
                    }
                }
                assert!(bound <= value + 1e-12);
            }
        }
    }

    #[test]
    fn duplicate_profiles_keep_their_full_charge_and_multiplicity() {
        let bins = [2., 2., 3., 2.].map(|v| Bin {
            column: vec![],
            resources: vec![Resource {
                slack: 0,
                capacity: 1.,
                weight: vec![v; 4],
            }],
        });

        let mut ceiling = [i64::MAX; 4];
        let cost = Costs::build(&bins, &mut ceiling);
        assert_eq!(cost.profiles.len(), 2);
        assert_eq!(cost.profiles[0].copies, 3);
        assert_eq!(cost.owner, [0, 0, 1, 0]);
        assert_eq!(
            lower(&cost, &ceiling, |v, _| v == 5 * SCALE as i64, &|| false),
            5 * SCALE as i64
        );
    }

    #[test]
    fn priced_cover_reuses_equal_bins_and_obeys_the_combined_penalty() {
        let n = 5;
        let mut table = vec![14; 36];

        for (i, j) in [(0, 2), (1, 3), (4, 4)] {
            table[(n + 1) * i + j] = if i == j { 0 } else { 2 };
            table[(n + 1) * j + i] = table[(n + 1) * i + j];
        }

        let costs = Costs {
            profiles: vec![Profile { table, copies: 3 }],
            owner: vec![0; 3],
        };

        let mut partners = Vec::new();
        let mut point = cover::find(&costs, &[0; 5], 4, &mut partners, &|| false).unwrap();
        point[..6].sort_unstable();
        assert_eq!(point[..6], [0, 1, 2, 3, 4, 5]);
        assert!(cover::find(&costs, &[0; 5], 3, &mut partners, &|| false).is_none());
        assert!(cover::find(&costs, &[0; 5], 4, &mut partners, &|| true).is_none());
    }

    #[test]
    fn matching_counts_singletons_and_distinct_jobs_per_profile_at_full_width() {
        let mut singles = vec![1; 65 * 65];
        let mut pairs = singles.clone();

        for j in 0..24 {
            singles[65 * j + j] = 0;
        }

        for j in (24..64).step_by(2) {
            pairs[65 * j + j + 1] = 0;
            pairs[65 * (j + 1) + j] = 0;
        }

        let mut cost = Costs {
            profiles: vec![
                Profile {
                    table: singles,
                    copies: 24,
                },
                Profile {
                    table: pairs,
                    copies: 20,
                },
            ],
            owner: (0..44).map(|k| usize::from(k >= 24)).collect(),
        };
        let mut slots = cover::find(&cost, &[0; 64], 0, &mut Vec::new(), &|| false).unwrap();
        slots.sort_unstable();
        assert_eq!(&slots[..64], (0..64).collect::<Vec<_>>());
        assert_eq!(slots[64..88], [64; 24]);
        // More singleton bins than eligible jobs, even though each job
        // still has a placement in an available profile.
        cost.profiles[0].copies += 1;
        cost.owner.push(0);
        assert!(cover::find(&cost, &[0; 64], 0, &mut Vec::new(), &|| false).is_none());
    }

    #[test]
    fn require_integral_choices_and_distinct_overload_charges() {
        let model = |second| {
            let entries = (0..6)
                .flat_map(|j| [(j / 2, j, 1.), (3 + j % 2, j, 1.), (5 + j % 2, j, 2.)])
                .chain([(5, 6, -1.), (6, second, -1.)]);
            Problem::minimize(
                vec![0., 0., 0., 0., 0., 0., 1., 1.],
                Csr::from_triplets(7, 8, entries).unwrap(),
                Bounds::new(
                    vec![1., 1., 1., 1., 1., f64::NEG_INFINITY, f64::NEG_INFINITY],
                    vec![1., 1., 1., f64::INFINITY, f64::INFINITY, 3., 3.],
                )
                .unwrap(),
                Bounds::nonnegative(8),
            )
            .unwrap()
        };

        let ids = [0, 1, 2, 3, 4, 5];
        let (bound, point) = evaluate(&model(7), &ids, || false).unwrap();
        assert_eq!(bound, 1.);
        assert!((point.unwrap().objective - 1.).abs() < 1e-12);
        let p = model(7);
        let mut lo = p.row_bounds().lower().to_vec();
        let mut hi = p.row_bounds().upper().to_vec();
        let mut triplets = Vec::new();

        for row in 0..p.num_rows() {
            let unit = if row % 2 == 0 { -3. } else { 0.25 };
            let (cols, a) = p.constraints().row(row);
            triplets.extend(
                cols.iter()
                    .zip(a)
                    .map(|(&j, &v)| (row, j as usize, unit * v)),
            );
            lo[row] *= unit;
            hi[row] *= unit;

            if unit < 0. {
                std::mem::swap(&mut lo[row], &mut hi[row]);
            }
        }
        let scaled = p
            .with_linear_rows(
                Csr::from_triplets(7, 8, triplets).unwrap(),
                Bounds::new(lo, hi).unwrap(),
            )
            .unwrap();
        let (bound, point) = evaluate(&scaled, &ids, || false).unwrap();
        assert_eq!(bound, 1.);
        assert_eq!(point.unwrap().objective, 1.);
        assert!(evaluate(&model(6), &ids, || false).is_none());
        assert!(evaluate(&model(7), &ids[1..], || false).is_none());
        assert!(evaluate(&model(7), &ids, || true).is_none());
    }
}
