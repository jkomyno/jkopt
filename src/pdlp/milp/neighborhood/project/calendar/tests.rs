use super::*;

fn make(capacity: usize, jobs: &[(usize, usize, usize, usize, i32)]) -> Calendar {
    let mut offset = 0;
    let mut horizon = 0;
    let mut jobs: Vec<_> = jobs
        .iter()
        .enumerate()
        .map(|(group, &(release, latest, duration, load, due))| {
            let job = Job {
                release,
                latest,
                duration,
                load,
                due,
                group,
                offset,
            };

            offset += latest + 1 - release;
            horizon = horizon.max(latest + duration);
            job
        })
        .collect();
    jobs.sort_by_key(|j| j.release);

    Calendar {
        jobs,
        capacity,
        horizon,
    }
}

fn enumerate(jobs: &[Job], available: &mut [usize], peak: bool) -> Option<i32> {
    let Some((job, rest)) = jobs.split_first() else {
        return Some(0);
    };

    let mut best = None;

    for t in job.release..=job.latest {
        let span = t..t + job.duration;

        if available[span.clone()].iter().any(|&v| v < job.load) {
            continue;
        }

        for v in &mut available[span.clone()] {
            *v -= job.load;
        }

        if let Some(cost) = enumerate(rest, available, peak) {
            let price = if peak {
                cost.max(job.cost(t))
            } else {
                cost + job.cost(t)
            };
            best = Some(best.map_or(price, |b: i32| b.min(price)));
        }

        for v in &mut available[span] {
            *v += job.load;
        }
    }

    best
}

#[test]
fn deliberate_idle_time_can_let_short_jobs_start_earlier() {
    let model = make(2, &[(0, 4, 5, 2, 0), (1, 5, 1, 1, 1), (1, 5, 1, 1, 1)]);
    let (schedule, cost) = model.minimum(&|| false).unwrap();
    assert_eq!(cost, 2);
    assert_eq!(&schedule[..3], &[2, 1, 1]);
    assert!(model.minimum(&|| true).is_none());
}

#[test]
fn simultaneous_completions_across_word_boundaries_match_slot_enumeration() {
    // The first two jobs may end together despite different releases.
    // The third needs both units. The last can finish at the horizon.
    for end in [63, 64, 65, 127, 128, 129, 191, 192, 193, 248] {
        for load in [1, 65536] {
            let model = make(
                2 * load,
                &[
                    (0, 0, end, load, 0),
                    (1, 2, end - 1, load, 2),
                    (end - 2, end + 1, 3, 2 * load, end as i32 - 2),
                    (end + 2, end + 5, HORIZON - end - 5, load, end as i32 + 2),
                ],
            );

            for peak in [false, true] {
                let mut room = vec![model.capacity; HORIZON];
                let expected = enumerate(&model.jobs, &mut room, peak);
                assert!(expected.is_some());
                let result = model.solve(peak, &|| false);
                assert_eq!(
                    result.map(|(_, cost)| cost),
                    expected,
                    "{end} {load} {peak}"
                );
            }
        }
    }
}

#[test]
fn dropping_an_overloaded_prefix_reopens_all_lower_choices() {
    // Place the flexible jobs in the highest four bits. Several pairs
    // exceed capacity, but a full batch can use the two lower bits.
    let mut jobs = vec![(0, 0, 1, 1, 0); N - 4];
    jobs.extend([
        (1, 4, 1, 34, 1),
        (1, 4, 1, 26, 1),
        (1, 4, 2, 35, 1),
        (1, 4, 2, 32, 1),
    ]);
    let model = make(60, &jobs);

    for peak in [false, true] {
        let expected = enumerate(&model.jobs, &mut vec![model.capacity; model.horizon], peak);
        let (starts, cost) = model.solve(peak, &|| false).unwrap();
        assert_eq!(Some(cost), expected);
        let mut room = vec![model.capacity; model.horizon];

        for (job, t) in model.jobs.iter().zip(starts) {
            assert!((job.release..=job.latest).contains(&t));

            for slot in &mut room[t..t + job.duration] {
                *slot = slot.checked_sub(job.load).unwrap();
            }
        }
    }
}

#[test]
fn event_search_matches_arbitrary_slot_enumeration() {
    let mut state = 81337u64;
    let mut sample = |size| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % size
    };

    for trial in 0..256 {
        let capacity = if trial < 128 {
            1 + sample(5)
        } else {
            65 + sample(131008)
        };

        let mut jobs = Vec::new();
        let priced = trial % 128 >= 96;
        let count = if priced { 9 + sample(3) } else { 4 + sample(4) };

        for _ in 0..count {
            let release = sample(10);
            let latest = release + 1 + if priced { 0 } else { sample(4) };
            let due = sample(14) as i32 - 2;
            jobs.push((release, latest, 1 + sample(5), 1 + sample(capacity), due));
        }
        let model = make(capacity, &jobs);

        for peak in [false, true] {
            let mut room = vec![capacity; model.horizon];
            let expected = enumerate(&model.jobs, &mut room, peak);
            let answer = if peak {
                model.minimum_peak(&|| false, WORK)
            } else {
                let mut search = model.search(&|| false, WORK, Vec::new()).unwrap();
                let answer = search.found.then_some((search.solution, search.ceiling));

                // Exercise full pricing independently even if the quick
                // search already completed on this small instance.
                search.prices = bound::Prices::new(&model, &|| false, Vec::new()).unwrap();

                if let Some(best) = expected {
                    assert!(search.prices.lower <= best * SCALE);
                }

                search.found = false;
                let maximum = model.jobs.iter().map(|j| j.cost(j.latest)).sum();
                search.optimize::<true>(maximum).unwrap();
                assert_eq!(search.found.then_some(search.ceiling), expected, "{jobs:?}");

                answer
            };
            assert_eq!(answer.map(|(_, cost)| cost), expected, "{jobs:?}");

            if let Some((x, price)) = answer {
                let mut check = 0_i32;

                for (j, t) in model.jobs.iter().zip(x) {
                    assert!((j.release..=j.latest).contains(&t));
                    check = if peak {
                        check.max(j.cost(t))
                    } else {
                        check + j.cost(t)
                    };

                    for slot in &mut room[t..t + j.duration] {
                        *slot = slot.checked_sub(j.load).unwrap();
                    }
                }
                assert_eq!(price, check);
            }
        }
    }
}

#[test]
fn projected_calendar_requires_complete_rectangles() {
    let mut rows: Vec<_> = (0..5)
        .map(|i| Row {
            variable: i,
            offset: 0.,
            lo: 0.,
            hi: 3.,
            value: 0.,
            weight: 1.,
            price: (i < 2).then_some((5 + i, 0.)),
        })
        .collect();

    let groups = [(1, vec![1, 0]), (1, vec![2, 3])];
    let prices = Pricing {
        peak: false,
        cost: vec![0., 1., 0., 1.],
        starts: vec![0, 1],
    };

    for (a, b, base) in [(0., 0., 0.), (-7., 5., 0.), (18., -3., 0.), (3., 0., 3.)] {
        // Either the coefficients are actual time slots with
        // separately shifted start variables, or local numbers
        // require the constant in the start equation.
        rows[0].offset = a;
        rows[0].price = Some((5, base));
        rows[1].offset = b;

        for end in [2, 3, 4] {
            let cols = Csr::from_triplets(
                4,
                5,
                [
                    (0, 0, -base),
                    (0, 2, 2.),
                    (0, 3, 2.),
                    (1, 0, 1. - base),
                    (1, 3, 2.),
                    (1, 4, 2.),
                    (2, 2, 1.),
                    (2, 3, 1.),
                    (3, 1, 1.),
                    (3, 3, 1.),
                    (3, end, 1.),
                ],
            )
            .unwrap();
            let recovered = read::calendar(&[0, 1], &groups, &cols, &rows, &prices);
            assert_eq!(recovered.is_some(), end == 4);
        }
    }
}

#[test]
fn shared_peak_preserves_offsets_and_rejects_interrupted_searches() {
    // All three jobs need the same machine. The last job can
    // finish early. The other two cannot both finish by time 3.
    let model = make(1, &[(0, 4, 2, 1, -2), (0, 4, 2, 1, -2), (3, 5, 1, 1, 8)]);
    let (schedule, cost) = model.minimum_peak(&|| false, WORK).unwrap();
    assert_eq!(cost, 4);
    assert_eq!(schedule[0] + schedule[1], 2);
    assert!(schedule[2] >= 4);
    assert!(model.minimum_peak(&|| true, WORK).is_none());
    assert!(model.minimum_peak(&|| false, 1).is_none());
}

#[test]
fn skipped_releases_cannot_hide_a_missed_deadline() {
    // When the long job runs first, the short job is blocked for
    // its entire window. Its release cannot create a new event.
    let model = make(3, &[(0, 5, 6, 3, 0), (1, 2, 1, 2, 0)]);
    let (schedule, cost) = model.minimum(&|| false).unwrap();
    assert_eq!(&schedule[..2], &[2, 1]);
    assert_eq!(cost, 3);

    let impossible = make(3, &[(0, 0, 6, 3, 0), (1, 2, 1, 2, 0)]);
    assert!(impossible.minimum(&|| false).is_none());
}

#[test]
fn tight_start_prices_force_a_whole_batch_before_subset_search() {
    // All available space belongs to the urgent jobs. Waiting even
    // for the first completion makes any one of them too expensive.
    let mut jobs = [(0, 12, 12, 1, 0); 16];
    jobs[0].4 = 12;
    let model = make(15, &jobs);
    let search = model.search(&|| false, 2, Vec::new()).unwrap();
    assert!(search.found);
    assert_eq!(search.ceiling, 0);
    assert_eq!(search.solution[0], 12);
    assert!(search.solution[1..16].iter().all(|&t| t == 0));
}

#[test]
fn a_delayed_job_that_fits_can_start_one_slot_after_an_event() {
    // At time 0 the second job could occupy the spare unit. It must
    // wait for the full-capacity job at time 1, but no longer.
    let model = make(2, &[(0, 0, 1, 1, 0), (0, 2, 3, 1, 0), (1, 1, 1, 2, 1)]);
    let (schedule, cost) = model.minimum(&|| false).unwrap();
    assert_eq!(&schedule[..3], &[0, 2, 1]);
    assert_eq!(cost, 2);

    let too_short = make(2, &[(0, 0, 1, 1, 0), (0, 1, 3, 1, 0), (1, 1, 1, 2, 1)]);
    assert!(too_short.minimum(&|| false).is_none());
}

#[test]
fn exchanging_equal_jobs_respects_release_deadline_and_delay_cost() {
    // At time 0 only the first job is available. The next two have
    // conflicting priorities. The tighter deadline has a later due date.
    let model = make(1, &[(0, 7, 2, 1, 0), (1, 4, 2, 1, 3), (1, 5, 2, 1, 0)]);
    let order = exchange::Order::new(&model);
    assert!(!order.inverted(1, 1));
    assert!(!order.inverted(7, 4));
    assert!(order.inverted(7, 1));

    let mut room = vec![model.capacity; model.horizon];
    let best = enumerate(&model.jobs, &mut room, false).unwrap();
    assert_eq!(model.minimum(&|| false).unwrap().1, best);

    // Late jobs have identical marginal delay even when their due
    // dates differ. Both may also start in the same batch.
    let model = make(2, &[(1, 2, 2, 1, 1), (1, 5, 2, 1, -3)]);
    let order = exchange::Order::new(&model);
    assert!(order.inverted(3, 2));
    assert!(!order.inverted(3, 3));
    assert_eq!(model.minimum(&|| false).unwrap().1, 4);
}

#[test]
fn adjacent_swaps_require_both_windows_and_nonincreasing_cost() {
    // At time 4 the long job has just finished. In the first row the
    // short job could instead run at 0. The final rows violate a
    // different condition each.
    for (latest, release, due, swap) in [
        (2, 0, 0, true),
        (2, 0, 2, true),
        (2, 0, 3, false),
        (1, 0, 0, false),
        (2, 1, 0, false),
    ] {
        let model = make(1, &[(0, latest, 4, 1, 0), (release, 5, 2, 1, due)]);
        let order = exchange::Order::new(&model);
        let events = Events::new(&model);
        assert_eq!(order.adjacent(&model, &events, 1, 4, 2) == 0, swap);

        let mut room = vec![model.capacity; model.horizon];
        let best = enumerate(&model.jobs, &mut room, false).unwrap();
        assert_eq!(model.minimum(&|| false).unwrap().1, best);
    }

    // Reversing two adjacent jobs could overload a third one if
    // their heights differed.
    let model = make(2, &[(0, 2, 4, 1, 0), (0, 4, 2, 2, 0), (0, 0, 4, 1, 0)]);
    let (schedule, cost) = model.minimum(&|| false).unwrap();
    assert_eq!(&schedule[..3], &[0, 4, 0]);
    assert_eq!(cost, 4);
}

#[test]
fn the_price_proposal_cannot_remove_a_unit_of_capacity() {
    // The first three slots are full with zero delay. Any permanent
    // reduction in capacity makes this infeasible.
    let model = make(3, &[(0, 1, 2, 1, 0), (0, 1, 2, 2, 0), (2, 3, 1, 3, 2)]);
    let prices = bound::Prices::new(&model, &|| false, Vec::new()).unwrap();
    assert!(prices.lower <= 0);
    assert_eq!(model.minimum(&|| false).unwrap().1, 0);
}

#[test]
fn short_unpriced_search_preserves_budget_and_avoids_the_price_table() {
    let model = make(2, &[(0, 4, 5, 2, 0), (1, 5, 1, 1, 1), (1, 5, 1, 1, 1)]);
    let result = model.search(&|| false, WORK, Vec::new()).unwrap();
    assert!(result.found);
    assert_eq!(result.ceiling, 2);
    assert!(result.prices.cost.is_empty());
    assert!((1..=15 * 32).contains(&(WORK - result.budget)));
}

#[test]
fn exhausted_unpriced_search_unwinds_before_pricing_the_same_calendar() {
    // All jobs are available immediately on a single machine.
    // Shortest processing time first minimizes the sum of starts.
    let jobs = (1..=12).map(|d| (0, 78 - d, d, 1, 0)).collect::<Vec<_>>();
    let model = make(1, &jobs);
    let result = model.search(&|| false, WORK, Vec::new()).unwrap();
    assert!(result.found);
    assert_eq!(result.ceiling, 286);
    assert!(!result.prices.cost.is_empty());
    assert!(result.budget < WORK - 8192);

    for (i, &t) in result.solution[..12].iter().enumerate() {
        assert_eq!(t, i * (i + 1) / 2);
    }

    assert!(result.ending.iter().all(|&n| n == 0));
    assert!(result.completions.iter().all(|&n| n == 0));
    assert!(result.finishing.iter().all(|&n| n == 0));

    let checks = std::cell::Cell::new(0);
    let stop = || {
        checks.set(checks.get() + 1);
        checks.get() >= 2
    };
    assert!(model.search(&stop, WORK, Vec::new()).is_none());
}

#[test]
fn scaled_capacity_preserves_every_simultaneous_set() {
    // Includes coprime loads, an unused remainder, and the largest
    // possible difference between an upper bound and a row origin.
    for (capacity, loads, expected) in [
        (2013, [996, 1000, 1002, 2001], Some(2)),
        (2000, [1000, 1001, 2000, 1000], Some(2000)),
        (65, [1, 2, 63, 64], Some(65)),
        (131072, [65536, 32768, 32768, 32768], Some(4)),
        (100, [101, 2, 3, 4], None),
    ] {
        let jobs = loads.map(|load| (0, 1, 1, load, 0));
        let model = Calendar::from_jobs(make(capacity, &jobs).jobs, capacity);
        assert_eq!(model.as_ref().map(|m| m.capacity), expected);

        if let Some(model) = model {
            for subset in 0..1 << loads.len() {
                let input: usize = bits(subset).map(|i| loads[i]).sum();
                let reduced: usize = model
                    .jobs
                    .iter()
                    .filter(|j| subset & (1 << j.group) != 0)
                    .map(|j| j.load)
                    .sum();
                assert_eq!(input <= capacity, reduced <= model.capacity);
            }
        }
    }
}

#[test]
fn irregular_capacity_handles_ties_and_single_unit_differences() {
    // At 2000, the first pair fits exactly while a 1001 cannot run
    // with either 1000. All sixty-four entries participate in the lookup.
    let mut jobs = [(0, 1, 1, 1001, 0); N];
    jobs[0].3 = 1000;
    jobs[1].3 = 1000;
    jobs[63].3 = 2000;
    let model = make(2000, &jobs);
    let events = Events::new(&model);

    for room in 0..=2000 {
        let expected = model
            .jobs
            .iter()
            .enumerate()
            .filter(|(_, job)| job.load <= room)
            .fold(0, |mask, (i, _)| mask | (1 << i));
        assert_eq!(events.fits::<true>(room), expected);
    }

    let model = make(
        2000,
        &[(0, 2, 1, 1000, 0), (0, 2, 1, 1000, 0), (0, 2, 1, 1001, 0)],
    );
    assert_eq!(model.minimum(&|| false).unwrap().1, 1);
    let full = make(131072, &[(0, 1, 1, 131072, -65536), (0, 1, 1, 1, -65536)]);
    let prices = bound::Prices::new(&full, &|| false, Vec::new()).unwrap();
    assert!(bound::charge(prices.sum[full.horizon], 131072, true) <= 64 * 1024 * SCALE);
    assert_eq!(full.minimum(&|| false).unwrap().1, 131073);
}

#[test]
fn subunit_load_prices_round_toward_a_lower_bound() {
    // At one extra bit of cost above an exact multiple the negative
    // credit must round away from zero. The same charge in two parts
    // may only get smaller, including across an idle event.
    assert_eq!(bound::charge(-2049, 1, true), -2);
    assert_eq!(bound::charge(2049, 1, true), 1);

    for amount in [1, 1000, 2047, 3009, 65535, 131072] {
        for price in [1, 3, 127, 2048, 2059, 65536] {
            let at = |p| bound::charge(p, amount, true);
            assert!(at(-price) + at(price / 2) + at(price - price / 2) <= 0);
        }
    }
}

#[test]
fn partial_peak_sharing_keeps_the_general_solver() {
    assert_eq!(Pricing::shared(&mut [3, 5, 1, 2]), Some(false));
    assert_eq!(Pricing::shared(&mut [7, 7, 7, 7]), Some(true));
    assert_eq!(Pricing::shared(&mut [1, 9, 4, 9]), None);
}
