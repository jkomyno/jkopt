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

fn enumerate(jobs: &[Job], available: &mut [usize]) -> Option<i32> {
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

        if let Some(cost) = enumerate(rest, available) {
            let price = cost + job.cost(t);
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
fn event_search_matches_arbitrary_slot_enumeration() {
    let mut state = 81337u64;
    let mut sample = |size| {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        (state >> 32) as usize % size
    };

    for _ in 0..40 {
        let capacity = 1 + sample(5);
        let mut jobs = Vec::new();

        for _ in 0..4 + sample(4) {
            let release = sample(10);
            let latest = release + 1 + sample(4);
            let due = sample(14) as i32 - 2;
            jobs.push((release, latest, 1 + sample(5), 1 + sample(capacity), due));
        }
        let model = make(capacity, &jobs);
        let mut room = vec![capacity; model.horizon];
        let expected = enumerate(&model.jobs, &mut room);
        let answer = model.minimum(&|| false);
        assert_eq!(answer.map(|(_, cost)| cost), expected, "{jobs:?}");

        if let Some((x, price)) = answer {
            let mut check = 0;

            for (j, t) in model.jobs.iter().zip(x) {
                assert!((j.release..=j.latest).contains(&t));
                check += j.cost(t);

                for slot in &mut room[t..t + j.duration] {
                    *slot = slot.checked_sub(j.load).unwrap();
                }
            }
            assert_eq!(price, check);
        }
    }
}

#[test]
fn projected_calendar_requires_complete_rectangles() {
    let rows: Vec<_> = (0..5)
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

    for end in [2, 3, 4] {
        let cols = Csr::from_triplets(
            4,
            5,
            [
                (0, 2, 2.),
                (0, 3, 2.),
                (1, 0, 1.),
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
