//! Release several competing stops together and repack them in
//! another order. Retain the best complete assignment through any
//! temporary increases in cost. All search rounds share one arena.

use super::{DATES, Fleet, Pick};
use crate::pdlp::milp::random_index;

pub(super) const BATCH: usize = 7;

#[derive(Default, Clone, Copy)]
pub(super) struct Plan {
    earned: i64,
    pub(super) picks: [Pick; DATES],
}

impl Fleet {
    pub(super) fn seed(&mut self, best: &mut [Plan], stop: &impl Fn() -> bool) -> Option<()> {
        for (g, slot) in best.iter_mut().enumerate() {
            if stop() {
                return None;
            }
            let (earned, picks, _) = self.schedule(&self.groups[g], stop);
            *slot = Plan { earned, picks };
            self.reserve(g, &picks, 1);
        }
        Some(())
    }

    pub(super) fn exchange(
        &mut self,
        best: &mut [Plan],
        scratch: &mut [Plan],
        stop: &impl Fn() -> bool,
    ) -> bool {
        let n = self.groups.len();
        let (current, trial) = scratch.split_at_mut(n);
        let mut order = std::array::from_fn::<_, 32, _>(|i| i);
        let initial = best.iter().map(|plan| plan.earned).sum::<i64>();
        let mut profit = initial;
        let mut record = initial;

        current.copy_from_slice(best);

        let mut draw = random_index(0x9e37_79b9_7f4a_7c15);
        let heat = self.stops.iter().map(|s| s.fee).sum::<i64>() / (2 * self.stops.len() as i64);
        let rounds = n * 20;
        let mut visits = 0;

        for left in (1..=rounds).rev() {
            if visits >= 131072 || stop() {
                break;
            }

            let count = 2 + draw(n.min(BATCH) - 1);

            for i in 0..count {
                order.swap(i, i + draw(n - i));
            }
            let batch = &order[..count];

            for &g in batch {
                self.reserve(g, &current[g].picks, -1);
            }

            let mut delta = 0;

            for (&g, slot) in batch.iter().zip(trial.iter_mut()) {
                let (earned, picks, work) = self.schedule(&self.groups[g], stop);
                visits += work;
                *slot = Plan { earned, picks };
                delta += earned - current[g].earned;
                self.reserve(g, &picks, 1);
            }

            // Cool in units of typical stop fees. Draws near zero
            // favor small moves even in the first few rounds.
            let roll = draw(256) as i64;
            let allowance = heat * left as i64 * roll.pow(3) / (rounds as i64 * 256i64.pow(3));

            if delta >= -allowance {
                for (&g, &schedule) in batch.iter().zip(trial.iter()) {
                    current[g] = schedule;
                }

                profit += delta;

                if profit > record {
                    record = profit;
                    best.copy_from_slice(current);
                }
            } else {
                for (&g, schedule) in batch.iter().zip(trial.iter()) {
                    self.reserve(g, &schedule.picks, -1);
                }
                for &g in batch {
                    self.reserve(g, &current[g].picks, 1);
                }
            }
        }

        for (g, plan) in current.iter().enumerate() {
            self.reserve(g, &plan.picks, -1);
        }
        if record > initial {
            for (g, plan) in best.iter().enumerate() {
                self.reserve(g, &plan.picks, 1);
            }
            true
        } else {
            false
        }
    }
}

#[test]
fn exchanges_restore_inventory_and_keep_the_best_complete_plan() {
    use crate::pdlp::milp::backlog::{read, tests::vehicles};

    let mut improved = false;

    for seed in 0..24 {
        let (p, ids, empty) = vehicles(5, seed, seed % 2 == 0, false);
        let o = read::orders(&p, &ids, false, &|| false).unwrap();
        let mut fleet = Fleet::read(&p, &o).unwrap();
        let stocks = |f: &Fleet| f.stocks.iter().map(|s| s.available).collect::<Vec<_>>();
        let space = |f: &Fleet| {
            f.vehicles
                .iter()
                .map(|v| (v.free, v.mode, v.used))
                .collect::<Vec<_>>()
        };

        let supply = stocks(&fleet);
        let capacity = space(&fleet);
        let n = fleet.groups.len();
        let mut best = vec![Plan::default(); n];

        let mut scratch = vec![Plan::default(); 2 * n];
        fleet.seed(&mut best, &|| false).unwrap();
        let first = best.iter().map(|p| p.earned).sum::<i64>();
        let changed = fleet.exchange(&mut best, &mut scratch, &|| false);

        if changed {
            for (g, p) in best.iter().enumerate() {
                fleet.reserve(g, &p.picks, -1);
            }
        }
        assert_eq!(stocks(&fleet), supply);
        assert_eq!(space(&fleet), capacity);
        let profit = best.iter().map(|p| p.earned).sum::<i64>();
        assert!(profit >= first);
        improved |= profit > first;

        let mut x = vec![0.; p.num_vars()];

        for (g, p) in best.iter().enumerate() {
            fleet.reserve(g, &p.picks, 1);
        }
        fleet.lift(&mut x, &best);
        super::super::activate(&p, &o.integer, &mut x);
        let point = super::candidate(&p, x, &ids, 0.).unwrap();
        assert_eq!(empty - profit as f64, p.sense().sign() * point.objective);
    }
    assert!(improved);
}
