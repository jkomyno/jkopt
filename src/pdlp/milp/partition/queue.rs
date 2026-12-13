//! A bounded best-bound frontier for large binary partitions.

#[derive(Default)]
pub(in crate::pdlp::milp) struct Queue {
    current: Vec<(usize, f64)>,
    open: Vec<(f64, Vec<(usize, f64)>)>,
}

impl Queue {
    // Once the queue is full, finish a subtree by depth-first search
    // before switching again. Only unfixed binary columns can branch.
    pub(in crate::pdlp::milp) fn split(&mut self, j: usize, bound: f64) -> bool {
        if self.open.len() >= 63 || self.current.len() >= 32 {
            return false;
        }
        for v in [0., 1.] {
            let mut child = self.current.clone();
            child.push((j, v));
            self.open.push((bound, child));
        }
        true
    }

    pub(in crate::pdlp::milp) fn next(&mut self, lo: &mut [f64], hi: &mut [f64]) -> Option<f64> {
        let (k, _) = self
            .open
            .iter()
            .enumerate()
            .min_by(|(_, a), (_, b)| a.0.total_cmp(&b.0))?;
        let (bound, child) = self.open.swap_remove(k);

        for &(j, _) in &self.current {
            lo[j] = 0.;
            hi[j] = 1.;
        }
        for &(j, v) in &child {
            lo[j] = v;
            hi[j] = v;
        }
        self.current = child;

        Some(bound)
    }

    pub(in crate::pdlp::milp) fn lower(&self, bound: f64) -> f64 {
        self.open.iter().fold(bound, |b, (v, _)| b.min(*v))
    }
}
