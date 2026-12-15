struct Walk<'a> {
    g: &'a [Vec<usize>],
    picked: Vec<bool>,
    count: Vec<usize>,
    size: usize,
    rand: u64,
}

impl<'a> Walk<'a> {
    fn new(g: &'a [Vec<usize>]) -> Self {
        Self {
            g,
            picked: vec![false; g.len()],
            count: vec![0; g.len()],
            size: 0,
            rand: 123,
        }
    }

    fn pick(&mut self, i: usize) {
        self.picked[i] = true;
        self.size += 1;

        for &j in &self.g[i] {
            self.count[j] += 1;
        }
    }

    fn remove(&mut self, i: usize) {
        self.picked[i] = false;
        self.size -= 1;

        for &j in &self.g[i] {
            self.count[j] -= 1;
        }
    }

    fn random(&mut self, k: usize) -> usize {
        self.rand ^= self.rand << 13;
        self.rand ^= self.rand >> 7;
        self.rand ^= self.rand << 17;
        self.rand as usize % k
    }

    fn greedy(&mut self) {
        loop {
            let mut top = usize::MAX;
            let mut choice = 0;
            let mut ties = 0;

            for j in 0..self.g.len() {
                if self.count[j] == 0 && !self.picked[j] {
                    let d = self.g[j].iter().filter(|&&r| self.count[r] == 0).count();

                    if d < top {
                        top = d;
                        choice = j;
                        ties = 1;
                    } else if d == top {
                        ties += 1;

                        if self.random(ties) == 0 {
                            choice = j;
                        }
                    }
                }
            }

            if top == usize::MAX {
                break;
            }

            self.pick(choice);
        }
    }

    // Two nonadjacent vertices blocked only by the same chosen
    // neighbor can replace it. Then refill the newly available region.
    fn swap(&mut self) -> bool {
        let n = self.g.len();
        let start = self.random(n);

        for t in 0..n {
            let i = (start + t) % n;

            if !self.picked[i] {
                continue;
            }
            for (l, &a) in self.g[i].iter().enumerate() {
                if self.count[a] != 1 {
                    continue;
                }
                for &b in &self.g[i][..l] {
                    if self.count[b] == 1 && !self.g[a].contains(&b) {
                        self.remove(i);
                        self.pick(a);
                        self.pick(b);
                        self.greedy();
                        return true;
                    }
                }
            }
        }
        false
    }

    fn perturb(&mut self) {
        let n = self.g.len();

        for _ in 0..(1 + self.random(3)) {
            let mut i = self.random(n);

            for _ in 0..5 {
                let j = self.random(n);

                if self.count[j] > 0 && (self.count[i] == 0 || self.count[j] < self.count[i]) {
                    i = j;
                }
            }
            if self.picked[i] {
                continue;
            }
            for &j in &self.g[i] {
                if self.picked[j] {
                    self.remove(j);
                }
            }
            self.pick(i);
        }
        self.greedy();
    }
}

pub(super) fn improve(
    g: &[Vec<usize>],
    chosen: &mut [bool],
    upper: usize,
    steps: usize,
    stop: &impl Fn() -> bool,
) {
    let mut peak = chosen.iter().filter(|&&v| v).count();
    let mut walk = Walk::new(g);
    let mut best = 0;
    let mut saved = Vec::new();
    let mut counts = Vec::new();

    for t in 0..steps {
        if peak == upper || (t % 16 == 0 && stop()) {
            break;
        }
        if t % 2048 == 0 {
            walk.picked.fill(false);
            walk.size = 0;
            walk.count.fill(0);
            walk.greedy();
            best = 0;
        }
        while walk.swap() {}
        if walk.size > peak {
            peak = walk.size;
            chosen.copy_from_slice(&walk.picked);
        }
        if walk.size >= best {
            best = walk.size;
            saved.clone_from(&walk.picked);
            counts.clone_from(&walk.count);
        } else if walk.random(10) != 0 {
            walk.picked.clone_from(&saved);
            walk.count.clone_from(&counts);
            walk.size = best;
        }
        walk.perturb();
    }
}
