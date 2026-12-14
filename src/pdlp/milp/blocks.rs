//! Connected components of the row-column incidence graph after removing
//! shared constraints. A column belongs to exactly one local problem.

use super::Problem;
use crate::Csr;

#[derive(Default)]
pub(super) struct Block {
    pub cols: Vec<usize>,
    pub rows: Vec<usize>,
}

// Walk the two sparse orientations directly. Materializing the column
// intersection graph would take quadratic space for a dense local row.
pub(super) fn split(
    p: &Problem,
    columns: &Csr<f64>,
    shared: &[usize],
    limit: usize,
    stop: &impl Fn() -> bool,
) -> Option<Vec<Block>> {
    let mut visited = vec![false; p.num_rows()];

    for &i in shared {
        visited[i] = true;
    }

    let mut seen = vec![false; p.num_vars()];
    let mut blocks = Vec::new();

    for j in 0..p.num_vars() {
        if std::mem::replace(&mut seen[j], true) {
            continue;
        }

        if blocks.len() == limit || stop() {
            return None;
        }

        let mut block = Block::default();
        block.cols.push(j);

        let mut k = 0;

        while k < block.cols.len() {
            if k % 256 == 255 && stop() {
                return None;
            }
            for &i in columns.row(block.cols[k]).0 {
                let i = i as usize;

                if std::mem::replace(&mut visited[i], true) {
                    continue;
                }
                block.rows.push(i);

                for &c in p.constraints().row(i).0 {
                    if !std::mem::replace(&mut seen[c as usize], true) {
                        block.cols.push(c as usize);
                    }
                }
            }
            k += 1;
        }
        blocks.push(block);
    }
    // Empty rows have no incident column. Callers check every original
    // constraint before accepting a solution.
    Some(blocks)
}
