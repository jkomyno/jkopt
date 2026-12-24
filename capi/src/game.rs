//! Finite simultaneous tag games.

use super::{
    Fault, JkoptCode, JkoptControl, JkoptSettings, copy, create, guard, output, read, release,
    settings, slice,
};
use jkopt::game::{self, Game, Scoring};

/// Route menus in member-major order. All square IDs are unsigned.
#[repr(C)]
pub struct JkoptMenus {
    /// Number of members.
    pub members: usize,
    /// Number of routes per member, length members.
    pub counts: *const usize,
    /// Member, route, turn ordering. Includes each route's starting square.
    pub squares: *const u32,
    /// Must equal sum(counts) times (turns + 1).
    pub length: usize,
}

/// Inputs for one simultaneous game. Arrays are borrowed only during the call.
#[repr(C)]
pub struct JkoptGame {
    /// Number of moves, excluding the initial position.
    pub turns: usize,
    /// Maximizing side.
    pub taggers: JkoptMenus,
    /// Minimizing side.
    pub runners: JkoptMenus,
    /// Absorbing squares. Every runner must reach one if nonempty.
    pub safe: *const u32,
    /// Number of absorbing squares.
    pub num_safe: usize,
    /// Zero for repeated contact, one for distinct runners.
    pub distinct: u32,
}

/// Owned game results. Release with jkopt_game_free().
pub struct JkoptGameSolution {
    taggers: game::Policy,
    runners: game::Policy,
    payoff: Vec<f64>,
    lower: f64,
    upper: f64,
}

/// All pointers are read-only and valid until the solution is released.
/// Joint actions are in lexicographic order, last member varying fastest.
#[repr(C)]
pub struct JkoptGameInfo {
    /// Number of tagger joint actions.
    pub rows: usize,
    /// Number of runner joint actions.
    pub cols: usize,
    /// Tagger probabilities, length rows.
    pub taggers: *const f64,
    /// Runner probabilities, length cols.
    pub runners: *const f64,
    /// Row-major payoff matrix of length rows times cols.
    pub payoff: *const f64,
    /// Worst expected damage guaranteed by the taggers.
    pub lower: f64,
    /// Worst expected damage conceded by the runners.
    pub upper: f64,
}

fn fault(error: game::Error) -> Fault {
    match error {
        game::Error::Stopped(_) | game::Error::Unverified => {
            Fault(JkoptCode::Numerical, error.to_string())
        }
        _ => Fault::invalid(error),
    }
}

/// # Safety
/// Arrays must be readable for their declared sizes.
unsafe fn menus(raw: &JkoptMenus, width: usize) -> Result<Vec<Vec<Vec<u32>>>, Fault> {
    // SAFETY: the caller guarantees both array lengths.
    let (counts, flat) = unsafe {
        (
            slice(raw.counts, raw.members, "menu counts")?,
            slice(raw.squares, raw.length, "menu squares")?,
        )
    };
    let size = counts
        .iter()
        .copied()
        .try_fold(0usize, usize::checked_add)
        .and_then(|n| n.checked_mul(width));

    if size != Some(raw.length) || counts.contains(&0) {
        return Err(Fault::invalid("invalid route counts"));
    }

    let mut routes = flat.chunks_exact(width);

    Ok(counts
        .iter()
        .map(|&n| routes.by_ref().take(n).map(<[u32]>::to_vec).collect())
        .collect())
}

/// # Safety
/// The descriptor and its arrays must be readable for their declared sizes.
unsafe fn with_game<T>(
    raw: *const JkoptGame,
    f: impl FnOnce(Game<'_>) -> Result<T, Fault>,
) -> Result<T, Fault> {
    // SAFETY: the caller guarantees the descriptor is live.
    let raw = unsafe { read(raw, "game")? };
    let width = raw
        .turns
        .checked_add(1)
        .ok_or_else(|| Fault::invalid("turn count overflow"))?;

    let scoring = match raw.distinct {
        0 => Scoring::Repeated,
        1 => Scoring::Distinct,
        _ => return Err(Fault::invalid("distinct flag")),
    };

    // SAFETY: the caller guarantees all nested arrays are readable.
    let (a, b, safe) = unsafe {
        (
            menus(&raw.taggers, width)?,
            menus(&raw.runners, width)?,
            slice(raw.safe, raw.num_safe, "safe squares")?,
        )
    };
    f(Game {
        taggers: &a,
        runners: &b,
        safe,
        scoring,
    })
}

/// Solve with single-thread CPU simplex. Null options select defaults.
/// Method and node_limit are ignored. A stopped solve returns an error and no policy.
///
/// # Safety
/// The descriptor and its arrays must be readable for the stated lengths.
/// Optional settings and control must be live. The output must be writable.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_solve(
    raw: *const JkoptGame,
    options: *const JkoptSettings,
    control: *const JkoptControl,
    out: *mut *mut JkoptGameSolution,
) -> JkoptCode {
    let solve = || {
        // SAFETY: the caller guarantees all inputs and nested array lengths.
        let (_, options) = unsafe { settings(options, control)? };
        // SAFETY: the borrowed descriptor and arrays remain live through the call.
        let result = unsafe { with_game(raw, |g| g.solve(options).map_err(fault))? };
        Ok(JkoptGameSolution {
            taggers: result.taggers,
            runners: result.runners,
            payoff: result.payoff.into_iter().flatten().collect(),
            lower: result.lower,
            upper: result.upper,
        })
    };
    // SAFETY: caller provides exclusive output storage.
    unsafe { create(out, solve) }
}

/// Borrow the strategies, score matrix and bounds.
///
/// # Safety
/// The handle must be live and out must be writable.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_info(
    solution: *const JkoptGameSolution,
    out: *mut JkoptGameInfo,
) -> JkoptCode {
    guard(|| {
        // SAFETY: the caller guarantees the handle and output storage.
        let (s, out) = unsafe { (read(solution, "game solution")?, output(out, "game info")?) };
        out.write(JkoptGameInfo {
            rows: s.taggers.choices.len(),
            cols: s.runners.choices.len(),
            taggers: s.taggers.probabilities.as_ptr(),
            runners: s.runners.probabilities.as_ptr(),
            payoff: s.payoff.as_ptr(),
            lower: s.lower,
            upper: s.upper,
        });
        Ok(())
    })
}

/// Sample one team using a uniform draw in [0,1). Side 0 selects taggers, 1 runners.
///
/// # Safety
/// The solution must be live. Choices must be writable for members entries.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_sample(
    solution: *const JkoptGameSolution,
    side: u32,
    draw: f64,
    choices: *mut usize,
    members: usize,
) -> JkoptCode {
    guard(|| {
        // SAFETY: the caller guarantees a live handle.
        let s = unsafe { read(solution, "game solution")? };
        let policy = match side {
            0 => &s.taggers,
            1 => &s.runners,
            _ => return Err(Fault::invalid("game side")),
        };

        let result = policy.sample(draw).map_err(fault)?;

        if result.len() != members {
            return Err(Fault::invalid("member count"));
        }

        // SAFETY: the length matches the caller's output storage.
        unsafe { copy(result, choices, "route choices") }
    })
}

/// Replay chosen routes. SIZE_MAX denotes no escape.
///
/// # Safety
/// The descriptor and arrays must be readable. Choices a and b have one entry per
/// tagger and runner respectively. Both outputs need one writable entry per runner.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_score(
    raw: *const JkoptGame,
    a: *const usize,
    b: *const usize,
    damage: *mut usize,
    escaped_at: *mut usize,
) -> JkoptCode {
    guard(|| {
        // SAFETY: the descriptor, choices and outputs have the stated sizes.
        unsafe {
            with_game(raw, |g| {
                let a = slice(a, g.taggers.len(), "tagger choices")?;
                let b = slice(b, g.runners.len(), "runner choices")?;
                let result = g.score(a, b).map_err(fault)?;
                let exits: Vec<_> = result
                    .escaped_at
                    .iter()
                    .map(|t| t.unwrap_or(usize::MAX))
                    .collect();
                copy(&result.damage, damage, "damage")?;

                copy(&exits, escaped_at, "escape times")
            })
        }
    })
}

/// Enumerate directed routes into caller storage. No partial menu is returned.
///
/// # Safety
/// edges has two square IDs per edge, safe has num_safe IDs, paths has space
/// for capacity times (turns + 1) IDs and count receives the number of routes.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_routes(
    edges: *const u32,
    num_edges: usize,
    start: u32,
    safe: *const u32,
    num_safe: usize,
    turns: usize,
    paths: *mut u32,
    capacity: usize,
    count: *mut usize,
) -> JkoptCode {
    guard(|| {
        let len = num_edges
            .checked_mul(2)
            .ok_or_else(|| Fault::invalid("edge count overflow"))?;

        // SAFETY: the caller guarantees all input sizes and a writable count.
        let (edges, safe, count) = unsafe {
            (
                slice(edges, len, "edges")?,
                slice(safe, num_safe, "safe")?,
                output(count, "route count")?,
            )
        };
        count.write(0);

        let routes =
            game::routes(edges.as_chunks::<2>().0, start, safe, turns, capacity).map_err(fault)?;
        let n = routes.len();
        let data: Vec<_> = routes.into_iter().flatten().collect();
        // SAFETY: routes enforces capacity and a fixed width.
        unsafe { copy(&data, paths, "routes")? };

        count.write(n);
        Ok(())
    })
}

/// Release the solution and invalidate all borrowed views.
///
/// # Safety
/// The handle must be live or null and cannot be used after release.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn jkopt_game_free(solution: *mut JkoptGameSolution) {
    // SAFETY: ownership of the handle is transferred by the caller.
    unsafe { release(solution) }
}
