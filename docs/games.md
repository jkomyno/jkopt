# Team tag and escape games

A tagger team maximizes total contact points. The runners minimize that same
score while reaching safety. Both teams choose routes simultaneously and
privately. Teammates can coordinate their choices. The two sides can have
different sizes, different movement rules and different starting squares.

In the [interactive notebook](../examples/notebooks/05_escape_games.ipynb),
change the matchup and scoring rule, then replay both teams’ choices.

Run the [Rust example](../examples/escape.rs) for one against three, three
against one and two against three.

```sh
mise exec -- cargo run --locked --example escape
```

## Try three corridors

Two taggers can cover two of three lanes. Three runners must pass through a
lane on their way to square 5. The taggers can guarantee two points in
expectation by leaving one uniformly random lane open. Each runner can cap
its expected loss at two thirds by picking a uniform lane.

```python
from jkopt import game

lanes = game.routes([[0, i] for i in (1, 2, 3)] + [[i, i] for i in (1, 2, 3)],
                    start=0, safe=[], turns=2)
exits = game.routes([[4, i] for i in (1, 2, 3)] + [[i, 5] for i in (1, 2, 3)],
                    start=4, safe=[5], turns=2)
board = game.Game([lanes] * 2, [exits] * 3, safe=[5], scoring=game.Scoring.DISTINCT)
s = board.solve()
assert abs(s.lower - 2) < 1e-8 and abs(s.upper - 2) < 1e-8
assert s.payoff.shape == (9, 27)

# Fixed draws make this replay reproducible.
a, b = s.taggers.sample(0.17), s.runners.sample(0.81)
outcome = board.score(a, b)
print(a, b, outcome.damage, outcome.escaped_at)
```

Use one independent uniform draw in [0, 1) per team in live play. Sampling
teammates independently can put both taggers in the same corridor and lose
the guarantee. Each policy lists joint route indices in `choices` and their
weights in `probabilities`. The last member's index changes fastest.
You can also replay your own distribution with
`game.Policy([[0], [1]], [0.25, 0.75]).sample(0.6)`.

## Routes and scoring

Each side supplies nonempty menus indexed by member, route and turn. Every
route includes turn zero, starts on its member's initial square and spans
the same positive number of moves. Square labels are unsigned 32-bit integers.
Use the directed graph helper to enforce legal moves, including explicit
self-edges for waiting, or supply prevalidated menus directly.

When the safe set is nonempty, every runner route must reach a safe square by
the final turn and stay on that square. The graph helper pads the remaining
turns automatically. Use an empty safe set for taggers, or for runners in a
game without exits. A runner that starts safe has escape time zero. With
no exit, the escape time is `None` in Rust and Python or `SIZE_MAX` in C.

After each move, sharing a square or swapping squares with any tagger counts
as contact. Starting overlap scores nothing. Arrival at safety takes priority
on that move and stops all future scoring for that runner. Multiple taggers
at the same contact earn one point together.

| Rule | What earns a point | Best choice in a sample play |
| --- | --- | --- |
| `Repeated` | Each contacted runner on each exposed turn | Follow one runner for three turns to earn three points. |
| `Distinct` | The first contact with each runner | Visit two different runners to earn two points. |

See the [strategy regression](../tests/game.rs) for both choices on the same board.
The damage vector records game points per runner.

## What the bounds cover

Let $A_{ij}$ be total points for tagger action $i$ and runner action $j$.
The Rust driver solves one double-precision CPU simplex LP maximizing $v$
subject to $p ≥ 0$, $∑_i p_i=1$ and $A^T p ≥ v$. Row prices give the runner
distribution $q$. After normalization, the driver checks every pure response.

$$
L = \min_j (A^T p)_j, \qquad U = \max_i (A q)_i.
$$

The result exposes both bounds and the full matrix. An excessive absolute
gap, cancellation or a time limit yields an error without a policy.
The guarantee applies to the enumerated simultaneous game. Each team commits
to its full route at the start. Replanning after observing a move defines a
different game.

Joint action counts multiply across teammates. The solver rejects more than
one million action pairs or 64 million products of action pairs, taggers,
runners and route length. Graph enumeration rejects menus over the requested
route limit, one million path entries or one million search steps. A rejected
search never silently drops routes.

[Lean replay](../verification/README.md#flight-and-team-games) checks the
two-corridor example and general scoring bounds. The [C interface](../capi/README.md#team-games)
calls the same Rust routines as Python.
