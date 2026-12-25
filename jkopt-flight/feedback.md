# Planar feedback and capture

Use [`Game::solve`](src/hji.rs) to compute the grid once. Pass a new
observation to `Grid::feedback` on each turn and count down the remaining
intervals. The returned `value` bounds optimal play under the sampled-time
model. The two commands optimize a nominal estimate. Their actual closest
approach is a separate measurement.

```sh
mise exec -- cargo run --release --locked --example feedback
mise exec -- cargo run --release --locked --example feedback -- --boundary
mise exec -- cargo run --release --locked --example feedback -- --limit
mise exec -- cargo test --locked -p jkopt-flight --test feedback
```

## Model

Let $q=x_e-x_p$ be the evader's position relative to the pursuer. Each
travels at fixed speed $v_i$ with heading $θ_i$ and $|θ'_i|≤Ω_i$. Write
$d(θ)=(\cos θ,\sin θ)$ and $ℓ(q)=\|q\|-R$. Contact counts as capture.
The evader maximizes the minimum of $ℓ$ over the whole play. The pursuer
minimizes it. Both observe the state.

In continuous time with time to go $T$, the Hamilton-Jacobi-Isaacs
obstacle problem has initial value $V(0)=ℓ$ and

$$
\max(V-ℓ,\partial_T V-H)=0,\qquad
H=\nabla_q V\cdot(v_e d(θ_e)-v_p d(θ_p))
  +Ω_e|V_{θ_e}|-Ω_p|V_{θ_p}|.
$$

The instantaneous controls enter separate additive terms, so the two
orders of optimization agree. See [Mitchell, Bayen and Tomlin on
time-dependent reachability](https://people.eecs.berkeley.edu/~tomlin/papers/MBT05.pdf)
for background.

Here one interval of length $h$ first changes each heading by $h u_i$,
then moves in a straight line. The pursuer can reply to the current
evader command. With state $z$, successor $z'$ and exact closest range
$c$ on the relative chord, the finite-step recursion is

$$
V_0=ℓ,\qquad V_k(z)=\max_{u_e}\min_{u_p}\min(c-R,V_{k-1}(z')).
$$

The continuous Isaacs condition alone gives no simultaneous saddle for
this finite step. The estimates below concern the turn-then-move model.
They exclude the error of approximating continuous turns by chords.

## Reading the grid

Rotation leaves three coordinates, range $r$ and the two headings
relative to $q$. Each limited player has $N$ periodic bearings and
$2M+1$ possible increments including both extremes and zero. Zero turn
rate needs one action. A player with $hΩ_i≥π$ can choose any heading
in one interval. That coordinate collapses to one entry and its menu
contains $2M$ equally spaced directions, including the radial direction.
The grid stores at most two million values and estimates at most fifty
million move pairs before allocation.

* `boundary([α, β], k)` gives the midpoint of the outermost radial
  interval with a nonpositive nominal inner value, up to roundoff.
  It cannot describe holes. The nominal update uses trilinear
  interpolation with periodic angles.
* `feedback(state, k)` recomputes the first move and reply at the
  actual observation. A positive lower bound means `Escape`. A
  nonpositive upper bound means `Capture`. Otherwise the result is
  `Unresolved`.
* `cover_radius(k)` encloses all headings and includes uncertain cells.
  Outside this disc, the game value is positive under the enclosure
  assumptions below. Inside, a particular pair of headings may still
  allow escape.

Applying matching turn increments in world coordinates keeps initial
heading differences fixed. By the triangle inequality the difference
in closest approach, and hence in optimal value, is at most

$$
D=|Δr|+kh(v_e|Δα|+v_p|Δβ|).
$$

Free steering removes the corresponding angular term. At each query take
the largest corner lower bound minus its $D$ and the smallest upper bound
plus its $D$. Take minima and maxima componentwise. To allow for unsampled
pursuer replies subtract $khv_p\min(hΩ_p,π)/(2M)$ from the lower bound.
Add the analogous evader error to the upper bound. For a freely steering
player replace $k$ in this correction by one, since the next move can
restore the desired absolute heading. Widening the interval to include
the nominal estimate preserves the inequalities.

At the nearest node the radial error is at most half a cell and each
bearing error is at most $π/N$. Include the outer half-cell edge whenever
the node lower bound is at most this combined margin. Clip edges at
$R+kh(v_e+v_p)$, since more distant starts stay clear even at maximum
closing speed. The outer grid radius must exceed this reach. The same
speed bound supplies the continuation lower bound beyond the grid.

[`hjiResponseBound` and `hjiGridEscape`](../verification/Games.lean)
prove the response and disc implications given valid errors and lower
bounds. They assume real arithmetic. The Rust code adds a roundoff
allowance of $64\,ε(k+1)r_{max}$ and keeps exact initial contact.
This allowance is heuristic. The proofs do not audit floating-point
operations or certify the commands chosen by nominal interpolation.

## Measurements

The [four-step example](../benchmarks/results/hji-feedback.csv) uses
$h=0.2$ s, speeds 1 and 1.5 m/s, turn limits 1 and 1.5 rad/s, and
$R=1$ m. The mesh has 100 radial cells of 0.05 m, $N=16$ and $M=2$.
From $q=(2.4,0)$ m and headings 0.8 and −0.5 rad, the nominal boundary
is 1.425 m. The value interval is [0.377, 1.318] m rounded to three
decimals. The closest recorded range was 1.967 m. Across 256 bearing
pairs the nominal outer boundary ranged from 1.025 to 2.825 m.
The all-heading cover reached the speed limit of 3 m.

In the [free-steering comparison](../benchmarks/results/hji-limit.csv),
$R=2.03$ m, $h=0.1$ s, the same speeds apply, and both turn limits are
32 rad/s. In the band around the front, steering radially outward
guarantees the evader at least $r-h(v_p-v_e)$ throughout the interval.
A radial pursuer guarantees at most that range at the end by the
triangle inequality when $r≥h v_p$. Thus after four turns the exact
boundary is $R+4h(v_p-v_e)=2.23$ m.

Both menus contain these directions. With $s=h(v_e+v_p)$ and radial
spacing $Δ$, nodes at least $k(s+Δ)$ from both radial ends only use
successors in the preceding layer's band. There the value is affine in
range and interpolation is exact in real arithmetic. The larger-radius
corner also gives this affine lower bound less accumulated steering
errors. Thus the midpoint error is at most $Δ/2$ and the cover excess is
at most $Δ+4hv_pπ/(2M)$ in this experiment. Here $M=16$ and the outer
radius is 8 m. The test allows an additional $10^{-12}$ m for roundoff.

| Spacing (m) | Midpoint (m) | Error (m) | Error limit (m) | Cover (m) | Excess (m) | Excess limit (m) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.16 | 2.16 | 0.07 | 0.08 | 2.32 | 0.09 | 0.218905 |
| 0.08 | 2.20 | 0.03 | 0.04 | 2.36 | 0.13 | 0.138905 |
| 0.04 | 2.22 | 0.01 | 0.02 | 2.30 | 0.07 | 0.098905 |
| 0.02 | 2.23 | 0.00 | 0.01 | 2.29 | 0.06 | 0.078905 |

The [tests](tests/feedback.rs) independently apply the chosen rates
in Cartesian coordinates. Across the tested radial nodes near the
analytic boundary, escape occurred exactly outside the computed slice.
The same check covers two limited-turn heading pairs at four ranges.
These finite comparisons provide no general converse for the outer disc.
