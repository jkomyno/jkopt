# Moving-horizon feedback games

[`gnep::Controller`](src/gnep.rs) plans for two or more players in two
or three dimensions. Each player tracks its own goal. One command
accelerates several players, so a change that helps its owner can move
a neighbor. The controller checks both the shared trajectory and each
player's incentive to change its commands.

## Run the comparison

```sh
mise exec -- cargo run --release --locked -p jkopt-flight --example gnep > gnep.tsv
mise exec -- cargo test --locked -p jkopt-flight --test gnep --example gnep
```

The [example](examples/gnep/main.rs) starts two or four players from the
same observations for all three policies. Goals lie two units apart.
Each plan spans eight one-second intervals, with a command limit of 1
per component and minimum x spacing of 1. The effort weight is 0.25,
the coupling is 0.12 and $\alpha=0.005$. At the start of tick 3 in the
disturbed runs each y velocity increases by 0.12.

* **Feedback** solves the continuous game from each observation and
  executes just the first joint command.
* **Commitment** executes the initial feedback plan in full and then
  applies zero commands. A disturbance can leave a residual velocity.
* **Matrix** builds a fresh [finite game](examples/gnep/matrix.rs) at
  each tick. Each player steers its transformed double integrator to
  rest in 2, 3, 4 or 8 steps with minimum squared effort. A neighbor
  can still move it physically until all players stop. A feasible
  shifted plan adds a fifth choice.
  A table stores each player's cost for every feasible combination.
  The selected profile minimizes the largest gain from switching one
  player's schedule. All selected profiles in these runs had zero
  regret within the menu. This is a general-sum game with shared
  constraints, so the two-team zero-sum route solver does not apply.

Each TSV row gives one player's pre-command state, command, cost and
diagnostics. `player_total` accumulates that player's realized costs.
`total` repeats the sum over players. Read it once at tick 11 for each
run. It includes all 12 stage costs and one final state penalty.

| Players | Disturbance | Feedback | Commitment | Matrix |
| ---: | --- | ---: | ---: | ---: |
| 2 | None | 0.40430682 | 0.40430686 | 0.40826040 |
| 2 | Velocity | 0.42722317 | 4.65248476 | 0.43298220 |
| 4 | None | 0.82578849 | 0.82578851 | 0.83447952 |
| 4 | Velocity | 0.87006699 | 9.32056671 | 0.87925620 |

These are single deterministic trajectories. Without the impulse the
initial commitment and continuous feedback cost almost the same. With
the impulse the committed players finish with a state error norm of
1.087 each. Both replanning policies finish below $2\times10^{-6}$.

All 48 continuous feedback calls returned a plan. The table gives maxima
over both runs and the first and last **nominal** upper value estimates.
The example checks the decrease inequality below on all 42 transitions
unaffected by the impulse. It resets the comparison at the disturbance.

| Players | Rounds per tick | Max unilateral gain bound | Max saddle gap | Max terminal error | First upper | Last upper |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 2 | 2–4 | 9.74e-9 | 1.75e-12 | 4.45e-16 | 0.002022 | 5.44e-14 |
| 4 | 2–3 | 5.91e-9 | 4.13e-11 | 1.78e-15 | 0.004129 | 8.99e-14 |

## Model

Write $e_i=p_i-g_i$ for position error, $v_i$ for velocity, $u_i$ for
command and $h$ for the time step. On each coordinate let $S$ have zero
diagonal and off-diagonal entries $b=\beta/(n-1)$ for coupling $\beta$.
With $C=I+S$ the [physical replay](src/gnep/motion.rs) integrates constant
accelerations.

$$
a=Cu,\qquad p^+=p+h v+\tfrac12 h^2 a,\qquad v^+=v+h a.
$$

Player $i$ pays the stage cost
$\ell_i=(\lVert e_i\rVert^2+\lVert v_i\rVert^2+r\lVert u_i\rVert^2)/2$
and terminal penalty $m_i=(\lVert e_i\rVert^2+\lVert v_i\rVert^2)/2$.
Write $J_i$ for their sum over a horizon of $H$ intervals, counting
$m_i$ once. A joint plan belongs to $K(x)$ when every input component
lies in its box, all players finish at their goals at rest and neighbors
preserve their x order with the required spacing. The three Bézier points
$p$, $p+hv/2$, $p^+$ bound each quadratic arc. Requiring separation at
all three is sufficient throughout the interval. This condition can
exclude trajectories that would be clear in Euclidean distance.

### Two response maps

The modified Nikaido–Isoda objective follows
[Hante, Schmidt and Topalović, section 4.1](https://optimization-online.org/wp-content/uploads/2024/06/mpc-for-dynamic-gneps-preprint.pdf#page=8).
Here $w_i$ is a replacement command sequence for player $i$.

$$
\Psi_\alpha(u,w)=
\alpha\sum_i J_i(u)+(1-\alpha)\sum_i[J_i(u)-J_i(w_i,u_{-i})],
\qquad V_H(x)=\min_{u\in K(x)}\max_{w\in U^H}\Psi_\alpha(u,w).
$$

$U$ is the product of actuator boxes. The shared restrictions apply to
the proposal. A best response in the maximum may violate the terminal
or separation conditions. Its improvement therefore bounds the gain
available under those constraints. The controller also checks the
unweighted gains because minimizing this perturbed objective can still
leave a profitable unilateral change.

The [QP builder](src/gnep/qp.rs) applies $C^{-1}$ to each position error
and velocity. The resulting states $z$ evolve independently under $u$.
Write $y$ for the same coordinates driven by $w$. At each sample after
the observation, tracking uses $Cz$ for the proposal and $y+Sz$ for
the unilateral responses. Substitution gives the two QPs below. Each
uses an input Hessian $rI$.

| Minimization | State Hessian | Linear state coefficient | Constraints |
| --- | --- | --- | --- |
| Joint proposal for fixed $y$ | $I+2S+\alpha S^2$ | $-(1-\alpha)Sy$ | $K(x)$ |
| Independent responses for fixed $z$ | $I$ | $Sz$ | Dynamics and input boxes |

A session retains its matrices and starting point as the initial
conditions and objectives change. Because these QPs are convex, the
more general lifting in [Lu and Wang](https://optimization-online.org/wp-content/uploads/2026/05/Constrained_NCNCV_rev.pdf#page=1)
is unnecessary here.

In the norm with squared weights $1$ on states and $r$ on commands,
the response map has Lipschitz bound $\beta$ since $\lVert S\rVert_2=\beta$.
The joint Hessian has curvature at least $1-2\beta$ in that norm.
Strong convexity on the fixed feasible set bounds the joint map by
$(1-\alpha)\beta/(1-2\beta)$. Construction requires $0\le\beta<1/2$
and a strict contraction of the two exact responses.

$$
q=\frac{(1-\alpha)\beta^2}{1-2\beta}<1.
$$

For the example $q<0.019$. The bound assumes a feasible observation
and exact subproblem solves. A finite iteration budget can still expire.

### What one tick verifies

The [error calculation](src/gnep/gap.rs) evaluates both objectives at
the **new** response pair. For a QP with Hessian $Q$, let $M$ be a
positive diagonal curvature bound with $Q\succeq M$. For any row
prices $\lambda$ with valid signs, put $g=Qx+c-A^T\lambda$ and choose
the lower row bound $b_j$ for positive prices and the upper for negative
prices. Ignore zero prices. For any feasible alternative $x+d$, the
decrease in cost is bounded by

$$
\sum_j \max(0,\lambda_j((Ax)_j-b_j))+
\max_{l\le x+d\le u}\left(-g^T d-\tfrac12 d^T M d\right).
$$

This follows by expanding the quadratic and using row feasibility of
$x+d$. The box maximum clips $-g_j/M_{jj}$ to the allowed displacement.
The controller uses $1-2\beta$ for joint state curvature, 1 for a
player's state and $r$ for inputs. The deviation QP separates by
player, so applying its prices at the proposal gives an improvement
bound $G_i$ for each player.

Let $E$ be the joint decrease bound at the updated response. In exact
arithmetic the reported interval comes from

$$
\Psi_\alpha(u,w)-E \le V_H(x) \le
\alpha\sum_i J_i(u)+(1-\alpha)\sum_i G_i .
$$

If the box bounds do not establish the requested residual, a third
session holds the other players fixed. Each neighboring gap then gives
an interval for a single player's Bézier control point. This session
enforces terminal conditions too. It can reduce `report.gains` while
the value estimates still refer to the original maximum. The
[three-step test](tests/gnep.rs) demonstrates a saddle with an achievable
gain above $10^{-6}$. The controller withholds that plan at the default
tolerance.

The controller requires both the largest gain and the saddle gap to
fall strictly below the requested tolerance. It targets a tighter gap
near rest to resolve value decay. Each round reconstructs the last
two controls from the terminal equations and replays the commands in
physical coordinates. Returned command components all lie within their
boxes. The absolute tolerance on separation and terminal
components is $10^{-8}$. The joint QP reserves up to $10^{-10}$ extra
spacing and the value bound prices the original or a weaker row.

These are floating-point estimates. `roundoff` accounts for the observed
cost discrepancy between coordinate systems and a summation allowance.
The controller rejects unresolved displacements and inconsistent
replays. It returns an error on a failed QP or a missed accuracy target.
The tests include a binding input and arc constraint with an exact
rational reference value. No hard wall-clock deadline is implied.

### Stability under exact feedback

Assume a feasible initial plan, fixed goals, exact dynamics and exact
solutions at every tick. Let $F_H(x,u)=\max_w\Psi_\alpha(u,w)$.
From the optimal plan apply $u_0$ to reach $x^+$. Shift the remaining
commands and append zero to form $\bar u$. The terminal rest condition
makes $\bar u$ feasible and its appended stage costs zero.

Prefixing $u_0$ to any shorter deviation gives the first inequality
below. In the shifted game every extra deviation stage costs at least
the terminal penalty it replaces, since $\ell_i\ge m_i$ at that state
and the new terminal penalty is nonnegative. This gives the second
inequality.

$$
\begin{aligned}
V_H(x)&\ge \alpha\sum_i \ell_i(x,u_0)+F_{H-1}(x^+,u_{1:H})\\
&\ge \alpha\sum_i \ell_i(x,u_0)+F_H(x^+,\bar u)\\
&\ge \alpha\sum_i \ell_i(x,u_0)+V_H(x^+).
\end{aligned}
$$

The choice $w=u$ gives $V_H(x)\ge\alpha\sum_i m_i(x)$. Near the
goals, two commands linear in the latent position and velocity can
steer to rest, followed by zeros. Strict goal spacing and positive
command limits make this feasible in a neighborhood. The aggregate
cost of that plan bounds $V_H$ above by a constant times the squared
state error. Together the bounds give local stability. Summing the
decrease inequality shows that squared errors are summable, hence the
error tends to zero along the feasible exact loop. The finite traces
test the decrease numerically. They do not prove convergence after
arbitrary disturbances or persistent solve errors.
