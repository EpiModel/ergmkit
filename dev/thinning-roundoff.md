# Rounding in the thinning bound

`draw_thinned` (`src/engine/thinning.rs`) keeps a candidate of dyad ij with probability
`min(1, exp(log(mu_ij) - L_ij))`, where `L_ij` is the log of the dyad's candidate rate. The draw is exact only
if `L_ij >= log(mu_ij)`: clamping at 1 cannot restore candidates that were never proposed. Since
`mu <= exp(eta)`, it is enough that `L_ij` is at least the dyad's `eta` as `EtaParts::eta` computes it, a
stronger condition, which this note shows `rounding_slack` ensures.

## The two computed sums

Notation: `u = f64::EPSILON / 2` is the unit roundoff, and `gamma(n) = n u / (1 - n u)` bounds the rounding
error of a sum of `n + 1` terms in any order, relative to the sum of their magnitudes (Higham, *Accuracy and
Stability of Numerical Algorithms*, 2nd ed., section 4.2). `gamma(n) <= 1.011 n u` while `n u <= 0.01`.

The stored parts, the same values on both sides: `c` the constant, `a_i` the nodal values with
`m = max a`, `T_ij` the table's cells with `T* = max T`, and for each remainder term k its bound `b_k`
(`Term::eta_bound`).

- **The dyad's eta,** `eta^ = fl(c + a_i + a_j + T_ij + sum_k rho_k)`, where `rho_k` is term k's part as
  computed at the dyad. It has `N1 = 4 + len` terms at most (`len` the model's number of statistics), so
  `|eta^ - S| <= gamma(N1) E1`, with `S` the exact sum of those computed terms and `E1` the sum of their
  magnitudes.
- **The bound,** `L^ = fl(c + m + m + B + slack + (a_i - m) + (a_j - m))`, with `B = fl(T* + sum_k b_k)`. Each
  addition or subtraction rounds once: `N2 = 8 + len` operations at most, so `|L^ - U| <= gamma(N2) E2`, with
  `U` the exact sum and `E2` the sum of the magnitudes it adds.

Neither sum, nor any partial sum of them, overflows. `check_predictor_overflow` (`src/compile/model.rs`) has
refused coefficients and values for which twice `M0`, the sum of the terms' `Term::eta_magnitude`, is not finite.
In exact arithmetic, `M = |c| + 2|m| + |T*| + sum_k |b_k|` below is at most `M0`: each part is at most its terms'
magnitudes, and a node's `|a_i|` at most half the nodal terms'. As computed, the two group their terms differently
and `M` can exceed `M0` by rounding; while `(N1 + N2) u <= 0.01`, the factor of two absorbs that and the slack.

## Why the computed eta stays below the bound

Every computed part is at most its bound: `T_ij <= T*`, and `rho_k <= b_k` because both are the same rounded
operations on a smaller statistic (rounding is monotone; for `absdiff` with a `pow` other than 1 or 2 this
assumes the platform's `powf` is monotone). Let the dyad's deficit be
`D = (T* - T_ij) + sum_k (b_k - rho_k) >= 0` and its nodal gap `G = (m - a_i) + (m - a_j) >= 0`. Then:

- `S = U - slack - D`, since the nodal values cancel exactly in `U`;
- `|T_ij| <= |T*| + (T* - T_ij)`, `|rho_k| <= |b_k| + (b_k - rho_k)` and `|a_i| <= |m| + (m - a_i)`, so with
  `M = |c| + 2|m| + |T*| + sum_k |b_k|`, `E1 <= M + G + D` and `E2 <= M + G + slack`.

So `eta^ - L^ <= gamma(N1) (M + G + D) + gamma(N2) (M + G + slack) - slack - D`. The deficit is covered by
itself (`gamma(N1) < 1`), so `eta^ <= L^` holds when `slack >= (gamma(N1) + gamma(N2)) (M + G) / (1 - gamma(N2))`.

A dyad far below the bound (a very negative cell, or a residual part far below its bound) only adds to `D`,
which covers its own rounding: it does not widen the slack. `G` is bounded because the draw refuses a node
whose weight `exp(a_i - m)` is below the smallest normal double, which happens below `a_i - m = -708.4`:
`G <= 1417`.

`rounding_slack` returns `1.03 u (N1 + N2) (M + 1417)`. While `(N1 + N2) u <= 0.01`, that is for any model
of fewer than about 10^13 statistics, `gamma(N1) + gamma(N2) <= 1.011 u (N1 + N2)` and `1 / (1 - gamma(N2))
<= 1.0102`, whose product with 1.011 is below 1.03, so it is at least the bound above.

## What it does not cover

The weights `exp(a_i - m)`, all normal doubles since a subnormal one is refused, their sum and the alias
table carry relative errors of a few `u`: the candidates'
rates differ from `exp(L^)` by a factor `1 + O(u)`, as in any floating-point sampler. These relative errors
are not bound violations and are left uncorrected.
