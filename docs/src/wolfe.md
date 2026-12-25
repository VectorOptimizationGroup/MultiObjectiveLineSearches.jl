# [Wolfe](@id wolfe)

`Wolfe` searches along a descent direction for a step size that satisfies the
multiobjective Wolfe conditions, with the algorithm of
[Lucambio Pérez](https://orcid.org/0000-0001-8755-285X) and [Prudente](https://orcid.org/0000-0003-1098-4317) [LPP2019](@cite): an outer loop over the objectives and an inner
Moré–Thuente search on one objective at a time. It offers the strong
conditions of that algorithm (default), the standard conditions and the
conditions with an upper tolerance on the curvature, given at each search.

## Overview

Let ``F=(F_1,\ldots,F_m):\mathbb{R}^n\to\mathbb{R}^m`` be continuously
differentiable, let ``x`` be the current point and let ``d(x)`` be a search
direction at ``x``. Along ``d(x)``, write

```math
\phi_i(\alpha)=F_i(x+\alpha d(x)),\qquad
\phi_i'(\alpha)=\nabla F_i(x+\alpha d(x))^\mathsf{T}d(x),\qquad i=1,\ldots,m,
```

and

```math
\mathcal{D}(x,d(x))=\max_{1\leq i\leq m}\phi_i'(0),
```

the generalized directional derivative of [BackTracking](@ref armijo-condition).
The caller passes the slopes ``\phi_i'(0)`` (`slopes`); the direction must be a
descent direction, ``\mathcal{D}(x,d(x))<0``. During the search, `Wolfe`
evaluates the values ``\phi_i(\alpha)`` and the directional derivatives
``\phi_i'(\alpha)`` of every objective at the trial steps through the callbacks
given at preparation: `value_derivative!`, or `evaluate!` and `derivative!`
(see [Extending the protocol](@ref)).

| Option | Default | Meaning |
|:---|:---|:---|
| `condition` | `:strong` | `:strong`, `:standard` or `:tolerance`; see [Wolfe conditions](@ref wolfe-conditions) |
| `c_1` | `1e-4` | Sufficient decrease coefficient |
| `c_2` | `0.1` | Curvature coefficient |
| `initial_step` | `InitialStatic(alpha=1.0)` | First trial step of each search |
| `minstep` | `0.0` | Lower bound of the inner search interval |
| `maxstep` | `1e10` | Maximum step ``\alpha_{\max}`` |
| `max_iters` | `100` | Maximum number of outer iterations |
| `max_inner_iters` | `100` | Maximum number of inner iterations in each outer iteration |
| `xtol` | `1e-20` | Relative interval tolerance of the inner search |
| `inner_upper` | `:inner` | Upper bound of the inner criterion. With `condition = :strong`: `:inner` (``-\bar c_2\mathcal{D}(x,d(x))``) or `:outer` (``-c_2\mathcal{D}(x,d(x))``). With `condition = :tolerance`: `:inner` (``(\bar c_2/c_2)\varepsilon``) or `:outer` (``\varepsilon``). See [Implementation notes](@ref wolfe-notes) |
| `verbose` | `0` | `1` logs the final diagnostic with `@info` |

[`configure_linesearch`](@ref) converts the options to the element type `T` and
checks that ``0<c_1<c_2<1``, that `minstep`, `maxstep` and the initial step are
finite with `0 <= minstep < maxstep` and `minstep <= initial_step.alpha <= maxstep`,
that the initial step is positive, that `xtol` is finite and nonnegative, and
that `max_iters` and `max_inner_iters` are nonnegative, that `condition` is
`:strong`, `:standard` or `:tolerance`, and that `inner_upper`
is `:inner` or `:outer`. Preparation without
`derivative!` or `value_derivative!` raises `ArgumentError`.

Each execution takes

```julia
perform_linesearch!(search, x, d, Fx; slopes, maxstep=Inf, alpha0=nothing, upper_tol=nothing)
```

`slopes` must be finite with a negative maximum, otherwise `ArgumentError` is
raised. `alpha0` replaces the initial step for one execution and must be
positive and in `[minstep, maxstep]` after conversion. The search uses
``\alpha_{\max}`` equal to the smaller of the option `maxstep` and the per-call
`maxstep`; a per-call bound that is zero or below `minstep` returns
`:step_limit` without evaluation. The initial trial is the smaller of the
initial step and ``\alpha_{\max}``. There is no `factor` or `reference`
keyword.

With `condition = :tolerance`, `upper_tol` is the upper bound ``\varepsilon``
of the curvature condition for one execution. It must be nonnegative after
conversion to `T`. The values `0` and `Inf` are accepted, and the bound is
`Inf` when `upper_tol` is omitted or `nothing`. A negative or `NaN` value
raises `ArgumentError`, and so does `upper_tol` with another condition.

## [Wolfe conditions](@id wolfe-conditions)

Lucambio Pérez and Prudente [LPP2018](@cite), Definition 3.1, extend the
standard and strong Wolfe conditions to vector optimization. In
[LPP2019](@cite), Algorithm 1 seeks a step ``\alpha>0`` that satisfies their
conditions (9), which with `condition = :strong` read

```math
\begin{aligned}
\phi_i(\alpha)&\leq\phi_i(0)+c_1\alpha\mathcal{D}(x,d(x)),
\qquad i=1,\ldots,m,\\
\Bigl|\max_{1\leq i\leq m}\phi_i'(\alpha)\Bigr|
&\leq-c_2\mathcal{D}(x,d(x)).
\end{aligned}
```

They note that any step satisfying (9) satisfies the strong Wolfe conditions
of [LPP2018](@cite) (page 37:4), and that a step satisfying the strong
conditions satisfies the standard ones (page 37:3). [LPP2019](@cite) states
the algorithm for a cone ``K`` whose positive polar cone ``K^*`` is finitely
generated, ``K^*=\operatorname{cone}(\operatorname{conv}(\{w_1,\ldots,w_p\}))``,
with ``\phi_i(\alpha)=\langle w_i,F(x+\alpha d(x))\rangle`` (Section 3,
page 37:4). `Wolfe` handles the multiobjective case, ``K=\mathbb{R}^m_+``
with the canonical basis of ``\mathbb{R}^m`` as ``w_1,\ldots,w_m``
(page 37:3), where ``\phi_i`` is the ``i``-th objective along the direction.

With `condition = :standard`, the curvature condition is replaced by

```math
\max_{1\leq i\leq m}\phi_i'(\alpha)\geq c_2\mathcal{D}(x,d(x)),
```

the standard Wolfe conditions used in the BFGS methods of Souza
[S2023](@cite), Section 1.3, equations (1-12) and (1-13), of Prudente and
Souza [PS2022](@cite), Algorithm 1, equations (13) and (14), and of Prudente and
Souza [PS2024](@cite), Algorithm 1, equations (17) and (18). The standard
condition accepts steps where some derivative is large and positive, which the
strong condition rejects.

The figure, adapted from Figure 1.2 of Souza [S2023](@cite), shows both
variants for ``m=2``, ``c_1=0.15`` and ``c_2=0.5``. The curvature conditions
involve only ``\max_i\phi_i'(\alpha)``, drawn in the third panel, so the set
of acceptable steps is common to the objectives: the sufficient decrease
interval (red), with the steps where the maximum lies above
``c_2\mathcal{D}(x,d(x))`` (standard, green) or between
``c_2\mathcal{D}(x,d(x))`` and ``-c_2\mathcal{D}(x,d(x))`` (strong, blue).

```@raw html
<figure style="margin: 1.5em auto; max-width: 620px;">
  <img src="../assets/wolfe.svg" alt="Two objectives along a direction, the maximum of their derivatives, and the steps that satisfy the standard and strong Wolfe conditions" style="width: 100%;">
</figure>
```

With `condition = :tolerance`, the curvature condition is replaced by

```math
c_2\mathcal{D}(x,d(x))\leq\max_{1\leq i\leq m}\phi_i'(\alpha)\leq\varepsilon,
```

where ``\varepsilon\geq0`` is given at each search (`upper_tol`). It is
condition (2.6) of Lucambio Pérez and Prudente [LPP2026](@cite) and condition
(21b) of Gonçalves and Prudente [GP2020](@cite). With ``\varepsilon=+\infty``
it coincides with the standard condition and with
``\varepsilon=-c_2\mathcal{D}(x,d(x))``, with the strong one.

These references prove that, for every ``\varepsilon\geq0``, there are steps
that satisfy the condition, and they point to the algorithm of
[LPP2019](@cite) as a basis for computing them. The finite termination proved
in [LPP2019](@cite) refers to the strong condition. In this implementation the
algorithm is the same as for the other two conditions and only the upper bound
of the curvature test changes. The iteration limits are the safeguard, and a
search that reaches them ends with a warning and returns the last step.

The smaller ``\varepsilon``, the more evaluations the search tends to use.
Negative values of ``\varepsilon`` are not accepted.

The coefficients have different names in the sources:

| This package | [LPP2019](@cite), [PS2024](@cite) | [S2023](@cite), [PS2022](@cite) | LSVecOpt | [MT1994](@cite) |
|:---|:---|:---|:---|:---|
| `c_1` | ``\rho`` | ``c_1`` | `ftol` | ``\mu`` |
| `c_2` | ``\sigma`` | ``c_2`` | `gtol` | ``\eta`` |

## [Algorithm](@id wolfe-algorithm)

Algorithm 1 of [LPP2019](@cite) takes ``0<c_1<\bar c_1<\bar c_2<c_2<1``,
``\delta>1`` and ``\alpha_{\max}>0``, and starts at
``\alpha_0\in(0,\alpha_{\max})`` with `brackt` false. At iteration ``k``:

1. Stop with convergence if ``\alpha_k`` satisfies conditions (9). Stop with a
   warning if ``\alpha_k=\alpha_{\max}``, the sufficient decrease holds at
   ``\alpha_{\max}`` and ``\phi_i'(\alpha_{\max})<c_2\mathcal{D}(x,d(x))`` for
   all ``i``, their conditions (10).
2. If some ``i`` violates the sufficient decrease or has
   ``\phi_i'(\alpha_k)>-c_2\mathcal{D}(x,d(x))``, their condition (11), set
   `brackt` true and ``\alpha_{\max}=\alpha_k``, and compute with an inner
   solver a step ``\alpha_{k+1}\in(0,\alpha_{\max})`` that satisfies, for an
   index ``i_k`` with (11),

   ```math
   \phi_{i_k}(\alpha_{k+1})\leq\phi_{i_k}(0)+\bar c_1\alpha_{k+1}\mathcal{D}(x,d(x)),
   \qquad
   |\phi_{i_k}'(\alpha_{k+1})|\leq-\bar c_2\mathcal{D}(x,d(x)),
   ```

   their conditions (12).
3. If `brackt` is false, choose
   ``\alpha_{k+1}\in[\min\{\delta\alpha_k,\alpha_{\max}\},\alpha_{\max}]``.

Their Theorem 2 shows that, if the inner solver terminates finitely, Algorithm 1
terminates in a finite number of outer iterations.

`Wolfe` follows Section 4 of [LPP2019](@cite):

- The inner coefficients are
  ``\bar c_1=\min\{1.1c_1,\,0.75c_1+0.25c_2\}`` and
  ``\bar c_2=\max\{0.9c_2,\,0.25c_1+0.75c_2\}`` (``\bar\rho`` and ``\bar\sigma``
  in their Section 4.1).
- The inner solver is the algorithm of Moré and Thuente [MT1994](@cite)
  applied to ``\phi_{i_k}``, with ``\mathcal{D}(x,d(x))`` in place of
  ``\phi_{i_k}'(0)`` (their Section 4.2, equation (32)), on the interval
  from `minstep` to ``\alpha_{\max}``.
- In the bracketing phase (Step 3), the inner solver is run on
  ``\phi_{\hat\imath}``, with ``\hat\imath`` the index of the smallest slope,
  starting at ``\alpha_k``, and its extrapolation gives ``\alpha_{k+1}`` (their
  Section 4.3). An outer iteration in this phase ends after one inner step
  unless the inner solver brackets a step.

The inner solver keeps an interval with the safeguarded cubic, quadratic and
secant steps of [MT1994](@cite), Sections 2 to 4, and a bisection when the
interval does not shrink by the factor 0.66 in two trials. It is restarted at
every outer iteration, with initial trial step ``\alpha_k``. In the bracketing
phase, the outer iteration ends after this first inner step, so
``\alpha_{k+1}`` lies in the initial range ``[0,5\alpha_k]`` of MINPACK-2,
capped at ``\alpha_{\max}``. The range with the factors 1.1 and 4 that
[MT1994](@cite) use after their equation (2.2) applies only to later inner
steps without bracketing, which `Wolfe` does not take.
With `condition = :strong`, it stops when both conditions (12) hold. With
`condition = :standard`, the bound on the derivative is one-sided,
``\phi_{i_k}'(\alpha)\geq\bar c_2\mathcal{D}(x,d(x))``. With
`condition = :tolerance`, condition (11) reads
``\phi_i'(\alpha_k)>\varepsilon`` and the bound on the derivative is
``\bar c_2\mathcal{D}(x,d(x))\leq\phi_{i_k}'(\alpha)\leq\bar\varepsilon``,
where ``\bar\varepsilon`` is ``(\bar c_2/c_2)\varepsilon`` with
`inner_upper = :inner` and ``\varepsilon`` with `inner_upper = :outer`.

## Termination

The result `status` is `:success`, `:warning` or `:failure`; see
[Using a line search](@ref). On `:warning`, `alpha` is the last evaluated step
(with `:indistinguishable_point`, the best step of the inner search, whose
point may equal the last evaluated one), `x_trial`, `F_trial` and `D_trial` are
complete at `alpha`, and the sufficient decrease may fail except at
`:maximum_step`; the consumer decides whether to accept the step.

| `reason` | `status` | Meaning |
|:---|:---|:---|
| `:success` | `:success` | The conditions of [Wolfe conditions](@ref wolfe-conditions) hold (Step 1, convergence) |
| `:maximum_step` | `:warning` | ``\alpha=\alpha_{\max}`` without bracketing; the sufficient decrease holds and the curvature condition does not (Step 1, conditions (10)) |
| `:minimum_step` | `:warning` | The inner search stopped at `minstep` |
| `:rounding_errors` | `:warning` | Rounding errors prevent progress in the inner search |
| `:interval_tolerance` | `:warning` | The inner interval is below `xtol` relative to its upper end |
| `:max_iterations` | `:warning` | `max_iters` outer iterations made |
| `:max_inner_iterations` | `:warning` | `max_inner_iters` inner iterations made in one outer iteration |
| `:indistinguishable_point` | `:warning` | The next inner trial point repeats, in floating point, ``x`` or the point of an endpoint of the inner interval; the best step of the inner search is returned |
| `:indistinguishable_point` | `:failure` | The first trial point, or the best step of the inner search, gives ``x`` itself; as in [BackTracking](@ref backtracking), the search ends without evaluating it |
| `:evaluation_failure` | `:failure` | A callback returned an error message |
| `:nonfinite_evaluation` | `:failure` | No step with finite values and directional derivatives was found: the step cannot be halved further, or a limit was reached at a nonfinite trial (see [Implementation notes](@ref wolfe-notes)) |
| `:step_limit` | `:failure` | The per-call `maxstep` is zero or below `minstep`; nothing is evaluated |

## Counters

`nfev` and `ndev` count calls to the vector callbacks: each call evaluates every
objective and adds one. Each trial step is evaluated once, values and
directional derivatives together, and the outer test reuses the values computed
for the inner solver at the same step, so `nfev == ndev`, also when a value is
not finite. Only an error returned by `evaluate!` ends the search before
`derivative!` is called, and then `nfev == ndev + 1`. `iterations` counts
outer iterations and `inner_iterations` the inner iterations of all outer
iterations (the columns outiter and initer of Table 1 of [LPP2019](@cite)).

In Table 1 of [LPP2019](@cite), nfev and ngev are the numbers of evaluations of
the functions and of the derivatives, and the authors' code counts each
objective separately. The counters of `Wolfe` therefore differ from that table:
for Problem 1 below, Table 1 reports nfev 21 and ngev 19, and `Wolfe` reports
`nfev = ndev = 16`.

## Usage

Problem 1 of [LPP2019](@cite), Section 5, combines the functions (36) and (37),
with their parameter ``\beta=0.16`` in (36) and ``\beta=0.004`` in (37)
(page 37:15),

```math
F_1(t)=-\frac{t}{t^2+0.16},\qquad
F_2(t)=(t+0.004)^5-2(t+0.004)^4,
```

at the point ``x=0`` with direction ``d(x)=1``, so ``\phi_i=F_i``. Then
``\phi_1'(0)=-1/0.16=-6.25`` and
``\phi_2'(0)=(5\cdot0.004-8)\cdot0.004^3\approx-5.1\cdot10^{-7}``, so
``\mathcal{D}(x,d(x))=\phi_2'(0)``. With ``\alpha_0=3`` and the defaults
``c_1=10^{-4}`` and ``c_2=0.1``, Table 1 reports the step 0.4 after two outer
iterations and 17 inner iterations.

```jldoctest wolfe_usage
julia> using MultiObjectiveLineSearches

julia> function objectives!(F, y)
           t = y[1]
           F[1] = -t / (t^2 + 0.16)
           F[2] = (t + 0.004)^5 - 2 * (t + 0.004)^4
           return nothing
       end;

julia> function directional!(D, y, d)
           t = y[1]
           D[1] = (t^2 - 0.16) / (t^2 + 0.16)^2 * d[1]
           D[2] = (5 * (t + 0.004)^4 - 8 * (t + 0.004)^3) * d[1]
           return nothing
       end;

julia> x = [0.0]; d = [1.0]; Fx = zeros(2); slopes = zeros(2);

julia> objectives!(Fx, x); directional!(slopes, x, d);

julia> search = configure_linesearch(Wolfe(), objectives!, x, Fx; derivative! = directional!);

julia> result = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 3.0);

julia> (result.status, isapprox(result.alpha, 0.4; rtol = 1e-6))
(:success, true)

julia> (result.iterations, result.inner_iterations, result.nfev, result.ndev)
(2, 17, 16, 16)

julia> abs(maximum(result.D_trial)) <= -0.1 * maximum(slopes)
true
```

The standard conditions accept a longer step at which ``\phi_2'`` is large and
positive:

```jldoctest wolfe_usage
julia> standard = configure_linesearch(Wolfe(condition = :standard), objectives!, x, Fx;
                                       derivative! = directional!);

julia> result = perform_linesearch!(standard, x, d, Fx; slopes, alpha0 = 3.0);

julia> (result.status, round(result.alpha; digits = 4), result.iterations)
(:success, 1.8997, 1)

julia> round.(result.D_trial; digits = 2)
2-element Vector{Float64}:
  0.24
 10.47
```

With `condition = :tolerance` and no `upper_tol`, the search is the standard
one. A bound given at the call limits the largest derivative at the step:

```jldoctest wolfe_usage
julia> bounded = configure_linesearch(Wolfe(condition = :tolerance), objectives!, x, Fx;
                                      derivative! = directional!);

julia> result = perform_linesearch!(bounded, x, d, Fx; slopes, alpha0 = 3.0);

julia> (result.status, round(result.alpha; digits = 4), result.iterations)
(:success, 1.8997, 1)

julia> result = perform_linesearch!(bounded, x, d, Fx; slopes, alpha0 = 3.0, upper_tol = 1.0);

julia> (result.status, round(result.alpha; digits = 4))
(:success, 1.5974)

julia> 0.1 * maximum(slopes) <= maximum(result.D_trial) <= 1.0
true
```

On success, copy `result.x_trial` and `result.F_trial` (and `result.D_trial`,
if the consumer needs the derivatives) before the next call; see
[Using a line search](@ref).

## Credits

**Multiobjective Wolfe line search.** Julia reimplementation of the algorithm of
[L. R. Lucambio Pérez](https://orcid.org/0000-0001-8755-285X) and [L. F. Prudente](https://orcid.org/0000-0003-1098-4317), *A Wolfe line search algorithm for
vector optimization*, ACM Trans. Math. Softw. 45(4), Article 37, 2019
[LPP2019](@cite), for the vector Wolfe conditions of L. R. Lucambio Pérez and
L. F. Prudente, *Nonlinear conjugate gradient methods for vector optimization*,
SIAM J. Optim. 28(3):2690–2720, 2018 [LPP2018](@cite). Based on the authors'
Fortran 90 code LSVecOpt
(<https://lfprudente.github.io/files/LSVecOpt.tar.gz>, L. F. Prudente's web
page; version of July 2018). The variant with the standard Wolfe conditions was
modified to meet the BFGS methods of [PS2022](@cite) and [PS2024](@cite),
following the versions of the code at <https://github.com/lfprudente/bfgsMOP>
and <https://github.com/lfprudente/GlobalBFGS>. The conditions with an upper
tolerance are those of [GP2020](@cite) and [LPP2026](@cite). The option
`inner_upper = :outer` and the treatment of nonfinite values are based on the
authors' code CGMOP (<https://github.com/lfprudente/CGMOP>); the rules are
listed in the [Implementation notes](@ref wolfe-notes).

**Inner solver.** Reimplementation of the algorithm of J. J. Moré and
D. J. Thuente, *Line search algorithms with guaranteed sufficient decrease*,
ACM Trans. Math. Softw. 20(3):286–307, 1994 [MT1994](@cite), using as a
reference the routines `dcsrch`/`dcstep` of MINPACK-2 (Moré and Thuente, 1983;
Averick, Carter and Moré, 1993),
<https://ftp.mcs.anl.gov/pub/MINPACK-2/csrch/>.

## [Implementation notes](@id wolfe-notes)

- **Strong and standard conditions.** [LPP2019](@cite) states the algorithm
  for the strong Wolfe conditions (9). The standard variant changes only the
  curvature test, as in the versions of the code used in [PS2022](@cite) and
  [PS2024](@cite). The finite termination proved in [LPP2019](@cite) refers to
  the strong variant.
- **Termination of the standard variant.** Finite termination is proved in
  [LPP2019](@cite), Theorem 2, for conditions (9), with an inner solver for
  the two-sided conditions (12). No source cited here proves finite
  termination for the standard variant, whose inner criterion is one-sided;
  `max_iters` and `max_inner_iters` are safeguards.
- **Inner criterion.** The versions of the code used in
  [PS2022, PS2024](@cite) use, in the strong search, ``c_2`` (``\sigma``) as the upper
  bound of the inner criterion; [LPP2019](@cite), (12), uses ``\bar c_2``
  (``\bar\sigma``) on both sides. This implementation uses ``\bar c_2``, as in
  [LPP2019](@cite). In the standard variant, the inner criterion bounds the
  derivative only from below. With `inner_upper = :outer`, the strong search
  uses instead the criterion
  ``\bar c_2\mathcal{D}(x,d(x))\leq\phi_{i_k}'(\alpha)\leq-c_2\mathcal{D}(x,d(x))``,
  whose upper bound is that of the outer strong condition. Since
  ``\bar c_2<c_2``, this inner criterion accepts more steps; the outer test is
  the same. The default follows [LPP2019](@cite). Both choices return, on `:success`, a step
  that satisfies the strong Wolfe conditions (9); only the path of the inner
  search changes. The finite termination of [LPP2019](@cite), Theorem 2, assumes the
  two-sided conditions (12) with ``\bar c_2``.
- **Upper tolerance.** With `condition = :tolerance`, the bound
  ``\varepsilon`` of the call replaces ``-c_2\mathcal{D}(x,d(x))`` as the upper
  bound of the outer curvature test and of condition (11). With
  `inner_upper = :inner`, the inner criterion uses the upper bound
  ``(\bar c_2/c_2)\varepsilon``, and with `:outer` it uses ``\varepsilon``. The
  first keeps, between the inner and the outer upper bounds, the ratio
  ``\bar c_2/c_2`` of the strong search, and it equals the inner bound of the
  strong search when ``\varepsilon=-c_2\mathcal{D}(x,d(x))``. The finite
  termination proved in [LPP2019](@cite) refers to the strong condition, and
  `max_iters` and `max_inner_iters` are safeguards. With ``\varepsilon`` equal
  or close to zero, the inner criterion accepts only derivatives on one side
  of zero. A search whose trial steps approach a minimizer of
  ``\phi_{i_k}`` from the side of the positive derivatives may end with the
  warning `:rounding_errors`.
- **Nonfinite values.** [LPP2019](@cite) assumes finite objectives. A trial
  step at which some value or directional derivative is `NaN` or infinite
  violates the conditions: the first such objective, in the order of the outer
  test, becomes a violator, so the step becomes ``\alpha_{\max}`` and the
  search is bracketed. The inner search goes on with the first violating
  objective alone, so nonfinite values of the other objectives do not stop it.
  `NaN` also violates the test of sufficient decrease. When the value or
  the derivative of the objective of the inner search is not finite, the step
  is halved towards the best inner step ``\alpha_l``
  (``0`` at the start of an outer iteration), as
  [BackTracking](@ref backtracking) halves it, and the outer test runs at the
  new step. The derivatives are evaluated even when a value is not finite. The
  search fails with `:nonfinite_evaluation` when the halved step is not below
  the current one or gives the point of ``\alpha_l``, or when it would end
  with a warning at a nonfinite trial (`max_iters`, `max_inner_iters` or
  another warning of the inner search).
- **Coefficients.** A comment in LSVecOpt says that `gtol` must be less than
  `ftol`, while the code requires `ftol < gtol`. It appears to be a
  typographical error; we read it as ``c_1<c_2`` (``\rho<\sigma``), the
  condition of [LPP2019](@cite).
- **Bound on ``c_1``.** A comment in LSVecOpt states ``c_1\leq1/2`` in
  general, but the code requires it only with quadratic objectives; we follow
  [LPP2019](@cite).
- **Termination reasons.** [LPP2019](@cite) provides two outcomes (convergence
  and a warning at ``\alpha_{\max}``). The other outcomes (minimum step,
  rounding errors, small interval, iteration limit) come from LSVecOpt and
  MINPACK-2; in this implementation they are warnings, with the last step
  returned.
- **Extrapolation.** [LPP2019](@cite) leaves ``\delta>1`` free and runs Step 3
  with the inner solver, stating ``\delta=1.1`` (Sections 4.1 and 4.3). As
  in LSVecOpt, the inner solver is restarted at every outer iteration, so the
  step of the bracketing phase comes from its first step, in the initial range
  ``[0,5\alpha_k]`` of MINPACK-2 capped at ``\alpha_{\max}``: the ratio
  ``\alpha_{k+1}/\alpha_k`` is at most 5 and may be below 1.1. The factors 1.1
  and 4 of Moré–Thuente act only in later inner steps without bracketing.
- **Indistinguishable points.** When ``\alpha d(x)`` is below the resolution
  of ``x``, distinct steps give the same point ``x+\alpha d(x)``, and the
  inner solver may keep proposing steps whose point was already evaluated
  until the interval reaches the precision of ``\alpha``. Before evaluating
  a step, `Wolfe` compares its point, component by component, with ``x`` and
  with the points of the two endpoints ``\alpha_l`` and ``\alpha_u`` of the
  inner interval, and on a repetition stops with `:indistinguishable_point`:
  a warning with ``\alpha_l``, evaluated again only if the last evaluated
  point is another one, or a failure if the point of ``\alpha_l`` (or of the
  first trial) is ``x``. A return of the inner solver to ``\alpha_l`` itself,
  which ends the inner search with `:rounding_errors`, is not a repetition.
  LSVecOpt and MINPACK-2 evaluate every trial step, so this implementation
  differs from them only when a point repeats; in the cases compared with
  them, no point repeats.
- **Constants.** [LPP2019](@cite) does not fix the outer iteration limit, the
  interval tolerance or the minimum step; we chose 100, `1e-20` and 0, the
  values of LSVecOpt.
- **Choice of ``i_k``.** [LPP2019](@cite) admits any index for which (11) holds;
  we choose the first violator, testing the sufficient decrease before the
  curvature, as in LSVecOpt.
- **Quadratic objectives.** The special treatment of convex quadratic
  objectives in [LPP2019](@cite), Section 4.4, is not implemented.
- **Returned values.** LSVecOpt returns only the step and the counters; this
  implementation also returns the values and the directional derivatives at
  the accepted step, as the versions used in [PS2022, PS2024](@cite) do, to
  avoid reevaluation by the solver.
- **Default ``c_2``.** [LPP2019](@cite) recommends ``c_2`` (``\sigma``)
  between 0.1 and 0.9; we chose 0.1, the value used in the experiments of
  [LPP2019](@cite) (except Problem 4, where they set ``10^{-3}`` for reasons
  of scale; pages 37:17 and 37:19), of the thesis [S2023](@cite) and of
  [PS2022, PS2024](@cite).
- **Cone.** [LPP2019](@cite) handles cones ``K`` whose positive polar cone
  ``K^*`` is finitely generated, by ``w_1,\ldots,w_p`` (Section 3); this
  implementation handles the Pareto order (``\mathbb{R}^m_+``). For another
  such cone, pass ``\langle w_i,F\rangle``, ``i=1,\ldots,p``, as the
  objectives.
- **Notation.** ``c_1`` and ``c_2`` correspond to ``\rho`` and ``\sigma`` of
  [LPP2019](@cite) and [PS2024](@cite), to ``c_1`` and ``c_2`` of the thesis
  [S2023](@cite) and of [PS2022](@cite), to `ftol` and `gtol` of LSVecOpt and
  to ``\mu`` and ``\eta`` of Moré–Thuente; see the table in [Wolfe
  conditions](@ref wolfe-conditions).
- **Single precision.** The constants, including `xtol = 1e-20`, are the same
  for every element type. In `Float32`, when ``|\mathcal{D}(x,d(x))|`` is at
  the scale of the precision of the type, the search may end with
  `:rounding_errors`, including with `alpha = 0`.
- **Counters.** `nfev` and `ndev` count calls to the vector callbacks, so they
  differ from nfev and ngev of Table 1 of [LPP2019](@cite), since the
  authors' code counts each objective; see [Counters](@ref).
- **Cost per inner step.** The inner solver works with one objective, but each
  inner step evaluates all ``m`` objectives and their directional derivatives
  through the vector callbacks; there is no per-objective callback. The values
  are reused by the outer test at the same step.

## Method reference

```@docs
MultiObjectiveLineSearches.Wolfe
```
