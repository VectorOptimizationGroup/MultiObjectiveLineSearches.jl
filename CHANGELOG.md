# Changelog

Notable user-visible changes to MultiObjectiveLineSearches.jl are documented
here.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and releases follow [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.1.0] - 2026-12-18

First registered release.

### Added

- `Wolfe(condition = :tolerance)`: Wolfe conditions with an upper tolerance on
  the curvature, `c_2 𝒟 ≤ max_i φ'_i(α) ≤ ε`, where `ε ≥ 0` is given at each
  search by the new keyword `upper_tol` of `perform_linesearch!` (`Inf` when
  omitted). It is condition (2.6) of Lucambio Pérez and Prudente (2026) and
  (21b) of Gonçalves and Prudente (2020); `ε = Inf` gives the standard
  condition and `ε = -c_2 𝒟` the strong one. `inner_upper` sets the upper bound
  of the inner criterion: `(c̄_2/c_2) ε` (`:inner`, default) or `ε` (`:outer`).
  A negative or `NaN` `upper_tol`, or `upper_tol` with another condition,
  raises `ArgumentError`. `:strong` and `:standard` searches are unchanged.

- `Wolfe(inner_upper = :outer)`: with `condition = :strong`, the inner
  Moré–Thuente search accepts `c̄_2 𝒟 ≤ φ'(α) ≤ -c_2 𝒟`, with the upper bound
  of the outer strong condition. The default, `:inner` (`|φ'(α)| ≤ -c̄_2 𝒟`),
  is unchanged.

### Changed

- `Wolfe`: a trial step with a nonfinite value or directional derivative no
  longer ends the search with `:nonfinite_evaluation`. The step violates the
  conditions and becomes the upper end of the search; the inner search goes on
  with the first violating objective, and when the values
  of that objective are not finite the step is halved towards the best inner
  step. `:nonfinite_evaluation` now means that no finite step was found.
  Searches whose trials are all finite are unchanged. With separate callbacks,
  `derivative!` is now called also after a nonfinite value (`nfev == ndev`).

### Changed

- `Wolfe`: new termination reason `:indistinguishable_point`. Before evaluating
  a trial step, the search compares its point `x + αd` with `x` and with the
  points of the endpoints of the inner interval; on a repetition it returns a
  `:warning` with the best step of the inner search and complete buffers, or a
  `:failure` (without evaluation, as `BackTracking`) if that step, or the first
  trial, does not change `x`. Searches that used to evaluate the same point
  many times until `:rounding_errors` or `:max_inner_iterations` now stop
  earlier, with fewer evaluations; the other searches are unchanged.

### Changed

- **Breaking:** `LineSearchResult` has the positional constructor
  `LineSearchResult(status, alpha, reason, message, nfev, ndev, iterations,
  inner_iterations, x_trial, F_trial, D_trial)`; `success` is derived from
  `status`. Code that only reads fields is unaffected.
- `LineSearchResult` adds `status` (`:success`, `:warning` or `:failure`),
  `inner_iterations` and `D_trial` (directional derivatives at `alpha`, or
  `nothing`). On `:warning` the step and buffers are complete at `alpha` and
  the consumer decides. `BackTracking` returns `:success` or `:failure`,
  `inner_iterations = 0` and `D_trial = nothing`, with unchanged steps and
  counters.
- `nfev`/`ndev` count calls to vector callbacks (one call evaluates every
  objective).

- **Breaking:** prepare with `configure_linesearch(spec, evaluate!, x, Fx)`;
  execute with `perform_linesearch!(search, x, d, Fx; slopes, factor, maxstep)`.
  Evaluators and work buffers now belong to the prepared method; old signatures
  have no compatibility overloads.
- Results borrow trial buffers and add the derivative counter `ndev`; a joint
  value/derivative callback increments both `nfev` and `ndev`.
- Per-call `maxstep` restricts the step conservatively; an incompatible bound
  returns `:step_limit` without evaluation.
- Local methods extend the same two functions with their own state and callbacks.

### Added

- `Wolfe`: the multiobjective Wolfe line search of Lucambio Pérez and Prudente
  (ACM TOMS, 2019), with the strong (default) or the standard Wolfe conditions
  and an inner Moré–Thuente search reimplemented from the 1994 paper. Requires
  `derivative!` or `value_derivative!` at preparation and `slopes` at each call
  (optional `alpha0` and `maxstep`); returns the values and directional
  derivatives at the step, outer and inner iteration counts, and warnings
  (`:maximum_step`, `:minimum_step`, `:rounding_errors`, `:interval_tolerance`,
  `:max_iterations`, `:max_inner_iterations`) with complete buffers.
- Documentation page for `Wolfe` with the conditions, the algorithm, credits and
  implementation notes on the differences from the authors' Fortran code.
- `BackTracking`: backtracking for an Armijo-type sufficient decrease
  condition in every objective, with safeguarded quadratic interpolation and
  configurable `c_1`, `tau_1`, `tau_2`, step limits and reduction budget.
- Preparation through `configure_linesearch` and in-place execution through
  `perform_linesearch!`, with method-owned work buffers.
- `LineSearchResult` with borrowed accepted/scratch arrays, step, termination
  reason, message, value/derivative counts and reduction count.
- Documentation relating the condition to the multiobjective literature, with
  executable examples.
- `BackTracking` accepts a vector `factor` (one negative term per objective),
  which gives the Armijo-like rule of Fliege and Svaiter with `factor = slopes`.
- Optional per-call `reference` (at least `Fx` componentwise) for nonmonotone
  searches, such as the max-type search of Mita, Fukuda and Yamashita; the
  caller keeps the history. Interpolation still uses `Fx`.
- Optional per-call `alpha0` replacing the configured initial step, for steps
  computed by the caller (for example, Barzilai–Borwein steps).

[Unreleased]: https://github.com/VectorOptimizationGroup/MultiObjectiveLineSearches.jl/compare/v0.1.0...HEAD
[0.1.0]: https://github.com/VectorOptimizationGroup/MultiObjectiveLineSearches.jl/releases/tag/v0.1.0
