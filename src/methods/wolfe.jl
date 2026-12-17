"""
    Wolfe(; condition=:strong, c_1=1e-4, c_2=0.1, initial_step=InitialStatic(),
          minstep=0.0, maxstep=1e10, max_iters=100, max_inner_iters=100,
          xtol=1e-20, verbose=0)

Multiobjective Wolfe line search of Lucambio Pérez and Prudente (ACM TOMS, 2019)
for the Pareto order: an outer loop over the objectives with an inner
Moré–Thuente search on one objective at a time.

`condition = :strong` seeks, with `𝒟 = maximum(slopes) < 0`,

- sufficient decrease `F_i(x + αd) ≤ F_i(x) + c_1 α 𝒟` for every `i`, and
- `|max_i φ'_i(α)| ≤ -c_2 𝒟`, where `φ'_i(α)` is the directional derivative
  of objective `i` at `x + αd`;

`condition = :standard` replaces the second condition by
`max_i φ'_i(α) ≥ c_2 𝒟`. `max_iters` bounds outer iterations and
`max_inner_iters` the inner iterations of each outer iteration; `xtol` is the
relative interval tolerance of the inner search. `verbose=1` logs the final
diagnostic.

Prepare with [`configure_linesearch`](@ref), supplying `derivative!` or
`value_derivative!`, and pass `slopes` (the directional derivatives at `x`) to
each execution; `alpha0` is optional per call. `nfev` and `ndev` count calls to
the vector callbacks. The [Wolfe](@ref wolfe) page gives the algorithm, the
credits and the implementation notes.
"""
struct Wolfe{I<:InitialStatic,C<:Real,S<:Real,L<:Real,U<:Real,X<:Real} <: AbstractLineSearchMethod
    condition::Symbol
    c_1::C
    c_2::S
    initial_step::I
    minstep::L
    maxstep::U
    max_iters::Int
    max_inner_iters::Int
    xtol::X
    verbose::Int
end

function Wolfe(; condition::Symbol=:strong, c_1::Real=1e-4, c_2::Real=0.1,
               initial_step::InitialStatic=InitialStatic(), minstep::Real=0.0,
               maxstep::Real=1e10, max_iters::Integer=100,
               max_inner_iters::Integer=100, xtol::Real=1e-20, verbose::Integer=0)
    return Wolfe(condition, c_1, c_2, initial_step, minstep, maxstep, Int(max_iters),
                 Int(max_inner_iters), xtol, Int(verbose))
end

struct WolfeParams{T<:AbstractFloat}
    strong::Bool
    c_1::T
    c_2::T
    inner_c_1::T   # ρ̄ = min(1.1ρ, 0.75ρ + 0.25σ)
    inner_c_2::T   # σ̄ = max(0.9σ, 0.25ρ + 0.75σ)
    initial_step::InitialStatic{T}
    minstep::T
    maxstep::T
    max_iters::Int
    max_inner_iters::Int
    xtol::T
    verbose::Int
end

struct PreparedWolfe{T<:AbstractFloat,E,G,J,X<:AbstractVector,F<:AbstractVector,D<:AbstractVector}
    options::WolfeParams{T}
    evaluate!::E
    derivative!::G
    value_derivative!::J
    x_trial::X
    F_trial::F
    D_trial::D
    inner::MTState{T}
end

function configure_linesearch(spec::Wolfe, evaluate!::E, x::AbstractVector,
                              Fx::AbstractVector; derivative!::G = nothing,
                              value_derivative!::J = nothing) where {E,G,J}
    T = eltype(x)
    T <: AbstractFloat && isconcretetype(T) ||
        throw(ArgumentError("execution type must be concrete and floating"))
    eltype(Fx) === T || throw(ArgumentError("point and objectives must have the same element type"))
    !isempty(x) && !isempty(Fx) || throw(ArgumentError("prototypes must be nonempty"))
    all(isfinite, x) && all(isfinite, Fx) || throw(ArgumentError("prototypes must be finite"))
    derivative! === nothing && value_derivative! === nothing &&
        throw(ArgumentError("Wolfe requires derivative! or value_derivative!"))
    spec.condition === :strong || spec.condition === :standard ||
        throw(ArgumentError("condition must be :strong or :standard"))
    spec.max_iters >= 0 && spec.max_inner_iters >= 0 ||
        throw(ArgumentError("max_iters and max_inner_iters must be nonnegative"))
    spec.verbose in (0, 1) || throw(ArgumentError("verbose must be 0 or 1"))
    c_1, c_2 = T(spec.c_1), T(spec.c_2)
    zero(T) < c_1 < c_2 < one(T) ||
        throw(ArgumentError("require 0 < c_1 < c_2 < 1 after conversion"))
    lo, hi, alpha, xtol = T(spec.minstep), T(spec.maxstep), T(spec.initial_step.alpha), T(spec.xtol)
    all(isfinite, (lo, hi, alpha)) && zero(T) <= lo < hi && lo <= alpha <= hi && alpha > zero(T) ||
        throw(ArgumentError("require finite 0 <= minstep < maxstep and minstep <= alpha <= maxstep, alpha > 0, after conversion"))
    isfinite(xtol) && xtol >= zero(T) ||
        throw(ArgumentError("xtol must be finite and nonnegative after conversion"))
    inner_c_1 = min(T(1.1) * c_1, T(0.75) * c_1 + T(0.25) * c_2)
    inner_c_2 = max(T(0.9) * c_2, T(0.25) * c_1 + T(0.75) * c_2)
    options = WolfeParams(spec.condition === :strong, c_1, c_2, inner_c_1, inner_c_2,
                          InitialStatic(alpha), lo, hi, spec.max_iters,
                          spec.max_inner_iters, xtol, spec.verbose)
    x_trial, F_trial, D_trial = similar(x), similar(Fx), similar(Fx)
    all(b -> eltype(b) === T, (x_trial, F_trial, D_trial)) ||
        throw(ArgumentError("trial buffers must preserve the execution type"))
    axes(x_trial) == axes(x) && axes(F_trial) == axes(Fx) && axes(D_trial) == axes(Fx) ||
        throw(DimensionMismatch("trial buffers must preserve prototype axes"))
    buffers = (x_trial, F_trial, D_trial)
    for buffer in buffers, input in (x, Fx)
        Base.mightalias(buffer, input) && throw(ArgumentError("trial buffers must not alias prototypes"))
    end
    for i in 1:3, j in i+1:3
        Base.mightalias(buffers[i], buffers[j]) &&
            throw(ArgumentError("trial buffers must not alias each other"))
    end
    if value_derivative! === nothing
        applicable(evaluate!, F_trial, x_trial) ||
            throw(ArgumentError("evaluate! must accept the prepared value and point buffers"))
        applicable(derivative!, D_trial, x_trial, x) ||
            throw(ArgumentError("derivative! must accept the prepared derivative, point and direction buffers"))
    else
        applicable(value_derivative!, F_trial, D_trial, x_trial, x) ||
            throw(ArgumentError("value_derivative! must accept the prepared buffers"))
    end
    return PreparedWolfe(options, evaluate!, derivative!, value_derivative!,
                         x_trial, F_trial, D_trial, MTState{T}())
end

function _validate_wolfe_inputs(::Type{T}, search, x, d, Fx, slopes) where {T}
    slopes isa AbstractVector || throw(ArgumentError("slopes must be a vector"))
    inputs = (x, d, Fx, slopes)
    buffers = (search.x_trial, search.F_trial, search.D_trial)
    all(v -> eltype(v) === T, inputs) ||
        throw(ArgumentError("all vectors must have the configured element type $T"))
    !isempty(x) && !isempty(Fx) || throw(ArgumentError("input vectors must be nonempty"))
    axes(x) == axes(d) == axes(search.x_trial) ||
        throw(DimensionMismatch("point, direction and trial-point axes must match"))
    axes(Fx) == axes(slopes) == axes(search.F_trial) ||
        throw(DimensionMismatch("objective, slope and trial-objective axes must match"))
    for buffer in buffers, input in inputs
        Base.mightalias(buffer, input) && throw(ArgumentError("trial buffers must not alias inputs"))
    end
    all(v -> all(isfinite, v), inputs) || throw(ArgumentError("initial inputs must be finite"))
    theta = maximum(slopes)
    theta < zero(T) ||
        throw(ArgumentError("d must be a descent direction: maximum(slopes) must be negative"))
    if search.value_derivative! === nothing
        applicable(search.derivative!, search.D_trial, search.x_trial, d) ||
            throw(ArgumentError("derivative! cannot accept the direction container"))
    else
        applicable(search.value_derivative!, search.F_trial, search.D_trial, search.x_trial, d) ||
            throw(ArgumentError("value_derivative! cannot accept the direction container"))
    end
    return theta
end

_wolfe_initial_step(::Type, options, ::Nothing) = options.initial_step.alpha

function _wolfe_initial_step(::Type{T}, options, alpha0::Real) where {T}
    alpha = T(alpha0)
    isfinite(alpha) && alpha > zero(T) && options.minstep <= alpha <= options.maxstep ||
        throw(ArgumentError("alpha0 must be finite, positive and in [minstep, maxstep] after conversion"))
    return alpha
end

_wolfe_initial_step(::Type, options, alpha0) =
    throw(ArgumentError("alpha0 must be nothing or a real number"))

@inline function _callback_message(message, name)
    message === nothing && return nothing
    message isa AbstractString || throw(ArgumentError("$name must return nothing or an error message"))
    return String(message)
end

# Evaluate every objective and directional derivative at x + alpha d into the
# trial buffers. Returns (reason, message, nfev, ndev); reason is :ok on success.
@inline function _wolfe_evaluate!(search, x, d, alpha, nfev, ndev)
    x_trial, F_trial, D_trial = search.x_trial, search.F_trial, search.D_trial
    @. x_trial = x + alpha * d
    if search.value_derivative! === nothing
        nfev += 1
        message = _callback_message(search.evaluate!(F_trial, x_trial), "evaluate!")
        message === nothing || return :evaluation_failure, message, nfev, ndev
        all(isfinite, F_trial) ||
            return :nonfinite_evaluation, "Nonfinite objective value at the trial point", nfev, ndev
        ndev += 1
        message = _callback_message(search.derivative!(D_trial, x_trial, d), "derivative!")
    else
        nfev += 1
        ndev += 1
        message = _callback_message(search.value_derivative!(F_trial, D_trial, x_trial, d),
                                    "value_derivative!")
    end
    message === nothing || return :evaluation_failure, message, nfev, ndev
    all(isfinite, F_trial) && all(isfinite, D_trial) ||
        return :nonfinite_evaluation, "Nonfinite value or directional derivative at the trial point",
               nfev, ndev
    return :ok, nothing, nfev, ndev
end

# Whether x + a d and x + b d are the same point in floating point, component by
# component, with the expression that `_wolfe_evaluate!` uses for x_trial.
@inline function _same_point(x, d, a::T, b::T) where {T}
    for j in eachindex(x, d)
        x[j] + a * d[j] == x[j] + b * d[j] || return false
    end
    return true
end

# Whether the point at the new inner trial `alpha` is x or the point of an
# endpoint (α_l, α_u) of the inner interval, whose values are known. The return of
# `mt_step!` to α_l itself (no further progress possible) is not a repetition:
# α_l is evaluated again and the inner search stops on it.
@inline function _repeats_point(x, d, alpha::T, inner::MTState{T}) where {T}
    alpha == inner.best && return false
    return _same_point(x, d, alpha, zero(T)) || _same_point(x, d, alpha, inner.best) ||
           _same_point(x, d, alpha, inner.other)
end

# Outer test at the evaluated trial (P (9) and (11)). Sufficient decrease is
# tested for every objective before the curvature; the first violator in
# increasing index order is returned (0 if none), as in LSVecOpt (V9 (a)).
@inline function _wolfe_test(search, Fx, alpha::T, decrease::T, curvature::T) where {T}
    F, D = search.F_trial, search.D_trial
    strong = search.options.strong
    violator = 0
    for i in eachindex(Fx)
        if !(F[i] <= Fx[i] + alpha * decrease)
            violator = i
            break
        end
    end
    sufficient = violator == 0
    if sufficient && strong
        for i in eachindex(D)
            if D[i] > curvature
                violator = i
                break
            end
        end
    end
    largest = maximum(D)
    curvature_ok = strong ? abs(largest) <= curvature : largest >= -curvature
    return violator, sufficient && curvature_ok
end

@inline function _wolfe_finish(search, status, alpha, reason, message, nfev, ndev,
                               iterations, inner)
    if search.options.verbose == 1
        @info "Wolfe finished" reason alpha nfev ndev iterations inner
    end
    return LineSearchResult(status, alpha, reason, message, nfev, ndev, iterations, inner,
                            search.x_trial, search.F_trial, search.D_trial)
end

const _WOLFE_WARNINGS = (
    minimum_step = "The inner search stopped at the minimum step",
    maximum_step = "The step reached the maximum step without satisfying the curvature condition",
    rounding_errors = "Rounding errors prevent progress in the inner search",
    interval_tolerance = "The inner search interval is below the tolerance",
    max_iterations = "Maximum number of outer iterations reached",
    max_inner_iterations = "Maximum number of inner iterations reached",
    indistinguishable_point = "The next trial point repeats an evaluated point",
)

# Same message as BackTracking.
const _WOLFE_SAME_AS_X = "The trial point is indistinguishable from x"

"""
    perform_linesearch!(search::PreparedWolfe, x, d, Fx; slopes, maxstep=Inf, alpha0=nothing)

Run the multiobjective Wolfe search from `x` along `d`. `slopes` holds the
directional derivatives of the objectives at `x` (finite, with negative
maximum `𝒟`). `alpha0` replaces the configured initial step for this call and
must lie in `[minstep, maxstep]` and be positive. The effective maximum step is
the smaller of the configured `maxstep` and the call's `maxstep`; a call bound
below `minstep`, or zero, returns `:step_limit` without evaluation.

Returns `:success` when the condition holds; warnings (`:maximum_step`,
`:minimum_step`, `:rounding_errors`, `:interval_tolerance`, `:max_iterations`,
`:max_inner_iterations`) return the last evaluated step with complete buffers;
failures are `:evaluation_failure`, `:nonfinite_evaluation` and `:step_limit`.
`:indistinguishable_point` ends the search when a trial point repeats, in
floating point, `x` or an endpoint of the inner interval: a warning with the best
step of the inner search and complete buffers, or a failure if that step (or the
first trial) does not change `x`.
`iterations` counts outer iterations and `inner_iterations` the inner iterations.
See [`Wolfe`](@ref) for the conditions and [Termination](@ref) for the reasons.
"""
function perform_linesearch!(search::PreparedWolfe{T}, x::AbstractVector, d::AbstractVector,
                             Fx::AbstractVector; slopes, maxstep=Inf, alpha0=nothing) where {T}
    options = search.options
    theta = _validate_wolfe_inputs(T, search, x, d, Fx, slopes)
    initial = _wolfe_initial_step(T, options, alpha0)
    limit = _step_limit(T, maxstep)
    if limit < options.minstep || iszero(limit)
        return _wolfe_finish(search, :failure, limit, :step_limit,
                             "The consumer step limit is below the minimum or zero", 0, 0, 0, 0)
    end
    alpha_max = min(options.maxstep, limit)
    alpha = min(initial, alpha_max)
    decrease = options.c_1 * theta        # slope of the sufficient-decrease line
    curvature = -options.c_2 * theta      # -σΘ > 0
    criterion = options.strong ? :two_sided : :lower_only
    F_trial, D_trial = search.F_trial, search.D_trial
    nfev = ndev = iterations = inner_total = 0

    # Initial index: the objective with the most negative slope (P §4.3).
    ind = firstindex(slopes)
    for i in eachindex(slopes)
        slopes[i] < slopes[ind] && (ind = i)
    end

    _same_point(x, d, alpha, zero(T)) &&
        return _wolfe_finish(search, :failure, alpha, :indistinguishable_point,
                             _WOLFE_SAME_AS_X, 0, 0, 0, 0)
    reason, message, nfev, ndev = _wolfe_evaluate!(search, x, d, alpha, nfev, ndev)
    reason === :ok ||
        return _wolfe_finish(search, :failure, alpha, reason, message, nfev, ndev, 0, 0)
    violator, converged = _wolfe_test(search, Fx, alpha, decrease, curvature)
    is_bracketed = false
    if violator != 0
        ind, is_bracketed, alpha_max = violator, true, alpha
    end
    inner_status = :evaluate

    while true
        warning = :none
        if converged
            return _wolfe_finish(search, :success, alpha, :success, nothing, nfev, ndev,
                                 iterations, inner_total)
        elseif inner_status === :minimum_step
            warning = :minimum_step
        elseif !is_bracketed && alpha == alpha_max
            warning = :maximum_step
        elseif inner_status === :rounding_errors
            warning = :rounding_errors
        elseif inner_status === :interval_tolerance
            warning = :interval_tolerance
        elseif iterations >= options.max_iters
            warning = :max_iterations
        end
        if warning !== :none
            return _wolfe_finish(search, :warning, alpha, warning, _WOLFE_WARNINGS[warning],
                                 nfev, ndev, iterations, inner_total)
        end

        # Inner Moré–Thuente search on objective `ind` with φ(0) = Fx[ind] and
        # φ'(0) replaced by Θ, on [minstep, alpha_max] (P (12)/(32)).
        iterations += 1
        inner = search.inner
        mt_start!(inner, alpha, Fx[ind], theta, options.inner_c_1, options.inner_c_2,
                  options.xtol, options.minstep, alpha_max, criterion)
        steps = 0
        while true
            if steps >= options.max_inner_iters
                return _wolfe_finish(search, :warning, alpha, :max_inner_iterations,
                                     _WOLFE_WARNINGS.max_inner_iterations, nfev, ndev,
                                     iterations, inner_total)
            end
            steps += 1
            inner_total += 1
            next, inner_status = mt_step!(inner, alpha, F_trial[ind], D_trial[ind])
            inner_status === :evaluate || break
            is_bracketed |= bracketed(inner)
            if _repeats_point(x, d, next, inner)
                # Nothing new to evaluate: end with the best step α_l.
                best = inner.best
                _same_point(x, d, best, zero(T)) &&
                    return _wolfe_finish(search, :failure, best, :indistinguishable_point,
                                         _WOLFE_SAME_AS_X, nfev, ndev, iterations, inner_total)
                if !_same_point(x, d, alpha, best)   # the buffers hold another point
                    reason, message, nfev, ndev = _wolfe_evaluate!(search, x, d, best, nfev, ndev)
                    reason === :ok ||
                        return _wolfe_finish(search, :failure, best, reason, message, nfev, ndev,
                                             iterations, inner_total)
                end
                return _wolfe_finish(search, :warning, best, :indistinguishable_point,
                                     _WOLFE_WARNINGS.indistinguishable_point, nfev, ndev,
                                     iterations, inner_total)
            end
            alpha = next
            reason, message, nfev, ndev = _wolfe_evaluate!(search, x, d, alpha, nfev, ndev)
            reason === :ok ||
                return _wolfe_finish(search, :failure, alpha, reason, message, nfev, ndev,
                                     iterations, inner_total)
            # Without bracketing, one extrapolation step ends the inner search.
            is_bracketed || break
        end
        is_bracketed |= bracketed(inner)

        converged = false
        if inner_status in (:evaluate, :convergence, :maximum_step)
            violator, converged = _wolfe_test(search, Fx, alpha, decrease, curvature)
            if violator != 0
                ind, is_bracketed, alpha_max = violator, true, alpha
            end
        end
    end
end
