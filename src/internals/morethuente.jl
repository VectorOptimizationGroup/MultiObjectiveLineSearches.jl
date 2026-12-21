# Internal Moré–Thuente line search for a scalar function φ on [stpmin, stpmax].
#
# Reimplementation of J. J. Moré and D. J. Thuente, "Line search algorithms with
# guaranteed sufficient decrease", ACM Trans. Math. Softw. 20(3):286–307, 1994:
# search algorithm and updating rules (§2), switch from ψ to φ (§3), trial value
# selection, cases 1–4 (§4), extrapolation (2.2) with δ ∈ [1.1, 4], (2.5) and
# bisection with factor 0.66. Behavior not fixed by the paper follows the
# MINPACK-2 routines `dcsrch`/`dcstep` (consulted for behavior only; see
# FEAT-003 F3 in the package research memory): first extrapolation range
# [0, 5α₀], initial interval widths, ψ only while a lower but not sufficiently
# low value is found, case 3 and 4 choices before bracketing, and the order of
# the termination tests.
#
# Reverse communication without allocation: the caller evaluates φ and φ' at the
# step returned by `mt_step!` while the status is `:evaluate`.

const _MT_STATUSES = (:evaluate, :convergence, :minimum_step, :maximum_step,
                      :rounding_errors, :interval_tolerance)

"""
    MTState{T}()

Mutable state of the internal Moré–Thuente search. Create once, reuse across
searches: `mt_start!` resets every field. `best`/`other` are the
interval endpoints α_l and α_u with their values and slopes; `lo`/`hi` bound
the next trial.
"""
mutable struct MTState{T<:AbstractFloat}
    best::T
    fbest::T
    gbest::T
    other::T
    fother::T
    gother::T
    lo::T
    hi::T
    width::T
    width_old::T
    f0::T
    g0::T
    slope_test::T   # ftol * g0: slope of the sufficient-decrease line
    gtol::T
    xtol::T
    stpmin::T
    stpmax::T
    upper::T        # upper bound of φ' in the :bounded criterion
    bracketed::Bool
    use_phi::Bool   # false while ψ may still drive the trial selection
    lower_only::Bool
    bounded::Bool
end

function MTState{T}() where {T<:AbstractFloat}
    z = zero(T)
    return MTState{T}(z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z, z,
                      false, false, false, false)
end

"""
    bracketed(st::MTState) -> Bool

Whether the current interval has finite endpoints (an acceptable step is
bracketed).
"""
bracketed(st::MTState) = st.bracketed

"""
    mt_start!(st, stp, f0, g0, ftol, gtol, xtol, stpmin, stpmax, criterion,
              upper=zero(T)) -> stp

Reset `st` for a search from φ(0) = `f0`, φ'(0) = `g0 < 0` with first trial
`stp ∈ [stpmin, stpmax]`, and return `stp` (to be evaluated). Sufficient
decrease is φ(α) ≤ f0 + ftol·α·g0. `criterion` is `:two_sided`
(|φ'(α)| ≤ gtol·|g0|, MT (1.2)), `:lower_only` (φ'(α) ≥ gtol·g0) or `:bounded`
(gtol·g0 ≤ φ'(α) ≤ `upper`, with `upper ≥ 0`: the modified `dcsrch` of the
CGMOP code, `morethuente.f`, lines 250–251); `upper` is used only by `:bounded`.
"""
function mt_start!(st::MTState{T}, stp::T, f0::T, g0::T, ftol::T, gtol::T, xtol::T,
                   stpmin::T, stpmax::T, criterion::Symbol,
                   upper::T=zero(T)) where {T<:AbstractFloat}
    criterion === :two_sided || criterion === :lower_only || criterion === :bounded ||
        throw(ArgumentError("criterion must be :two_sided, :lower_only or :bounded"))
    g0 < zero(T) || throw(ArgumentError("the initial slope must be negative"))
    ftol >= zero(T) && gtol >= zero(T) && xtol >= zero(T) ||
        throw(ArgumentError("ftol, gtol and xtol must be nonnegative"))
    criterion === :bounded && !(upper >= zero(T)) &&
        throw(ArgumentError("the upper bound of :bounded must be nonnegative"))
    zero(T) <= stpmin <= stp <= stpmax ||
        throw(ArgumentError("require 0 <= stpmin <= stp <= stpmax"))
    st.best = st.other = zero(T)
    st.fbest = st.fother = f0
    st.gbest = st.gother = g0
    st.f0, st.g0 = f0, g0
    st.slope_test = ftol * g0
    st.gtol, st.xtol = gtol, xtol
    st.stpmin, st.stpmax = stpmin, stpmax
    # Before any trial the extrapolation range is [0, stp + 4 stp] (MP2).
    st.lo = zero(T)
    st.hi = stp + T(4) * stp
    st.width = stpmax - stpmin
    st.width_old = T(2) * st.width
    st.bracketed = false
    st.use_phi = false
    st.lower_only = criterion === :lower_only
    st.bounded = criterion === :bounded
    st.upper = upper
    return stp
end

@inline function _mt_converged(st::MTState{T}, f::T, g::T, ftest::T) where {T}
    f <= ftest || return false
    st.bounded && return g >= st.gtol * st.g0 && g <= st.upper
    return st.lower_only ? g >= st.gtol * st.g0 : abs(g) <= -st.gtol * st.g0
end

"""
    mt_step!(st, stp, f, g) -> (stp_next, status)

Process φ(`stp`) = `f`, φ'(`stp`) = `g`. With `status === :evaluate`, evaluate
at `stp_next`; otherwise the search ended at `stp_next == stp` with status
`:convergence`, `:minimum_step`, `:maximum_step`, `:rounding_errors` or
`:interval_tolerance`.
"""
function mt_step!(st::MTState{T}, stp::T, f::T, g::T) where {T<:AbstractFloat}
    ftest = st.f0 + stp * st.slope_test
    # §3: once ψ(α) ≤ 0 and φ'(α) ≥ 0, select trials with φ from then on.
    if !st.use_phi && f <= ftest && g >= zero(T)
        st.use_phi = true
    end

    if _mt_converged(st, f, g, ftest)
        return stp, :convergence
    elseif stp == st.stpmin && (f > ftest || g >= st.slope_test)
        return stp, :minimum_step
    elseif stp == st.stpmax && f <= ftest && g <= st.slope_test
        return stp, :maximum_step
    elseif st.bracketed && st.hi - st.lo <= st.xtol * st.hi
        return stp, :interval_tolerance
    elseif st.bracketed && (stp <= st.lo || stp >= st.hi)
        return stp, :rounding_errors
    end

    # ψ(α) = φ(α) - ftol·g0·α drives the selection only while a lower value
    # than at the best point is found without sufficient decrease (MP2).
    shift = !st.use_phi && f <= st.fbest && f > ftest ? st.slope_test : zero(T)
    choice = _mt_step_choice(st.best, st.fbest - st.best * shift, st.gbest - shift,
                             st.other, st.fother - st.other * shift, st.gother - shift,
                             stp, f - stp * shift, g - shift, st.bracketed, st.lo, st.hi)
    st.best, st.other = choice.best, choice.other
    st.fbest = choice.fbest + choice.best * shift
    st.gbest = choice.gbest + shift
    st.fother = choice.fother + choice.other * shift
    st.gother = choice.gother + shift
    st.bracketed = choice.bracketed
    next = choice.step

    if st.bracketed
        # Bisect when two trials did not shrink the interval by the factor 0.66.
        gap = abs(st.other - st.best)
        if gap >= T(0.66) * st.width_old
            next = st.best + (st.other - st.best) / T(2)
        end
        st.width_old = st.width
        st.width = gap
        st.lo, st.hi = minmax(st.best, st.other)
    else
        # Extrapolation range (2.2): next trial in stp + [1.1, 4]·(stp - α_l).
        st.lo = next + T(1.1) * (next - st.best)
        st.hi = next + T(4) * (next - st.best)
    end
    next = min(max(next, st.stpmin), st.stpmax)
    # No further progress is possible: return to the best point.
    if st.bracketed && (next <= st.lo || next >= st.hi || st.hi - st.lo <= st.xtol * st.hi)
        next = st.best
    end
    return next, :evaluate
end

# Minimizer of the cubic interpolating (a, fa, ga) and (b, fb, gb), written as
# a + r (b - a). Returns (r, γ); γ = 0 flags a cubic without a proper
# minimizer (the discriminant is clipped at zero).
@inline function _cubic_ratio(a::T, fa::T, ga::T, b::T, fb::T, gb::T) where {T}
    theta = T(3) * (fa - fb) / (b - a) + ga + gb
    scale = max(abs(theta), abs(ga), abs(gb))
    disc = (theta / scale)^2 - (ga / scale) * (gb / scale)
    gamma = scale * sqrt(max(zero(T), disc))
    b < a && (gamma = -gamma)
    return ((gamma - ga) + theta) / (((gamma - ga) + gamma) + gb), gamma
end

# Zero of the secant of φ' through (a, ga) and (b, gb), from a.
@inline _secant_step(a::T, ga::T, b::T, gb::T) where {T} = a + (ga / (ga - gb)) * (b - a)

"""
    _mt_step_choice(best, fbest, gbest, other, fother, gother, stp, f, g,
                    bracketed, lo, hi)

Trial value selection of MT 1994 §4 and modified updating algorithm (§3,
cases a–c) for the endpoints α_l = `best`, α_u = `other` and trial α_t = `stp`.
`lo`/`hi` bound the result before bracketing. Pure; returns a named tuple with
the updated endpoints, `bracketed` and the new trial `step`.
"""
function _mt_step_choice(best::T, fbest::T, gbest::T, other::T, fother::T, gother::T,
                         stp::T, f::T, g::T, bracketed::Bool, lo::T, hi::T) where {T}
    opposite = g * sign(gbest) < zero(T)   # φ' changes sign between α_l and α_t
    if f > fbest
        # Case 1: higher value; average cubic and quadratic unless the cubic is closer.
        r, _ = _cubic_ratio(best, fbest, gbest, stp, f, g)
        cubic = best + r * (stp - best)
        h = stp - best
        quad = best + (gbest / ((fbest - f) / h + gbest)) / T(2) * h
        step = abs(cubic - best) < abs(quad - best) ? cubic : cubic + (quad - cubic) / T(2)
        bracketed = true
    elseif opposite
        # Case 2: slopes of opposite sign; take the step farther from α_t.
        r, _ = _cubic_ratio(stp, f, g, best, fbest, gbest)
        cubic = stp + r * (best - stp)
        secant = _secant_step(stp, g, best, gbest)
        step = abs(cubic - stp) >= abs(secant - stp) ? cubic : secant
        bracketed = true
    elseif abs(g) < abs(gbest)
        # Case 3: same sign, decreasing slope magnitude.
        r, gamma = _cubic_ratio(stp, f, g, best, fbest, gbest)
        cubic = r < zero(T) && !iszero(gamma) ? stp + r * (best - stp) :
                (stp > best ? hi : lo)
        secant = _secant_step(stp, g, best, gbest)
        if bracketed
            step = abs(cubic - stp) < abs(secant - stp) ? cubic : secant
            limit = stp + T(0.66) * (other - stp)
            step = stp > best ? min(limit, step) : max(limit, step)
        else
            step = abs(cubic - stp) > abs(secant - stp) ? cubic : secant
            step = max(lo, min(hi, step))
        end
    elseif bracketed
        # Case 4: cubic through α_t and α_u.
        r, _ = _cubic_ratio(stp, f, g, other, fother, gother)
        step = stp + r * (other - stp)
    else
        step = stp > best ? hi : lo
    end

    # Modified updating algorithm (§3): cases a, c and b.
    if f > fbest
        other, fother, gother = stp, f, g
    else
        if opposite
            other, fother, gother = best, fbest, gbest
        end
        best, fbest, gbest = stp, f, g
    end
    return (best=best, fbest=fbest, gbest=gbest, other=other, fother=fother,
            gother=gother, bracketed=bracketed, step=step)
end
