# `Wolfe(condition = :tolerance)`: sufficient decrease and the curvature condition
# c_2 𝒟 ≤ max_i φ'_i(α) ≤ ε, with the upper bound ε given at each call (`upper_tol`).
# Uses the problems and helpers of test/wolfe.jl.
#
# Assertions on the returned step are the conditions themselves, evaluated on the
# returned buffers, so they do not depend on the rounding of the platform. Exact
# comparisons are made only between two runs of the same search on the same
# machine, and success is required only in Float64 on problems evaluated with
# +, -, * and / alone.

function tolerance_search(point, x, Fx; path = :joint, kw...)
    cb = Counted(point)
    search = configure_linesearch(Wolfe(; kw...), value_cb(cb), x, Fx; capabilities(cb, path)...)
    return search, cb
end

# Every field of the result, with copies of the borrowed buffers; `isequal`
# compares the numbers bit by bit (and tells 0.0 from -0.0).
tolerance_fields(r) = (r.status, r.reason, r.message, r.alpha, r.nfev, r.ndev, r.iterations,
                       r.inner_iterations, copy(r.F_trial), copy(r.D_trial))

function tolerance_fields(point, x, d, Fx, slopes; alpha0, upper_tol = nothing, kw...)
    search, = tolerance_search(point, x, Fx; kw...)
    return tolerance_fields(perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol))
end

# Sufficient decrease and c_2 𝒟 ≤ max_i φ'_i(α) ≤ upper at the returned step.
function check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper)
    theta = maximum(slopes)
    decrease = all(i -> r.F_trial[i] <= Fx[i] + r.alpha * (c_1 * theta), eachindex(Fx))
    return decrease, c_2 * theta <= maximum(r.D_trial) <= upper
end

# F_i(y) = -y_1/(y_1² + β_i), function (36) of P with one β per objective, evaluated
# with +, -, * and / only.
struct Rational1D{T}
    beta::Vector{T}
end
function (p::Rational1D)(F, D, y, d)
    a = y[1]
    for i in eachindex(p.beta)
        den = a * a + p.beta[i]
        F === nothing || (F[i] = -a / den)
        D === nothing || (D[i] = (a * a - p.beta[i]) / (den * den) * d[1])
    end
    return nothing
end

@testset "Wolfe :tolerance limits: Inf is :standard, -c_2 𝒟 is :strong" begin
    cases = [c for c in LSVECOPT_REFERENCE["caso"] if !any(c["quadraticas"])]
    @test length(cases) == 80
    for c in cases
        point = line_point(line_problem(Float64, c["funcoes"], c["escala"]))
        x, d = [0.0], [1.0]
        Fx, slopes = base_data(point, x, d, length(c["funcoes"]))
        run(; kw...) = tolerance_fields(point, x, d, Fx, slopes; alpha0 = c["alpha0"],
                                        c_1 = c["rho"], c_2 = c["sigma"],
                                        minstep = c["alpha_min"], maxstep = c["alpha_max"], kw...)
        standard = run(condition = :standard)
        strong_bound = -c["sigma"] * maximum(slopes)
        for inner_upper in (:inner, :outer)
            @test isequal(run(; condition = :tolerance, inner_upper), standard)
            @test isequal(run(; condition = :tolerance, inner_upper, upper_tol = Inf), standard)
            @test isequal(run(; condition = :tolerance, inner_upper, upper_tol = strong_bound),
                          run(; condition = :strong, inner_upper))
        end
    end
end

@testset "Wolfe :tolerance limits on random problems ($T)" for T in (Float32, Float64)
    rng = XorShift(0x0000000001352a6e)
    for m in (1, 2, 5, 50), convex in (true, false), path in (:joint, :separate, :both), trial in 1:3
        p, x, d = random_problem(rng, T, m, 4, convex)
        Fx, slopes = base_data(p, x, d, m)
        c_1, c_2 = T(1e-4), T(trial == 3 ? 0.9 : 0.1)
        alpha0 = (T(1e-3), T(1), T(50))[trial]
        run(; kw...) = tolerance_fields(p, x, d, Fx, slopes; alpha0, c_1, c_2, maxstep = 100,
                                        path, kw...)
        standard = run(condition = :standard)
        strong_bound = -c_2 * maximum(slopes)
        for inner_upper in (:inner, :outer)
            @test isequal(run(; condition = :tolerance, inner_upper), standard)
            @test isequal(run(; condition = :tolerance, inner_upper, upper_tol = T(Inf)), standard)
            @test isequal(run(; condition = :tolerance, inner_upper, upper_tol = strong_bound),
                          run(; condition = :strong, inner_upper))
        end
    end
end

@testset "Wolfe :tolerance on a scalar quadratic ($T)" for T in (Float32, Float64)
    # φ(α) = (α - 1)²/2 with 𝒟 = -1, c_1 = 1e-4 and c_2 = 0.1: φ'(α) = α - 1, and
    # the acceptable steps are [0.9, min(1 + ε, 2 - 2c_1)].
    quad = Simple(T[0.5], T[1], T[0])
    x, d = T[0], T[1]
    Fx, slopes = base_data(quad, x, d, 1)
    c_1, c_2 = T(1e-4), T(0.1)
    @test slopes == T[-1]
    for inner_upper in (:inner, :outer), alpha0 in (T(1.5), T(0.5)),
        upper_tol in (T(0.6), T(0.25), T(0.1), zero(T))
        search, cb = tolerance_search(quad, x, Fx; condition = :tolerance, inner_upper)
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol)
        @test r.alpha isa T && eltype(r.F_trial) === T && eltype(r.D_trial) === T
        @test r.status in (:success, :warning)
        T === Float64 && @test r.status === :success
        if r.status === :success
            @test all(check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper_tol))
            # x_trial = α and φ'(α) = α - 1 are exact here.
            @test r.x_trial[1] == r.alpha && r.D_trial[1] == r.alpha - 1
            @test -c_2 <= r.alpha - 1 <= upper_tol && r.alpha < 2
        end
        @test cb.joint == r.nfev == r.ndev
        if alpha0 == T(1.5) && upper_tol == T(0.6)
            # φ'(1.5) = 0.5 ≤ ε: the first trial is accepted, as by the standard condition.
            @test (r.status, r.alpha, r.nfev, r.iterations) == (:success, T(1.5), 1, 0)
        else
            # The first trial has φ' = 0.5 > ε or φ' = -0.5 < c_2 𝒟.
            @test r.nfev > 1 && r.iterations >= 1
        end
        if upper_tol == T(0.1)
            # ε = -c_2 𝒟: the strong condition, with the same path.
            @test isequal(tolerance_fields(r),
                          tolerance_fields(quad, x, d, Fx, slopes; alpha0, condition = :strong,
                                           inner_upper))
        end
    end
end

@testset "Wolfe :tolerance with two objectives ($T)" for T in (Float32, Float64)
    # φ_1(α) = (α - 1)²/2 and φ_2(α) = (α - 1/2)², both with slope -1 at 0:
    # max_i φ'_i(α) = 2α - 1 for α > 0, and the acceptable steps are
    # [0.45, min((1 + ε)/2, 1 - c_1)]. From α_0 = 3 both objectives violate the
    # sufficient decrease, and near the minimizer of φ_1 the slope of φ_2 is 1.
    quad = Simple(T[0.5, 1], T[1, 0.5], T[0, 0])
    x, d = T[0], T[1]
    Fx, slopes = base_data(quad, x, d, 2)
    c_1, c_2 = T(1e-4), T(0.1)
    @test slopes == T[-1, -1]
    for inner_upper in (:inner, :outer), alpha0 in (T(0.2), T(0.9), T(3)),
        upper_tol in (zero(T), T(0.05), T(0.3), one(T), T(Inf))
        search, cb = tolerance_search(quad, x, Fx; condition = :tolerance, inner_upper)
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol)
        @test r.status in (:success, :warning)
        T === Float64 && @test r.status === :success
        if r.status === :success
            @test all(check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper_tol))
            slack = 8 * eps(T)
            @test T(0.45) - slack <= r.alpha <= min((1 + upper_tol) / 2, one(T)) + slack
        end
        @test cb.joint == r.nfev == r.ndev
        if alpha0 == T(0.9) && upper_tol >= one(T)
            # max_i φ'_i(0.9) = 0.8 ≤ ε: accepted at once.
            @test (r.status, r.alpha, r.nfev) == (:success, T(0.9), 1)
        else
            @test r.nfev > 1 && r.iterations >= 1
        end
    end
end

@testset "Wolfe :tolerance with a decreasing bound from the caller ($T)" for T in (Float32, Float64)
    # A caller that rejects an accepted step with max_i φ'_i > 0 and searches again
    # from the same point with half of that value as the bound, starting at the
    # rejected step.
    c_1, c_2 = T(1e-4), T(0.1)
    repeats = 0
    for (beta, first_step) in ((T[0.16, 1], T(0.7)), (T[1, 0.16], T(0.7)), (T[0.5, 4, 0.02], T(0.4)))
        p = Rational1D(beta)
        x, d = T[0], T[1]
        Fx, slopes = base_data(p, x, d, length(beta))
        search, cb = tolerance_search(p, x, Fx; condition = :tolerance)
        # With ε = Inf the first trial is accepted with a positive derivative.
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = first_step)
        @test (r.status, r.alpha, r.nfev) == (:success, first_step, 1)
        @test maximum(r.D_trial) > 0
        for _ in 1:5
            (r.status === :success && maximum(r.D_trial) > 0) || break
            repeats += 1
            previous, upper_tol = r.alpha, maximum(r.D_trial) / 2
            # The previous step violates the new bound.
            @test !check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper_tol)[2]
            r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = previous, upper_tol)
            @test r.status in (:success, :warning)
            T === Float64 && @test r.status === :success
            @test r.nfev >= 2 && r.iterations >= 1
            if r.status === :success
                @test all(check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper_tol))
                @test r.alpha < previous
            end
        end
    end
    @test repeats >= 3   # at least the first repetition of each problem
end

@testset "Wolfe :tolerance conditions on random problems ($T)" for T in (Float32, Float64)
    rng = XorShift(0x0000000001352a6e)
    seen = Set{Symbol}()
    for m in (1, 2, 5, 50), convex in (true, false), trial in 1:3
        p, x, d = random_problem(rng, T, m, 4, convex)
        Fx, slopes = base_data(p, x, d, m)
        c_1, c_2 = T(1e-4), T(trial == 3 ? 0.9 : 0.1)
        alpha0 = (T(1e-3), T(1), T(50))[trial]
        for inner_upper in (:inner, :outer), tol in (0, 1e-12, 1e-6, 1e-2, 1, 1e99, Inf)
            search, cb = tolerance_search(p, x, Fx; condition = :tolerance, c_1, c_2,
                                          maxstep = 100, inner_upper)
            r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol = tol)
            push!(seen, r.status)
            upper = T(tol)   # 1e99 is Inf in Float32
            # The limits bound the work of every search.
            @test r.iterations <= 100 && r.inner_iterations <= 100 * r.iterations
            @test r.nfev == r.ndev <= r.inner_iterations + 1
            @test cb.joint == r.nfev
            if r.status === :success
                @test all(check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper))
            elseif r.status === :warning
                @test r.reason in (WOLFE_WARNINGS..., :indistinguishable_point)
                @test r.message isa String
                if r.reason === :maximum_step
                    # (10): sufficient decrease and every slope below c_2 𝒟.
                    @test check_tolerance_conditions(r, Fx, slopes, c_1, c_2, upper)[1]
                    @test r.alpha == T(100) && all(<(c_2 * maximum(slopes)), r.D_trial)
                end
            else
                # No step that changes x: the only failure with finite callbacks.
                @test r.reason === :indistinguishable_point
            end
            if r.status !== :failure
                # Complete, finite buffers, equal to an independent evaluation at the step.
                @test all(isfinite, r.F_trial) && all(isfinite, r.D_trial)
                y = x .+ r.alpha .* d
                F, D = similar(Fx), similar(Fx)
                p(F, D, y, d)
                @test r.x_trial == y && r.F_trial == F && r.D_trial == D
            end
        end
    end
    @test :success in seen
end

@testset "Wolfe :tolerance on the problems of P ($inner_upper)" for inner_upper in (:inner, :outer)
    cases = [c for c in LSVECOPT_REFERENCE["caso"] if !any(c["quadraticas"]) && c["variante"] == "forte"]
    @test length(cases) == 40
    successes = 0
    for c in cases, tol in (0.0, 1e-2, 1.0, 1e99)
        point = line_point(line_problem(Float64, c["funcoes"], c["escala"]))
        x, d = [0.0], [1.0]
        Fx, slopes = base_data(point, x, d, length(c["funcoes"]))
        search, cb = tolerance_search(point, x, Fx; condition = :tolerance, c_1 = c["rho"],
                                      c_2 = c["sigma"], minstep = c["alpha_min"],
                                      maxstep = c["alpha_max"], inner_upper)
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = c["alpha0"], upper_tol = tol)
        @test cb.joint == r.nfev == r.ndev
        if r.status === :success
            successes += 1
            @test all(check_tolerance_conditions(r, Fx, slopes, c["rho"], c["sigma"], tol))
        elseif r.status === :warning
            @test r.reason in (WOLFE_WARNINGS..., :indistinguishable_point)
            @test all(isfinite, r.F_trial) && all(isfinite, r.D_trial)
        else
            @test r.reason === :indistinguishable_point
        end
    end
    @test successes > 0
end

@testset "Wolfe :tolerance inputs ($T)" for T in (Float32, Float64)
    quad = Simple(T[0.5, 1], T[1, 0.5], T[0, 0])
    x, d = T[0], T[1]
    Fx, slopes = base_data(quad, x, d, 2)
    search, cb = tolerance_search(quad, x, Fx; condition = :tolerance)
    @test search.options.tolerance && !search.options.strong
    run(; kw...) = perform_linesearch!(search, x, d, Fx; slopes, kw...)

    # Invalid bounds, before any evaluation.
    for bad in (-1, -1e-3, T(-0.5), -Inf, NaN, T(NaN), -floatmin(Float64), "1", :none, 1 + 0im)
        @test_throws ArgumentError run(upper_tol = bad)
    end
    @test cb.joint == 0

    # The bound is converted to the element type: integers, other float types,
    # rationals. Zero and Inf are accepted; `nothing` is Inf.
    reference = tolerance_fields(run(upper_tol = T(0.25)))
    for same in (0.25, 0.25f0, 1 // 4, big"0.25")
        @test isequal(tolerance_fields(run(upper_tol = same)), reference)
    end
    unbounded = tolerance_fields(run())
    for same in (nothing, Inf, Inf32, 1e99)
        @test isequal(tolerance_fields(run(upper_tol = same)), unbounded)
    end
    @test isequal(tolerance_fields(run(upper_tol = 1)), tolerance_fields(run(upper_tol = one(T))))
    @test isequal(tolerance_fields(run(upper_tol = 0)), tolerance_fields(run(upper_tol = zero(T))))
    @test isequal(tolerance_fields(run(upper_tol = false)), tolerance_fields(run(upper_tol = -0.0)))
    if T === Float32
        # Positive in Float64 and zero after conversion.
        @test isequal(tolerance_fields(run(upper_tol = 1e-60)), tolerance_fields(run(upper_tol = 0)))
    end

    # `upper_tol` belongs to `condition = :tolerance` only.
    for condition in (:strong, :standard), inner_upper in (:inner, :outer)
        other, cbo = tolerance_search(quad, x, Fx; condition, inner_upper)
        @test !other.options.tolerance
        for value in (0, 0.5, Inf, T(Inf), -1, NaN, "1")
            @test_throws ArgumentError perform_linesearch!(other, x, d, Fx; slopes, upper_tol = value)
        end
        @test cbo.joint == 0
        r = perform_linesearch!(other, x, d, Fx; slopes, upper_tol = nothing)
        @test isequal(tolerance_fields(r), tolerance_fields(perform_linesearch!(other, x, d, Fx; slopes)))
    end
    @test_throws ArgumentError tolerance_search(quad, x, Fx; condition = :restricted)
end

@testset "Wolfe :tolerance inner upper bound ($T)" for T in (Float32, Float64)
    quad = Simple(T[0.5], T[1], T[0])
    x, Fx = T[0], T[0.5]
    inner_bound = MultiObjectiveLineSearches._wolfe_inner_upper
    inside = tolerance_search(quad, x, Fx; condition = :tolerance)[1].options
    outside = tolerance_search(quad, x, Fx; condition = :tolerance, inner_upper = :outer)[1].options
    @test !inside.outer_upper && outside.outer_upper
    for theta in (T(-1), T(-3), T(-1e-7), T(-12345.678))
        curvature = -inside.c_2 * theta
        # ε = -c_2 𝒟 gives -c̄_2 𝒟 exactly, the inner bound of the strong condition.
        @test inner_bound(inside, theta, curvature, curvature) === -inside.inner_c_2 * theta
        @test inner_bound(inside, theta, curvature, T(Inf)) === T(Inf)
        @test inner_bound(inside, theta, curvature, zero(T)) === zero(T)
        for upper in (T(1e-12), T(0.3), T(7), floatmax(T))
            inner = inner_bound(inside, theta, curvature, upper)
            @test zero(T) < inner <= upper
            upper < floatmax(T) && @test inner ≈ inside.inner_c_2 / inside.c_2 * upper
            @test inner_bound(outside, theta, curvature, upper) === upper
        end
    end
    # Never above the bound nor NaN when the quotient overflows or is 0/0.
    tiny = nextfloat(zero(T))
    @test inner_bound(inside, -tiny, zero(T), T(0.3)) === T(0.3)
    @test inner_bound(inside, -tiny, zero(T), zero(T)) === zero(T)
    @test inner_bound(inside, T(-1), tiny, floatmax(T)) === floatmax(T)

    # A slope at the bottom of the type, where c_2 𝒟 underflows: the search still
    # ends with one of its reasons.
    flat = Simple(T[0], T[0], T[-tiny])
    x, d = T[0], T[1]
    Fx, slopes = base_data(flat, x, d, 1)
    @test slopes == T[-tiny]
    for inner_upper in (:inner, :outer), upper_tol in (zero(T), T(0.3), T(Inf))
        search, = tolerance_search(flat, x, Fx; condition = :tolerance, inner_upper, maxstep = 10)
        r = perform_linesearch!(search, x, d, Fx; slopes, upper_tol)
        @test r.status in (:success, :warning, :failure)
    end
end

function tolerance_allocations(search, x, d, Fx, slopes, alpha0, upper_tol)
    perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol)
    return @allocated perform_linesearch!(search, x, d, Fx; slopes, alpha0, upper_tol)
end

@testset "Wolfe :tolerance inference and allocation ($T)" for T in (Float32, Float64)
    # Without (b), whose tiny slope makes Θ too small for Float32.
    for letters in (["a", "c"], ["a", "c", "d", "e", "f", "g", "h"]), path in (:joint, :separate),
        inner_upper in (:inner, :outer)
        p = line_problem(T, letters, ones(length(letters)))
        point = line_point(p)
        x, d = T[0], T[1]
        Fx, slopes = base_data(point, x, d, length(letters))
        values! = (F, y) -> (point(F, nothing, y, nothing); nothing)
        deriv! = (D, y, d) -> (point(nothing, D, y, d); nothing)
        joint! = (F, D, y, d) -> (point(F, D, y, d); nothing)
        spec = Wolfe(; condition = :tolerance, inner_upper)
        search = path === :joint ?
            configure_linesearch(spec, values!, x, Fx; value_derivative! = joint!) :
            configure_linesearch(spec, values!, x, Fx; derivative! = deriv!)
        # The bound in the element type, in another float type, as an integer and omitted.
        for upper_tol in (T(0.05), 0.05, 0.05f0, 1, 0, Inf, nothing)
            r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = T(3), upper_tol)
            @test r.alpha isa T && eltype(r.D_trial) === T
            @test tolerance_allocations(search, x, d, Fx, slopes, T(3), upper_tol) == 0
        end
    end
end
