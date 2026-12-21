# Seeded generator without the Random stdlib (not a test dependency):
# 64-bit xorshift, uniform in [0, 1) and Box–Muller normals.
mutable struct XorShift
    state::UInt64
end
function uniform!(g::XorShift)
    x = g.state
    x ⊻= x << 13; x ⊻= x >> 7; x ⊻= x << 17
    g.state = x
    return (x >> 11) * 2.0^-53
end
normal!(g::XorShift) = sqrt(-2log(1 - uniform!(g))) * cospi(2uniform!(g))
rand_vec(g, n) = [uniform!(g) for _ in 1:n]
randn_vec(g, n...) = reshape([normal!(g) for _ in 1:prod(n)], n...)

include("wolfe_problems.jl")

const LSVECOPT_REFERENCE = TOML.parsefile(joinpath(@__DIR__, "data", "lsvecopt_reference.toml"))
const INFO_REASON = Dict(0 => :success, 1 => :minimum_step, 2 => :maximum_step,
                         3 => :rounding_errors, 4 => :interval_tolerance, 5 => :max_iterations)
const WOLFE_WARNINGS = (:maximum_step, :minimum_step, :rounding_errors, :interval_tolerance,
                        :max_iterations, :max_inner_iterations)

# Callbacks for problems with F and JF·d computed by `point(y, d)`, counting calls.
mutable struct Counted{P}
    point::P
    values::Int
    derivatives::Int
    joint::Int
end
Counted(point) = Counted(point, 0, 0, 0)
function value_cb(c::Counted)
    return (F, y) -> (c.values += 1; c.point(F, nothing, y, nothing); nothing)
end
function derivative_cb(c::Counted)
    return (D, y, d) -> (c.derivatives += 1; c.point(nothing, D, y, d); nothing)
end
function joint_cb(c::Counted)
    return (F, D, y, d) -> (c.joint += 1; c.point(F, D, y, d); nothing)
end

# Capabilities for the three evaluation paths.
function capabilities(c::Counted, path)
    path === :joint && return (value_derivative! = joint_cb(c),)
    path === :separate && return (derivative! = derivative_cb(c),)
    return (derivative! = derivative_cb(c), value_derivative! = joint_cb(c))
end

# F and directional derivatives for a LineProblem in a vector form.
line_point(p::LineProblem) = (F, D, y, d) -> begin
    for k in eachindex(p.letters)
        v, g = wolfe_phi(p.letters[k], y[1])
        F === nothing || (F[k] = p.scale[k] * v)
        D === nothing || (D[k] = p.scale[k] * g * d[1])
    end
end

# Random problems in ℝⁿ: F_i(y) = a_i/2 ‖y - c_i‖² + b_i sin(w_i·y) + t_i (u·y),
# with t_i chosen so that the slope of F_i at x along d is -s_i < 0.
struct RandomProblem{T}
    a::Vector{T}
    b::Vector{T}
    c::Matrix{T}
    w::Matrix{T}
    t::Vector{T}
    u::Vector{T}
end

function (p::RandomProblem{T})(F, D, y, d) where {T}
    for i in eachindex(p.a)
        r = zero(T); s = zero(T); gd = zero(T)
        for j in eachindex(y)
            r += (y[j] - p.c[j, i])^2
            s += p.w[j, i] * y[j]
        end
        lin = zero(T)
        for j in eachindex(y)
            lin += p.u[j] * y[j]
        end
        F === nothing || (F[i] = p.a[i] / 2 * r + p.b[i] * sin(s) + p.t[i] * lin)
        if D !== nothing
            for j in eachindex(y)
                gd += (p.a[i] * (y[j] - p.c[j, i]) + p.b[i] * cos(s) * p.w[j, i] + p.t[i] * p.u[j]) * d[j]
            end
            D[i] = gd
        end
    end
    return nothing
end

function random_problem(rng, ::Type{T}, m, n, convex) where {T}
    x = randn_vec(rng, n); d = randn_vec(rng, n)
    a = 0.1 .+ 2 .* rand_vec(rng, m)
    b = convex ? zeros(m) : 2 .* rand_vec(rng, m)
    c = randn_vec(rng, n, m); w = 3 .* randn_vec(rng, n, m)
    u = d ./ sum(abs2, d)
    t = zeros(m)
    p0 = RandomProblem{Float64}(a, b, c, w, t, u)
    D0 = zeros(m)
    p0(nothing, D0, x, d)
    t .= -(D0 .+ (0.1 .+ 2 .* rand_vec(rng, m)))   # slope_i = D0_i + t_i (u·d) = -s_i
    p = RandomProblem{T}(T.(a), T.(b), T.(c), T.(w), T.(t), T.(u))
    return p, T.(x), T.(d)
end

function base_data(point, x::AbstractVector{T}, d, m) where {T}
    Fx, slopes = zeros(T, m), zeros(T, m)
    point(Fx, slopes, x, d)
    return Fx, slopes
end

function check_wolfe_conditions(r, Fx, slopes, c_1, c_2, strong)
    T = eltype(Fx)
    theta = maximum(slopes)
    decrease = all(i -> r.F_trial[i] <= Fx[i] + r.alpha * (c_1 * theta), eachindex(Fx))
    largest = maximum(r.D_trial)
    curvature = strong ? abs(largest) <= -c_2 * theta : largest >= c_2 * theta
    return decrease, curvature
end

@testset "Wolfe against LSVecOpt and Table 1 of P" begin
    cases = [c for c in LSVECOPT_REFERENCE["caso"] if !any(c["quadraticas"])]
    @test length(cases) == 80
    table = 0
    for c in cases, path in (:joint, :separate, :both)
        p = line_problem(Float64, c["funcoes"], c["escala"])
        cb = Counted(line_point(p))
        x, d = [0.0], [1.0]
        Fx, slopes = base_data(cb.point, x, d, length(p.letters))
        spec = Wolfe(condition = c["variante"] == "forte" ? :strong : :standard,
                     c_1 = c["rho"], c_2 = c["sigma"], minstep = c["alpha_min"],
                     maxstep = c["alpha_max"])
        search = configure_linesearch(spec, value_cb(cb), x, Fx; capabilities(cb, path)...)
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = c["alpha0"])
        # Step (rtol 1e-6), termination and outer iterations as LSVecOpt; the inner
        # iterations and the vector counts (one per distinct trial step) also agree.
        @test isapprox(r.alpha, c["passo"]; rtol = 1e-6)
        @test r.reason === INFO_REASON[c["info"]] && r.status === :success
        @test r.iterations == c["outiter"]
        @test r.inner_iterations == c["totiniter"]
        @test r.nfev == r.ndev == c["nfev_vetor"] == c["ngev_vetor"]
        @test cb.values + cb.joint == r.nfev && cb.derivatives + cb.joint == r.ndev
        @test path === :separate ? cb.joint == 0 : cb.values == cb.derivatives == 0
        @test isapprox(r.F_trial, c["F_passo"]; rtol = 1e-6, atol = 1e-12)
        if get(c, "tabela1_sc", "") == "C"
            table += 1
            @test r.iterations == c["tabela1_outiter"]
        end
    end
    @test table == 3 * 32
end

@testset "Wolfe inner_upper = :outer (CGMOP inner criterion)" begin
    cases = [c for c in LSVECOPT_REFERENCE["caso"] if !any(c["quadraticas"])]
    changed = 0
    for c in cases
        p = line_problem(Float64, c["funcoes"], c["escala"])
        x, d = [0.0], [1.0]
        results = map((:inner, :outer)) do inner_upper
            cb = Counted(line_point(p))
            Fx, slopes = base_data(cb.point, x, d, length(p.letters))
            strong = c["variante"] == "forte"
            spec = Wolfe(; condition = strong ? :strong : :standard, c_1 = c["rho"],
                         c_2 = c["sigma"], minstep = c["alpha_min"], maxstep = c["alpha_max"],
                         inner_upper)
            search = configure_linesearch(spec, value_cb(cb), x, Fx; capabilities(cb, :joint)...)
            r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = c["alpha0"])
            (r = r, Fx = Fx, slopes = slopes, strong = strong)
        end
        a, b = results
        if !a.strong
            # No upper bound in the standard variant: the option has no effect.
            @test (a.r.alpha, a.r.reason, a.r.nfev, a.r.inner_iterations) ==
                  (b.r.alpha, b.r.reason, b.r.nfev, b.r.inner_iterations)
        else
            @test b.r.status in (:success, :warning)
            b.r.status === :success &&
                @test all(check_wolfe_conditions(b.r, b.Fx, b.slopes, c["rho"], c["sigma"], true))
            changed += (a.r.alpha, a.r.nfev) != (b.r.alpha, b.r.nfev)
        end
    end
    # The looser inner upper bound changes the path in some strong cases.
    @test changed > 0
    @test_throws ArgumentError configure_linesearch(Wolfe(inner_upper = :tight), (F, y) -> nothing,
                                                    [0.0], [0.0]; derivative! = (D, y, d) -> nothing)
end

@testset "Wolfe conditions on random problems ($T)" for T in (Float32, Float64)
    rng = XorShift(0x0000000001352a6e)
    seen = Set{Symbol}()
    for m in (1, 2, 5, 50), convex in (true, false), condition in (:strong, :standard),
        path in (:joint, :separate, :both), trial in 1:3
        p, x, d = random_problem(rng, T, m, 4, convex)
        cb = Counted(p)
        Fx, slopes = base_data(p, x, d, m)
        c_1, c_2 = T(1e-4), T(trial == 3 ? 0.9 : 0.1)
        alpha0 = (T(1e-3), T(1), T(50))[trial]
        search = configure_linesearch(Wolfe(; condition, c_1, c_2, maxstep = 100),
                                      value_cb(cb), x, Fx; capabilities(cb, path)...)
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0)
        push!(seen, r.reason)
        @test r.status in (:success, :warning)
        decrease, curvature = check_wolfe_conditions(r, Fx, slopes, c_1, c_2, condition === :strong)
        if r.status === :success
            @test decrease && curvature
        elseif r.reason === :maximum_step
            # (10): sufficient decrease and every slope below σΘ.
            @test decrease && r.alpha == T(100) && all(<(c_2 * maximum(slopes)), r.D_trial)
        else
            @test T === Float32 && r.reason in (:rounding_errors, :interval_tolerance)
        end
        # Buffers equal an independent evaluation at the returned step.
        y = x .+ r.alpha .* d
        F, D = similar(Fx), similar(Fx)
        p(F, D, y, d)
        @test r.x_trial == y && r.F_trial == F && r.D_trial == D
        @test cb.values + cb.joint == r.nfev && cb.derivatives + cb.joint == r.ndev
        @test r.nfev == r.ndev
        @test r.inner_iterations >= r.iterations
    end
    @test :success in seen
end

@testset "Wolfe with one objective reduces to Moré–Thuente ($T)" for T in (Float32, Float64)
    for letter in ("a", "b", "c", "d", "e", "f", "g", "h", "i"), alpha0 in (1e-3, 1e-1, 10, 1e3)
        p = line_problem(T, [letter], [1])
        cb = Counted(line_point(p))
        x, d = T[0], T[1]
        Fx, slopes = base_data(cb.point, x, d, 1)
        mu, eta = T(1e-3), T(0.1)
        search = configure_linesearch(Wolfe(c_1 = mu, c_2 = eta, maxstep = 1e4), value_cb(cb), x, Fx;
                                      value_derivative! = joint_cb(cb))
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0)
        if r.status === :success
            # MT (1.1) and (1.2) with φ'(0) = Θ.
            @test r.F_trial[1] <= Fx[1] + r.alpha * (mu * slopes[1])
            @test abs(r.D_trial[1]) <= eta * abs(slopes[1])
        else
            @test r.reason in WOLFE_WARNINGS
            @test T === Float32 || letter == "g"   # (g) has no minimizer
        end
    end
end

# Simple problems for the edge cases: F_i(y) = q_i (y[1] - c_i)^2 + l_i y[1].
struct Simple{T}
    q::Vector{T}
    c::Vector{T}
    l::Vector{T}
end
function (p::Simple)(F, D, y, d)
    for i in eachindex(p.q)
        F === nothing || (F[i] = p.q[i] * (y[1] - p.c[i])^2 + p.l[i] * y[1])
        D === nothing || (D[i] = (2p.q[i] * (y[1] - p.c[i]) + p.l[i]) * d[1])
    end
    return nothing
end

function edge_search(::Type{T}, p; spec = Wolfe(), path = :joint) where {T}
    cb = Counted(p)
    x, d = T[0], T[1]
    Fx, slopes = base_data(p, x, d, length(p.q))
    search = configure_linesearch(spec, value_cb(cb), x, Fx; capabilities(cb, path)...)
    return search, cb, x, d, Fx, slopes
end

struct Plateau1D end   # descent until α = 1, then a tiny positive slope
function (::Plateau1D)(F, D, y, d)
    T = eltype(y)
    a = y[1]
    F === nothing || (F[1] = a < 1 ? -a : T(-1) + T(1e-30) * a)
    D === nothing || (D[1] = (a < 1 ? -one(T) : T(1e-7)) * d[1])
    return nothing
end

@testset "Wolfe reasons and edge cases ($T)" for T in (Float32, Float64)
    quad = Simple(T[1, 2], T[1, 0.5], T[0, 0])
    # Success at the first trial, no outer or inner iteration.
    search, cb, x, d, Fx, slopes = edge_search(T, quad)
    r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = T(0.54))
    @test r.status === :success && r.success && r.reason === :success
    @test (r.iterations, r.inner_iterations, r.nfev, r.ndev) == (0, 0, 1, 1)
    @test r.message === nothing && r.D_trial === search.D_trial

    # :maximum_step: linear objectives unbounded below; (10) holds.
    lin = Simple(T[0, 0], T[0, 0], T[-1, -2])
    search, cb, x, d, Fx, slopes = edge_search(T, lin; spec = Wolfe(maxstep = 10))
    r = perform_linesearch!(search, x, d, Fx; slopes)
    @test (r.status, r.reason, r.alpha) == (:warning, :maximum_step, T(10))
    @test r.F_trial == T[-10, -20] && r.D_trial == T[-1, -2]
    r = perform_linesearch!(search, x, d, Fx; slopes, maxstep = 3)
    @test (r.reason, r.alpha) == (:maximum_step, T(3))
    # The call bound equal to the initial step: (10) at once, no iteration.
    r = perform_linesearch!(search, x, d, Fx; slopes, maxstep = 1)
    @test (r.reason, r.alpha, r.iterations, r.nfev) == (:maximum_step, one(T), 0, 1)

    # :minimum_step: acceptable steps lie below minstep.
    q01 = Simple(T[1], T[0.1], T[0])
    search, cb, x, d, Fx, slopes = edge_search(T, q01; spec = Wolfe(minstep = 0.5))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 5)
    @test (r.status, r.reason, r.alpha) == (:warning, :minimum_step, T(0.5))
    F, D = similar(Fx), similar(Fx); q01(F, D, T[0.5], d)
    @test r.F_trial == F && r.D_trial == D

    # :interval_tolerance with a large xtol on (b) of P.
    pb = line_point(line_problem(T, ["b"], [1]))
    cb = Counted(pb); x, d = T[0], T[1]
    Fx, slopes = base_data(pb, x, d, 1)
    search = configure_linesearch(Wolfe(c_1 = 0.1, c_2 = 0.2, xtol = 0.1), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 1e-3)
    @test (r.status, r.reason) == (:warning, :interval_tolerance) && 1.5 < r.alpha < 1.7

    # :rounding_errors: the curvature cannot hold near the kink at α = 1.
    cb = Counted(Plateau1D()); x, d = T[0], T[1]
    Fx, slopes = base_data(cb.point, x, d, 1)
    search = configure_linesearch(Wolfe(c_1 = 1e-10, c_2 = 1e-9, xtol = 0), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 0.5)
    @test (r.status, r.reason) == (:warning, :rounding_errors) && r.alpha >= 1

    # :max_iterations: no outer iteration allowed.
    pa = line_problem(T, ["a", "b"], [1, 1])
    cb = Counted(line_point(pa)); x, d = T[0], T[1]
    Fx, slopes = base_data(cb.point, x, d, 2)
    search = configure_linesearch(Wolfe(max_iters = 0), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 1e-3)
    @test (r.status, r.reason, r.alpha, r.iterations, r.nfev) ==
          (:warning, :max_iterations, T(1e-3), 0, 1)
    search = configure_linesearch(Wolfe(max_iters = 2), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 1e-3)
    @test (r.reason, r.iterations) == (:max_iterations, 2) && r.alpha ≈ T(0.025)

    # :max_inner_iterations: one inner step only, in the selection phase.
    search = configure_linesearch(Wolfe(max_inner_iters = 1), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 3)
    @test (r.status, r.reason, r.iterations, r.inner_iterations) ==
          (:warning, :max_inner_iterations, 1, 1)
    y = x .+ r.alpha .* d; F, D = similar(Fx), similar(Fx); cb.point(F, D, y, d)
    @test r.F_trial == F && r.D_trial == D && r.alpha < 3
    # Without inner iterations every outer iteration stops at once.
    search = configure_linesearch(Wolfe(max_inner_iters = 0), value_cb(cb), x, Fx;
                                  value_derivative! = joint_cb(cb))
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 3)
    @test (r.reason, r.alpha, r.iterations, r.inner_iterations) ==
          (:max_inner_iterations, T(3), 1, 0)

    # :step_limit without evaluation.
    search, cb, x, d, Fx, slopes = edge_search(T, quad; spec = Wolfe(minstep = 0.1))
    for bound in (0, 0.05)
        r = perform_linesearch!(search, x, d, Fx; slopes, maxstep = bound)
        @test (r.status, r.reason, r.nfev, r.ndev) == (:failure, :step_limit, 0, 0)
        @test r.alpha <= bound && (iszero(bound) || r.alpha > 0.99bound)
    end
    search, cb, x, d, Fx, slopes = edge_search(T, quad)
    r = perform_linesearch!(search, x, d, Fx; slopes, maxstep = 0)
    @test r.reason === :step_limit && cb.joint == 0

    # Callback failure and nonfinite output, at the first trial and inside the inner search.
    # A message fails at once; a nonfinite value or slope makes the trial too long and
    # the search recovers with a shorter finite step (G4-2).
    for (where, path) in ((1, :joint), (3, :joint), (1, :separate), (3, :separate))
        for fault in (:message, :nan_value, :inf_derivative)
            calls = Ref(0)
            point = (F, D, y, d) -> begin
                quad(F, D, y, d)
                F === nothing || (calls[] += 1)
                calls[] == where || return nothing
                fault === :message && return "domain error"
                fault === :nan_value && F !== nothing && (F[1] = T(NaN))
                fault === :inf_derivative && D !== nothing && (D[2] = T(Inf))
                return nothing
            end
            cbf = Counted(point)
            vf = (F, y) -> (cbf.values += 1; point(F, nothing, y, nothing))
            df = (D, y, d) -> (cbf.derivatives += 1; point(nothing, D, y, d))
            jf = (F, D, y, d) -> (cbf.joint += 1; point(F, D, y, d))
            x, d = T[0], T[1]
            Fx, slopes = base_data(quad, x, d, 2)
            search = path === :joint ?
                configure_linesearch(Wolfe(), vf, x, Fx; value_derivative! = jf) :
                configure_linesearch(Wolfe(), vf, x, Fx; derivative! = df)
            r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 4)
            @test cbf.values + cbf.joint == r.nfev && cbf.derivatives + cbf.joint == r.ndev
            if fault === :message
                @test (r.status, r.reason) == (:failure, :evaluation_failure)
                @test r.nfev == where && r.success == false && r.message == "domain error"
                path === :separate && @test r.ndev == where - 1
            else
                @test (r.status, r.reason) == (:success, :success)
                @test r.nfev == r.ndev > where
                @test all(isfinite, r.F_trial) && all(isfinite, r.D_trial)
                @test all(check_wolfe_conditions(r, Fx, slopes, 1e-4, 0.1, true))
                where == 1 && @test r.alpha < 4
            end
        end
    end

    # Overflow beyond a step: F_2 = Inf for y > 3 (minimizers at 1 and 0.5); the
    # search halves into the finite region.
    over = (F, D, y, d) -> begin
        quad(F, D, y, d)
        if y[1] > 3
            F === nothing || (F[2] = T(Inf))
            D === nothing || (D[2] = T(Inf))
        end
        return nothing
    end
    for (path, alpha0) in ((:joint, 8), (:separate, 8), (:both, 1e6))
        cb = Counted(over)
        x, d = T[0], T[1]
        Fx, slopes = base_data(quad, x, d, 2)
        search = configure_linesearch(Wolfe(), value_cb(cb), x, Fx; capabilities(cb, path)...)
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0)
        @test (r.status, r.reason) == (:success, :success) && r.alpha <= 3
        @test all(isfinite, r.F_trial) && r.nfev == r.ndev
        @test cb.values + cb.joint == r.nfev && cb.derivatives + cb.joint == r.ndev
        @test all(check_wolfe_conditions(r, Fx, slopes, 1e-4, 0.1, true))
    end

    # The inner search on a finite objective ignores nonfinite values of another one:
    # same trials as with a huge finite value (the CGMOP code runs its inner search on
    # one objective). F_1 violates the decrease at the first trial, so i_k = 1.
    trials = Dict{Symbol,Vector{T}}()
    for kind in (:inf, :huge)
        seen = T[]
        far = (F, D, y, d) -> begin
            F === nothing || push!(seen, y[1])
            quad(F, D, y, d)
            if y[1] > 2
                big = kind === :inf ? T(Inf) : floatmax(T) / 4
                F === nothing || (F[2] = big)
                D === nothing || (D[2] = big)
            end
            return nothing
        end
        cbk = Counted(far)
        x, d = T[0], T[1]
        Fx, slopes = base_data(quad, x, d, 2)
        search = configure_linesearch(Wolfe(), value_cb(cbk), x, Fx; capabilities(cbk, :joint)...)
        r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 6)
        @test r.status === :success && all(isfinite, r.F_trial)
        trials[kind] = seen
    end
    @test trials[:inf] == trials[:huge] && length(trials[:inf]) > 2

    # No finite step: from x = 0 the halving goes on until max_iters; from x = -1 until
    # the point stops changing. Both fail with :nonfinite_evaluation.
    for (x0, iters) in ((T(0), 5), (T(-1), 10_000))
        nan = (F, D, y, d) -> begin
            quad(F, D, y, d)
            y[1] != x0 && (F === nothing || (F[2] = T(NaN)))
            return nothing
        end
        cbn = Counted(nan)
        x, d = T[x0], T[1]
        Fx, slopes = base_data(quad, x, d, 2)
        search = configure_linesearch(Wolfe(max_iters = iters), value_cb(cbn), x, Fx;
                                      capabilities(cbn, :separate)...)
        r = perform_linesearch!(search, x, d, Fx; slopes)
        @test (r.status, r.reason) == (:failure, :nonfinite_evaluation)
        @test r.message isa String && r.nfev == r.ndev
        if iters == 5
            @test r.iterations == 5 && r.nfev == 6
        else
            @test r.iterations < 100 && x[1] + (r.alpha / 2) * d[1] == x[1]
        end
    end

    # Invalid inputs.
    search, cb, x, d, Fx, slopes = edge_search(T, quad)
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes = T[-1, 0])
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes = T[-1, 1])
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes = T[-1, NaN])
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 2e10)
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes, alpha0 = 0)
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes, alpha0 = "1")
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes, maxstep = -1)
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes = (T(-1), T(-1)))
    @test_throws MethodError perform_linesearch!(search, x, d, Fx; slopes, factor = -1)
    @test_throws UndefKeywordError perform_linesearch!(search, x, d, Fx)
    @test_throws DimensionMismatch perform_linesearch!(search, x, d, Fx; slopes = T[-1])
    @test_throws DimensionMismatch perform_linesearch!(search, T[0, 0], T[1, 1], Fx; slopes)
    other = T === Float64 ? Float32 : Float64
    @test_throws ArgumentError perform_linesearch!(search, other[0], other[1], other.(Fx);
                                                   slopes = other.(slopes))
    @test_throws ArgumentError perform_linesearch!(search, x, d, T[NaN, 0]; slopes)
    @test_throws ArgumentError perform_linesearch!(search, search.x_trial, d, Fx; slopes)
    @test_throws ArgumentError perform_linesearch!(search, x, d, search.F_trial; slopes)
    @test_throws ArgumentError perform_linesearch!(search, x, d, Fx; slopes = search.D_trial)
    @test cb.joint == 0
end

@testset "Wolfe configuration ($T)" for T in (Float32, Float64)
    p = Simple(T[1, 2], T[1, 0.5], T[0, 0])
    cb = Counted(p)
    x, Fx = T[0], T[1, 0.5]
    values!, deriv!, joint! = value_cb(cb), derivative_cb(cb), joint_cb(cb)
    s = @inferred configure_linesearch(Wolfe(), values!, x, Fx; derivative! = deriv!)
    @test s.options.c_1 === T(1e-4) && s.options.c_2 === T(0.1) && s.options.strong
    @test s.options.inner_c_1 === min(T(1.1) * T(1e-4), T(0.75) * T(1e-4) + T(0.25) * T(0.1))
    @test s.options.inner_c_2 === max(T(0.9) * T(0.1), T(0.25) * T(1e-4) + T(0.75) * T(0.1))
    @test (s.options.minstep, s.options.maxstep, s.options.xtol) == (zero(T), T(1e10), T(1e-20))
    @test (s.options.max_iters, s.options.max_inner_iters) == (100, 100)
    @test !configure_linesearch(Wolfe(condition = :standard), values!, x, Fx;
                                derivative! = deriv!).options.strong
    @test cb.values + cb.derivatives + cb.joint == 0   # preparation evaluates nothing
    bad(; kw...) = configure_linesearch(Wolfe(; kw...), values!, x, Fx; derivative! = deriv!)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, x, Fx)
    @test_throws ArgumentError bad(condition = :weak)
    @test_throws ArgumentError bad(c_1 = 0.1, c_2 = 0.1)
    @test_throws ArgumentError bad(c_1 = 0)
    @test_throws ArgumentError bad(c_2 = 1)
    @test_throws ArgumentError bad(minstep = -1)
    @test_throws ArgumentError bad(minstep = 2, maxstep = 1)
    @test_throws ArgumentError bad(maxstep = Inf)
    @test_throws ArgumentError bad(initial_step = InitialStatic(alpha = 0))
    @test_throws ArgumentError bad(initial_step = InitialStatic(alpha = 2e10))
    @test_throws ArgumentError bad(xtol = -1)
    @test_throws ArgumentError bad(max_iters = -1)
    @test_throws ArgumentError bad(max_inner_iters = -1)
    @test_throws ArgumentError bad(verbose = 2)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, x, Fx; derivative! = (D, y) -> nothing)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, x, Fx; value_derivative! = (F, D) -> nothing)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, T[NaN], Fx; derivative! = deriv!)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, Int[0], Int[1]; derivative! = deriv!)
    @test_throws ArgumentError configure_linesearch(Wolfe(), values!, x, Float16[1]; derivative! = deriv!)
    if T === Float32
        # Valid in Float64 but c_1 == c_2 after conversion.
        @test_throws ArgumentError bad(c_1 = 0.1, c_2 = 0.1 + 1e-12)
    end
    # Verbose logs the final diagnostic.
    s = configure_linesearch(Wolfe(verbose = 1), values!, x, Fx; value_derivative! = joint!)
    Fx0, slopes = base_data(p, x, T[1], 2)
    @test_logs (:info, "Wolfe finished") perform_linesearch!(s, x, T[1], Fx0; slopes)
end

function wolfe_allocations(search, x, d, Fx, slopes, alpha0)
    perform_linesearch!(search, x, d, Fx; slopes, alpha0)
    return @allocated perform_linesearch!(search, x, d, Fx; slopes, alpha0)
end

@testset "Wolfe inference and allocation ($T)" for T in (Float32, Float64)
    # Without (b), whose tiny slope makes Θ too small for Float32.
    for letters in (["a", "c"], ["a", "c", "d", "e", "f", "g", "h"]), path in (:joint, :separate)
        p = line_problem(T, letters, ones(length(letters)))
        point = line_point(p)
        x, d = T[0], T[1]
        Fx, slopes = base_data(point, x, d, length(letters))
        values! = (F, y) -> (point(F, nothing, y, nothing); nothing)
        deriv! = (D, y, d) -> (point(nothing, D, y, d); nothing)
        joint! = (F, D, y, d) -> (point(F, D, y, d); nothing)
        search = path === :joint ?
            configure_linesearch(Wolfe(), values!, x, Fx; value_derivative! = joint!) :
            configure_linesearch(Wolfe(), values!, x, Fx; derivative! = deriv!)
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = T(3))
        @test r.success && r.iterations >= 1 && r.inner_iterations > r.iterations
        @test wolfe_allocations(search, x, d, Fx, slopes, T(3)) == 0
    end
end

# Points on an integer grid: x = 2^(p-1) with p the precision of T, so x + αd with
# d = 1 is x plus α rounded to an integer, and distinct steps often give the same
# point. Two objectives with minimizers c and 2c along the direction.
function grid_search(::Type{T}, c, alpha0, condition, path) where {T}
    x, d = [T(2)^(precision(T) - 1)], T[1]
    points, record = T[], Ref(true)
    point = (F, D, y, dir) -> begin
        t = y[1] - x[1]
        F === nothing || (record[] && push!(points, t); F[1] = (t - c)^2; F[2] = (t - 2c)^2)
        D === nothing || (D[1] = 2(t - c) * dir[1]; D[2] = 2(t - 2c) * dir[1])
        return nothing
    end
    Fx, slopes = base_data(point, x, d, 2)
    empty!(points)
    cb = Counted(point)
    search = configure_linesearch(Wolfe(; condition), value_cb(cb), x, Fx; capabilities(cb, path)...)
    return search, cb, points, record, x, d, Fx, slopes
end

@testset "Wolfe :indistinguishable_point ($T)" for T in (Float32, Float64)
    for condition in (:strong, :standard), path in (:joint, :separate)
        # First trial: x + α₀d == x, a failure without evaluation, as in BackTracking.
        search, cb, points, record, x, d, Fx, slopes = grid_search(T, T(0.6), T(1.5), condition, path)
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = T(0.3))
        @test (r.status, r.reason, r.alpha) == (:failure, :indistinguishable_point, T(0.3))
        @test r.message == "The trial point is indistinguishable from x"
        @test (r.nfev, r.ndev, r.iterations, r.inner_iterations) == (0, 0, 0, 0) && isempty(points)

        # Inner search: the best step α_l is 0 and the next trial gives x again.
        r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0 = T(1.5))
        @test (r.status, r.reason, r.alpha) == (:failure, :indistinguishable_point, zero(T))
        @test r.message == "The trial point is indistinguishable from x"
        @test points == T[2] && (r.nfev, r.ndev) == (1, 1)

        # Warnings return α_l with complete buffers; every point is evaluated once,
        # and α_l again only when the last evaluated point is another one.
        for (c, alpha0, seen, last) in ((T(3.3), T(1.5), T[2, 8, 3], T(3)),
                                        (T(1.1), T(4), T[4, 1, 3, 1], T(1)))
            search, cb, points, record, x, d, Fx, slopes = grid_search(T, c, alpha0, condition, path)
            r = @inferred perform_linesearch!(search, x, d, Fx; slopes, alpha0)
            @test (r.status, r.reason) == (:warning, :indistinguishable_point)
            @test r.message == "The next trial point repeats an evaluated point"
            @test r.alpha == search.inner.best && points == seen
            @test r.nfev == r.ndev == length(seen)
            y = x .+ r.alpha .* d
            F, D = similar(Fx), similar(Fx); cb.point(F, D, y, d)
            @test r.x_trial == y && y[1] - x[1] == last && r.F_trial == F && r.D_trial == D
            @test r.F_trial[1] <= Fx[1]   # α_l: the lowest value of the inner objective
            record[] = false
            @test wolfe_allocations(search, x, d, Fx, slopes, alpha0) == 0
        end
    end

    # Which points are repetitions: x, α_l and α_u, except a return to α_l itself.
    x, d = [T(2)^(precision(T) - 1)], T[1]
    st = MultiObjectiveLineSearches.MTState{T}()
    st.best, st.other = T(1.8), T(6)
    repeats(a) = MultiObjectiveLineSearches._repeats_point(x, d, T(a), st)
    @test repeats(0.3) && repeats(2.2) && repeats(5.9)
    @test !repeats(1.8) && !repeats(3) && !repeats(0.6)
    x, d = T[0], T[1]   # every step gives a distinct point
    @test !repeats(0.3) && !repeats(2.2) && !repeats(5.9)
end
