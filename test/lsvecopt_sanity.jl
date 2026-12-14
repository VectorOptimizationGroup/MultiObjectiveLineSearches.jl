# F5 sanity check of `Wolfe` against the Fortran references in
# test/data/lsvecopt_reference.toml (LSVecOpt for the strong variant, the bfgsMOP
# copy for the standard one). test/wolfe.jl already compares the 80 cases without
# quadratics with rtol 1e-6; here the strong variant is held to rtol 1e-10 and
# the standard variant is compared only where the bfgsMOP scan order of the
# objectives equals the LSVecOpt one (V9); elsewhere only the conditions.
# P2 and P6 with informed quadratics are out of scope (E5) and not compared.

const _MLS = MultiObjectiveLineSearches

# Cases whose path differs from the Fortran one, by id, with tolerance and reason
# (recorded in the F5 log). Empty: every strong case matches with rtol 1e-10.
const SANITY_PATH_EXCEPTIONS = Dict{String,Tuple{Float64,String}}()

# Standard-variant cases where the bfgsMOP scan order differs from the LSVecOpt
# one at some outer test (V9; list in the F5 log): only the conditions are checked.
const SANITY_STANDARD_OTHER_ORDER = Set("P_padrao-" .* ["P4-a0=0.001", "P5-a0=0.001",
    "P7-a0=0.001", "P7-a0=0.3", "P7-a0=1.5", "P9-a0=0.001", "P9-a0=0.18", "P10-a0=0.001"])

# Outer loop of the Wolfe search on a LineProblem, with the scan order of the
# objectives as a parameter, used only to classify the cases by order (V9).
# `order = :lsvecopt`: increasing indices. `order = :bfgsmop`: after an inner
# search left without convergence (task FG), the working index is tested first
# and swapped with the first index; after inner convergence it is skipped
# (KNOW-004 (d), "Ordem de varredura"). Returns the working index of each outer
# iteration and whether the two orders differ at some outer test.
function scan_path(p::LineProblem{Float64}, rho, sigma, alpha0, alpha_max, strong, order)
    m = length(p.letters)
    phi(a) = (v = [p.scale[k] * wolfe_phi(p.letters[k], a)[1] for k in 1:m],
              g = [p.scale[k] * wolfe_phi(p.letters[k], a)[2] for k in 1:m])
    base = phi(0.0)
    theta = maximum(base.g)
    rho_bar = min(1.1rho, 0.75rho + 0.25sigma)
    sigma_bar = max(0.9sigma, 0.25rho + 0.75sigma)
    function outer_test(alpha, scan)
        trial = phi(alpha)
        violator = 0
        for i in scan
            trial.v[i] <= base.v[i] + alpha * rho * theta || (violator = i; break)
        end
        if violator == 0 && strong
            for i in scan
                trial.g[i] > -sigma * theta && (violator = i; break)
            end
        end
        largest = maximum(trial.g)
        ok = violator == 0 && (strong ? abs(largest) <= -sigma * theta : largest >= sigma * theta)
        return violator, ok
    end
    ind = argmin(base.g)
    alpha = min(alpha0, alpha_max)
    violator, converged = outer_test(alpha, 1:m)
    bracketed = violator != 0
    violator != 0 && ((ind, alpha_max) = (violator, alpha))
    indices = Int[]
    differs = false
    inner_status = :evaluate
    st = _MLS.MTState{Float64}()
    while !converged && inner_status ∉ (:minimum_step, :rounding_errors, :interval_tolerance) &&
          !(!bracketed && alpha == alpha_max) && length(indices) < 100
        push!(indices, ind)
        _MLS.mt_start!(st, alpha, base.v[ind], theta, rho_bar, sigma_bar, 1e-20, 0.0, alpha_max,
                       strong ? :two_sided : :lower_only)
        while true
            next, inner_status = _MLS.mt_step!(st, alpha, phi(alpha).v[ind], phi(alpha).g[ind])
            inner_status === :evaluate || break
            bracketed |= _MLS.bracketed(st)
            alpha = next
            bracketed || break
        end
        bracketed |= _MLS.bracketed(st)
        converged = false
        if inner_status in (:evaluate, :convergence, :maximum_step)
            scan = collect(1:m)
            # bfgsMOP order differs from the increasing one only here.
            differs |= inner_status === :evaluate && ind != 1
            if order === :bfgsmop && inner_status === :evaluate
                scan[1], scan[ind] = ind, 1
            elseif order === :bfgsmop && inner_status === :convergence
                deleteat!(scan, ind)
            end
            violator, converged = outer_test(alpha, scan)
            violator != 0 && ((ind, bracketed, alpha_max) = (violator, true, alpha))
        end
    end
    return (; indices, differs)
end

function run_reference_case(c)
    p = line_problem(Float64, c["funcoes"], c["escala"])
    cb = Counted(line_point(p))
    x, d = [0.0], [1.0]
    Fx, slopes = base_data(cb.point, x, d, length(p.letters))
    spec = Wolfe(condition = c["variante"] == "forte" ? :strong : :standard,
                 c_1 = c["rho"], c_2 = c["sigma"], minstep = c["alpha_min"],
                 maxstep = c["alpha_max"])
    search = configure_linesearch(spec, value_cb(cb), x, Fx; capabilities(cb, :joint)...)
    r = perform_linesearch!(search, x, d, Fx; slopes, alpha0 = c["alpha0"])
    return r, Fx, slopes
end

@testset "F5: sanity against LSVecOpt and bfgsMOP" begin
    cases = [c for c in LSVECOPT_REFERENCE["caso"] if !any(c["quadraticas"])]
    strong = [c for c in cases if c["variante"] == "forte"]
    standard = [c for c in cases if c["variante"] == "padrao"]
    @test length(strong) == 40 && length(standard) == 40
    # Out of scope (E5): P2 and P6 with informed quadratics.
    @test sort(unique(c["problema"] for c in LSVECOPT_REFERENCE["caso"] if any(c["quadraticas"]))) == [2, 6]

    @testset "strong variant × LSVecOpt" begin
        for c in strong
            r, = run_reference_case(c)
            rtol = haskey(SANITY_PATH_EXCEPTIONS, c["id"]) ? SANITY_PATH_EXCEPTIONS[c["id"]][1] : 1e-10
            @test r.reason === INFO_REASON[c["info"]]
            @test isapprox(r.alpha, c["passo"]; rtol)
            @test r.iterations == c["outiter"]
            @test r.inner_iterations == c["totiniter"]
            @test r.nfev == c["nfev_vetor"] && r.ndev == c["ngev_vetor"]
            # The LSVecOpt order is the one of the emulated outer loop.
            path = scan_path(line_problem(Float64, c["funcoes"], c["escala"]), c["rho"], c["sigma"],
                             c["alpha0"], c["alpha_max"], true, :lsvecopt)
            @test path.indices == c["indices"]
        end
    end

    @testset "standard variant × bfgsMOP" begin
        other = Set{String}()
        for c in standard
            p = line_problem(Float64, c["funcoes"], c["escala"])
            args = (c["rho"], c["sigma"], c["alpha0"], c["alpha_max"], false)
            dw = scan_path(p, args..., :bfgsmop)
            # The emulated bfgsMOP order reproduces the recorded working indices.
            @test dw.indices == c["indices"]
            r, Fx, slopes = run_reference_case(c)
            dw.differs && push!(other, c["id"])
            if !dw.differs
                @test r.reason === INFO_REASON[c["info"]]
                @test isapprox(r.alpha, c["passo"]; rtol = 1e-10)
                @test r.iterations == c["outiter"]
                @test r.inner_iterations == c["totiniter"]
                @test r.nfev == c["nfev_vetor"] && r.ndev == c["ngev_vetor"]
            else
                # Different scan order: only the conditions of the returned step.
                @test r.status === :success || r.reason in WOLFE_WARNINGS
                if r.status === :success
                    @test all(check_wolfe_conditions(r, Fx, slopes, c["rho"], c["sigma"], false))
                end
            end
        end
        @test other == SANITY_STANDARD_OTHER_ORDER
    end
end
