@testset "Result and independence" begin
    result = LineSearchResult(:success, 0.5f0, :success, nothing, 2, 0, 1, 0,
                              Float32[0.5], Float32[-0.5], nothing)
    @test result.alpha === 0.5f0
    @test result.success && result.status === :success
    @test result.nfev == 2 && result.iterations == 1 && result.inner_iterations == 0
    @test result.D_trial === nothing
    warning = LineSearchResult(:warning, 1.0, :maximum_step, SubString("at bound"), 3, 3, 2, 7,
                               [1.0], [0.0, 1.0], [-1.0, 0.5])
    @test !warning.success && warning.status === :warning
    @test warning.message === "at bound" && warning.inner_iterations == 7
    @test warning.D_trial == [-1.0, 0.5]
    failure = LineSearchResult(:failure, 0.0, :step_limit, nothing, 0, 0, 0, 0,
                               [1.0], [0.0], nothing)
    @test !failure.success && failure.status === :failure
    @test_throws ArgumentError LineSearchResult(:ok, 0.0, :success, nothing, 0, 0, 0, 0,
                                                [1.0], [0.0], nothing)
    @test !ismutabletype(typeof(result))
    @test result.ndev == 0
    @test !hasfield(typeof(result), :njoint)
    @test result.x_trial == Float32[0.5] && result.F_trial == Float32[-0.5]
    @test !hasfield(typeof(result), :F_final)
    # The package depends only on Julia's standard library.
    project = TOML.parsefile(joinpath(pkgdir(MultiObjectiveLineSearches), "Project.toml"))
    @test all(isdir(joinpath(Sys.STDLIB, name)) for name in keys(get(project, "deps", Dict())))
end
