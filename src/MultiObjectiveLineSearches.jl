"""
Multiobjective line searches with reusable preparation and in-place execution.
See [`configure_linesearch`](@ref), [`perform_linesearch!`](@ref),
[`BackTracking`](@ref) and [`Wolfe`](@ref).
"""
module MultiObjectiveLineSearches

export AbstractLineSearchMethod, BackTracking, InitialStatic, Wolfe
export LineSearchResult, configure_linesearch, perform_linesearch!

include("types.jl")
include("initial_step.jl")
include("internals/morethuente.jl")
include("interface.jl")
include("methods/backtracking.jl")
include("methods/wolfe.jl")

end
