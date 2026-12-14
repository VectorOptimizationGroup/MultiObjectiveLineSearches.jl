"""
Supertype for line-search specifications. Extend [`configure_linesearch`](@ref)
and [`perform_linesearch!`](@ref) to implement a method.
"""
abstract type AbstractLineSearchMethod end

"""
    LineSearchResult(status, alpha, reason, message, nfev, ndev,
                     iterations, inner_iterations, x_trial, F_trial, D_trial)

Search result with these fields:

- `success`: `status === :success`, computed by the constructor.
- `status`: `:success`, `:warning` or `:failure`.
- `alpha`: step; on failure, a diagnostic candidate only.
- `reason`, `message`: termination symbol and optional error detail.
- `nfev`, `ndev`: calls to the value and directional-derivative callbacks;
  each call evaluates every objective.
- `iterations`: method iterations (step reductions for BackTracking).
- `inner_iterations`: iterations of an inner solver; `0` without one.
- `x_trial`, `F_trial`, `D_trial`: borrowed work buffers; `D_trial` holds
  directional derivatives, or `nothing` for methods without derivatives.

On `:success` and `:warning`, `x_trial`, `F_trial` and (if not `nothing`)
`D_trial` are complete at `alpha`; on `:success` the step is accepted, on
`:warning` the consumer decides whether to use it. On `:failure` they are
scratch.

Counts reset per search and increment before callbacks, including reported
failures. A joint callback increments both counters once, even if one output
is discarded. Reused data do not count again; work/cache inside callbacks is
not tracked. Their sum is not a count of callback calls or computational cost.
Copy returned arrays before reuse; see [Using a line search](@ref).
"""
struct LineSearchResult{T<:AbstractFloat,X<:AbstractVector,F<:AbstractVector,
                        D<:Union{Nothing,AbstractVector}}
    success::Bool
    status::Symbol
    alpha::T
    reason::Symbol
    message::Union{Nothing,String}
    nfev::Int
    ndev::Int
    iterations::Int
    inner_iterations::Int
    x_trial::X
    F_trial::F
    D_trial::D

    function LineSearchResult(status::Symbol, alpha::T, reason::Symbol,
                              message::Union{Nothing,AbstractString},
                              nfev::Integer, ndev::Integer, iterations::Integer,
                              inner_iterations::Integer, x_trial::X, F_trial::F,
                              D_trial::D) where {T<:AbstractFloat,X<:AbstractVector,
                                                 F<:AbstractVector,
                                                 D<:Union{Nothing,AbstractVector}}
        status in (:success, :warning, :failure) ||
            throw(ArgumentError("status must be :success, :warning or :failure"))
        msg = message === nothing ? nothing : String(message)
        return new{T,X,F,D}(status === :success, status, alpha, reason, msg,
                            nfev, ndev, iterations, inner_iterations,
                            x_trial, F_trial, D_trial)
    end
end
