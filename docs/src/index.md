# MultiObjectiveLineSearches.jl

Multiobjective line searches with reusable preparation and in-place execution.
The available methods are [`BackTracking`](@ref), with an Armijo-type decrease
condition and safeguarded quadratic interpolation, and [`Wolfe`](@ref), the
multiobjective Wolfe line search of Lucambio Pérez and Prudente with an inner
Moré–Thuente search.

- [Installation](@ref) and [Quick Start](@ref): get started.
- [Using a line search](@ref): inputs, evaluators and result handling.
- [Extending the protocol](@ref): implement a method with its own state.
- [BackTracking](@ref backtracking): mathematics and literature comparisons.
- [Wolfe](@ref wolfe): conditions, algorithm, credits and implementation notes.
- [API Reference](@ref) and [References](@ref).
