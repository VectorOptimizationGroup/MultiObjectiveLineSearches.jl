# One-dimensional test functions φ(α) of Lucambio Pérez and Prudente (2019) §5,
# Fig. 2 (a)–(i), with the forms recorded in test/data/lsvecopt_reference.toml.
# Each returns (φ(α), φ'(α)).

function wolfe_phi(letter::AbstractString, a::T) where {T<:AbstractFloat}
    if letter == "a"
        beta = T(0.16)
        den = a^2 + beta
        return -a / den, (a^2 - beta) / den^2
    elseif letter == "b"
        beta = T(0.004)
        s = a + beta
        return s^5 - 2 * s^4, 5 * s^4 - 8 * s^3
    elseif letter == "c"
        beta = T(100)
        if a < 0
            return -beta * a + beta^2 * a^2, -beta + 2 * beta^2 * a
        elseif a <= 1
            return -log(1 + beta * a), -beta / (1 + beta * a)
        else
            q = beta^2 / (1 + beta)^2
            return -log(1 + beta) - beta / (1 + beta) * (a - 1) + q * (a - 1)^2,
                   -beta / (1 + beta) + 2 * q * (a - 1)
        end
    elseif letter == "d" || letter == "e"
        b1, b2 = letter == "d" ? (T(1e-2), T(1e-3)) : (T(1e-3), T(1e-2))
        gamma(b) = sqrt(1 + b^2) - b
        r1, r2 = sqrt((1 - a)^2 + b2^2), sqrt(a^2 + b1^2)
        return gamma(b1) * r1 + gamma(b2) * r2, gamma(b1) * (a - 1) / r1 + gamma(b2) * a / r2
    elseif letter == "f"
        e1 = exp(-((a - T(0.6)) / T(0.4))^2)
        e2 = exp(-((a - T(0.2)) / T(0.04))^2)
        return 2 - T(0.8) * e1 - e2,
               T(0.8) * e1 * 2 * (a - T(0.6)) / T(0.16) + e2 * 2 * (a - T(0.2)) / T(0.0016)
    elseif letter == "g"
        e = exp(-10 * a)
        return e, -10 * e
    elseif letter == "h"
        iszero(a) && return zero(T), -one(T)
        s, c = sincos(1 / a)
        return -a + 1000 * a^3 * s, -1 + 3000 * a^2 * s - 1000 * a * c
    elseif letter == "i"
        return T(0.1) * a^2 - a, T(0.2) * a - 1
    end
    throw(ArgumentError("unknown test function $letter"))
end

# Vector problem along the line x(α) = x + α d in ℝ¹: F_i(y) = s_i φ_i(y[1]).
struct LineProblem{T}
    letters::Vector{String}
    scale::Vector{T}
end

line_problem(::Type{T}, letters, scale) where {T} = LineProblem{T}(String.(letters), T.(scale))

function (p::LineProblem)(F, y)
    for (k, i) in enumerate(eachindex(F))
        F[i] = p.scale[k] * wolfe_phi(p.letters[k], y[1])[1]
    end
    return nothing
end

directional!(p::LineProblem) = (D, y, d) -> begin
    for (k, i) in enumerate(eachindex(D))
        D[i] = p.scale[k] * wolfe_phi(p.letters[k], y[1])[2] * d[1]
    end
    return nothing
end

joint!(p::LineProblem) = (F, D, y, d) -> begin
    for (k, i) in enumerate(eachindex(F))
        v, g = wolfe_phi(p.letters[k], y[1])
        F[i] = p.scale[k] * v
        D[i] = p.scale[k] * g * d[1]
    end
    return nothing
end
