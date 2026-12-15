# Writes docs/src/assets/armijo.svg and docs/src/assets/wolfe.svg, adapted from Figures 1.1 and
# 1.2 of Souza (2023): two objectives along a direction, drawn as SVG text with no plotting
# package. The curves are piecewise cubic Hermite interpolants of the knots below, so values and
# derivatives are exact, and the acceptable sets are computed on a grid.

const _C1, _C2 = 0.15, 0.5                       # c_1 and c_2 of the illustration
const _AMAX = 2.7                                # right end of the α axis

# Knots (α, φ(α), φ'(α)) of φ_1 and φ_2.
const _KNOTS = (
    [(0.0, 1.0, -2.5), (0.5, 0.25, 0.0), (0.95, 0.9, 2.2), (1.6, 1.85, 0.0), (2.4, 1.3, -0.6),
     (2.7, 1.2, -0.3)],
    [(0.0, 0.9, -6.0), (0.2, 0.3, -1.1), (0.55, 0.12, 0.0), (0.9, 0.25, 0.6), (1.5, 0.95, 0.0),
     (1.95, 0.0, 0.0), (2.3, 0.5, 2.0), (2.7, 1.9, 4.0)],
)

function _hermite(knots, a)
    for k in 1:length(knots)-1
        (a0, f0, g0), (a1, f1, g1) = knots[k], knots[k+1]
        a0 <= a <= a1 || continue
        h = a1 - a0; t = (a - a0) / h
        value = (2t^3 - 3t^2 + 1) * f0 + (t^3 - 2t^2 + t) * h * g0 + (-2t^3 + 3t^2) * f1 + (t^3 - t^2) * h * g1
        slope = ((6t^2 - 6t) * f0 + (3t^2 - 4t + 1) * h * g0 + (-6t^2 + 6t) * f1 + (3t^2 - 2t) * h * g1) / h
        return value, slope
    end
    return NaN, NaN
end

# Maximal intervals of the grid where `ok` holds.
function _intervals(grid, ok)
    out = Tuple{Float64,Float64}[]
    start = nothing
    for (a, o) in zip(grid, ok)
        if o && start === nothing
            start = a
        elseif !o && start !== nothing
            push!(out, (start, a)); start = nothing
        end
    end
    start === nothing || push!(out, (start, grid[end]))
    return out
end

function _illustration()
    grid = range(0.0, _AMAX; length = 3001)
    phi = [[_hermite(k, a) for a in grid] for k in _KNOTS]
    D = maximum(k[1][3] for k in _KNOTS)                   # 𝒟(x,d) = max_i φ_i'(0)
    armijo = [all(phi[i][j][1] <= _KNOTS[i][1][2] + _C1 * a * D for i in 1:2) for (j, a) in enumerate(grid)]
    maxslope = [maximum(phi[i][j][2] for i in 1:2) for j in eachindex(grid)]
    standard = armijo .& (maxslope .>= _C2 * D)
    strong = armijo .& (abs.(maxslope) .<= -_C2 * D)
    return (; grid, phi, D, maxslope, armijo = _intervals(grid, armijo),
            standard = _intervals(grid, standard), strong = _intervals(grid, strong))
end

const _RED, _BLUE, _GREEN, _GRAY = "#cc0000", "#1f5fbf", "#2e8b57", "#555555"

function write_linesearch_figures(dir)
    I = _illustration()
    f(v) = string(round(v; digits = 2))
    left = 20.0; width = 500.0; ph = 150.0; gap = 46.0; top = 24.0
    sx(a) = left + a / _AMAX * width
    xy(oy, lo, hi, a, v) = (sx(a), oy + ph - (v - lo) / (hi - lo) * ph)
    poly(ps) = join((f(p[1]) * "," * f(p[2]) for p in ps), " ")

    nclip = Ref(0)
    function panel(io, oy, lo, hi, values, label; lines = ())
        nclip[] += 1
        id = "p$(nclip[])"
        println(io, """<clipPath id="$id"><rect x="$(f(left))" y="$(f(oy - 4))" width="$(f(width))" height="$(f(ph + 8))"/></clipPath>""")
        println(io, """<line x1="$(f(left))" y1="$(f(oy + ph))" x2="$(f(left + width + 10))" y2="$(f(oy + ph))" stroke="black"/>""")
        println(io, """<line x1="$(f(left))" y1="$(f(oy - 6))" x2="$(f(left))" y2="$(f(oy + ph + 4))" stroke="black"/>""")
        println(io, """<text x="$(f(left + width + 14))" y="$(f(oy + ph + 4))" font-style="italic">α</text>""")
        println(io, """<text x="$(f(left + 8))" y="$(f(oy + 2))">$label</text>""")
        for (v, color, dash, text, at, dy) in lines
            ps = [xy(oy, lo, hi, a, v(a)) for a in (0.0, _AMAX)]
            println(io, """<polyline points="$(poly(ps))" fill="none" stroke="$color" stroke-width="1.2" stroke-dasharray="$dash"/>""")
            q = xy(oy, lo, hi, at, v(at))
            isempty(text) || println(io, """<text x="$(f(q[1]))" y="$(f(q[2] + dy))" text-anchor="middle" fill="$color">$text</text>""")
        end
        pts = [xy(oy, lo, hi, a, v) for (a, v) in zip(I.grid, values)]
        println(io, """<polyline points="$(poly(pts))" fill="none" stroke="black" stroke-width="2" clip-path="url(#$id)"/>""")
    end

    function band(io, y, intervals, color, text)
        for (a, b) in intervals
            println(io, """<line x1="$(f(sx(a)))" y1="$(f(y))" x2="$(f(sx(b)))" y2="$(f(y))" stroke="$color" stroke-width="5"/>""")
        end
        println(io, """<text x="$(f(sx(maximum(last, intervals)) + 8))" y="$(f(y + 4))" fill="$color">$text</text>""")
    end

    function objective_panels(io, oy)
        for i in 1:2
            y0 = oy + (i - 1) * (ph + gap)
            F0 = _KNOTS[i][1][2]
            panel(io, y0, -0.1, 2.0, [p[1] for p in I.phi[i]], "φ$(i == 1 ? "₁" : "₂")(α) = F$(i == 1 ? "₁" : "₂")(x + αd)";
                  lines = ((a -> F0 + _C1 * a * I.D, _GRAY, "6 4", "F$(i == 1 ? "₁" : "₂")(x) + c₁α𝒟(x,d)",
                            i == 1 ? 2.0 : 1.25, i == 1 ? -8 : 18),))
            # tangent of slope 𝒟(x,d) at α = 0, on the objective attaining the maximum
            if _KNOTS[i][1][3] == I.D
                ps = [xy(y0, -0.1, 2.0, a, F0 + a * I.D) for a in (0.0, 0.32)]
                println(io, """<polyline points="$(poly(ps))" fill="none" stroke="$_BLUE" stroke-width="1.4"/>""")
                println(io, """<text x="$(f(ps[2][1] + 6))" y="$(f(ps[2][2] + 4))" fill="$_BLUE">slope 𝒟(x,d)</text>""")
            end
        end
    end

    mkpath(dir)
    # Armijo-type condition with the common term 𝒟(x,d) (thesis, Figure 1.1).
    H = top + 2ph + gap + 40
    open(joinpath(dir, "armijo.svg"), "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 690 $(f(H))" font-family="serif" font-size="15">""")
        println(io, """<rect width="100%" height="100%" fill="white"/>""")
        objective_panels(io, top)
        band(io, top + 2ph + gap + 18, I.armijo, _RED, "sufficient decrease in every objective")
        for (a, b) in I.armijo, e in (a, b)
            println(io, """<line x1="$(f(sx(e)))" y1="$(f(top))" x2="$(f(sx(e)))" y2="$(f(top + 2ph + gap + 18))" stroke="$_RED" stroke-width="0.8" stroke-dasharray="2 3"/>""")
        end
        println(io, "</svg>")
    end

    # Standard and strong Wolfe conditions (thesis, Figure 1.2, with the curvature panel).
    H = top + 3ph + 2gap + 80
    open(joinpath(dir, "wolfe.svg"), "w") do io
        println(io, """<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 690 $(f(H))" font-family="serif" font-size="15">""")
        println(io, """<rect width="100%" height="100%" fill="white"/>""")
        objective_panels(io, top)
        y3 = top + 2ph + 2gap
        lo, hi = -3.0, 4.5
        panel(io, y3, lo, hi, I.maxslope, "maxᵢ φᵢ′(α)";
              lines = ((a -> _C2 * I.D, _GREEN, "6 4", "c₂𝒟(x,d)", 2.45, 16), (a -> -_C2 * I.D, _BLUE, "6 4", "−c₂𝒟(x,d)", 1.1, 16),
                       (a -> 0.0, _GRAY, "1 3", "", 0.0, 0)))
        yb = y3 + ph + 20
        band(io, yb, I.armijo, _RED, "sufficient decrease in every objective")
        band(io, yb + 18, I.standard, _GREEN, "standard Wolfe conditions")
        band(io, yb + 36, I.strong, _BLUE, "strong Wolfe conditions")
        for (a, b) in I.armijo, e in (a, b)
            println(io, """<line x1="$(f(sx(e)))" y1="$(f(top))" x2="$(f(sx(e)))" y2="$(f(yb))" stroke="$_RED" stroke-width="0.8" stroke-dasharray="2 3"/>""")
        end
        println(io, "</svg>")
    end
    return I
end
