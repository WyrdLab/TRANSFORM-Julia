"""
Small numerical functions shared by the closures. They take numbers; the symbolic versions are registered here.
"""
module Math

using Symbolics: @register_symbolic, @register_derivative, Num
using ForwardDiff: ForwardDiff

export ease, ease_sine, ease_power, ease_circle, ease_back, ease_expo, ease_elastic, ease_elastic_slow
export splice_tanh, cubic_hermite, signed_root, ramp, one_way, smooth_slopes, smooth_max, smooth_min, Table, solve_rising

"""
    splice_tanh(pos, neg, x, deltax)

Change smoothly from `neg` (at `x <= -deltax`) to `pos` (at `x >= deltax`).
TRANSFORM: `Math.spliceTanh`.
"""
function splice_tanh(pos, neg, x, deltax)
    s = x / deltax
    s <= -0.999999999 && return neg * one(s)
    s >= 0.999999999 && return pos * one(s)
    w = (tanh(tan(s * (π / 2))) + 1) / 2
    return pos * w + neg * (1 - w)
end
@register_symbolic splice_tanh(pos, neg, x, deltax)

"""
    cubic_hermite(x, x1, x2, y1, y2, d1, d2)

Cubic through `(x1, y1)` and `(x2, y2)` with slopes `d1` and `d2`; returns the value and the slope at `x`.
"""
function cubic_hermite(x, x1, x2, y1, y2, d1, d2)
    h = x2 - x1
    m = (y2 - y1) / h
    c2 = (3m - 2d1 - d2) / h
    c3 = (d1 + d2 - 2m) / h^2
    dx = x - x1
    return y1 + dx * (d1 + dx * (c2 + dx * c3)), d1 + dx * (2c2 + 3c3 * dx)
end

"""
    signed_root(x, a, b, small)

`sqrt(a * x)` for `x > 0` and `-sqrt(b * -x)` for `x < 0`, as of a pressure loss with the densities on both sides. Between
`-small` and `small` two cubics replace it, because the slope of a root is infinite at 0; the result rises everywhere.
With `b = 0` nothing flows back. In place of `Modelica.Fluid.Utilities.regRoot2`.

It has no kink at 0, for which the solver stopped: it takes the slope of one side to find the flow on the other.
"""
function signed_root(x, a, b, small)
    # A search for a start tries pressures at which a liquid of constant compressibility has a density below 0. Its size then, because
    # from a flow of 0 there the search does not find back. No limit above 0: a pinhole in a wide steam pipe has an `a` of 1e-12
    a, b = abs(a), abs(b)
    x >= small && return sqrt(a * x)
    b == 0 && x <= 0 && return zero(a * x) # the derivative of sqrt(0) would be NaN
    x <= -small && return -sqrt(b * -x)
    up, down = sqrt(a / small), b == 0 ? zero(a * x) : sqrt(b / small) # slopes of the chords
    middle = 2up * down / (up + down)
    x >= 0 && return cubic_hermite(x, 0, small, 0, up * small, middle, up / 2)[1]
    return -cubic_hermite(-x, 0, small, 0, down * small, middle, down / 2)[1]
end
@register_symbolic signed_root(x, a, b, small)

"    ramp(x, width)\n\n0 for `x < 0`, `x - width / 2` for `x > width`, and a parabola between."
ramp(x, width) = x <= 0 ? zero(x) : x < width ? x^2 / 2width : x - width / 2
@register_symbolic ramp(x, width)
@register_derivative ramp(x, width) 1 clamp(x / width, 0, 1)
@register_derivative ramp(x, width) 2 -clamp(x / width, 0, 1)^2 / 2

"    one_way(x, width)\n\n0 for `x < 0`, `x` for `x > width`, and a smooth cubic between."
one_way(x, width) = x <= 0 ? zero(x) : x < width ? x^2 * (2width - x) / width^2 : x
@register_symbolic one_way(x, width)

"""
    smooth_slopes(x, y)

Slopes at the points `(x, y)` for [`cubic_hermite`](@ref), so that the curve never leaves the range between two neighbouring points
(Fritsch and Carlson, 1980). TRANSFORM: `Math.splineDerivatives`, which only does so if all points rise or all fall.
"""
function smooth_slopes(x, y)
    secants = diff(y) ./ diff(x)
    inner = [a * b <= 0 ? 0.0 : (a + b) / 2 for (a, b) in zip(secants[1:(end - 1)], secants[2:end])]
    d = [secants[1]; inner; secants[end]]
    for (i, s) in enumerate(secants)
        size = s == 0 ? Inf : hypot(d[i] / s, d[i + 1] / s)
        size > 3 && (d[i:(i + 1)] .*= 3 / size)
    end
    return d
end

"""
    smooth_max(a, b, dx)
    smooth_min(a, b, dx)

The larger or smaller of two values, rounded by a parabola where they are closer than `dx`: by `dx / 4` where they are equal. TRANSFORM: `Math.smoothMax_quadratic`; it has
three more roundings, and the same for the minimum.
"""
smooth_max(a, b, dx) = ifelse(a - b >= dx, a, ifelse(a - b <= -dx, b, b + ramp(a - b + dx, 2dx)))
smooth_min(a, b, dx) = -smooth_max(-a, -b, dx)
@doc (@doc smooth_max) smooth_min

"""
    Table(x, y; hold = false)
    Table(x, y, z; hold = false)

A table with straight lines between its points, to call like a function: `Table([0, 1, 5], [20, 80, 60])(t)`. With two variables `z[i, j]` is the value at `x[i]` and `y[j]`.
Outside it goes on in a straight line, or with `hold` keeps the value at the edge. `x` and `y` must rise; along one with a single point the value is constant. TRANSFORM: `Math.interpolate_wLimit`, `Math.interpolate2D` and `Blocks.Tables`.
"""
struct Table <: Function
    x::Vector{Float64}
    y::Vector{Float64}
    z::Matrix{Float64}
    hold::Bool
    function Table(x, y, z = zeros(0, 0); hold = false)
        rising = all(>(0), diff(x)) && (isempty(z) || all(>(0), diff(y)))
        size(z) in ((0, 0), (length(x), length(y))) && rising && (!isempty(z) || length(x) == length(y)) || throw(ArgumentError("x and y must rise and fit the values"))
        return new(x, y, z, hold)
    end
end
function line(x, y, at, hold)
    length(x) == 1 && return y(1) + 0 * at
    hold && (at = clamp(at, x[1], x[end]))
    i = clamp(searchsortedlast(x, at), 1, length(x) - 1)
    return y(i) + (y(i + 1) - y(i)) * (at - x[i]) / (x[i + 1] - x[i])
end
lookup(t::Table, x::Real) = line(t.x, i -> t.y[i], x, t.hold)
lookup(t::Table, x::Real, y::Real) = line(t.x, i -> line(t.y, j -> t.z[i, j], y, t.hold), x, t.hold)
@register_symbolic lookup(t::Table, x)
@register_symbolic lookup(t::Table, x, y) false
slope(t::Table, x::Real) = ForwardDiff.derivative(x -> lookup(t, x), x)
slope(t::Table, k::Int, x::Real, y::Real) = ForwardDiff.derivative(d -> lookup(t, x + (k == 1) * d, y + (k == 2) * d), 0.0)
@register_symbolic slope(t::Table, x)
@register_symbolic slope(t::Table, k::Int, x, y) false
@register_derivative lookup(t, x) 2 slope(t, x)
@register_derivative lookup(t, x, y) 2 slope(t, 1, x, y)
@register_derivative lookup(t, x, y) 3 slope(t, 2, x, y)
(t::Table)(x...) = lookup(t, x...)

include("easing.jl")

"The number without its derivatives."
plain(x) = float(x)
plain(x::ForwardDiff.Dual) = plain(ForwardDiff.value(x))

# The x at which a rising function is 0. The last step is a Newton step, which carries the derivatives
function solve_rising(f, low, high)
    value(x) = plain(f(x))
    for _ in 1:60
        value(high) < 0 ? ((low, high) = (high, 2high)) : value(low) > 0 ? ((low, high) = (min(-1.0, 2low), low)) : break
    end
    for _ in 1:80
        middle = (low + high) / 2
        value(middle) < 0 ? (low = middle) : (high = middle)
        high - low <= 1.0e-14 * abs(high) && break
    end
    return high - f(high) / ForwardDiff.derivative(x -> f(x), high)
end

end
