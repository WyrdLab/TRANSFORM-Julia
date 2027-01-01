"""
Small numerical functions shared by the closures. They take numbers; the symbolic versions are registered here.
"""
module Math

using Symbolics: @register_symbolic

export splice_tanh, cubic_hermite, monotone_through_zero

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

end
