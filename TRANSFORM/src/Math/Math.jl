"""
Small numerical functions shared by the closures. They take numbers; the symbolic versions are registered here.
"""
module Math

using Symbolics: @register_symbolic

export splice_tanh, cubic_hermite, signed_root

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
In place of `Modelica.Fluid.Utilities.regRoot2`. With `b = 0` nothing flows back, and the slope at 0 is 0.
"""
function signed_root(x, a, b, small)
    x >= small && return sqrt(a * x)
    x <= -small && return -sqrt(b * -x)
    up, down = sqrt(a / small), sqrt(b / small) # slopes of the chords
    middle = 2up * down / max(up + down, 1.0e-100)
    x >= 0 && return cubic_hermite(x, 0, small, 0, up * small, middle, up / 2)[1]
    return cubic_hermite(x, -small, 0, -down * small, 0, down / 2, middle)[1]
end
@register_symbolic signed_root(x, a, b, small)

end
