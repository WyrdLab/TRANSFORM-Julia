"""
    ease(shape, pos, neg, x, deltax = 1; at = :both)

A step from `neg` at `x = -deltax` to `pos` at `x = deltax`, outside constant, in the shape of a curve `shape(s)` from 0 to 1 that starts gently. It is gentle `at = :start`, `:stop` or
`:both`. Shapes: `ease_sine`, `ease_power(n)`, `ease_expo`, `ease_circle`, `ease_back`, `ease_elastic`, or a function of your own.
The circle has a vertical slope at its steep end, and the last two go beyond the ends. TRANSFORM: `Math.Easing`, with `easeIn`, `easeOut` and `easeInOut`; `ease_power(2)` to `(5)` are its
`Quad`, `Cubic`, `Quart` and `Quint`.
"""
function ease(shape, pos, neg, x, deltax = 1; at = :both)
    at in (:start, :stop, :both) || throw(ArgumentError("at is :start, :stop or :both"))
    s = (x / deltax + 1) / 2
    s <= 0 && return neg * one(s)
    s >= 1 && return pos * one(s)
    y = at == :start ? shape(s) : at == :stop ? 1 - shape(1 - s) : s < 0.5 ? shape(2s) / 2 : 1 - shape(2 - 2s) / 2
    return neg + (pos - neg) * y
end
ease(shape, pos, neg, x::Num, deltax = 1; at = :both) = ease_symbolic(Ease(shape, at), pos, neg, x, deltax)
struct Ease{F}
    shape::F
    at::Symbol
end
ease_symbolic(e::Ease, pos::Real, neg::Real, x::Real, deltax::Real) = ease(e.shape, pos, neg, x, deltax; e.at)
@register_symbolic ease_symbolic(e::Ease, pos, neg, x, deltax)
ease_slope(e::Ease, k::Int, x::Vararg{Real, 4}) = ForwardDiff.derivative(d -> ease_symbolic(e, ntuple(i -> x[i] + (i == k) * d, 4)...), 0.0)
@register_symbolic ease_slope(e::Ease, k::Int, pos, neg, x, deltax)
@register_derivative ease_symbolic(e, pos, neg, x, deltax) 2 ease_slope(e, 1, pos, neg, x, deltax)
@register_derivative ease_symbolic(e, pos, neg, x, deltax) 3 ease_slope(e, 2, pos, neg, x, deltax)
@register_derivative ease_symbolic(e, pos, neg, x, deltax) 4 ease_slope(e, 3, pos, neg, x, deltax)
@register_derivative ease_symbolic(e, pos, neg, x, deltax) 5 ease_slope(e, 4, pos, neg, x, deltax)

ease_sine(s) = 1 - cos(π * s / 2)
ease_power(n) = s -> s^n
ease_circle(s) = s^2 / (1 + sqrt(max(0, 1 - s^2)))
ease_back(s) = s^2 * (4s - 3)
ease_expo(s) = without_jump(s -> exp2(10s - 10), s, exp2(-10), 10 * log(2) * exp2(-10))
# A swing. At both ends TRANSFORM has a slower one: 4.5 in place of 3 and 11.125 in place of 10.75
ease_elastic(s) = elastic(s, 2π / 3, 10.75)
ease_elastic_slow(s) = elastic(s, 2π / 4.5, 11.125)
function elastic(s, a, b)
    curve(s) = -exp2(10s - 10) * sin((10s - b) * a)
    return without_jump(curve, s, curve(0.0), -exp2(-10) * 10 * (log(2) * sin(-b * a) + a * cos(b * a)))
end
# The curve without its value and slope at 0, which would be a small jump there
without_jump(curve, s, value, slope) = curve(s) - (1 - s)^2 * (value + (slope + 2value) * s)
