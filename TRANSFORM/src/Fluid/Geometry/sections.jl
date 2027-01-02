export CrossSection, FlowChannel, standard_pipe

"""
    CrossSection(:circle; diameter)
    CrossSection(:annulus; inner, outer, offset = 0)           # diameters; offset between the two axes
    CrossSection(:rectangle; width, height)
    CrossSection(:duct; width, height, inner_width, inner_height)  # around a rectangular core
    CrossSection(:ellipse; width, height)                     # the two axes
    CrossSection(:triangle; height, angle)                    # angle between the two equal sides
    CrossSection(:trapezoid; top, bottom, height)
    CrossSection(:sector; radius, angle)                      # of a circle
    CrossSection(; area, perimeter, laminar = 1, turbulent = 1)

The section of a channel: its `area`, its wetted `perimeter`, and the factors `laminar` and `turbulent` on the friction factor of a round pipe with the same hydraulic diameter (Idelchik).
Lengths in m, angles in rad. Use it in a [`FlowChannel`](@ref) and, as the friction law, in `WallFriction(section)`; or in a [`PipeLoss`](@ref). The factors of a duct around a core are not known and left
at 1. TRANSFORM: `Geometry.Models.PipeLossResistance`.
"""
Base.@kwdef struct CrossSection <: Function
    area::Float64
    perimeter::Float64
    laminar::Float64 = 1.0
    turbulent::Float64 = 1.0
end
CrossSection(shape::Symbol; sizes...) = section(Val(shape); sizes...)
# As a friction law
(s::CrossSection)(Re, Delta) = splice_tanh(s.turbulent * swamee_jain(Re, Delta), s.laminar * 64 / Re, Re - 3150, 850)
swamee_jain(Re, Delta) = 0.25 / log10(Delta / 3.7 + 5.74 / max(Re, 10)^0.9)^2

section(::Val{:circle}; diameter) = CrossSection(π / 4 * diameter^2, π * diameter, 1, 1)
function section(::Val{:annulus}; inner, outer, offset = 0)
    r, e = inner / outer, abs(2 * offset / (outer - inner))
    B = Table(0:0.1:1, [0, 0.65, 0.9, 1.1, 1.22, 1.3, 1.39, 1.43, 1.45, 1.47, 1.48])(r)
    concentric = r <= 0 ? 1.0 : r > 0.9999 ? 1.5 : (1 - r)^2 / (1 + r^2 + (1 - r^2) / log(r))
    return CrossSection(
        π / 4 * (outer^2 - inner^2), π * (outer + inner), concentric / (1 + B * e^2),
        (1.065943 - 0.057142 * (r - 1)^2) * (1 - 0.9 * (1 - 2 / 3 * e) * e^2),
    )
end
flat(ratio) = (min(ratio, 1 / ratio) .|> (Table(FLAT_RATIO, [1.5, 1.34, 1.2, 1.02, 0.94, 0.9, 0.89]), Table(FLAT_RATIO, [1.1, 1.08, 1.06, 1.04, 1.02, 1.01, 1.0])))
const FLAT_RATIO = [0, 0.1, 0.2, 0.4, 0.6, 0.8, 1]
section(::Val{:rectangle}; width, height) = CrossSection(width * height, 2 * (width + height), flat(width / height)...)
section(::Val{:duct}; width, height, inner_width, inner_height) =
    CrossSection(width * height - inner_width * inner_height, 2 * (width + height + inner_width + inner_height), 1, 1)
function section(::Val{:ellipse}; width, height)
    a, b = width / 2, height / 2
    k = ((a - b) / (a + b))^2
    area, perimeter = π * a * b, π * (a + b) * (1 + 3k / (10 + sqrt(4 - 3k))) # Ramanujan
    return CrossSection(area, perimeter, (4 * area / perimeter)^2 / 8 * (1 / a^2 + 1 / b^2), 1)
end
const HALF_ANGLE = [0, 10, 20, 30, 40, 60, 80, 90]
const POINTED = Table(HALF_ANGLE, [0.75, 0.84, 0.89, 0.93, 0.96, 0.98, 0.99, 1.0]; hold = true)
section(::Val{:triangle}; height, angle) = CrossSection(
    height^2 * tan(angle / 2), 2 * height * (tan(angle / 2) + 1 / cos(angle / 2)),
    Table(HALF_ANGLE, [0.75, 0.81, 0.82, 0.83, 0.82, 0.8, 0.76, 0.75])(rad2deg(angle / 2)), POINTED(rad2deg(angle / 2)),
)
section(::Val{:sector}; radius, angle) = CrossSection(
    radius^2 * angle / 2, 2 * radius + radius * angle,
    Table(HALF_ANGLE, [0.75, 0.82, 0.86, 0.89, 0.92, 0.95, 0.98, 1.0]; hold = true)(rad2deg(angle / 2)), POINTED(rad2deg(angle / 2)),
)
# Both sides with the same slope. The factors are those of a rectangle of the mean width
section(::Val{:trapezoid}; top, bottom, height) =
    CrossSection(height * (top + bottom) / 2, top + bottom + 2 * hypot(height, (top - bottom) / 2), flat((top + bottom) / 2height)...)

"""
    FlowChannel(section; length, heated = perimeter, roughness = 2.5e-5, height = 0)
    FlowChannel(; area, perimeter, length, ...)

A pipe of any section. `section` is a [`CrossSection`](@ref); or give the `area` and the wetted `perimeter`. `heated` is the part of the perimeter that passes heat. `height` is how far the outlet is above the inlet.
Each of them may be a vector with a value for each volume; `length` and `height` are then those of the volumes, not the sums. TRANSFORM: `GenericPipe`, `StraightAnnulus`, `GenericAnnulus`, `StraightDuct`,
`GenericDuct`.
"""
Base.@kwdef struct FlowChannel <: AbstractPipeGeometry
    area::Union{Float64, Vector{Float64}}
    perimeter::Union{Float64, Vector{Float64}}
    length::Union{Float64, Vector{Float64}}
    heated::Union{Float64, Vector{Float64}} = perimeter
    roughness::Union{Float64, Vector{Float64}} = 2.5e-5
    height::Union{Float64, Vector{Float64}} = 0.0
end
FlowChannel(s::CrossSection; sizes...) = FlowChannel(; s.area, s.perimeter, sizes...)
function pipe_geometry(s::FlowChannel, n; name)
    parameter(name, x) = x isa Vector ? only(@parameters $name[1:n] = filled(x, n)) : only(@parameters $name = x)
    area, wetted, length, heated, roughness, height = [parameter(name, getfield(s, field)) for (name, field) in (:area => :area, :wetted => :perimeter, :length => :length, :perimeter => :heated, :roughness => :roughness, :height => :height)]
    each(x, given) = given isa Vector ? [x[i] for i in 1:n] : fill(x / n, n)
    @parameters diameter[1:n] = [4 * at(area, i) / at(wetted, i) for i in 1:n]
    @parameters dlength[1:n] = each(length, s.length) dheight[1:n] = each(height, s.height)
    return System(Equation[], t, [], [area, wetted, length, heated, roughness, height, diameter, dlength, dheight]; name)
end

"""
    standard_pipe(size, schedule)

Inner `diameter` and wall `thickness` in m of a nominal pipe size in inches (ASME B36.10 and B36.19): `standard_pipe("2 1/2", "40")`, `standard_pipe("6", "XS")`, `standard_pipe("1", "10s")`.

    (; diameter, thickness) = standard_pipe("6", "40")
    StraightPipe(; diameter, length = 10)
"""
function standard_pipe(size, schedule)
    haskey(PIPE_SIZES, size) || throw(ArgumentError("the sizes are $(join(sort!(collect(keys(PIPE_SIZES))), ", "))"))
    outside, walls = PIPE_SIZES[size]
    k = findfirst(w -> schedule in split(first(w), "/"), walls)
    k === nothing && throw(ArgumentError("NPS $size has the schedules $(join(first.(walls), ", "))"))
    thickness = last(walls[k])
    return (; diameter = (outside - 2 * thickness) / 1000, thickness = thickness / 1000)
end
# Outside diameter and wall thicknesses in mm
const PIPE_SIZES = Dict(
    "1/8" => (10.29, ["5s" => 0.889, "10s/10" => 1.245, "30" => 1.448, "40s/40/STD" => 1.727, "80s/80/XS" => 2.413]),
    "1/4" => (13.72, ["5s" => 1.245, "10s/10" => 1.651, "30" => 1.854, "40s/40/STD" => 2.235, "80s/80/XS" => 3.023]),
    "3/8" => (17.15, ["5s" => 1.245, "10s/10" => 1.651, "30" => 1.854, "40s/40/STD" => 2.311, "80s/80/XS" => 3.2]),
    "1/2" => (21.34, ["5s" => 1.651, "10s/10" => 2.108, "30" => 2.413, "40s/40/STD" => 2.769, "80s/80/XS" => 3.734, "160" => 4.775, "XXS" => 7.468]),
    "3/4" => (26.67, ["5s" => 1.651, "10s/10" => 2.108, "30" => 2.413, "40s/40/STD" => 2.87, "80s/80/XS" => 3.912, "160" => 5.563, "XXS" => 7.823]),
    "1" => (33.4, ["5s" => 1.651, "10s/10" => 2.769, "30" => 2.896, "40s/40/STD" => 3.378, "80s/80/XS" => 4.547, "160" => 6.35, "XXS" => 9.093]),
    "1 1/4" => (42.16, ["5s" => 1.651, "10s/10" => 2.769, "30" => 2.972, "40s/40/STD" => 3.556, "80s/80/XS" => 4.851, "160" => 6.35, "XXS" => 9.703]),
    "1 1/2" => (48.26, ["5s" => 1.651, "10s/10" => 2.769, "30" => 3.175, "40s/40/STD" => 3.683, "80s/80/XS" => 5.08, "160" => 7.137, "XXS" => 10.16]),
    "2" => (60.33, ["5s" => 1.651, "10s/10" => 2.769, "30" => 3.175, "40s/40/STD" => 3.912, "80s/80/XS" => 5.537, "160" => 8.738, "XXS" => 11.074]),
    "2 1/2" => (73.03, ["5s" => 2.108, "10s/10" => 3.048, "30" => 4.775, "40s/40/STD" => 5.156, "80s/80/XS" => 7.01, "120" => 7.62, "160" => 9.525, "XXS" => 14.021]),
    "3" => (88.9, ["5s" => 2.108, "10s/10" => 3.048, "30" => 4.775, "40s/40/STD" => 5.486, "80s/80/XS" => 7.62, "120" => 8.89, "160" => 11.125, "XXS" => 15.24]),
    "3 1/2" => (101.6, ["5s" => 2.108, "10s/10" => 3.048, "30" => 4.775, "40s/40/STD" => 5.74, "80s/80/XS" => 8.077, "XXS" => 16.154]),
    "4" => (114.3, ["5s" => 2.108, "10s/10" => 3.048, "30" => 4.775, "40s/40/STD" => 6.02, "80s/80/XS" => 8.56, "120" => 11.125, "160" => 13.487, "XXS" => 17.12]),
    "4 1/2" => (127, ["40s/40/STD" => 6.274, "80s/80/XS" => 9.017, "XXS" => 18.034]),
    "5" => (141.3, ["5s" => 2.769, "10s/10" => 3.404, "40s/40/STD" => 6.553, "80s/80/XS" => 9.525, "120" => 12.7, "160" => 15.875, "XXS" => 19.05]),
    "6" => (168.28, ["5s" => 2.769, "10s/10" => 3.404, "40s/40/STD" => 7.112, "80s/80/XS" => 10.973, "120" => 14.275, "160" => 18.263, "XXS" => 21.946]),
    "7" => (193.68, ["40s/40/STD" => 7.645, "80s/80/XS" => 12.7, "XXS" => 22.225]),
    "8" => (219.08, ["5s" => 2.769, "10s/10" => 3.759, "20" => 6.35, "30" => 7.036, "40s/40/STD" => 8.179, "60" => 10.312, "80s/80/XS" => 12.7, "100" => 15.088, "120" => 18.263, "140" => 20.625, "160" => 23.012, "XXS" => 22.225]),
    "9" => (244.48, ["40s/40/STD" => 8.687, "80s/80/XS" => 12.7]),
    "10" => (273.05, ["5s" => 3.404, "10" => 4.191, "20" => 6.35, "30" => 7.798, "40/STD" => 9.271]),
    "12" => (323.85, ["5s" => 3.962, "10" => 4.572, "20" => 6.35, "30" => 8.382, "STD" => 9.525, "40" => 10.312]),
)
