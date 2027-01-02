export InLiquid, InSteam, Spray, Riser

"""
Where a port of an [`EquilibriumVessel`](@ref) or a [`TwoRegionVessel`](@ref) sits. All set the pressure: join what sets the flow, as a `GenericPipe` with `pressure_at_a = false`.

- `InLiquid(height = 0; head = true)`: an opening with its lower edge that many m above the bottom. Under the liquid it has the pressure of the liquid above it, and liquid leaves. When less than 1 cm of liquid is left above the edge, steam
  leaves with it, and then only steam. What enters joins the liquid. With `head = false` the port has the pressure of the steam, as the feed of a boiler in TRANSFORM.
- `InSteam()`: steam leaves, and what enters joins the steam.
- `Spray()`: cold water falls through the steam, gets to the boiling point and condenses steam for it. What is boiling or steam already splits into water and steam.
- `Riser(height = 0; exponent = 1)`: a boiling mixture enters. The steam that separates takes some water with it: its quality is `1 - (rho_v / rho_l)^exponent`.

In an `EquilibriumVessel` everything mixes at once, and `Spray()` and `Riser()` are the same as `InSteam()` and `InLiquid(height)`.
"""
abstract type VesselPort end
struct InLiquid <: VesselPort
    height::Float64
    head::Bool
end
@doc (@doc VesselPort) InLiquid
InLiquid(height = 0; head = true) = InLiquid(height, head)
"See [`InLiquid`](@ref)."
struct InSteam <: VesselPort end
"See [`InLiquid`](@ref)."
struct Spray <: VesselPort end
"See [`InLiquid`](@ref)."
struct Riser <: VesselPort
    height::Float64
    exponent::Float64
end
Riser(height = 0; exponent = 1) = Riser(height, exponent)

# Share of liquid in what leaves, with this much liquid above the edge
smoothly(x) = (x = clamp(x, 0, 1); x^2 * (3 - 2x))
liquid_share(depth) = smoothly(depth / 0.01)
liquid_drawn(port::Union{InLiquid, Riser}, level) = liquid_share(level - port.height)
liquid_drawn(::VesselPort, level) = 0
liquid_above(port::InLiquid, level) = port.head ? max(0, level - port.height) : 0
liquid_above(port::Riser, level) = max(0, level - port.height)
liquid_above(::VesselPort, level) = 0
