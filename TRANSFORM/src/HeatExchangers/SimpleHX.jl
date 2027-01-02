export SimpleHX

# A volume without a shape: no height, and nothing that a friction or a heat transfer from the shape could use
struct ShapelessVolume <: AbstractPipeGeometry
    V::Float64
end
function Fluid.pipe_geometry(s::ShapelessVolume, n; name)
    @parameters V = s.V
    @parameters area = V dlength = 1 // n dheight = 0 diameter = 1 perimeter = 1 roughness = 0
    return System(Equation[], t, [], [V, area, dlength, dheight, diameter, perimeter, roughness]; name)
end

"""
    SimpleHX(; name, medium_1, medium_2, UA, V_1, V_2, start_1, start_2, R_1 = 1.0e3, R_2 = 1.0e3, n = 10, counter_flow = true)

A heat exchanger of which only the conductance is known. Two fluids, each a row of `n` mixed volumes, without a wall between them.
TRANSFORM: `HeatExchangers.Simple_HX`, and `Simple_HX_A` with `UA = A / (1 / alpha_1 + 1 / alpha_2)`.

- `port_a1` to `port_b1` is the way of fluid 1, `port_a2` to `port_b2` that of fluid 2. With `counter_flow` the two flow against each other when both go from a to b.
  The pressure is set at the `a` ends, the flow at the `b` ends.
- `UA`: the conductance from fluid to fluid in W/K, a number or an expression in time; or a vector, with one value for each volume of fluid 1.
- `V_1`, `V_2`: the volume of each fluid in m³. `R_1`, `R_2`: its pressure loss in Pa/(kg/s), in proportion to the flow.
- `start_1`, `start_2`: a [`FixedStart`](@ref) or a [`SteadyStart`](@ref) for each fluid.
- `n`: mixed volumes transfer less heat than the formulas for exchangers give. The more there are, the closer it comes.

`Q_flow` is the heat from fluid 1 to fluid 2. The fluids are two [`GenericPipe`](@ref)s, `side_1` and `side_2`, so `side_1.T[n]` is the temperature in its last volume, almost that
at which a liquid leaves. A fluid that boils cools more on the last half volume, where its pressure falls.
Either may boil or condense, also with this given `UA`.
"""
@component function SimpleHX(; name, medium_1, medium_2, UA, V_1, V_2, start_1, start_2, R_1 = 1.0e3, R_2 = 1.0e3, n = 10, counter_flow = true)
    side(name, medium, V, R, start) = GenericPipe(;
        name, medium, geometry = ShapelessVolume(V), start, n, friction = LinearFriction(m_flow_nominal = 1.0, dp_nominal = R),
        heat_transfer = IdealHeatTransfer()
    )
    side_1, side_2 = side(:side_1, medium_1, V_1, R_1, start_1), side(:side_2, medium_2, V_2, R_2, start_2)
    @named port_a1 = FluidPort(; medium = medium_1)
    @named port_b1 = FluidPort(; medium = medium_1)
    @named port_a2 = FluidPort(; medium = medium_2)
    @named port_b2 = FluidPort(; medium = medium_2)
    @named conductance = HeatConductance(; UA, n, counter_flow)
    vars = @variables Q_flow(t) [description = "Heat flow rate from fluid 1 to fluid 2"]
    eqs = [
        connect(port_a1, side_1.port_a), connect(side_1.port_b, port_b1),
        connect(port_a2, side_2.port_a), connect(side_2.port_b, port_b2),
        connect(side_1.heat_port, conductance.port_a), connect(conductance.port_b, side_2.heat_port),
        Q_flow ~ sum(conductance.port_a.Q_flow[i] for i in 1:n),
    ]
    return System(eqs, t, vars, []; name, systems = [port_a1, port_b1, port_a2, port_b2, side_1, side_2, conductance])
end
