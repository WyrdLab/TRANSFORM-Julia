# ModelingToolkit for someone who knows TRANSFORM

The code on this page runs as a test, from top to bottom.

## The idea

| In TRANSFORM | Here |
|:--|:--|
| `model` | a Julia function marked `@component` that returns a `System` |
| `connector` with `flow` and `stream` | the same, a function marked `@connector` |
| `connect(a, b)` | `connect(a, b)`, also of three or more |
| `parameter Real x = 1` | a keyword of the function; a number becomes a parameter |
| input variable `input Real x = ...` | the same keyword, given an expression in time |
| `replaceable package Medium` | keyword `medium = Water()` |
| `replaceable model HeatTransfer` | keyword `heat_transfer = TwoRegionNusselt()` |
| `redeclare` with your own | your own type with one or two methods |
| `pipe(wall(d = 2))` from outside | `sys.pipe.wall.d => 2` when you run it |
| `start=`, `fixed=true` / `false` | `FixedStart(...)` / `SteadyStart(...)` |
| `semiLinear`, `inStream` | `semi_linear`, `instream` |
| translate | `mtkcompile`, then `ODEProblem` |
| simulate | `solve` |
| result file | the solution: `sol[sys.pipe.T[1]]` |

## A first model

Water flows through a steel pipe whose outside is kept hot.

```julia
using TRANSFORM, ModelingToolkit, OrdinaryDiffEqBDF
using ModelingToolkit: t_nounits as t, D_nounits as D

water = Water()
n = 5 # volumes along the pipe

@named source = MassFlowSource(medium = water, m_flow = 0.5, T = 300.0)
@named sink = PressureBoundary(medium = water, p = 2.0e5, T = 300.0)
@named pipe = PipeWithWall(
    medium = water, geometry = StraightPipe(diameter = 0.05, length = 2.0), n = n,
    material = SS316(), thickness = 0.005, n_r = 2,
    start = FixedStart(p = 2.0e5, T = 300.0), start_wall = FixedStart(T = 300.0)
)
@named outside = FixedTemperature(T = 350.0, n = n)

@named model = System(
    [
        connect(source.port, pipe.port_a)
        connect(pipe.port_b, sink.port)
        connect(outside.port, pipe.heat_port)
    ], t, [], []; systems = [source, sink, pipe, outside]
)

sys = mtkcompile(model)
prob = ODEProblem(sys, [], (0.0, 60.0))
sol = solve(prob, FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
```

`@named` gives the component the name of its variable. SI units everywhere, temperatures in kelvin.

Every variable can be read from the solution, a state or not:

```julia
sol[sys.pipe.pipe.T[n]]                       # at every step
sol(30.0, idxs = sys.pipe.pipe.T[n])          # at 30 s
sol[sys.pipe.pipe.Q_flow[1]][end]             # heat from the wall into the first volume, at the end
```

## Change a number

Any parameter, however deep, is reached by its path. Nothing has to be passed up through the layers, and nothing is compiled again:

```julia
thicker = remake(prob; p = [sys.pipe.wall.thickness => 0.01, sys.outside.T => 340.0])
sol_thicker = solve(thicker, FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
```

The wall takes its radius from the pipe. Change `sys.pipe.pipe.geometry.diameter` and both follow.

What changes the *equations* is a keyword, and needs compiling again: the medium, a correlation, the number of volumes.

## Let a number vary

A boundary takes an expression in time where it takes a number. This is the "everything is an input" of TRANSFORM:

```julia
@named pulsing = MassFlowSource(medium = water, m_flow = 0.5 + 0.2 * sin(t), T = 300.0)
```

The price is that a number can be changed after compiling and an expression cannot, except for the parameters in it.

## Choose a start

- `FixedStart(p = ..., T = ...)`: the run starts there.
- `SteadyStart(p = ..., T = ...)`: the run starts where nothing changes. The values only say where to search, except the concentrations `C` of traces, which start at the given values.
  Give `solve` the option `initializealg = newton_start()`: the usual search begins with rougher methods, and may stop with a `SingularException`. Where nothing flows, give the pressure of each volume, as in `p = fill(2.0e5, n)`: from one number for all the search begins with a small flow, and may not find back to none.

Each value is a number or a vector with one for each volume. Inside, this is the difference between `initial_conditions` (fixed) and `guesses`; a user can override either in the `ODEProblem`.

To search from somewhere else, make a new `ODEProblem` from the same `sys`, with `sys.pipe.pipe.T_start => ...`. `remake` keeps the old guess. (A `FixedStart` can be changed by either.) The search ends when each balance is met to the `abstol` of `solve`: with 1e-6 that is 1e-8 kg/s and 0.01 W for the fluid and 1e-5 W for the wall. For water, 0.01 W is 0.002 K at a flow of 1 g/s but 2 K at 1 mg/s, so tighten it for very small flows.

```julia
@named steady = PipeWithWall(
    medium = water, geometry = StraightPipe(diameter = 0.05, length = 2.0), n = n,
    material = SS316(), thickness = 0.005,
    start = SteadyStart(p = 2.0e5, T = 310.0), start_wall = SteadyStart(T = 330.0)
)
```

## Water that boils

`Water()` is liquid, boiling water or steam, whichever its pressure and enthalpy say. Nothing in the pipe has to be switched. Here steam condenses to water in a cooled pipe:

```julia
@named condenser = GenericPipe(
    medium = water, geometry = StraightPipe(diameter = 0.02, length = 12.0), n = n,
    heat_transfer = BoilingTube(), start = FixedStart(p = 1.0e6, T = 500.0)
)
@named steam = MassFlowSource(medium = water, m_flow = 0.05, T = 500.0)
@named vessel = PressureBoundary(medium = water, p = 1.0e6, T = 500.0)
@named cooling = FixedTemperature(T = 380.0, n = n)
@named condensing = System(
    [connect(steam.port, condenser.port_a), connect(condenser.port_b, vessel.port), connect(cooling.port, condenser.heat_port)],
    t, [], []; systems = [condenser, steam, vessel, cooling]
)
sys_c = mtkcompile(condensing)
sol_c = solve(ODEProblem(sys_c, [], (0.0, 200.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
sol_c[sys_c.condenser.T[1]][end]              # steam and water together at 10 bar: 453 K
```

- To start or feed it as boiling water, give the enthalpy `h` in place of `T`.
- `BoilingTube()` is the heat transfer for liquid, boiling, the dry wall after it, steam, and condensation. It is for water in a tube, upright or with a fast flow; its text (`?BoilingTube`) says what each part comes from. `TwoRegionNusselt` has no value for boiling water, and the run stops.
- It does not know the critical heat flux. If you give the heat flux, compare it with that limit yourself: above it a real wall gets hundreds of kelvin hotter.
- A pipe without flow that gets a fixed heat flow boils dry and gets hotter until the run stops at 1073 K, the end of the water formulas.
- With hardly any flow (a pressure loss of a few Pa), set `friction = WallFriction(properties = :mean)` and a tolerance of 1e-8. At 1e-6 the error allowed in a pressure of 10 bar is already 1 Pa, and a quarter of such runs got stuck.
- Prefer a `FixedStart` and let the run settle. In a tall boiling pipe a `SteadyStart` did not find its state from half of the guesses tried. It then says so and stops.

## Controllers and signals

A quantity of a component that is a number can also be an expression in time, or `Input()`. Then you say with an equation where it comes from. Here a controller opens a valve so that a tank keeps its pressure:

```julia
@named supply = PressureBoundary(medium = water, p = 10.0e5, T = 300.0)
@named valve = Valve(medium = water, flow = LiquidFlow(2.0e-4), opening = Input())
@named tank = MixingVolume(medium = water, V = 0.5, start = FixedStart(p = 2.0e5, T = 300.0))
@named leak = Valve(medium = water, flow = LiquidFlow(1.0e-4), opening = 0.5)
@named drain = PressureBoundary(medium = water, p = 1.0e5, T = 300.0)
@named pid = Controller(setpoint = ifelse(t < 50, 3.0, 5.0), k = 0.1, Ti = 5.0, y_min = 0, y_max = 1)  # pressures in bar
eqs_p = [
    connect(supply.port, valve.port_a), connect(valve.port_b, tank.port_1), connect(tank.port_2, leak.port_a), connect(leak.port_b, drain.port),
    pid.measurement ~ tank.p / 1.0e5, valve.opening ~ pid.y,
]
@named kept = System(eqs_p, t, [], []; systems = [supply, valve, tank, leak, drain, pid])
sys_kept = mtkcompile(kept)
sol_kept = solve(ODEProblem(sys_kept, [], (0.0, 100.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6, tstops = [50.0])
sol_kept[sys_kept.tank.p][end]                      # 5 bar
```

- One `Controller` does P, PI, PID, limits, feed forward, a negative gain and a reset. Without `Ti` or `Td` it has no such part.
- `Hysteresis(signal = ..., low = ..., high = ...)` is a switch. Put `on = switch.y` into a controller, or use `switch.y` (0 or 1) in any equation. `TrackHold`, `SwitchHold` and `Stopwatch` remember a value or a time.
- Signals are functions of `t`: `rounded_ramp`, `ease`, `exponential_decay`, `pulse_sine`, `Table`. `binary_sequence`, `ternary_sequence` and `cosine_sequence` are test signals.
- The solver does not know when a signal jumps. Give it the times: `tstops = [50.0]`, or `tstops = switch_times(sequence, t_end)`. Without them it can step over a short pulse, and over a switch that goes on and off within one step; `dtmax` helps too.

## Other fluids and solids

```julia
salt = FLiBe()                                # also FLiNaK, KClMgCl2, SolarSalt, Sodium, NaK, Lithium, PbLi, Therminol66 and more
coolant = HeliumXenon(0.72)                   # mole fraction of helium; IdealGas(...) for any gas by numbers
own = Liquid(rho = (1020.0, -0.6), cp = 1900.0, mu = T -> 2.0e-5 * exp(1500 / T), lambda = 0.12, T_ref = 400.0, kappa_T = 8.0e-10) # rho = 1020 - 0.6 T
steel = SS304()                               # also Inconel690, HT9, Graphite, B4C, Concrete, UN, UZr and more
@named loop = GenericPipe(medium = salt, geometry = StraightPipe(diameter = 0.05, length = 2.0), n = 5, start = FixedStart(p = 2.0e5, T = 850.0))
```

Carbon dioxide, helium, nitrogen, hydrogen, R134a and a hundred more come from CoolProp. Install it with `] add CoolProp`; then `using CoolProp` switches on `CoolPropFluid("CarbonDioxide")`.

- TRANSFORM gives most liquids one heat capacity. Here it depends on the temperature wherever the source says so: for Therminol 66 it rises by half from 20 to 250 °C.
- The density of a solid is one number, so that a wall keeps its mass. `SS304_TRACE`, `SS316_TRACE` and the fuels take it at `T_density`, by default 298.15 K. In TRANSFORM it follows the temperature of the wall, or with `use_constantDensity = true` it is that at one temperature, for most in the middle of the range.
- No medium stops a run because a liquid freezes.
- `DIFFUSION`, `SIEVERTS` and `HENRY` hold data for hydrogen and tritium in metals and salts: `DIFFUSION[:H2_SS316](900.0)` is in m²/s.

## Trace substances

Small amounts of other substances travel along in a medium made with `WithTraces`. Give each a name and its usual size, in an amount per kg of fluid:

```julia
borated = WithTraces(water; boron = 1.0e-3, tritium = 1.0e-12)
@named inlet = MassFlowSource(medium = borated, m_flow = 1.0, T = 320.0, C = [2.0e-3, 0.0])
@named line = GenericPipe(medium = borated, geometry = StraightPipe(diameter = 0.05, length = 10.0), n = 5, start = FixedStart(p = 1.0e5, T = 320.0))
@named outlet = PressureBoundary(medium = borated, p = 1.0e5, T = 320.0)
@named dosing = System([connect(inlet.port, line.port_a), connect(line.port_b, outlet.port)], t, [], []; systems = [inlet, line, outlet])
sys_d = mtkcompile(dosing)
sol_d = solve(ODEProblem(sys_d, [], (0.0, 60.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
sol_d[sys_d.line.C[5, 1]][end]                # boron in the last volume: 2 g/kg
```

`C[i, k]` is substance `k` in volume `i`. Everything that is connected needs the same substances, in any order: a port has a variable for each, such as `line.port_a.C_boron`. Radioactive ones, and those that catch neutrons, are under [Fuel that flows with the salt](#fuel-that-flows-with-the-salt).

## Swap a correlation, or write one

```julia
@named pipe2 = GenericPipe(
    medium = LinearLiquid(), geometry = StraightPipe(diameter = 0.05, length = 2.0),
    heat_transfer = ConstantCoefficient(2000.0), start = FixedStart(p = 2.0e5, T = 300.0)
)
```

Any Nusselt number goes into `Nusselt`, as a function of the fluid `f` in a volume. There are ready ones for rods, tube banks, liquid metals, hot gas and others, all with names that begin with `nusselt_`:

```julia
@named pipe4 = GenericPipe(
    medium = Sodium(), geometry = StraightPipe(diameter = 0.01, length = 1.0),
    heat_transfer = Nusselt(f -> nusselt_kazimi_carelli(f.Re, f.Pr, 1.2)), start = FixedStart(p = 2.0e5, T = 700.0)
)
own = Nusselt(f -> laminar_turbulent(f.Re, 4.36, 0.025 * f.Re^0.8 * f.Pr^0.4))
```

Without a pipe, `convection` gives the coefficient of any of these options, and `free_convection` and `gas_layer` are for a fluid that only its weight moves:

```julia
@named air_gap = HeatConductance(UA = (T_a, T_b) -> 0.5 * gas_layer(IdealGas(M = 0.02897, cp = 1006.0, mu = 1.85e-5, lambda = 0.026), 1.0e5, T_a, T_b, 0.02; height = 1.0))
```

Friction is as open: any function of the Reynolds number and the relative roughness goes into `WallFriction`. Channels of another shape, with sizes that change along the way, and standard pipes are a `geometry`:

```julia
slot = CrossSection(:rectangle; width = 0.02, height = 0.005)   # also :annulus, :ellipse, :triangle, :trapezoid, :sector
@named channel = GenericPipe(
    medium = water, geometry = FlowChannel(slot; length = 2.0), friction = WallFriction(slot), # knows the laminar flow in a slot
    heat_transfer = ConstantCoefficient(2000.0), start = FixedStart(p = 2.0e5, T = 300.0)
)
diffuser = FlowChannel(area = [0.001, 0.002, 0.003], perimeter = [0.11, 0.16, 0.2], length = 0.5)  # a value for each of n = 3 volumes
smooth = WallFriction((Re, Delta) -> 0.184 / Re^0.2)
wires = WallFriction(wire_wrap_friction(rod = 8.0e-3, wire = 1.0e-3, lead = 0.2))               # rods with a wire around them
six_inch = standard_pipe("6", "40")
```

An option whose numbers are parameters of the model needs a type for its numbers and a method for its formula:

```julia
Base.@kwdef struct PowerLaw <: AbstractHeatTransfer
    C::Float64 = 0.023
    exponent::Float64 = 0.8
end

TRANSFORM.Fluid.heat_transfer_coefficient(::PowerLaw, parameters, f) =
    parameters.C * f.Re^parameters.exponent * f.Pr^0.4 * f.lambda / f.diameter

@named pipe3 = GenericPipe(
    medium = water, geometry = StraightPipe(diameter = 0.05, length = 2.0),
    heat_transfer = PowerLaw(C = 0.025), start = FixedStart(p = 2.0e5, T = 300.0)
)
```

Its numbers are parameters like any other, at `pipe3.heat_transfer.C`. A formula with `if`, or a long one, goes into a function of its own with `@register_symbolic`, as in `internal_flow.jl`. A medium works the same way: a type, `fluid_state` and `enthalpy`.

## Write a component

A tank that is always full and well stirred:

```julia
using TRANSFORM.Fluid: FluidPort
using TRANSFORM.Utilities: semi_linear

@component function StirredTank(; name, medium, volume, p_start = 1.0e5, T_start = 300.0)
    @named port_a = FluidPort()
    @named port_b = FluidPort()
    pars = @parameters volume = volume p_start = p_start T_start = T_start
    vars = @variables h(t) T(t)
    fluid = fluid_state(medium, port_a.p, h)
    eqs = [
        port_a.p ~ port_b.p
        port_a.m_flow + port_b.m_flow ~ 0 # the density hardly changes
        port_a.h_outflow ~ h
        port_b.h_outflow ~ h
        T ~ fluid.T
        fluid.rho * volume * D(h) ~
            semi_linear(port_a.m_flow, instream(port_a.h_outflow), h) +
            semi_linear(port_b.m_flow, instream(port_b.h_outflow), h)
    ]
    return System(
        eqs, t, vars, pars; name, systems = [port_a, port_b],
        initial_conditions = [h => enthalpy(medium, p_start, T_start)]
    )
end

@named feed = MassFlowSource(medium = water, m_flow = 1.0, T = 320.0)
@named tank = StirredTank(medium = water, volume = 0.1)
@named drain = PressureBoundary(medium = water, p = 1.0e5, T = 300.0)
```

An equation is written with `~`; `=` is Julia's assignment. Arrays of equations are ordinary Julia arrays, so a loop over volumes is an ordinary loop.

## Connect volumes to resistances

As in TRANSFORM, an end of a pipe either sets the pressure (a volume is there) or the flow (a resistance is there): `pressure_at_a` and `pressure_at_b`. Alternate them. The pipe's default, pressure at `a` and flow at `b`, lets pipes follow one another.

Two volumes directly joined also run: ModelingToolkit removes one state. It then warns that there are more start values than states ("initialization system is overdetermined"), and the two start pressures must agree. Two resistances directly joined give an algebraic equation that is solved in every step.

Where three or more ports meet, ModelingToolkit smooths the mixing below 1e-4 kg/s, and the mixture is then wrong: 0.01 and 0.03 g/s at 100 and 200 kJ/kg gave 152 instead of 175. Put a volume at a joint whose flows may be that small or stop:

```julia
@named tee = MixingVolume(medium = water, V = 0.001, n = 3, start = FixedStart(p = 1.0e5, T = 300.0))
```

It has the ports `tee.port_1` to `tee.port_3`, which all set the pressure. `heights` tells how high each is, and `heat_port = true` adds a port for heat.

## Tanks, drums and condensers

A `Tank` holds one liquid with gas above it. Its shape gives the level, and each port has a height:

```julia
@named reservoir = Tank(;
    medium = water, shape = UprightCylinder(diameter = 2, height = 4), level_start = 1.5, start = FixedStart(p = 1.0e5, T = 300.0),
    ports = (feed = 3.5, outlet = 0.0),
)
# connect to reservoir.port_feed and reservoir.port_outlet
```

The shapes are `UprightCylinder`, `LyingCylinder`, `TankShape` (a table of areas) and `Drum` (pieces with round ends). `V_inside` is the room that tubes take. With `n_gas = 1` the gas is closed in and is pressed together. An `openings = (outlet = 0.1,)` lets a port run dry; without it the run stops when liquid would leave above the level.

With steam above its own water there are two choices:

| | `EquilibriumVessel` | `TwoRegionVessel` |
|:--|:--|:--|
| water and steam | at one temperature | each with its own |
| for | condensers, deaerators, feedwater heaters | pressurizers, boiler drums |
| TRANSFORM | `Condenser`, `Deaerator`, `Pressurizer_Simple` | `Pressurizer`, `BoilerDrum` |

Their ports have a place, and the place says what leaves and where that goes which enters:

```julia
@named pressurizer = TwoRegionVessel(;
    medium = water, shape = Drum(diameter = 2, height = 1), level_start = 1.5, p_start = 155.0e5,
    ports = (surge = InLiquid(), spray = Spray(), relief = InSteam()), heat_ports = true,
)
# heaters at pressurizer.heat_liquid
```

A wall is a part of its own. For a `TwoRegionVessel` give `wall = (liquid = 200, steam = 200)`, the heat transfer coefficients inside, and join a `HeatCapacitor` to its port `wall`. For a heat loss join a `HeatConductance` to that.

A condenser is an `EquilibriumVessel` with a bundle of tubes at its `heat_port`:

```julia
n_tubes, d_i, d_o = 1800, 0.016, 0.020
@named shell = EquilibriumVessel(;
    medium = water, shape = LyingCylinder(diameter = 3, length = 5, V_inside = n_tubes * π / 4 * d_o^2 * 5), level_start = 0.4, p_start = 1.2e4, heat_port = true,
)
@named outside = HeatConductance(UA = 3000 * n_tubes * π * d_o * 5)
@named tubes = PipeWithWall(;
    medium = water, geometry = StraightPipe(diameter = d_i, length = 5), thickness = (d_o - d_i) / 2, material = SS316(), n_parallel = n_tubes,
    start = FixedStart(p = 2.0e5, T = 290.0), start_wall = FixedStart(T = 300.0), pressure_at_b = false,
)
@named exhaust = MassFlowSource(medium = water, m_flow = 5, h = 2.4e6)
@named condensate = MassFlowSource(medium = water, m_flow = -5, h = 2.0e5)
@named river = MassFlowSource(medium = water, m_flow = 300, T = 290)
@named river_back = PressureBoundary(medium = water, p = 1.0e5, T = 300)
eqs = [
    connect(exhaust.port, shell.port_feed), connect(shell.port_drain, condensate.port), connect(shell.heat_port, outside.port_a), connect(outside.port_b, tubes.heat_port),
    connect(river.port, tubes.port_a), connect(tubes.port_b, river_back.port),
]
@named plant = System(eqs, t, [], []; systems = [shell, outside, tubes, exhaust, condensate, river, river_back])
sys_v = mtkcompile(plant)
sol_v = solve(ODEProblem(sys_v, [], (0.0, 600.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
sol_v[sys_v.shell.p][end]   # 7.8 kPa
```

An `IdealCondenser` keeps its pressure and tells the heat that takes. A `Thermocline` is a full tank with hot liquid above cold. `MixingVolume(; separator = 0.95, ...)` takes water out of wet steam.

## Valves

One component, `Valve`, with the law of the flow as an option:

```julia
area = flow_area(m_flow = 1.3, dp = 2.0e5, rho = 950.0)  # from one known point of the open valve; or flow_area_Kv(Kv)
@named control = Valve(medium = water, flow = LiquidFlow(area), opening = min(1, t / 10), characteristic = equal_percentage)
@named relief = Valve(medium = water, flow = GasFlow(1.0e-4))               # steam, which expands and may choke
@named letdown = Valve(medium = water, flow = VaporizingFlow(1.0e-4))        # hot water that boils inside and chokes
@named orifice = Valve(medium = water, flow = LinearFlow(1.0e4), check = true)  # 1e4 Pa for each kg/s, one way only
```

`CheckValve(; medium)` lets fluid pass one way and takes 100 Pa while open. If a one-way valve stops the solver, take the setting for flows that stop under [Solvers and tolerance](#solvers-and-tolerance).

A valve sets the flow at both ends, so put something that sets the pressure on each side. `opening` is a number or an expression. Where it jumps, name the times: `solve(...; tstops = [3.0, 4.0])`. The solver may otherwise step over a valve that opens from 3 to 4 s and never see it. The same holds for every other value that jumps, and for a short push on a model at rest, where a `dtmax` helps too. Heat that jumps can stop the solver where water boils, because the temperature of the wall must then jump too: let it change within a millisecond or more instead. Water that turns to steam inside a valve (`ValveVaporizing`) is not there yet: `LiquidFlow` does not limit its flow.

## Bends and other fittings

One component, `Fitting`, with the pressure loss as an option:

```julia
@named bend = Fitting(medium = water, loss = Bend(diameter = 0.05, angle = π / 2))          # radius 1.5 diameters
@named nozzle = Fitting(medium = water, loss = Cone(diameter_a = 0.05, diameter_b = 0.03, half_angle = deg2rad(10)))
@named step = Fitting(medium = water, loss = SuddenChange(diameter_a = 0.03, diameter_b = 0.05))
@named plate = Fitting(medium = water, loss = FixedLoss(orifice_loss(0.36); diameter = 0.05)) # holes of 36 % of the pipe
@named inlet = Fitting(medium = water, loss = FixedLoss(0.5; K_back = 1.0, diameter = 0.05), dheight = 2.0) # from a vessel, 2 m up
```

`PipeLoss(diameter = 0.05, length = 3.0, K = 1.5)` is a whole pipe as one resistance, and `MixingVolume(; n = 3, losses = TeeLosses(diameter = 0.05), ...)` a tee whose losses depend on how the flow divides. `FixedLoss` takes any coefficient K from a handbook. If you know the loss at one flow instead, a `Valve` with `LiquidFlow(flow_area(; m_flow, dp, rho))` has the same square law as TRANSFORM's `NominalLoss`; at small pressure losses each rounds it in its own way. Like a valve, a fitting sets the flow at both ends.

## Sensors

Most need none: every variable of a model can be read after the run (`sol[sys.tank.T]`, `sol[sys.pump.port_b.p - sys.pump.port_a.p]`) and used in an equation. For the temperature and the other properties of what flows *between* two components, put a sensor there:

```julia
@named outlet_sensor = FluidSensor(medium = water)   # m_flow, V_flow, p, T, h, rho, and C of a medium with traces; with_entropy = true adds s
```

Its value can drive another component, as in `opening = max(0, min(1, (outlet_sensor.T - 300) / 50))`.

## Pumps

```julia
head = QuadraticHead(V_flow = 0.01, head = 20.0)              # or HeadCurve(V_flows, heads), through points
@named circulator = Pump(medium = water, head = head, efficiency = 0.7, speed = max(0.0, 1 - t / 60))
watts = PowerCurve([0.0, 0.01, 0.015], [2.0e3, 3.0e3, 3.3e3]; rho = 996.0)
@named measured = Pump(medium = water, head = head, power = watts, check = true, n_parallel = 2)
@named dosing_pump = MassFlowPump(medium = water, m_flow = 0.2)
```

`speed` is a part of the nominal one. Flow, head and power follow it by the affinity laws, down to a pump at rest, which is then a resistance. (Near rest the resistance is rounded, so the laws do not hold exactly: for a `QuadraticHead` below some percent of the nominal flow, for a `HeadCurve` below some percent of the nominal speed.) The curves are fixed when the model is compiled; `speed` and `efficiency` can be changed after. A pump has no volume: put one on each side, or a boundary. An `efficiency` holds while the pump pushes forward. For a running pump whose flow turns back or stops, give a `PowerCurve`.

### A shaft, and a pump that trips

With `speed = Shaft(w_nominal)`, in rad/s, the pump has a port `shaft`. Motors, inertias and gears for it are in ModelingToolkitStandardLibrary, which has most of what `Modelica.Mechanics` has. `FluidInertia` keeps the water moving for a while; without it the flow follows the speed at once.

```julia
using ModelingToolkitStandardLibrary.Mechanical.Rotational: Inertia, Torque
@named a = PressureBoundary(medium = water, p = 2.0e5, T = 300.0)
@named b = PressureBoundary(medium = water, p = 2.5e5, T = 300.0)
@named line = FluidInertia(medium = water, length = 50.0, area = 0.01, m_flow_start = 9.0, check = true)
@named friction = Fitting(medium = water, loss = FixedLoss(100.0; area = 0.01))
@named tripped = Pump(medium = water, head = head, power = watts, speed = Shaft(150.0))
@named flywheel = Inertia(J = 1.0, phi = 0.0, w = 140.0)
@named motor = Torque()
@named trip = System(
    [
        connect(a.port, line.port_a), connect(line.port_b, friction.port_a), connect(friction.port_b, tripped.port_a), connect(tripped.port_b, b.port),
        connect(motor.flange, flywheel.flange_a), connect(flywheel.flange_b, tripped.shaft),
        motor.tau.u ~ 20 * max(0, min(1, 5 - t)),   # off within a second from 4 s on
    ], t, [], []; systems = [a, b, line, friction, tripped, flywheel, motor]
)
sys_t = mtkcompile(trip)
sol_t = solve(ODEProblem(sys_t, [], (0.0, 60.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
```

`check = true` in the inertia stands for a check valve in the line. Next to an inertia use this, and not a one-way valve or a pump with `check`: both would set the flow, and in trials every such run stopped. Without a check the water flows back through the slow pump, and then its power is not that of a real one.

### A pump driven backwards

A curve from the maker ends at zero flow. After a trip the water may turn round and drive the pump, which slows down, stops and runs backwards as a turbine. `PumpMap` knows all of this from a pump of the same kind, for which it takes the nominal point, and if you have them the curves too:

```julia
V_flow, lift = 0.05, 30.0                                      # m³/s and m at the nominal speed of 150 rad/s
specific_speed(150.0, V_flow, lift)                            # 25: nearest to the set :radial, which has 35
map = PumpMap(:radial; V_flow, head = lift, efficiency = 0.8, rho = 996.0)
@named backwards = Pump(medium = water, head = map, speed = Shaft(150.0))

# with the maker's curve: the head at three flows, and the efficiency there
map = PumpMap(:radial; V_flow, head = lift, rho = 996.0, curve = HeadCurve([0.0, 0.05, 0.075], [36.0, 30.0, 20.0]), efficiency = [0.5, 0.8, 0.7])
```

It has the head and the torque, so the pump takes neither `efficiency` nor `power`. Friction in the bearings is a part of its own on the shaft. The other sets are `:mixed`, `:axial`, `:bingham`, `:loft`, `:semiscale` and `:westinghouse`.

To find the speed for a wanted flow or pressure, leave it open and give one equation more:

```julia
@named regulated = Pump(medium = water, head = map, speed = Input())
wanted = regulated.port_b.p ~ 6.0e5                            # among the equations of the system around it
```

`PressurePump(medium = water, dp = 2.0e5)` only holds a pressure and knows nothing of head or power. `Compressor(medium = gas, efficiency = 0.8, p_ratio = 3)` is for gases. `suction_head(medium, p, T)` is the height left before the pump until the water boils in it. `resized(head, 1.1)` gives the curves with an impeller 10 % wider.

## Many equal pipes

`n_parallel = 100`: the ports carry the flow of all hundred, everything inside is one pipe.

## More that a pipe can do

Steam runs ahead of the water it is mixed with. `slip` says by how much, as a number, an expression, or a function of both densities. The pipe then holds more water than the flow through it would suggest; once nothing changes any more, what leaves at the same flow and heat is the same. `Q_gen` is heat made in the fluid itself, in W, one value or one for each volume.

```julia
@named riser = GenericPipe(medium = water, geometry = StraightPipe(diameter = 0.05, length = 4.0), n = 4, slip = (rho_l, rho_v) -> cbrt(rho_l / rho_v), Q_gen = 4.0e4, start = FixedStart(p = 7.0e6, h = 1.27e6))
```

The other options are for special cases: `axial_conduction` for liquid metal at rest, `trace_gen` for a substance that is made or decays, and `mass_transfer` for one that passes through the wall. The last gives the pipe one more port, such as `mole_tritium`, to join to a `Conduction` with `diffusing = (tritium = ...,)`:

```julia
salt = WithTraces(LinearLiquid(rho_ref = 1900.0, cp = 2400.0, mu = 5.0e-3, lambda = 1.0); tritium = 1.0e-6)
through_wall = MassTransfer(sherwood = f -> laminar_turbulent(f.Re, 3.66, nusselt_dittus_boelter(f.Re, f.Sc)), diffusion = DIFFUSION[:T2_FLiBe], per_mole = 0.003)
@named loop_pipe = GenericPipe(medium = salt, geometry = StraightPipe(diameter = 0.02, length = 3.0), n = 5, mass_transfer = (tritium = through_wall,), start = FixedStart(p = 2.0e5, T = 900.0, C = 1.0e-6))
```

`PipeWithWall` takes a tuple for a wall of several layers, from the inside out: `material = (steel, wool), thickness = (0.003, 0.04)`.

A long pipe in which a change of temperature should arrive late and sharp needs many volumes. `PlugFlowPipe(; medium, V)` needs none: what enters leaves unchanged when its turn comes, also if the flow turns on the way. It has no friction and no heat transfer; put a `Fitting` next to it.

## Heat in solids

`Conduction` is a wall, a rod or a ball, divided in one, two or three directions. Give it a shape, `Box`, `Cylinder` or `Sphere`, and the number of cells along each direction. Its ports are the faces that you name: `a1` is where direction 1 begins and `b1` where it ends. Here fuel makes heat along its height, and its surface is cooled:

```julia
power(z) = 3.0e8 * sin(pi * z)
@named rod = Conduction(
    material = UO2(), geometry = Cylinder(r_outer = 0.004, length = 2.0), n = (5, 1, 10), ports = (:b1,),
    q = [power((k - 0.5) / 10) for i in 1:5, j in 1:1, k in 1:10], start = FixedStart(T = 600.0)
)
@named film = HeatConductance(UA = 3.0e4 * 2pi * 0.004 * 2.0, n = 10)
@named coolant = FixedTemperature(T = 580.0, n = 10)
@named cooled = System([connect(rod.port_b1, film.port_a), connect(film.port_b, coolant.port)], t, [], []; systems = [rod, film, coolant])
sys_r = mtkcompile(cooled)
sol_r = solve(ODEProblem(sys_r, [], (0.0, 100.0)), FBDF())
sol_r[sys_r.rod.T[1, 1, 5]][end]   # near the axis, at half height
```

- `q` may be a number, an expression in time, a function of the temperature or an array of these.
- A full circle, as in `n = (5, 12, 1)`, is closed.
- `diffusing = (hydrogen = DIFFUSION[:H2_SS316],)` lets a substance move through the same cells. It has ports of its own, `hydrogen_a1` and so on; `FixedConcentration`, `MassConductance` and `SolubilityInterface` connect to them.
- For a steady wall with heat flow in one direction, a constant conductivity and the same heat source everywhere one cell is exact. The default scheme of TRANSFORM needs more cells.
- After a sudden change at a surface, a coarse cell next to it can at first move a little the wrong way. Make the cells at that surface thin, and each next one at most about three times as thick.

A wall that stores no heat is a `HeatConductance(UA = conductance(Cylinder(r_inner = 0.01, r_outer = 0.012, length = 2.0), 15.0))`. Surfaces far apart in temperature exchange heat by `Radiation`, and `fin_efficiency(StraightFin(L = 0.02, th = 0.001), alpha, lambda)` tells how much a fin helps. `SharedArea` lays zones of changing size, such as water and steam in a tank, along a wall.

## Heat exchangers

`SimpleHX` is for an exchanger of which you know the conductance `UA`, not the construction:

```julia
@named cooler = SimpleHX(
    medium_1 = water, medium_2 = water, UA = 2000.0, V_1 = 0.005, V_2 = 0.005,
    start_1 = FixedStart(p = 2.0e5, T = 350.0), start_2 = FixedStart(p = 2.0e5, T = 300.0)
)
@named hot = MassFlowSource(medium = water, m_flow = 1.0, T = 350.0)
@named cold = MassFlowSource(medium = water, m_flow = 1.5, T = 300.0)
@named hot_out = PressureBoundary(medium = water, p = 2.0e5, T = 350.0)
@named cold_out = PressureBoundary(medium = water, p = 2.0e5, T = 300.0)
@named cooling_water = System(
    [
        connect(hot.port, cooler.port_a1), connect(cooler.port_b1, hot_out.port),
        connect(cold.port, cooler.port_a2), connect(cooler.port_b2, cold_out.port),
    ], t, [], []; systems = [cooler, hot, cold, hot_out, cold_out]
)
sys_x = mtkcompile(cooling_water)
sol_x = solve(ODEProblem(sys_x, [], (0.0, 200.0)), FBDF(); reltol = 1.0e-6, abstol = 1.0e-6)
sol_x[sys_x.cooler.Q_flow][end]               # W, from fluid 1 to fluid 2
sol_x[sys_x.cooler.side_1.T[10]][end]         # in the last volume, where fluid 1 leaves; 10 volumes unless you give `n`
```

The fluids are two `GenericPipe`s and may differ. To change the conductance after compiling, set `sys_x.cooler.conductance.UA`. It may also be an expression, for an exchanger that fouls or that is switched on.

**If you know the construction**, a `HeatExchanger` calculates the heat transfer from it. It has one group of settings for the tubes and one for the shell:

```julia
@named boiler = HeatExchanger(
    tube = (
        medium = water, geometry = StraightPipe(diameter = 0.015, length = 6.0), material = SS316(), thickness = 0.002,
        heat_transfer = BoilingTube(), start = FixedStart(p = 1.0e6, T = 440.0),
    ),
    shell = (medium = water, geometry = Shell(diameter = 0.15, length = 6.0), start = FixedStart(p = 1.5e7, T = 560.0)),
    n = 10, n_tubes = 20, fouling = 5.0e-5
)
```

`tube` takes what a `PipeWithWall` takes and describes one tube, `shell` takes what a `GenericPipe` takes. The `Shell` is the empty one: the tubes are taken off its area. `fouling` is the resistance of a layer around the tubes in m²·K/W, the unit of the tables in handbooks. The ports are `port_a_tube`, `port_b_tube`, `port_a_shell` and `port_b_shell`; from a to b the two fluids flow against each other, unless you set `counter_flow = false`. After compiling, `boiler.tube.pipe.geometry.diameter` and the like change the shell with them.

- The correlations are for a flow along the tubes. Baffles make it cross them: give the shell one `BaffledShell(...)` with the sizes of the bundle, both as `friction` and as `heat_transfer`. It keeps these sizes: if you change the tubes of a compiled exchanger, build it again.
- Each fluid is a row of mixed volumes, so too few of them transfer too little heat. Try `2n`.
- The wall has two nodes across. With tubes of 20 mm and a wall of 3 mm the heat was 0.4 % above the solution by hand, and 0.03 % with `n_r = 8`.

**Plates and printed circuits** are a `PlateHX`, two sets of channels with a flat wall between them. `plate_channels` and `printed_channels` give the sizes for the usual stacks:

```julia
sizes = plate_channels(height_1 = 0.004, height_2 = 0.006, width = 0.2, length = 0.5, thickness = 5.0e-4, n_1 = 20, n_2 = 20)
@named plates = PlateHX(
    side_1 = (; sizes.side_1..., medium = water, heat_transfer = TwoRegionNusselt(), start = FixedStart(p = 2.0e5, T = 350.0)),
    side_2 = (; sizes.side_2..., medium = water, heat_transfer = TwoRegionNusselt(), start = FixedStart(p = 2.0e5, T = 300.0)),
    wall = (; geometry = sizes.wall, material = SS316())
)
```

**For a first estimate**, or an exchanger that answers at once, take the effectiveness of the arrangement. The same formulas size it:

```julia
C_cold, C_hot = 1.2 * 4180, 2.0 * 4310                              # W/K: flow times heat capacity
part = (80 - 20) / (160 - 20)                                       # of the most that is possible: water from 20 to 80 °C, heated by water of 160 °C
NTU = transfer_units(CounterFlow(), part, C_cold / C_hot)
area = NTU * C_cold / 640                                           # m², for 640 W/(m²·K)
@named heater = EffectivenessHX(medium_1 = water, medium_2 = water, UA = 640 * area, arrangement = CounterFlow())
```

The arrangements are `CounterFlow()`, `ParallelFlow()`, `ShellPasses(n)` and `CrossFlow(mixed = ...)`. `effectiveness` is the inverse of `transfer_units`, and `log_mean` the log mean temperature difference.

## A reactor core

A `CoreChannel` joins three things that exist on their own too: `GenericPipe` for the coolant, `FuelRod`, and `PointKinetics` for the power. Each has its group of settings:

```julia
@named core = CoreChannel(
    coolant = (medium = water, geometry = RodLattice(pitch = 0.0126, length = 3.66), start = FixedStart(p = 1.55e7, T = 575.0)),
    fuel = (layers = [Layer(UO2(), 0.0041, 4), Layer(HeliumGap(), 8.0e-5), Layer(ZrNb(), 5.7e-4, 2)], start = FixedStart(T = 700.0)),
    kinetics = (Q_nominal = 1.0e8, decay_heat = TRACE_DECAY_HEAT),
    n = 5, n_parallel = 10_000, alpha_fuel = -2.5e-5, alpha_coolant = -3.0e-4
)
```

- This is one rod with the water around it, ten thousand times. `RodDuct` is a bundle in a duct, with `n_rods` in each. The layers go from the inside out: material, thickness in m, nodes.
- `rho` in `kinetics` is the reactivity from outside, such as that of control rods: a number or an expression. The temperatures add `alpha_fuel` and `alpha_coolant` for each kelvin.
- The core is critical at the start: a constant `core.kinetics.rho_critical` makes up for everything else, so you need no reference temperatures as long as the coefficients are constant. Set `critical = false` and give them if you know them.
- `core.kinetics.Q_total` is the power with the decay heat, `core.fuel.T_fuel` and `core.T_coolant` are the temperatures that count for the reactivity.
- An absorber in the coolant, such as boron, does not change the reactivity yet, and a heated duct wall is not there.
- To give the power yourself, set `Q_fission` in `kinetics`. `shares` is its shape along the rods.

A whole plant, with a pump, a steam generator, a tank whose pressure is held, and the turbine of the next section with its generator at the grid:

```julia
@named main_pump = Pump(medium = water, head = QuadraticHead(V_flow = 0.8, head = 10.0), efficiency = 0.8)
@named generator = SimpleHX(
    medium_1 = water, medium_2 = water, UA = 4.0e6, V_1 = 5.0, V_2 = 5.0, R_1 = 100.0,
    start_1 = FixedStart(p = 1.55e7, T = 575.0), start_2 = FixedStart(p = 6.0e6, h = 1.5e6)
)
@named surge_tank = MixingVolume(medium = water, V = 5.0, n = 3, start = FixedStart(p = 1.55e7, T = 565.0))
@named surge = Valve(medium = water, flow = LinearFlow(1.0e4))
@named pressurizer = PressureBoundary(medium = water, p = 1.55e7, T = 575.0)
@named feedwater = MassFlowSource(medium = water, m_flow = 57.0, T = 500.0)
@named steam_header = MixingVolume(medium = water, V = 20.0, start = FixedStart(p = 6.0e6, h = 2.75e6))
@named steam_turbine = Turbine(
    medium = water, flow = Stodola(stodola_area(m_flow = 57.0, p_in = 6.0e6, p_out = 7.0e3, rho = 31.0)), efficiency = 0.85, moisture = 1,
    admission = 0.95 + 0.05 * max(0, min(1, (t - 1000) / 10)), shaft = Shaft(2π * 50)   # it opens its last nozzles at 1000 s
)
@named condenser_inlet = PressureBoundary(medium = water, p = 7.0e3, h = 2.0e6)
@named machine = Generator(efficiency = 0.98)
@named grid = Grid(f = 50)
@named plant = System(
    [
        connect(main_pump.port_b, core.port_a), connect(core.port_b, generator.port_a1), connect(generator.port_b1, surge_tank.port_1), connect(surge_tank.port_2, main_pump.port_a),
        connect(pressurizer.port, surge.port_a), connect(surge.port_b, surge_tank.port_3),
        connect(feedwater.port, generator.port_a2), connect(generator.port_b2, steam_header.port_1),
        connect(steam_header.port_2, steam_turbine.port_a), connect(steam_turbine.port_b, condenser_inlet.port),
        connect(steam_turbine.shaft, machine.shaft), connect(machine.port, grid.port),
    ], t, [], []; systems = [core, main_pump, generator, surge_tank, surge, pressurizer, feedwater, steam_header, steam_turbine, condenser_inlet, machine, grid]
)
sys_p = mtkcompile(plant)
sol_p = solve(ODEProblem(sys_p, [], (0.0, 3000.0)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7, tstops = [1000.0], dtmax = 50.0)
sol_p([990.0, 3000.0], idxs = [sys_p.core.kinetics.Q_total, sys_p.grid.port.W])   # W
```

Nothing tells the core to make more power. When the turbine takes more steam, the pressure in the steam generator falls by 1.6 bar and its water boils at a lower temperature. So the loop cools, colder water adds reactivity, and the power of the core rises by 4 % until its temperatures balance again. The steam gets drier, and the grid gets 7 % more.

- **A reactor at rest gives the solver nothing to see**, so it can step over a short push. Name its times in `tstops` and limit the steps with `dtmax`, as above, whenever `rho` changes for a while.
- For a steady start use `SteadyStart` for coolant and fuel. It was found in all of 225 trials with liquid water, with the flow in either direction. Where the water boils use `FixedStart`.
- If the flow may stop, give the coolant `heat_transfer = BoilingTube()`. The run ends where the steam reaches 1073 K. Some cores that start without flow need the solver `careful` of the next section.
- A core that is shut down for long needs a source of neutrons, `Q_external`, and a small `abstol`: its fission power can fall below a part in 10⁹.
- `nuclides = iodine_and_xenon(), fissile = (V = ..., Sigma_f = ...)` adds the xenon, `absorbers` of `CoreChannel` the boron in its coolant, and `history` starts precursors and decay heat from the power of the days before.

## Fuel that flows with the salt

`Nuclides` is a list of what decays, catches neutrons and turns into something else. There are ready ones, such as `iodine_and_xenon()`, `TRITIUM` or `fission_products_91()`, and `merge` joins them. In a molten salt the list travels along as trace substances, in atoms per kg. `FuelSaltChannel` is a core through which the fuel itself flows; outside of it, tell each pipe and tank that the nuclides decay there too:

```julia
list = merge(Nuclides(TRACE_PRECURSORS), iodine_and_xenon())       # precursors of the delayed neutrons, and xenon
fuel_salt = WithTraces(FLiBe(), list)
salt_start = FixedStart(p = 2.0e5, T = 900.0)
decays = (; trace_gen = decaying(list), Q_gen = decay_heating(list))
@named salt_core = FuelSaltChannel(
    salt = (; medium = fuel_salt, geometry = StraightPipe(diameter = 0.05, length = 2.0), start = salt_start), n = 4, n_parallel = 10, nuclides = list,
    kinetics = (; Q_nominal = 1.0e6, Q_fission = 1.0e6, fissile = (; Sigma_f = 2.0))   # 1 MW, given; without Q_fission the reactivity sets it
)
@named salt_inlet = MassFlowSource(medium = fuel_salt, m_flow = 50.0, T = 900.0)
@named salt_line = GenericPipe(; medium = fuel_salt, geometry = StraightPipe(diameter = 0.1, length = 6.0), n = 6, start = salt_start, pressure_at_a = false, decays...)
@named salt_outlet = PressureBoundary(medium = fuel_salt, p = 2.0e5, T = 900.0)
@named salt_run = System([connect(salt_inlet.port, salt_core.port_a), connect(salt_core.port_b, salt_line.port_a), connect(salt_line.port_b, salt_outlet.port)], t, [], []; systems = [salt_inlet, salt_core, salt_line, salt_outlet])
sys_f = mtkcompile(salt_run)
sol_f = solve(ODEProblem(sys_f, [], (0.0, 100.0)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7)
sol_f[sys_f.salt_line.C[6, 1]][end]           # atoms per kg of the longest-lived precursor at the end of the line
```

A gas that leaves the salt goes through these two. A `TraceSeparator` takes substances out, or hands them to a second fluid, its `carrier`. An `AdsorberBed`, such as one of charcoal, holds them back until they have decayed, and is heated by that:

```julia
xenon = Nuclides(Xe135 = (lambda = log(2) / 32760, w_near = 9.1e-14))
off_gas = WithTraces(IdealGas(), xenon)
@named dirty = MassFlowSource(medium = off_gas, m_flow = 1.0e-3, T = 300.0, C = [1.0e16])
@named filter = TraceSeparator(medium = off_gas, share = (Xe135 = 0.5,))
@named charcoal = AdsorberBed(medium = off_gas, nuclides = xenon, K = (Xe135 = 0.5,), mass = 2000.0, R = 1.0e5, n = 5, start = FixedStart(T = 300.0))
@named stack = PressureBoundary(medium = off_gas, p = 1.0e5, T = 300.0)
@named clean = System([connect(dirty.port, filter.port_a), connect(filter.port_b, charcoal.port_a), connect(charcoal.port_b, stack.port)], t, [], []; systems = [dirty, filter, charcoal, stack])
sys_g = mtkcompile(clean)
sol_g = solve(ODEProblem(sys_g, [], (0.0, 3600.0)), FBDF(); reltol = 1.0e-7, abstol = 1.0e-7)
sol_g[sys_g.charcoal.C[6, 1]][end]
```

What gets out gives a dose: `gamma_dose_rate(activity, energy, distance)`, `tissue_dose_rate` and `beam_dose_rate`, in Gy/s.

## Turbines and generators

```julia
design = (m_flow = 50.0, p_in = 6.0e6, p_out = 1.5e6, rho = density(water, 6.0e6, enthalpy(water, 6.0e6, 700.0)))
@named wheel = Turbine(medium = water, flow = Stodola(stodola_area(; design...)), efficiency = 0.85)      # its power is wheel.W
@named governed = Turbine(
    medium = water, flow = Stodola(stodola_area(; design...)), efficiency = 0.85, moisture = 1,  # 1 % of water in the steam takes 1 % off the efficiency
    admission = min(1, 0.5 + t / 100), shaft = Shaft(2π * 50), delay = [0.3 => 0.3, 0.7 => 7.0]     # the part behind a reheater follows later
)
@named train = MultiStageTurbine(medium = water, p = [6.0e6, 1.5e6, 1.0e5], m_flow = [50.0, 42.0], T = 700.0, efficiency = 0.85, V_tap = 0.5)
@named gas_wheel = Turbine(medium = IdealGas(), flow = Stodola(0.01), efficiency = 0.9)
```

- A turbine has no volume and sets the flow at both ends. Put a `MixingVolume` or a boundary on each side.
- `MultiStageTurbine` has a port `tap_1`, `tap_2` and so on between its stages for steam that is taken out. It sizes each stage for the state in which the steam gets there by design. In TRANSFORM you give these temperatures, and wrong ones shift all pressures.
- With `shaft = Shaft(w_nominal)` the turbine gives its full power from that speed on, and below it a torque that rises to about twice the nominal one at rest. Join the `shaft` to a `Generator`, and with an `Inertia(J = ...)` if the speed is free.
- The electrical side has ports with a frequency and a power: `Generator`, `Grid`, `PowerSource` (a load if negative), `Battery`. A `Grid` holds the speed, unless it has a `droop`. A generator and loads without a grid run at the speed that their powers leave them, so something must govern the turbine: without it the speed rises or falls as long as the powers differ.

## Solvers and tolerance

Start with `FBDF()` and `reltol = abstol = 1e-6`. Dymola's usual 1e-4 is not enough here: one pipe with a wall was 1.3 K off at 1e-3 and 0.03 K at 1e-4, and took longer than at 1e-6, where it was 0.0002 K off. `Rodas5P()` is more exact for the same tolerance in small models. Where steam becomes wet on its way, as in a turbine with taps, its properties have a kink, and `FBDF()` can stop at 1e-8: take 1e-6, or `QNDF()`.

**Where a flow stops or turns next to a one-way part**, the run may end with "dt was forced below floating point epsilon". Then let the solver calculate its slopes anew in every step:

```julia
using OrdinaryDiffEqBDF: NLNewton
careful = FBDF(nlsolve = NLNewton(always_new = true))
```

In trials with five one-way valves next to 23 resistances from 3 to 1,000,000 Pa/(kg/s), 20 of 230 runs stopped with `FBDF()` and none with this. Of 360 runs of a `FluidInertia` with a check, 14 stopped and none, and of 150 starts of a pump on a shaft 7 and 1. It takes two to four times as long in a pipe of 10 or 50 volumes, and it is not better everywhere: a sealed pipe that is heated stopped with it and not with `FBDF()`.

Pressure and enthalpy are what the solver integrates, so the mass is only as exact as the tolerance. A closed volume with 9.8 kg of water that was cooled until it began to boil lost 7 g at 1e-6 and 0.03 g at 1e-8. Check the mass where a closed loop starts or stops boiling.

From about 50 volumes add `sparse = true, sparsity = true` to the `ODEProblem`. At 100 volumes it makes the run many times faster.

The first run of a model compiles it: seconds for 10 volumes, about half a minute for 300, minutes for 1,000. Later runs, also with other parameters, need no compiling. See [ADR 8](adr/0008-number-of-volumes.md).

## What was awkward before

The README of the old Dyad trial listed what stood in the way. Tried again in ModelingToolkit 11.50:

| Then | Now |
|:--|:--|
| A parameter cannot become a variable without a new model | Solved for boundaries: the keyword takes either. A new component does it with `quantity!`. |
| Start value: fixed or a guess? | Two separate things, see above |
| A parameter deep inside must be passed through each layer | Solved, by path |
| No sub-folders, so no two components with one name | Solved by Julia modules |
| Unit types clash with component names | No unit types here; units are in the text. But Julia's own names clash: `Pipe` is taken. |
| `*_flow` names | Used |
| `connect` with more than two | Works |
| Values that are not states | Works, and for models without any state |
| Replaceable models | Keywords, see above |
| `if` / `elseif` / `else` | In an ordinary function. In an equation itself, `ifelse` |
| "Cyclic guesses" error in a chain of resistances | Gone: a chain without states or guesses runs |
| An extra `analysis` for each simulation | Gone |
| Several tests at once fail | Works |
| Constants such as `pi` | `π` is part of Julia; others from the package PhysicalConstants |
| Ports with other names mapped automatically | Still no: write a small adapter component |
| A diagram | None. This is the largest loss against Dymola. |
