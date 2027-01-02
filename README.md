# TRANSFORM-Julia

A prototype of [TRANSFORM](https://github.com/WyrdLab/TRANSFORM-Library), the Modelica library for thermal-hydraulic systems, in Julia with [ModelingToolkit](https://docs.sciml.ai/ModelingToolkit/stable/). So far: pipes with a wall, volumes, valves, fittings, pumps with a shaft, heat exchangers, a reactor core with fuel rods and point kinetics, and turbines with a generator and a grid, for water, boiling water and steam, with trace substances. Anything may still change.

- [docs/guide.md](docs/guide.md): how to use it, for someone who knows TRANSFORM. Start here.
- [docs/port-map.md](docs/port-map.md): which TRANSFORM classes are here.
- [docs/adr](docs/adr): why it is built this way, with the trials behind it.
- [CONTRIBUTING.md](CONTRIBUTING.md): how to add a component.
- `obsolete/`: earlier trials with Dyad, ModelingToolkit and Modia. Nothing in them is a model to follow.

## Run it

Install [Julia](https://julialang.org/downloads/) 1.13, then in this folder:

```
cd TRANSFORM
julia --project=test -e 'using Pkg; Pkg.instantiate()'
julia --project=test test/runtests.jl
```

The first command takes some minutes, once. The tests take about three.
