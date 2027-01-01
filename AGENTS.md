# Instructions for AI coding agents

TRANSFORM in Julia: thermal-hydraulic components on ModelingToolkit. It is a prototype; nothing is promised to anyone.

- `TRANSFORM/`: the package. `src/` has the domains of the Modelica library as modules: `Media`, `Math`, `HeatAndMassTransfer`, `Fluid`, `Utilities`.
- `docs/guide.md`: how it is used. Its code runs as a test.
- `docs/adr/`: decisions. Read the one that binds what you change; its number is not repeated in the code.
- `docs/port-map.md`: one row for each TRANSFORM class. Update the row when you port one.
- `obsolete/`: old trials. Do not copy from them.

Follow [CONTRIBUTING.md](CONTRIBUTING.md). Reviews start from [REVIEW.md](REVIEW.md).

The repository is public: no local paths, server names or private projects, and no links to chat sessions.

Before you say that something works, run it:

```
cd TRANSFORM
julia --project=test test/runtests.jl pipe dymola      # or no name for all
julia --project=@runic -m Runic --inplace .            # formats; needs Runic added to @runic once
```

Your knowledge of ModelingToolkit may be of version 9 or 10. In 11 there is no `defaults`, no `structural_simplify` and no `ODESystem`; `@mtkmodel` is deprecated. Read the installed source or its documentation before you guess.
