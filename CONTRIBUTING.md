# Adding a component

Port the physics and what a user needs, not the file. Ten Modelica classes that differ in one equation become one component with an option.

## Write it

1. Find the TRANSFORM class and what it is for. Read its tests: they say what it must do.
2. Write a function with `@component` in the folder of its domain. Look at `CylinderWall.jl` for the order: documentation, ports, parameters, variables, equations, start.
3. Names are those of TRANSFORM in Julia's style: types `CamelCase`, everything else `snake_case`, flows `*_flow`, ports `port_a` and `port_b`. SI units, written in the description or the documentation string. A name that Julia exports already (`Pipe`, `Channel`) needs another.
4. Options that change the equations (medium, correlation, geometry) are Julia values of a small type; numbers are parameters. See [the guide](docs/guide.md).
5. Start values are numbers or expressions the user gives, never numbers copied from a run.
6. A correlation is a plain function of numbers, tested alone, then registered with `@register_symbolic` and marked `@noinline`.
7. Comments say why. The documentation string says what it is, what each port does, and the name of the TRANSFORM class.
8. Write it simply. Add a layer, a file or an option when there is a second use for it, not before.

## It is done when

- it is tested against something it did not produce: a solution by hand, a value from the literature, a balance, or a recorded Dymola result. The test says which;
- a difference from the reference is explained. Nothing is tuned to hide it;
- it has run at zero flow and reversed flow, with more than one number of volumes, and with inputs that are not the defaults;
- its row in `docs/port-map.md` is right;
- if TRANSFORM itself looks wrong, that is shown with an outside source and listed in `docs/transform-findings.md`.

A decision that others will run into gets a short record in `docs/adr/`, with the trial that settled it.

## Pull requests

Small ones, on a branch. All checks pass: the tests and the format (Runic). The versions of ModelingToolkit and the solvers are fixed in `TRANSFORM/test/Project.toml`, so that everyone runs what was tested; change them in a pull request of its own.
