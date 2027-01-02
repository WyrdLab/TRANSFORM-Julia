# 6. Parameters deep inside are reached by their path

**Decision.** A component does not repeat the parameters of its parts. The user writes `sys.pipe.wall.thickness => 0.01` in the `ODEProblem` or in `remake`, without compiling again.

A component repeats a keyword only when it is needed to build the part (number of volumes, medium, options) or when a user nearly always sets it.

**A part that takes a value from its neighbour**, such as the wall its radius from the pipe, declares the parameter without a value (`nothing`), and the component around both binds it with `bindings`. Then both always agree, also after a change.

**Trial.** ModelingToolkit documents `ParentScope` for this. It works for a component alone and fails with "bindings can only be functions of other parameters" as soon as that component is inside another (version 11.50.2). `bindings` works at each depth.
