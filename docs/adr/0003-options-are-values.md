# 3. What is `replaceable` in Modelica is a Julia value here

**Decision.** Medium, geometry, friction and heat transfer are keywords that take a value of a small type, such as `heat_transfer = ConstantCoefficient(2000.0)`. The equations call one function on it, such as `heat_transfer_coefficient`. A new option is a new type with a method for that function; no existing file changes.

The numbers of an option become parameters in a small system inside the component, at `pipe.heat_transfer.alpha`, so that they can be changed without compiling.

**Alternatives.** *A component for each option*, connected inside the pipe, is closest to Modelica, but adds ports and equations for what is one formula. *A plain function* as option is shorter, but its numbers would be fixed in the compiled code.

**Trial.** The guide adds a correlation in six lines from outside the package and runs it; the tests add a medium in the same way.
