# 1. ModelingToolkit, in one package

**Decision.** TRANSFORM is ported to ModelingToolkit 11 on Julia 1.13, not to Dyad. It is one package with a Julia module for each domain (`Fluid`, `HeatAndMassTransfer`, `Media`, ...) and folders below them as in the Modelica library.

**Why.** Dyad compiles to ModelingToolkit, so the solvers and the limits are the same; it adds a language with its own license and tools and, in the old trial, no sub-folders. The owner chose ModelingToolkit on 2027-01-01.

Modules give every domain its own names. Several packages would each need a version and a release, and nothing yet asks for a part without the rest. A file is one component or one family, at the path where TRANSFORM has it.

**Cost.** No diagrams. Loading the package and its tools takes about 7 s.
