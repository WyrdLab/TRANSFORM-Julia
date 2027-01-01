# 8. Each volume has its own equations; the cost is compiling

**Decision.** A pipe writes its equations volume by volume. This is easy to read and every variable can be looked up. It is comfortable to about 300 volumes and a patience test at 1,000.

**Measured** with `benchmark/pipe.jl`: a pipe with a wall, flow that swings between 0 and 0.1 kg/s, 100 s, tolerance 1e-6, sparse, in seconds.

| Volumes | States | Model and problem | First run | Later runs | Steps |
|--:|--:|--:|--:|--:|--:|
| 10 | 30 | 0.6 | 0.8 | 0.012 | 218 |
| 100 | 300 | 1.9 | 6.9 | 0.13 | 224 |
| 300 | 900 | 5.1 | 33 | 0.55 | 232 |
| 1,000 | 3,000 | 20 | 334 | 1.5 | 223 |

The first run includes compiling; loading the packages (7 s) and the first small model (about 10 s) come before it. Changing parameters needs no compiling. Many components cost about as much as the same volumes in one: a hundred pipes with walls in a row, of 3 volumes each, took 7.5 s for model and problem, 36 s for the first run and 0.46 s for later ones.

Dymola's records have no such pipe. The two small references beside it, run time without translation or compiling:

| | Dymola, 1e-4 | Here, 1e-6 | Dymola translates | Here, model, problem and first run in a new session |
|:--|--:|--:|--:|--:|
| `withWall`, 4 states there, 3 here | 7.6 ms | 0.35 ms | 4.8 s | 11 s |
| `nParallel_FlowBoundary` | 41 ms, 80 states | 20 ms, 20 states | 27 s | 4 s |

The second row is not the same work: the Dymola model holds two pipes with trace substances, this one a single pipe. The machines are also not known to be the same.

**What helped.**

- One property call for each volume ([ADR 4](0004-fluid-state.md)).
- `sparse = true, sparsity = true`: both are needed. With the first alone, 200 volumes took 4.4 s for each run instead of about 0.3 s.

**What did not help.** Writing the equations with whole arrays gives the same compiled code: ModelingToolkit 11.50 takes them apart. Forbidding Julia to copy the property functions into the code changed little.

**If 1,000 volumes are needed often**, in this order:

1. `julia -O0`: 124 s for the first run, 4 s for later ones.
2. ModelingToolkit splits large functions by itself, but not when the parts would repeat much work, and here they repeat all of it. With that limit raised from 1.25 to 5 (by changing its source in memory) the first run took 74 s and later ones 4.8 s. A question to its developers, not something to build on.
3. One Julia function for the whole pipe, with its sparsity given by hand. Fast, but the equations are then hidden from ModelingToolkit.
