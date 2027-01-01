# 7. Parallel pipes

**Decision.** `n_parallel` as in TRANSFORM: flows at the ports are those of all pipes, every variable inside is that of one. A pipe's wall takes the number from the pipe.

It is a parameter, so it can change without compiling, and need not be whole.

**Checked** against Dymola for 1 and 10 pipes, and with 7 pipes and their walls against one pipe with a seventh of the flow.
