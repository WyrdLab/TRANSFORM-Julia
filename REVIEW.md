# Reviewing a change

What a wrong change looks like here, most important first.

1. **A test passes but the result is wrong.** The test checks only what its boundary conditions fix, or compares the code with itself. Ask what in the test would fail if the equation were wrong.
2. **It fails where the test did not look:** zero or reversed flow, one volume, an array where a number was given, parallel pipes, a parameter changed after compiling.
3. **A physical value is clamped or smoothed inside its real range**, or a formula is used outside its range without a `NaN`.
4. **A failure is hidden:** a looser tolerance, a start value from a run, a removed test.
5. **More structure than the problem needs.** A layer, type or option with one use.

Start with the number of findings; none is a good answer. Each names a file, a line and a case: these inputs give this wrong result. Few notes on style.
