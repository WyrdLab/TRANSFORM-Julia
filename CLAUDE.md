**Stage: prototype** (owner, 2027-01-01 · written by /soul-stage — re-run with a stage to change or refresh)
- Relied on from outside: nothing — nothing is promised
- Rules:
  - We're finding out what to build. It may be thrown away or grow into the real thing. Nothing here is promised to anyone — change anything freely.
  - Make it easy to run and easy to change, and skip the polish: no extra error handling, no abstractions.
  - Save to disk only what you need, and name it so it's obviously from a prototype.
  - Write only a handful of tests that run the main thing from start to end, and none for details. When the direction changes, delete the tests for what was dropped. Other existing tests stay unless the owner says so.
  - Before code or a test is thrown away, write down what it taught (`/soul-capture idea` or `witness`). The code can go; the answer can't.
- Next stage when: not known yet
- Owner's additions: none.
- Propose `/soul-stage` if something outside this project starts relying on it,
  the first release is cut, a rule above is about to be overridden, or you find yourself
  adding a deprecation path, alias or shim — one sentence, then wait; only the
  owner changes the stage.
- Always check that a change works (rule 4). Which new tests to write is set by this stage,
  for rule 1 too: where it asks for none, a comment records the decision.
The contract's rules and the completion gate apply unchanged.
