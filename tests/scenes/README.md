# Scenes loaded by the unit tests

The tests are written in C++ and do not depend on SofaPython3, so these scenes are in XML. **The examples to run and to start from are
the Python scenes of the same names in `examples/python_scenes/`**: same motion, with named parameters and a better display.
When one of the two changes, change the other one as well.

| Scene | Checked by |
|---|---|
| `warmStart.scn` | `PersistentIdsTest.cpp` |
| `barrierContact.scn`, `thinPlate.scn`, `frictionSlope.scn` | `BarrierContactTest.cpp` |
| `grooveBeads.scn` | `BarrierAllPairsTest.cpp` |
| `ridgeRope.scn` | `BarrierWholeEdgesTest.cpp` |
