# xml_scenes — obsolete

`beamContact.scn` and `liver.scn` were written for an older version of SOFA and of the plugins and **do not load any more**
(checked on SOFA 26.12: `ConstraintGeometryPlugin`/`CollisionAlgorithmPlugin` are now `ConstraintGeometry`/`CollisionAlgorithm`,
`GenericConstraintSolver` is `BlockGaussSeidelConstraintSolver`, `FindClosestProximityAlgorithm` no longer exists, `EulerImplicit`
is `EulerImplicitIntegrationScheme` ..., and they need a Geomagic haptic plugin).  They are kept as a record only.

`warmStart.scn` works (warm start of the constraint solver, checked by `tests/unit/PersistentIdsTest.cpp`).

Working scenes: `../../../CollisionAlgorithm/examples/NeedleInsertion.py` (needle in a gel) and
`../../../CollisionAlgorithm/examples/RodOnSurface.py` (a flexible rod resting on a triangle surface, with friction).

`barrierContact.scn` works (a string of beads held by the barrier of IPC, checked by `tests/unit/BarrierContactTest.cpp`).

`thinPlate.scn` works (fast beads stopped by a plate 1 mm thick thanks to the continuous collision detection of the barrier, checked
by the same test).

`frictionSlope.scn` works (two blocks on a slope, one slides and the other one is held by the friction of the barrier, checked by the
same test).

`grooveBeads.scn` works (beads held by both faces of a groove at once, with a stiffness that adapts to their weight, checked by
`tests/unit/BarrierAllPairsTest.cpp`).
