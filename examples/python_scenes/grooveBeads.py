"""Three beads fall into a groove made of triangles and stop at the bottom, held by both faces at once.

What makes it work is ALL_PAIRS: every triangle near a bead gives a pair, and the barrier adds them up without counting
their common edges and vertices twice.  Set it to False (one pair per bead): the force jumps from one face to the other
and `scheme.converged` stays false once a bead is at the bottom.

TARGET_GAP adapts the stiffness of the barrier: STIFFNESS is only its first value, about twenty times too low here.

To look at: `scheme.converged` and `scheme.iterations` (iterations of Newton of the step), `barrier.minGap` (the
smallest gap: about TARGET_GAP * BARRIER_WIDTH once the beads are at rest) and `barrier.currentKappa` (stiffness in this
step).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry grooveBeads.py
"""

ALL_PAIRS = True
BEADS = [[-0.8, -1.2, 1.2], [0.3, 0.1, 1], [1.2, 1.3, 1.5]]
BEAD_RADIUS = 0.5
BARRIER_WIDTH = 0.05                      # the barrier pushes a bead when its gap is below
STIFFNESS = 1e4
TARGET_GAP = 0.5
ACROSS, ALONG = range(-3, 4), (-2, -0.5, 1, 2.5)   # vertices of the groove, along x and y
SLOPE = (2, 5)                            # of its faces: 2 mm up for 5 mm across


def add_groove(parent):
    vertices = [[x, y, SLOPE[0] * abs(x) / SLOPE[1]] for x in ACROSS for y in ALONG]
    n = len(ALONG)
    # Seen from the beads, the corners of the triangles turn counterclockwise
    triangles = [triangle for i in range(len(ACROSS) - 1) for a in range(i * n, i * n + n - 1)
                 for triangle in ([a, a + n, a + 1], [a + n, a + n + 1, a + 1])]
    groove = parent.addChild("groove")
    groove.addObject("TriangleSetTopologyContainer", name="topology", position=vertices, triangles=triangles)
    groove.addObject("MechanicalObject", name="state", template="Vec3d", position=vertices)
    groove.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    groove.addObject("BVHBroadPhase", geometry="@geometry")
    groove.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    groove.addObject("FixedProjectiveConstraint", fixAll=True)
    # Each triangle has its own corners, for a sharp bottom
    groove.addChild("drawn").addObject("OglModel", name="model", color=[0.7, 0.7, 0.7, 1],
                                      position=[vertices[i] for triangle in triangles for i in triangle],
                                      triangles=[[i, i + 1, i + 2] for i in range(0, 3 * len(triangles), 3)])


def add_beads(parent):
    beads = parent.addChild("beads")
    beads.addObject("MechanicalObject", name="state", template="Vec3d", position=BEADS)
    beads.addObject("UniformMass", totalMass=len(BEADS))
    beads.addObject("PointGeometry", name="geometry", mstate="@state")
    beads.addObject("VisualPointCloud", name="spheres", position="@state.position", drawMode="Sphere",
                    sphereRadius=[BEAD_RADIUS] * len(BEADS), color=[0.95, 0.45, 0.1, 1])


def createScene(root):
    root.gravity = [0, 0, -9810]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.Constraint.Projective",
                                                 "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Mass",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels")
    root.addObject("InteractiveCamera", name="camera", position=[0, -8, 5], lookAt=[0, 0, 0.5])
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    # distance: more than BEAD_RADIUS + BARRIER_WIDTH
    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@dynamics/groove/geometry", allPairs=ALL_PAIRS,
                   distance=1, **{"from": "@dynamics/beads/geometry"})

    # The scheme, both bodies and the barrier are in the same node
    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-7, maxIterations=100,
                       rayleighMass=10)
    dynamics.addObject("CGLinearSolver", iterations=500, tolerance=1e-12, threshold=1e-40)
    add_groove(dynamics)
    add_beads(dynamics)
    dynamics.addObject("BarrierContactForceField", name="barrier", input="@/detection.collisionOutput",
                       handler="@groove/normals", dest="@groove/geometry", contactDistance=BEAD_RADIUS,
                       dhat=BARRIER_WIDTH, kappa=STIFFNESS, targetGap=TARGET_GAP, floor=1e-3,
                       mechanicalStates="@beads/state @groove/state", **{"from": "@beads/geometry"})
    return root
