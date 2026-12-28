"""Beads thrown at a plate 1 mm thick, up to 20 mm per time step: they stop on it, without constraint nor constraint
solver.

The detection only sees the plate from DETECTION away, so most beads would jump over it.  With CONTINUOUS, the links
`from` and `dest` of the barrier limit the steps of the solver by a continuous collision detection.  Set it to False to
see the beads go through.

To look at: `scheme.smallestFilter` (part of the last step that the filter allowed, 1: not limited) and `barrier.minGap`
(the smallest gap between a bead and the plate: it must stay positive).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry thinPlate.py
"""

CONTINUOUS = True
SPEEDS = [100, 400, 700, 1100, 1500, 2000]   # of the beads, towards the plate
BEAD_RADIUS = 0.5
BARRIER_WIDTH = 0.05                         # the barrier pushes a bead when its gap is below
DETECTION = 1.5                              # distance of detection


def add_plate(parent):
    corners = [[x, y, z] for z in (-1, 0) for y in (-10, 10) for x in (-10, 40)]
    # Seen from outside, the corners of the triangles turn counterclockwise
    triangles = [[0, 2, 1], [1, 2, 3], [4, 5, 6], [5, 7, 6], [0, 1, 4], [1, 5, 4], [2, 6, 3], [3, 6, 7], [0, 4, 2],
                 [2, 4, 6], [1, 3, 5], [3, 7, 5]]
    plate = parent.addChild("plate")
    plate.addObject("TriangleSetTopologyContainer", name="topology", position=corners, triangles=triangles)
    plate.addObject("MechanicalObject", name="state", template="Vec3d", position=corners)
    plate.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    plate.addObject("GouraudTriangleNormalHandler", name="normals", geometry="@geometry")
    plate.addObject("FixedProjectiveConstraint", indices=list(range(8)))
    # Each triangle has its own corners, for sharp edges
    plate.addChild("drawn").addObject("OglModel", name="model", color=[0.7, 0.7, 0.7, 1],
                                     position=[corners[i] for triangle in triangles for i in triangle],
                                     triangles=[[i, i + 1, i + 2] for i in range(0, 3 * len(triangles), 3)])


def add_beads(parent):
    beads = parent.addChild("beads")
    beads.addObject("MechanicalObject", name="state", template="Vec3d",
                    position=[[6 * i, 1, 9] for i in range(len(SPEEDS))], velocity=[[0, 0, -v] for v in SPEEDS])
    beads.addObject("UniformMass", totalMass=len(SPEEDS))
    beads.addObject("PointGeometry", name="geometry", mstate="@state")
    beads.addObject("VisualPointCloud", name="spheres", position="@state.position", drawMode="Sphere",
                    sphereRadius=[BEAD_RADIUS] * len(SPEEDS), color=[0.95, 0.45, 0.1, 1])


def createScene(root):
    root.gravity = [0, 0, 0]
    root.dt = 0.01
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.Constraint.Projective",
                                                 "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Mass",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels")
    root.addObject("InteractiveCamera", name="camera", position=[15, -40, 18], lookAt=[15, 0, 0])
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@dynamics/plate/geometry", distance=DETECTION,
                   **{"from": "@dynamics/beads/geometry"})

    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-8, maxIterations=100)
    dynamics.addObject("CGLinearSolver", iterations=500, tolerance=1e-12, threshold=1e-40)
    add_plate(dynamics)
    add_beads(dynamics)
    # The same geometries as in the detection
    links = {"from": "@beads/geometry", "dest": "@plate/geometry"} if CONTINUOUS else {}
    dynamics.addObject("BarrierContactForceField", name="barrier", input="@/detection.collisionOutput",
                       handler="@plate/normals", contactDistance=BEAD_RADIUS, dhat=BARRIER_WIDTH, kappa=1e8, floor=1e-3,
                       mechanicalStates="@beads/state @plate/state", **links)
    return root
