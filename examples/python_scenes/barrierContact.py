"""A string of beads falls on the ground and is held by the barrier energy of IPC: no constraint, no constraint solver.

The barrier acts when the gap between a bead and the ground is below BARRIER_WIDTH.  Raise STIFFNESS when the gaps at
rest are too small, lower it when the iterations of Newton are slow.

To look at, on `barrier`: `minGap` (the smallest gap: it must stay positive) and `numActive` (beads that the barrier
holds).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry barrierContact.py
"""

BEADS = [[5 * i, 0, 2 + i] for i in range(6)]
BEAD_RADIUS = 0.5
BARRIER_WIDTH = 0.05                      # the barrier pushes a bead when its gap is below
STIFFNESS = 1e8                           # of the barrier


def add_ground(parent):
    corners = [[-10, -10, 0], [40, -10, 0], [-10, 10, 0], [40, 10, 0]]
    ground = parent.addChild("ground")
    # Seen from the beads, the corners of the triangles turn counterclockwise
    ground.addObject("TriangleSetTopologyContainer", name="topology", position=corners,
                     triangles=[[0, 1, 2], [1, 3, 2]])
    ground.addObject("MechanicalObject", name="state", template="Vec3d", position=corners)
    ground.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    ground.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    ground.addObject("FixedProjectiveConstraint", indices=[0, 1, 2, 3])
    ground.addChild("drawn").addObject("OglModel", name="model", position=corners, triangles=[[0, 1, 2], [1, 3, 2]],
                                       color=[0.7, 0.7, 0.7, 1])


def add_beads(parent):
    beads = parent.addChild("beads")
    beads.addObject("MechanicalObject", name="state", template="Vec3d", position=BEADS)
    beads.addObject("UniformMass", totalMass=len(BEADS))
    # First bead, second bead, stiffness, damping, length at rest
    beads.addObject("SpringForceField", name="springs",
                    spring=" ".join(f"{i} {i + 1} 1e4 10 5.1" for i in range(len(BEADS) - 1)))
    beads.addObject("PointGeometry", name="geometry", mstate="@state")
    beads.addObject("VisualPointCloud", name="spheres", position="@state.position", drawMode="Sphere",
                    sphereRadius=[BEAD_RADIUS] * len(BEADS), color=[0.95, 0.45, 0.1, 1])


def createScene(root):
    root.gravity = [0, 0, -9810]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.Constraint.Projective",
                                                 "Sofa.Component.LinearSolver.Iterative", "Sofa.Component.Mass",
                                                 "Sofa.Component.SolidMechanics.Spring",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels")
    root.addObject("InteractiveCamera", name="camera", position=[15, -40, 18], lookAt=[15, 0, 0])
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@dynamics/ground/geometry", distance=10,
                   **{"from": "@dynamics/beads/geometry"})

    # The scheme, both bodies and the barrier are in the same node
    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-8, maxIterations=100,
                       rayleighMass=5)
    dynamics.addObject("CGLinearSolver", iterations=500, tolerance=1e-12, threshold=1e-40)
    add_ground(dynamics)
    add_beads(dynamics)
    dynamics.addObject("BarrierContactForceField", name="barrier", input="@/detection.collisionOutput",
                       handler="@ground/normals", contactDistance=BEAD_RADIUS, dhat=BARRIER_WIDTH, kappa=STIFFNESS,
                       floor=1e-3, mechanicalStates="@beads/state @ground/state")
    return root
