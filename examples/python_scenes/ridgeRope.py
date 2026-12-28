"""A rope made of five edges falls across the ridge of a roof and rests on it, held by friction.

The edge above the ridge touches it neither by its nodes nor by its middle.  What makes it work is WHOLE_EDGES: the
nodes of the rope are held, and so is each edge, wherever it meets an edge of the surface.  Set it to False (only the
middle of each edge is held, `samples=1`): the ridge stops the edge beside it, nothing pushes it back, and
`scheme.converged` stays false.

To look at: `scheme.converged` and `scheme.iterations` (iterations of Newton of the step), `scheme.smallestFilter` (part
of the step that the ridge allows: near 0 when the rope is stuck) and `barrier.minGap` (the smallest gap between the
rope and the roof).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry ridgeRope.py
"""

WHOLE_EDGES = True
ROPE = [[x, 0.1, 0.8] for x in (-2.7, -1.7, -0.7, 0.3, 1.3, 2.3)]
ROPE_RADIUS = 0.2
BARRIER_WIDTH = 0.05                      # the barrier pushes the rope when its gap is below
FRICTION = 0.5
ACROSS, ALONG = range(-4, 5), (-1.5, -0.5, 0.5, 1.5)   # vertices of the roof, along x and y


def add_roof(parent):
    vertices = [[x, y, -abs(x)] for x in ACROSS for y in ALONG]
    n = len(ALONG)
    # Seen from the rope, the corners of the triangles turn counterclockwise
    triangles = [triangle for i in range(len(ACROSS) - 1) for a in range(i * n, i * n + n - 1)
                 for triangle in ([a, a + n, a + 1], [a + n, a + n + 1, a + 1])]
    roof = parent.addChild("roof")
    roof.addObject("TriangleSetTopologyContainer", name="topology", position=vertices, triangles=triangles)
    roof.addObject("MechanicalObject", name="state", template="Vec3d", position=vertices)
    roof.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    roof.addObject("BVHBroadPhase", geometry="@geometry")
    roof.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    roof.addObject("FixedProjectiveConstraint", fixAll=True)
    # Each triangle has its own corners, for a sharp ridge
    roof.addChild("drawn").addObject("OglModel", name="model", color=[0.7, 0.7, 0.7, 1],
                                    position=[vertices[i] for triangle in triangles for i in triangle],
                                    triangles=[[i, i + 1, i + 2] for i in range(0, 3 * len(triangles), 3)])


def add_rope(parent):
    edges = [[i, i + 1] for i in range(len(ROPE) - 1)]
    rope = parent.addChild("rope")
    rope.addObject("EdgeSetTopologyContainer", name="topology", position=ROPE, edges=edges)
    rope.addObject("MechanicalObject", name="state", template="Vec3d", position=ROPE)
    rope.addObject("UniformMass", totalMass=3)
    # First node, second node, stiffness, damping, length at rest
    rope.addObject("SpringForceField", name="springs", spring=" ".join(f"{a} {b} 1e6 0 1" for a, b in edges))
    rope.addObject("EdgeGeometry", name="geometry", mstate="@state", topology="@topology")
    rope.addChild("drawn").addObject("CylinderVisualModel", name="model", position="@../state.position",
                                     edges="@../topology.edges", radius=ROPE_RADIUS, color=[0.95, 0.45, 0.1, 1])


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
    root.addObject("InteractiveCamera", name="camera", position=[0, -12, 5], lookAt=[0, 0, -1.5])
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    # distance: more than ROPE_RADIUS + BARRIER_WIDTH
    root.addObject("ClosestProximityAlgorithm", name="detection", dest="@dynamics/roof/geometry", allPairs=True,
                   wholeEdges=WHOLE_EDGES, samples=1, distance=0.5, **{"from": "@dynamics/rope/geometry"})

    # The scheme, both bodies and the barrier are in the same node
    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-6, maxIterations=100,
                       rayleighMass=20)
    dynamics.addObject("CGLinearSolver", iterations=1000, tolerance=1e-12, threshold=1e-40)
    add_roof(dynamics)
    add_rope(dynamics)
    dynamics.addObject("BarrierContactForceField", name="barrier", input="@/detection.collisionOutput",
                       handler="@roof/normals", dest="@roof/geometry", contactDistance=ROPE_RADIUS, dhat=BARRIER_WIDTH,
                       kappa=1e6, floor=1e-3, friction=FRICTION, frictionLag=True, frictionVelocityEps=0.5,
                       mechanicalStates="@rope/state @roof/state", **{"from": "@rope/geometry"})
    return root
