"""A truss of springs falls on the ground and rests on it, with friction, held by constraints.

PERSISTENT_IDS: each contact keeps its identifier from one step to the next, so that LCPConstraintSolver starts from
the forces of the previous step (its option `initial_guess`, on by default).  Set it to False to compare the iterations
of the solver: `solver.graph` holds one residual per iteration of the last step.  `frictionBlock`: each contact also
keeps its tangents, along which its friction forces are given.

The contacts are on the lower nodes, by the distance of detection: the closest point of an edge that lies flat on the
ground is not unique, it would jump from one end to the other.
Units: m, kg, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry warmStart.py
"""

PERSISTENT_IDS = True
FRICTION = 0.3
CONTACT_DISTANCE = 0.2                    # between a node of the truss and the ground
LENGTH = 7                                # number of nodes along the truss


def add_truss(parent):
    nodes = [[1 + i, 5, z] for z in (0.3, 1.3) for i in range(LENGTH)]
    below, above = range(LENGTH), range(LENGTH, 2 * LENGTH)
    edges = [[row[i], row[i + 1]] for row in (below, above) for i in range(LENGTH - 1)]    # along the truss
    edges += [[below[i], above[i]] for i in range(LENGTH)]                                  # upright
    edges += [[below[i], above[i + 1]] for i in range(LENGTH - 1)]                          # both diagonals
    edges += [[below[i + 1], above[i]] for i in range(LENGTH - 1)]

    truss = parent.addChild("truss")
    truss.addObject("EulerImplicitIntegrationScheme", rayleighStiffness=0.1, rayleighMass=0.1)
    truss.addObject("SparseLDLSolver", template="CompressedRowSparseMatrixMat3x3d")
    truss.addObject("EdgeSetTopologyContainer", name="topology", position=nodes, edges=edges)
    truss.addObject("MechanicalObject", name="state", template="Vec3d", position=nodes)
    truss.addObject("UniformMass", totalMass=1.4)
    truss.addObject("MeshSpringForceField", stiffness=10000, damping=10)
    truss.addObject("PointGeometry", name="geometry", mstate="@state")
    truss.addObject("LinearSolverConstraintCorrection")
    truss.addChild("drawn").addObject("CylinderVisualModel", name="model", position="@../state.position",
                                      edges="@../topology.edges", radius=0.05, color=[0.95, 0.45, 0.1, 1])


def add_ground(parent):
    corners = [[0, 0, 0], [10, 0, 0], [0, 10, 0], [10, 10, 0]]
    ground = parent.addChild("ground")
    ground.addObject("TriangleSetTopologyContainer", name="topology", position=corners,
                     triangles=[[0, 1, 2], [1, 3, 2]])
    ground.addObject("MechanicalObject", name="state", template="Vec3d", position=corners)
    ground.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    ground.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geometry")
    ground.addChild("drawn").addObject("OglModel", name="model", position=corners, triangles=[[0, 1, 2], [1, 3, 2]],
                                       color=[0.7, 0.7, 0.7, 1])


def createScene(root):
    root.gravity = [0, 0, -10]
    root.dt = 0.01
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.AnimationLoop",
                                                 "Sofa.Component.Constraint.Lagrangian.Correction",
                                                 "Sofa.Component.Constraint.Lagrangian.Solver",
                                                 "Sofa.Component.IntegrationScheme.Backward",
                                                 "Sofa.Component.LinearSolver.Direct", "Sofa.Component.Mass",
                                                 "Sofa.Component.SolidMechanics.Spring",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels")
    root.addObject("InteractiveCamera", name="camera", position=[4, -6, 5], lookAt=[4, 5, 0.5])
    root.addObject("FreeMotionAnimationLoop")
    root.addObject("CollisionLoop")
    root.addObject("LCPConstraintSolver", name="solver", mu=FRICTION, tolerance=1e-8, maxIt=1000)
    add_truss(root)
    add_ground(root)
    root.addObject("ClosestProximityAlgorithm", name="detect", dest="@ground/geometry", distance=0.6,
                   **{"from": "@truss/geometry"})
    root.addObject("ContactDirection", name="direction", handler="@ground/normals")
    root.addObject("ConstraintUnilateral", name="contact", input="@detect.collisionOutput", directions="@direction",
                   mu=FRICTION, frictionBlock=True, contactDistance=CONTACT_DISTANCE, persistentIds=PERSISTENT_IDS)
    return root
