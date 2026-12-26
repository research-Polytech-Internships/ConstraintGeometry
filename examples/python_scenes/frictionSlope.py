"""Two blocks on a slope, held by the barrier energy of IPC and by its friction: one slides, the other one stays.

The same scene as ../xml_scenes/frictionSlope.scn, with the slope and the coefficients of friction as parameters.  A
block slides if its coefficient is below SLOPE (the tangent of the angle), with the acceleration
g (sin(angle) - mu cos(angle)); above it, it stays.  The friction is smoothed: a block that stays creeps by less than
FRICTION_EPS per step.  No constraint, no constraint solver.

To look at, on each barrier: `numSliding` (feet with a friction force) and `frictionForce` (their sum).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry frictionSlope.py
"""
from math import atan, cos, sin

SLOPE = 0.5                               # tangent of the angle of the slope
BLOCKS = {"sliding": (0.45, -8.0),        # name: (coefficient of friction, position across the slope)
          "held": (0.55, 8.0)}
FOOT_RADIUS = 0.5
BARRIER_WIDTH = 0.05                      # the barrier pushes a foot when its gap is below
FRICTION_EPS = 1e-3                       # slip over a step under which the friction is smoothed


def add_slope(parent):
    corners = [[x, y, -SLOPE * x] for y in (-20, 20) for x in (-20, 2000)]
    slope = parent.addChild("slope")
    # Seen from the blocks, the corners of the triangles turn counterclockwise
    slope.addObject("TriangleSetTopologyContainer", name="topology", position=corners, triangles=[[0, 1, 2], [1, 3, 2]])
    slope.addObject("MechanicalObject", name="state", template="Vec3d", position=corners)
    slope.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    slope.addObject("GouraudTriangleNormalHandler", name="normals", geometry="@geometry")
    slope.addObject("FixedProjectiveConstraint", indices=[0, 1, 2, 3])


def add_block(parent, name, across):
    """A rigid block with four feet, laid on the slope with a gap a little smaller than the width of the barrier"""
    angle, height = atan(SLOPE), FOOT_RADIUS + 0.8 * BARRIER_WIDTH
    block = parent.addChild(name)
    block.addObject("MechanicalObject", name="state", template="Rigid3d",
                    position=[[height * sin(angle), across, height * cos(angle), 0, sin(angle / 2), 0, cos(angle / 2)]])
    block.addObject("UniformMass", vertexMass="4 1  2 0 0  0 2 0  0 0 2")
    feet = block.addChild("feet")
    feet.addObject("MechanicalObject", name="state", template="Vec3d", showObject=True, showObjectScale=10,
                   position=[[-3, -3, 0], [3, -3, 0], [-3, 3, 0], [3, 3, 0]])
    feet.addObject("PointGeometry", name="geometry", mstate="@state")
    feet.addObject("RigidMapping")


def createScene(root):
    root.gravity = [0, 0, -9810]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.Constraint.Projective",
                                                 "Sofa.Component.LinearSolver.Iterative",
                                                 "Sofa.Component.Mapping.NonLinear", "Sofa.Component.Mass",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showBehaviorModels showCollisionModels")
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    for name in BLOCKS:
        root.addObject("ClosestProximityAlgorithm", name="detection_" + name, dest="@dynamics/slope/geometry",
                       distance=2, **{"from": f"@dynamics/{name}/feet/geometry"})

    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-8, maxIterations=100)
    dynamics.addObject("CGLinearSolver", iterations=500, tolerance=1e-12, threshold=1e-40)
    add_slope(dynamics)
    for name, (mu, across) in BLOCKS.items():
        add_block(dynamics, name, across)
        # frictionLag: the friction of IPC, for this scheme
        dynamics.addObject("BarrierContactForceField", name="barrier_" + name,
                           input=f"@/detection_{name}.collisionOutput", handler="@slope/normals",
                           contactDistance=FOOT_RADIUS, dhat=BARRIER_WIDTH, kappa=1e8, floor=1e-3,
                           friction=mu, frictionLag=True, frictionEps=FRICTION_EPS,
                           mechanicalStates=f"@{name}/feet/state @slope/state")
    return root
