"""Two blocks on a slope, held by the barrier energy of IPC and by its friction: one slides, the other one stays.

The same motion as in ../xml_scenes/frictionSlope.scn, with the slope and the coefficients of friction as parameters.  A
block slides if its coefficient is below SLOPE (the tangent of the angle), with the acceleration
g (sin(angle) - mu cos(angle)); above it, it stays.  The friction is smoothed: a block that stays creeps by less than
FRICTION_EPS per step.  No constraint, no constraint solver.

On the screen: the sliding block is orange, the held one is blue, and the stripes of the slope are STRIPE long.  The
orange block leaves the view after about 0.85 s (170 steps) and the slope after about 3 s.  The visual models only
follow the blocks: they do not change the motion.

To look at, on each barrier: `numSliding` (feet with a friction force) and `frictionForce` (their sum).
Units: mm, g, s.   runSofa -l SofaPython3 -l CollisionAlgorithm -l ConstraintGeometry frictionSlope.py
"""
from math import atan, cos, sin

SLOPE = 0.5                               # tangent of the angle of the slope
BLOCKS = {"sliding": (0.45, -8.0, [0.95, 0.45, 0.10, 1]),   # name: (coefficient of friction, position across the slope,
          "held": (0.55, 8.0, [0.15, 0.45, 0.85, 1])}       #        color)
FOOT_RADIUS = 0.5
BARRIER_WIDTH = 0.05                      # the barrier pushes a foot when its gap is below
FRICTION_EPS = 1e-3                       # slip over a step under which the friction is smoothed
LENGTH, HALF_WIDTH = 2000, 20             # of the slope, along x and y
STRIPE = 10                               # length of a stripe, along the slope


def draw_slope(parent):
    """Stripes of two greys, to see the distance covered"""
    step = STRIPE * cos(atan(SLOPE))
    starts = [-20 + i * step for i in range(int((LENGTH + 20) / step))]
    for name, first, grey in (("light", 0, 0.75), ("dark", 1, 0.55)):
        position = [[x, y, -SLOPE * x] for start in starts[first::2]
                    for x, y in ((start, -HALF_WIDTH), (start + step, -HALF_WIDTH),
                                 (start + step, HALF_WIDTH), (start, HALF_WIDTH))]
        parent.addChild(name).addObject("OglModel", name="model", position=position, color=[grey, grey, grey, 1],
                                        quads=[[i, i + 1, i + 2, i + 3] for i in range(0, len(position), 4)])


def draw_block(block, color):
    """A box whose lower corners are the centers of the feet.  Each face has its own corners, for sharp edges"""
    corners = [[x, y, z] for z in (0, 4) for y in (-3, 3) for x in (-3, 3)]
    faces = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]
    box = block.addChild("box")
    box.addObject("OglModel", name="model", color=color, position=[corners[i] for face in faces for i in face],
                  quads=[[i, i + 1, i + 2, i + 3] for i in range(0, 24, 4)])
    box.addObject("RigidMapping")


def add_camera(root):
    """Close to the start of the slope, from the side of the sliding block and from above.  The mouse turns around the
    middle of this view (pivot=0), not around the middle of the slope.  The interface of SOFA then moves any camera back
    to see the whole scene, and reads frictionSlope.py.view last: this file holds the same position and orientation"""
    root.addObject("InteractiveCamera", name="camera", position=[27.9, -80.1, 60.3], distance=115,
                   orientation=[0.3812, -0.0334, -0.0805, 0.9204], pivot=0)


def add_slope(parent):
    corners = [[x, y, -SLOPE * x] for y in (-HALF_WIDTH, HALF_WIDTH) for x in (-20, LENGTH)]
    slope = parent.addChild("slope")
    # Seen from the blocks, the corners of the triangles turn counterclockwise
    slope.addObject("TriangleSetTopologyContainer", name="topology", position=corners, triangles=[[0, 1, 2], [1, 3, 2]])
    slope.addObject("MechanicalObject", name="state", template="Vec3d", position=corners)
    slope.addObject("TriangleGeometry", name="geometry", mstate="@state", topology="@topology")
    slope.addObject("GouraudTriangleNormalHandler", name="normals", geometry="@geometry")
    slope.addObject("FixedProjectiveConstraint", indices=[0, 1, 2, 3])
    draw_slope(slope)


def add_block(parent, name, across, color):
    """A rigid block with four feet, laid on the slope with a gap a little smaller than the width of the barrier"""
    angle, height = atan(SLOPE), FOOT_RADIUS + 0.8 * BARRIER_WIDTH
    block = parent.addChild(name)
    block.addObject("MechanicalObject", name="state", template="Rigid3d",
                    position=[[height * sin(angle), across, height * cos(angle), 0, sin(angle / 2), 0, cos(angle / 2)]])
    block.addObject("UniformMass", vertexMass="4 1  2 0 0  0 2 0  0 0 2")
    feet = block.addChild("feet")
    feet.addObject("MechanicalObject", name="state", template="Vec3d",
                   position=[[-3, -3, 0], [3, -3, 0], [-3, 3, 0], [3, 3, 0]])
    feet.addObject("PointGeometry", name="geometry", mstate="@state")
    feet.addObject("RigidMapping")
    feet.addObject("VisualPointCloud", name="spheres", position="@state.position", drawMode="Sphere",
                   sphereRadius=[FOOT_RADIUS] * 4, color=[0.2, 0.2, 0.2, 1])
    draw_block(block, color)


def createScene(root):
    root.gravity = [0, 0, -9810]
    root.dt = 0.005
    root.addObject("RequiredPlugin", pluginName=["Sofa.Component.Constraint.Projective",
                                                 "Sofa.Component.LinearSolver.Iterative",
                                                 "Sofa.Component.Mapping.NonLinear", "Sofa.Component.Mass",
                                                 "Sofa.Component.StateContainer",
                                                 "Sofa.Component.Topology.Container.Dynamic", "Sofa.Component.Visual",
                                                 "Sofa.GL.Component.Rendering3D",
                                                 "CollisionAlgorithm", "ConstraintGeometry"])
    root.addObject("VisualStyle", displayFlags="showVisualModels")
    add_camera(root)
    root.addObject("DefaultAnimationLoop")
    root.addObject("CollisionLoop")
    for name in BLOCKS:
        root.addObject("ClosestProximityAlgorithm", name="detection_" + name, dest="@dynamics/slope/geometry",
                       distance=2, **{"from": f"@dynamics/{name}/feet/geometry"})

    dynamics = root.addChild("dynamics")
    dynamics.addObject("IncrementalPotentialIntegrationScheme", name="scheme", tolerance=1e-8, maxIterations=100)
    dynamics.addObject("CGLinearSolver", iterations=500, tolerance=1e-12, threshold=1e-40)
    add_slope(dynamics)
    for name, (mu, across, color) in BLOCKS.items():
        add_block(dynamics, name, across, color)
        # frictionLag: the friction of IPC, for this scheme
        dynamics.addObject("BarrierContactForceField", name="barrier_" + name,
                           input=f"@/detection_{name}.collisionOutput", handler="@slope/normals",
                           contactDistance=FOOT_RADIUS, dhat=BARRIER_WIDTH, kappa=1e8, floor=1e-3,
                           friction=mu, frictionLag=True, frictionEps=FRICTION_EPS,
                           mechanicalStates=f"@{name}/feet/state @slope/state")
    return root
