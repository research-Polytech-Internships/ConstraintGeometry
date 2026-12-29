# Constraint Geometry Plugin

A library for defining and managing geometric constraints in SOFA, particularly for contact modeling and response.

This plugin provides components to define constraint directions, normals, and resolutions, extending SOFA's constraint capabilities.

## Dependencies

- A C++11 compliant compiler (e.g., GCC, Clang, MSVC)
- CMake (version 3.10 or higher)
- SOFA Framework
- CollisionAlgorithm plugin

## How to Build

You can build this project as a plugin for the SOFA Framework.

1.  **Clone the repository:**
    ```bash
    git clone <your-repository-url>
    cd ConstraintGeometry
    ```

2.  **Configure with CMake:**
    ```bash
    cmake -B build .
    ```

3.  **Compile the project:**
    ```bash
    cmake --build build
    ```

## How to Use

### Quick Start

ConstraintGeometry works with CollisionAlgorithm to transform collision detections into constraints:

```python
# 1. Add collision detection (CollisionAlgorithm)
root.addObject("CollisionLoop")
root.addObject("InsertionAlgorithm", name="detection", ...)

# 2. Setup normal handlers
tissue.addObject("PhongTriangleNormalHandler", name="normals", geometry="@geom")

# 3. Setup constraint directions
root.addObject("SecondDirection", name="dir", handler="@Tissue/normals")

# 4. Create constraints
root.addObject("ConstraintUnilateral",
    input="@detection.collisionOutput",  # From CollisionAlgorithm
    directions="@dir",                   # Constraint directions
    mu=0.3)                              # Friction coefficient
```

### Constraint Types

- **ConstraintBilateral** - Fixed attachment (equality constraints)
- **ConstraintUnilateral** - Contact with optional friction (inequality constraints)  
- **ConstraintInsertion** - Needle insertion with sliding friction

**For complete usage guide with patterns and examples, see [doc/QUICK_REFERENCE.md](doc/QUICK_REFERENCE.md)**

### Radial play, barrier and IPC time stepping

- **ConstraintClearance** - Keeps a point within a given distance of an axis (rod inside a tube), Lagrange multipliers
- **BarrierClearanceForceField** - The same with the barrier energy of IPC, no constraint solver
- **BarrierContactForceField** - Contact with a surface with the same barrier energy, with friction on request.
  On a surface with hollows (a tube, a mesh finer than the body), set `allPairs = true` in `ClosestProximityAlgorithm`: with one
  pair per point the force jumps from one triangle to the next and the iterations do not converge. The triangles must
  share their vertices (merge those of an STL file). For a rod made of edges,
  also set `wholeEdges = true`: its nodes and its whole edges are then held (`samples` can be 0). Without it, a ridge that sticks
  out between two samples stops the rod for good. Examples: `examples/python_scenes/grooveBeads.py` (points in a groove),
  `examples/python_scenes/ridgeRope.py` (a rope across a ridge).
  With the links `from` and `dest`, the steps are limited by a continuous collision detection: a fast body does not go
  through a thin wall (points carried far from a frame that turns fast excepted). Examples: `examples/python_scenes/barrierContact.py`, `examples/python_scenes/thinPlate.py` (fast beads), `examples/python_scenes/frictionSlope.py`
  (friction).
- **Stiffness of the two barriers** - `kappa`, constant by default. With `targetGap` (0.5 for instance) it is only the first value:
  the stiffness is set at each step so that the smallest gap comes near `targetGap * dhat` (output `currentKappa`).
- **IncrementalPotentialIntegrationScheme** - Implicit Euler step solved as in IPC: Newton with inertia, step filter that keeps
  the gaps of the barriers positive, line search. The filter is a
  continuous collision detection with `BarrierContactForceField` and its links only, an estimate to first order otherwise. The barrier and the scheme go in the same node, with a matrix-free linear solver when both bodies are
  mapped; the animation loop is `DefaultAnimationLoop`.
  With mappings that have a `geometricStiffness` (off by default in `Frames2StrainCosseratMapping`: set it to `True` for a Cosserat rod),
  `tangentFallback`, on by default, leaves it out of the iterations where the Newton direction climbs, which happens in compression.
- **Positions imposed by writing them before the step** (a controller that drives a base): by default they are not in the velocity of the step
  (with stiffness-proportional Rayleigh damping this compresses the first element of a rod), not filtered, and the friction of the barrier does not
  see them on the bodies in contact.  `prescribedMotion = true` of the scheme takes them as a motion of the step, applied in parts if it would cross a
  barrier.
- **Coulomb friction** (off by default): `ConstraintClearance.mu` adds a third line per pair (the axis, force bounded by `mu` times the norm of the disk
  force); `friction` of the two barriers (with `frictionEps` or `frictionVelocityEps`, `frictionLag`, outputs `frictionForce`, `numSliding`) adds a
  smoothed friction potential as in IPC: in the plane tangent to the surface for `BarrierContactForceField`, along the axis for
  `BarrierClearanceForceField` (output `axialForce`).  It needs a scheme that computes the forces several times per step: with
  `EulerImplicitIntegrationScheme` it is a viscous resistance without bound (a warning says so).  For the IPC scheme take the normal force of the start of the step (`frictionLag = true`), and
  `frictionIterations > 1` to set it again within the step; for the static barrier at large steps keep `frictionLag = false`.
  `frictionDirection = "tangent"` of `BarrierClearanceForceField` also opposes the slip around the axis; the constraint is axial only.  The
  rotation of a rod about itself is not seen.  A body held by the friction creeps by less than `frictionEps` per step.
- **Contact options of `ConstraintUnilateral`** (off by default, also for `ConstraintSweptSphere`): `compliance` (soft contact), `maxRecovery`
  (largest part of an already present penetration corrected in one step; the approach during the step is always cancelled; keep it above the error of one correction step - with a strongly nonlinear mapping such as a long Cosserat rod, a too small limit lets the penetration grow), `frictionBlock` (the two tangential forces solved together on the Coulomb disk, so that a sliding
  contact slips against its friction force).
- **Warm start** (off by default): with `persistentIds = true`, a constraint gives the solver an identifier per contact, kept from one step to the
  next, so that the solver can start from the previous forces (`LCPConstraintSolver` of SOFA, the `WarmStart...` solvers of the ContactSolvers plugin).
  A contact is followed along the element of its first proximity, also when it slides to the neighbour triangle of the second one: put the rod in
  `from`. A contact that appears on an element at the step where another one leaves it takes its identifier, and
  several contacts of the same two elements are told apart by their order only. If `ProximityKey` does not know the first proximity (tetrahedra,
  fixed points), the contact is new at every step, and `LCPConstraintSolver`, which never forgets an identifier, uses more memory at every step.
  With `frictionBlock` (and no `maxForce1` nor `maxForce2`), a contact also keeps its tangent directions; otherwise the friction forces of the previous step may be taken along other
  axes. The other friction laws depend on these directions, which are then computed again at every step: prefer `frictionBlock` with a warm start.
  Example: `examples/python_scenes/warmStart.py`. If the contacts of a constraint have different numbers of lines, no identifier is given and a warning is written.
- **Swept spheres** - `ConstraintSweptSphere`, `ConstraintSweptClearance` (thickness read from `RadiusProfile`), `surfaceContact` for friction at the surface.

Unit tests are in `tests/unit`; they cover the clearance constraint and its friction, the unilateral resolutions and their options, the barrier and its
friction, the incremental potential scheme on cases with a known answer (imposed motion, friction iterations), the swept constraints, and
the identifiers of the contacts.  Not covered:
the scheme on two mapped bodies, and large scenes.  Known SOFA defect: with two
mapped states of different sizes `MatrixProjectionMethod` reads out of bounds; use a matrix-free solver with the barrier.

## Architecture Overview

ConstraintGeometry transforms collision detections from **CollisionAlgorithm** into constraint-based contact resolution using SOFA's Lagrangian constraint solver.

### Plugin Relationship

```
CollisionAlgorithm → ConstraintGeometry → SOFA ConstraintSolver
   (Detection)          (Constraint)         (Resolution)
```

**CollisionAlgorithm** detects proximities (contacts) between geometries and outputs `DetectionOutputVector`.

**ConstraintGeometry** reads these detections and creates Lagrangian constraints with appropriate directions and resolution strategies.

**SOFA GenericConstraintSolver** solves the resulting LCP (Linear Complementarity Problem) to compute constraint forces.

### Core Components

The plugin is structured around components that work together to define and solve constraints:

-   **`BaseConstraint`**: Transforms collision detections into constraints. Inherits from SOFA's `BaseLagrangianConstraint`.
    - `ConstraintBilateral` - Equality constraints (rigid attachment)
    - `ConstraintUnilateral` - Inequality constraints (contact with friction)
    - `ConstraintInsertion` - Needle insertion with sliding friction

-   **`ConstraintDirection`**: Computes constraint directions from geometric normals.
    - `BindDirection` - Use first geometry's normal
    - `ContactDirection` - Use second geometry's normal  
    - `FirstDirection` / `SecondDirection` - Proximity-based directions
    - `FixedFrameDirection` - Fixed frame basis

-   **`BaseNormalHandler`**: Provides geometric normal information.
    - `EdgeNormalHandler` - For beam/edge geometries
    - `PhongTriangleNormalHandler` - Smooth triangle normals
    - `GouraudTriangleNormalHandler` - Vertex-interpolated normals

-   **Constraint Resolution**: Defines solver behavior for each constraint type.
    - `BilateralResolution.h` - Enforces exact attachment
    - `UnilateralResolution.h` - Non-penetration with optional friction
    - `InsertionResolution.h` - Anisotropic friction model

### Detailed Documentation

**For complete architecture, mathematical formulations, and implementation details, see [doc/ARCHITECTURE.md](doc/ARCHITECTURE.md)**

Topics covered:
- Plugin dependency diagram
- Data flow pipeline
- Component interaction diagrams
- Mathematical formulations for all constraint types
- Constraint building process
- Needle insertion complete example
- Performance optimization strategies

## Acknowledgments
This project builds upon the original repository from [ICube Laboratory, University of Strasbourg](https://icube.unistra.fr/en/) and extends it with custom constraints specifically designed for needle insertion simulations.
