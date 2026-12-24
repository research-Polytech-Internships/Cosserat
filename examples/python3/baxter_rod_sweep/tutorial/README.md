# Building the Baxter scene in twelve steps

Each step is a scene that runs. It imports the previous ones, so its file only shows **what it adds**.

![The twelve steps](../doc/tutorial.png)

## Before starting

The meshes are generated, not stored in git. From the root of the plugin:

    python3.14 -m venv .venv-assets
    .venv-assets/bin/pip install trimesh==5.2.6 pycollada==0.9.3 numpy==2.5.5 scipy==1.18.1 networkx==3.7 lxml==6.2.1 fast_simplification==0.2.0
    .venv-assets/bin/python examples/python3/baxter_rod_sweep/tools/urdf_to_sofa.py
    .venv-assets/bin/python examples/python3/baxter_rod_sweep/tools/lighten_meshes.py

Then, from this directory, with the panels of SOFA (press *Animate*):

    runSofa -l SofaPython3,SofaImGui -g imgui step_01_world.py

## The steps

| Step | What it adds | What to look at | Try |
|---|---|---|---|
| 1 `world` | gravity, time step, animation loop, camera, floor | the scene graph | - |
| 2 `table` | five boxes | sharp edges: vertices are repeated on each face | another colour |
| 3 `joints` | 15 joint angles -> 20 frames, by `KinematicChainMapping` | the frames of the segments | change an angle in the `joints` object |
| 4 `meshes` | one mesh per segment, by `RigidMapping` | the skin follows the frames | `show_frames=True` |
| 5 `rod` | a Cosserat rod held at one end | it swings like a soft cable | Young's modulus x 100 |
| 6 `two_grippers` | the other end | the equilibrium: a U | `rayleighStiffness` = 0 |
| 7 `motion` | a controller for the joints and the ends of the rod | the rod lags behind the hands | see below |
| 8 `objects` | five rigid bodies, contact with the table | they land and stay still | `tolerance=1e-4`: they creep |
| 9 `rod_contact` | contact of the rod | four objects fall, the cone stays | `ROD_FRICTION = 0.5`: the cone falls too |
| 10 `shadows` | camera, light and shadows of the reference | - | - |
| 11 `measure` | a controller that prints the falls | sphere, block, cuboid, can | - |
| 12 `real_time` | several steps of physics per image | the same falls, at the speed of the clock | `SUBSTEPS = 1` |

## Four points worth understanding

**The unknowns of the rod (step 5).** They are the poses of 61 nodes. The strains between two neighbours (bending, twist,
stretch, shear) give the elastic forces. Each node only touches two others, hence a block tridiagonal matrix, which
`BTDLinearSolver` solves in a time proportional to the number of nodes.

**Held nodes that move (step 7).** `FixedProjectiveConstraint` prevents the solver from moving the ends: the controller
does it, at the beginning of the step. Their velocity must not be the real one: `dt K v` would count twice the
displacement that the elastic force already contains. Only the damping part is kept, hence the factor.

**Points and lines (step 9).** The rod needs a line model *and* a point model. Without the points, `LocalMinDistance`
misses most contacts and the rod goes through the objects.

**The price of an image (step 12).** The GUI draws one image per step of the root. With one step of 5 ms per image,
200 images per simulated second would be needed. The physics is therefore moved to a child node, advanced by five
steps for each image. The measurements are in `PROGRESS.md`, section "Version temps réel".

## Checking a step without a window

    cd .. && source tools/sofa_env.sh
    TUTORIAL_STEP=09 BAXTER_PACED=0 sofa_batch 1375 tools/check_tutorial.py
