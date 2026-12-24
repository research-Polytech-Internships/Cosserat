"""Table, floor and movable objects, with their collision models."""
import os

from baxter_model import GENERATED

LIGHT = os.path.join(GENERATED, "light")  # written by tools/lighten_meshes.py
STATIC_GROUP, ROD_GROUP = 1, 2  # models of a same group are not tested against each other


def box_mesh(size):
    x, y, z = (0.5 * s for s in size)
    points = [[a * x, b * y, c * z] for c in (-1, 1) for b in (-1, 1) for a in (-1, 1)]
    quads = [[0, 2, 3, 1], [4, 5, 7, 6], [0, 1, 5, 4], [2, 6, 7, 3], [0, 4, 6, 2], [1, 3, 7, 5]]  # outward
    triangles = [t for a, b, c, d in quads for t in ([a, b, c], [a, c, d])]
    return points, triangles, quads


def add_collision_models(node, group=0, moving=True, contact_distance=0.0, lines=True):
    options = {"moving": moving, "simulated": moving, "contactDistance": contact_distance,
               **({"group": group} if group else {})}
    node.addObject("TriangleCollisionModel", **options)
    if lines:
        node.addObject("LineCollisionModel", **options)
        node.addObject("PointCollisionModel", **options)


def add_static_world(root, world, floor_size=40.0):
    """The table (its parts are boxes) and the floor."""
    with root.addChild("table") as table:
        for part in world["statics"]:
            points, triangles, quads = box_mesh(part["size"])
            assert part["pose"][3:] == [0.0, 0.0, 0.0, 1.0]
            points = [[p + c for p, c in zip(point, part["pose"][:3])] for point in points]
            with table.addChild(part["name"]) as node:
                # No edges given: MeshTopology deduces them, and reads out of bounds if the diagonals are missing.
                node.addObject("MeshTopology", position=points, triangles=triangles)
                node.addObject("MechanicalObject", template="Vec3d", position=points)
                add_collision_models(node, STATIC_GROUP, moving=False)
                with node.addChild("visual") as visual:
                    # Vertices are repeated on each face, to keep sharp edges.
                    visual.addObject("OglModel", name="model", color=part["color"],
                                     position=[points[i] for quad in quads for i in quad],
                                     quads=[[4 * k + i for i in range(4)] for k in range(len(quads))])
    with root.addChild("floor") as floor:
        a, z = 0.5 * floor_size, world["floorHeight"]
        points = [[-a, -a, z], [a, -a, z], [a, a, z], [-a, a, z]]
        floor.addObject("MeshTopology", position=points, triangles=[[0, 1, 2], [0, 2, 3]])
        floor.addObject("MechanicalObject", template="Vec3d", position=points)
        add_collision_models(floor, STATIC_GROUP, moving=False, lines=False)
        with floor.addChild("visual") as visual:
            visual.addObject("OglModel", name="model", color=[0.745, 0.765, 0.81, 1.0], position=points,
                             quads=[[0, 1, 2, 3]])


def add_objects(root, world, light=()):
    """Free rigid bodies. Returns their MechanicalObject by name. light: names whose collision mesh is the light one."""
    bodies = {}
    with root.addChild("movables") as parent:
        for item in world["objects"]:
            with parent.addChild(item["name"]) as node:
                node.addObject("EulerImplicitIntegrationScheme", rayleighMass=0.0, rayleighStiffness=0.0)
                node.addObject("SparseLDLSolver", name="solver", template="CompressedRowSparseMatrixd")
                body = node.addObject("MechanicalObject", name="body", template="Rigid3d", position=[item["pose"]])
                # Not UniformMass, which applies the inertia along the world axes even when the body turns.
                # stiffness=False leaves out the unsymmetric gyroscopic tangent: the matrix is factorised as LDL^T.
                node.addObject("RigidBodyMass", mass=[item["mass"]], inertia=[[*item["inertia"], 0.0, 0.0, 0.0]],
                               stiffness=False)
                node.addObject("LinearSolverConstraintCorrection", linearSolver="@solver")
                with node.addChild("collision") as collision:
                    # The sphere is a fine mesh too: SphereCollisionModel applies the contact forces at the centre,
                    # hence no friction torque, and the sphere would slide without rolling.
                    collision.addObject("MeshOBJLoader", name="loader",
                                        filename=os.path.join(LIGHT if item["name"] in light else GENERATED,
                                                              item["collision"]))
                    collision.addObject("MeshTopology", src="@loader")
                    collision.addObject("MechanicalObject", name="points", template="Vec3d")
                    add_collision_models(collision)
                    collision.addObject("RigidMapping")
                with node.addChild("visual") as visual:
                    visual.addObject("MeshOBJLoader", name="loader", filename=os.path.join(GENERATED, item["visual"]))
                    visual.addObject("OglModel", name="model", src="@loader", color=item["color"])
                    visual.addObject("RigidMapping", input=body.getLinkPath(), output="@model")
                bodies[item["name"]] = body
    return bodies
