"""Deformable solids: tetrahedral meshes of simple shapes, and their finite element model."""
import itertools

import numpy as np

# The six tetrahedra around the diagonal of a cube. Two neighbouring cubes cut their common face the same way.
KUHN = [[(0, 0, 0), *(tuple(int(a in order[:k]) for a in range(3)) for k in (1, 2)), (1, 1, 1)]
        for order in itertools.permutations(range(3))]


def grid_mesh(shape, divisions):
    """Points and tetrahedra of a solid that fills the cube [-1, 1]^3 before `shape` maps it."""
    nx, ny, nz = divisions
    index = np.arange((nx + 1) * (ny + 1) * (nz + 1)).reshape(nx + 1, ny + 1, nz + 1)
    axes = [np.linspace(-1.0, 1.0, n + 1) for n in divisions]
    points = shape(np.stack(np.meshgrid(*axes, indexing="ij"), axis=-1).reshape(-1, 3))
    tetrahedra = np.array([[index[i + a, j + b, k + c] for a, b, c in tet]
                           for i, j, k in itertools.product(range(nx), range(ny), range(nz)) for tet in KUHN])
    negative = volumes(points, tetrahedra) < 0.0
    tetrahedra[negative] = tetrahedra[negative][:, [0, 1, 3, 2]]
    return points, tetrahedra


def volumes(points, tetrahedra):
    a, b, c, d = (np.asarray(points)[tetrahedra[:, k]] for k in range(4))
    return np.einsum("ij,ij->i", np.cross(b - a, c - a), d - a) / 6.0


def surface(tetrahedra):
    """Faces that belong to one tetrahedron only, oriented outwards."""
    faces = np.vstack([tetrahedra[:, f] for f in ([0, 2, 1], [0, 1, 3], [1, 2, 3], [0, 3, 2])])
    _, first, count = np.unique(np.sort(faces, axis=1), axis=0, return_index=True, return_counts=True)
    return faces[first[count == 1]]


def rounded(points, axes):
    """Sends the square (two axes) or the cube (three axes) to the disc or to the ball."""
    p = points.copy()
    norm = np.linalg.norm(p[:, axes], axis=1)
    p[:, axes] *= (np.abs(p[:, axes]).max(axis=1) / np.where(norm > 0.0, norm, 1.0))[:, None]
    return p


def box(size, divisions):
    return grid_mesh(lambda p: 0.5 * np.array(size) * p, divisions)


def ball(radius, divisions=6):
    return grid_mesh(lambda p: radius * rounded(p, [0, 1, 2]), [divisions] * 3)


def frustum(bottom_radius, top_radius, bottom, top, divisions=(4, 4, 6)):
    """Cylinder or truncated cone, of axis z."""
    def shape(p):
        p, s = rounded(p, [0, 1]), 0.5 * (p[:, 2:] + 1.0)
        return np.hstack([p[:, :2] * (bottom_radius + s * (top_radius - bottom_radius)), bottom + s * (top - bottom)])
    return grid_mesh(shape, divisions)


def load_solid(node, filename):
    """Points and tetrahedra of a Gmsh file, looked for in the resources of SOFA too."""
    loader = node.addObject("MeshGmshLoader", name="loader", filename=filename)
    points, tetrahedra = np.array(loader.position.value), np.array(loader.tetrahedra.value)
    negative = volumes(points, tetrahedra) < 0.0
    tetrahedra[negative] = tetrahedra[negative][:, [0, 1, 3, 2]]
    return points, tetrahedra


def add_soft_body(parent, name, mesh, mass, young_modulus, poisson_ratio, color, damping=0.01, skin=None, **contact):
    """Corotational finite elements. `mesh` is in world coordinates.

    skin: arguments of a MeshOBJLoader, for a finer visual mesh than the surface of the tetrahedra.
    """
    points, tetrahedra = mesh
    faces = surface(tetrahedra)
    node = parent.addChild(name)
    node.addObject("EulerImplicitIntegrationScheme", rayleighMass=0.0, rayleighStiffness=damping)
    node.addObject("SparseLDLSolver", name="solver", template="CompressedRowSparseMatrixMat3x3d",
                   parallelInverseProduct=True)
    node.addObject("MeshTopology", name="mesh", position=points.tolist(), tetrahedra=tetrahedra.tolist())
    body = node.addObject("MechanicalObject", name="body", template="Vec3d", position=points.tolist())
    node.addObject("TetrahedronFEMForceField", name="elasticity", method="large", youngModulus=young_modulus,
                   poissonRatio=poisson_ratio)
    node.addObject("UniformMass", totalMass=mass)
    node.addObject("LinearSolverConstraintCorrection", linearSolver="@solver")

    # The points inside the solid have no contact: the surface is renumbered.
    used, renumbered = np.unique(faces, return_inverse=True)
    triangles = renumbered.reshape(faces.shape).tolist()
    collision = node.addChild("collision")
    collision.addObject("MeshTopology", position=points[used].tolist(), triangles=triangles)
    collision.addObject("MechanicalObject", name="points", template="Vec3d", position=points[used].tolist())
    for primitive in ("Triangle", "Line", "Point"):
        collision.addObject(f"{primitive}CollisionModel", **contact)
    collision.addObject("SubsetMapping", indices=used.tolist())
    visual = node.addChild("visual")
    if skin:
        visual.addObject("MeshOBJLoader", name="loader", **skin)
        visual.addObject("OglModel", name="model", src="@loader", color=color)
        visual.addObject("BarycentricMapping", input=body.getLinkPath(), output="@model")
        return body
    visual.addObject("OglModel", name="model", position=points[used].tolist(), triangles=triangles, color=color)
    visual.addObject("SubsetMapping", indices=used.tolist(), input=body.getLinkPath(), output="@model")
    return body
