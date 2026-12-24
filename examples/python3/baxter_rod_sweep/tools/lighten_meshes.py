"""Light meshes for the real-time scene, from the files written by urdf_to_sofa.py.

    assets/generated/robot_*.obj -> assets/generated/light/robot_*.obj    a tenth of the triangles
    round objects                -> assets/generated/light/collision_*.obj

    .venv-assets/bin/python examples/python3/baxter_rod_sweep/tools/lighten_meshes.py
"""
import json
import os
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import trimesh
from urdf_to_sofa import CREASE_ANGLE, OUT

LIGHT = os.path.join(OUT, "light")
KEPT, FEWEST = 0.1, 300  # fraction of the triangles, and number under which a mesh is not reduced
SIDES, SPHERE_LEVEL = 12, 3  # 24 and 4 in urdf_to_sofa.py: the contacts at rest are twice to three times fewer


def lighten_visual(name):
    mesh = trimesh.load(os.path.join(OUT, name), process=False)
    mesh = trimesh.Trimesh(mesh.vertices, mesh.faces, process=True)  # merges the vertices split along the creases
    before = len(mesh.faces)
    if before > FEWEST:
        mesh = mesh.simplify_quadric_decimation(face_count=max(FEWEST, int(KEPT * before)))
    mesh = trimesh.graph.smooth_shade(mesh, angle=CREASE_ANGLE)
    normals = np.array(mesh.vertex_normals)
    normals[np.linalg.norm(normals, axis=1) < 1e-9] = (0.0, 0.0, 1.0)
    mesh.vertex_normals = normals
    mesh.export(os.path.join(LIGHT, name), include_normals=True, include_texture=False, include_color=False)
    return name, before, len(mesh.faces)


def round_mesh(item):
    """Same radius and height as the collision mesh of urdf_to_sofa.py, None for a box."""
    if item["shape"] == "box":
        return None
    if item["shape"] == "sphere":
        return trimesh.creation.icosphere(subdivisions=SPHERE_LEVEL, radius=item["radius"])
    low, high = trimesh.load(os.path.join(OUT, item["collision"]), process=False).bounds
    if item["shape"] == "cylinder":
        mesh = trimesh.creation.cylinder(high[0], high[2] - low[2], sections=SIDES)
    else:
        mesh = trimesh.creation.cone(high[0], high[2] - low[2], sections=SIDES)
    mesh.apply_translation([0.0, 0.0, low[2] - mesh.bounds[0][2]])
    return mesh


def main():
    os.makedirs(LIGHT, exist_ok=True)
    with open(os.path.join(OUT, "robot.json")) as f:
        names = [visual["file"] for visual in json.load(f)["visuals"]]
    with ProcessPoolExecutor(max_workers=4) as pool:
        results = list(pool.map(lighten_visual, names))
    print(f"robot: {sum(r[1] for r in results)} -> {sum(r[2] for r in results)} triangles")
    with open(os.path.join(OUT, "world.json")) as f:
        for item in json.load(f)["objects"]:
            mesh = round_mesh(item)
            if mesh is not None:
                mesh.export(os.path.join(LIGHT, item["collision"]), include_normals=False, include_texture=False,
                            include_color=False)
                print(f"{item['collision']}: {len(mesh.vertices)} vertices, z from {mesh.bounds[0][2]:.3f} to "
                      f"{mesh.bounds[1][2]:.3f}")


if __name__ == "__main__":
    main()
