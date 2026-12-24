#!/usr/bin/env python3
"""Converts the URDF / world description files into data that a SOFA scene can load.

    assets/urdf/*.urdf, *.world, assets/meshes_src/**/*.DAE
        -> assets/generated/robot.json    kinematic tree (KinematicChainMapping conventions) and visuals
        -> assets/generated/world.json    static boxes, movable objects (mass, inertia, pose), rod
        -> assets/generated/*.obj         one mesh per segment and colour, in the frame of the segment

It only reads geometry and parameters. Run it with the virtual environment of the assets:

    .venv-assets/bin/python examples/python3/baxter_rod_sweep/tools/urdf_to_sofa.py
"""
import json
import os
import xml.etree.ElementTree as ET
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import trimesh
from scipy.spatial.transform import Rotation

ASSETS = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "assets")
OUT = os.path.join(ASSETS, "generated")
# Frames kept as segments of their own, in addition to one segment per revolute joint.
KEPT_LINKS = ("torso", "right_gripper", "left_gripper", "right_soft_object")
DEFAULT_COLOR = [0.80, 0.80, 0.80, 1.0]  # visuals without URDF material (the torso)
CREASE_ANGLE = np.radians(35.0)
ROUND_SIDES = 24  # sides of the collision mesh of round objects


def floats(text):
    return [float(v) for v in text.split()]


def transform(xyz=(0, 0, 0), rpy=(0, 0, 0)):
    T = np.eye(4)
    T[:3, :3] = Rotation.from_euler("xyz", rpy).as_matrix()
    T[:3, 3] = xyz
    return T


def origin(element):
    o = element.find("origin")
    if o is None:
        return np.eye(4)
    return transform(floats(o.get("xyz", "0 0 0")), floats(o.get("rpy", "0 0 0")))


def pose7(T):
    """x y z qx qy qz qw, the Rigid3d convention of SOFA."""
    return [float(v) for v in (*T[:3, 3], *Rotation.from_matrix(T[:3, :3]).as_quat())]


def primitive(geometry, sections=48):
    shape = geometry[0]
    if shape.tag == "box":
        return trimesh.creation.box(extents=floats(shape.get("size")))
    if shape.tag == "cylinder":
        return trimesh.creation.cylinder(float(shape.get("radius")), float(shape.get("length")), sections=sections)
    if shape.tag == "sphere":
        # Uniform triangles, for the contact (facets at most 0.1 % of the radius below the sphere).
        return trimesh.creation.icosphere(subdivisions=4, radius=float(shape.get("radius")))
    return None


def load_mesh(path):
    loaded = trimesh.load(path)
    if isinstance(loaded, trimesh.Scene):
        loaded = loaded.to_geometry()
    return trimesh.Trimesh(loaded.vertices, loaded.faces, process=True)


def write_visual(job):
    """Merges the parts of one visual and splits its vertices along the creases."""
    name, parts = job
    meshes = []
    for path, geometry_xml, T in parts:
        mesh = load_mesh(path) if path else primitive(ET.fromstring(geometry_xml))
        mesh.apply_transform(np.array(T))
        meshes.append(mesh)
    mesh = trimesh.util.concatenate(meshes)
    mesh = trimesh.graph.smooth_shade(mesh, angle=CREASE_ANGLE)
    normals = np.array(mesh.vertex_normals)
    normals[np.linalg.norm(normals, axis=1) < 1e-9] = (0.0, 0.0, 1.0)  # vertices of degenerate triangles
    mesh.vertex_normals = normals
    mesh.export(os.path.join(OUT, name), include_normals=True, include_texture=False, include_color=False)
    return name, len(mesh.faces)


def convert_robot(urdf, base):
    robot = ET.parse(urdf).getroot()
    links = {l.get("name"): l for l in robot.findall("link")}
    joints = {j.find("child").get("link"): j for j in robot.findall("joint")}
    segments, visuals, index = [], {}, {}

    def visit(link, parent, T_parent_link):
        """parent: segment that carries the link (-1: world), T_parent_link: pose of the link in it."""
        joint = joints.get(link)
        revolute = joint is not None and joint.get("type") == "revolute"
        if revolute or link in KEPT_LINKS:
            segment = {"name": link, "parent": parent, "restPose": pose7(T_parent_link),
                       "type": "revolute" if revolute else "fixed",
                       "axis": [0.0, 0.0, 1.0], "pivot": [float(v) for v in T_parent_link[:3, 3]]}
            if revolute:
                axis = T_parent_link[:3, :3] @ np.array(floats(joint.find("axis").get("xyz")))
                segment.update(joint=joint.get("name"), axis=[float(v) for v in axis / np.linalg.norm(axis)],
                               limits=[float(joint.find("limit").get(k)) for k in ("lower", "upper")])
            parent, T_parent_link = len(segments), np.eye(4)
            index[link] = parent
            segments.append(segment)
        for visual in links[link].findall("visual"):
            material = visual.find("material")
            color = material.find("color") if material is not None else None
            rgba = tuple(floats(color.get("rgba"))) if color is not None else tuple(DEFAULT_COLOR)
            geometry = visual.find("geometry")
            if geometry[0].tag == "sphere" and float(geometry[0].get("radius")) <= 0.001:
                continue  # 1 mm markers of the head collision frames, attached to the world
            path = None
            if geometry[0].tag == "mesh":
                path = os.path.join(ASSETS, "meshes_src", geometry[0].get("filename").split("/meshes/")[1])
            visuals.setdefault((parent, rgba), []).append(
                (path, ET.tostring(geometry, encoding="unicode"), (T_parent_link @ origin(visual)).tolist()))
        for child, j in joints.items():
            if j.find("parent").get("link") == link:
                visit(child, parent, T_parent_link @ origin(j))

    root = next(l for l in links if l not in joints)
    visit(root, -1, base)

    # The left end of the rod: predecessor frame of the loop closure, fixed to the left gripper.
    loop = robot.find("loop/predecessor")
    segments.append({"name": "rod_tip_target", "parent": index[loop.get("name")], "restPose": pose7(origin(loop)),
                     "type": "fixed", "axis": [0.0, 0.0, 1.0], "pivot": [0.0, 0.0, 0.0]})

    jobs, entries = [], []
    for k, ((segment, rgba), parts) in enumerate(visuals.items()):
        name = f"robot_{k:02d}_{segments[segment]['name']}.obj"
        jobs.append((name, parts))
        entries.append({"segment": segment, "file": name, "color": rgba})

    deformable = links["right_soft_object"].find("hurdf/deformable")
    rod = {"length": float(deformable.find("geometry").get("length")),
           "radius": float(deformable.find("geometry").get("radius")),
           "youngModulus": float(deformable.find("material").get("youngs_modulus")),
           "poissonRatio": float(deformable.find("material").get("poissons_ratio")),
           "density": float(deformable.find("material").get("density")),
           "damping": float(deformable.find("material").get("damping")),
           "restStrain": {k: float(v) for k, v in deformable.find("rest_strain").items()},
           # Strain orders of the source model (-1: disabled) and its collision points, for information.
           "sourceOrders": {k: int(v) for k, v in deformable.find("discretization/orders").items()},
           "sourceCollisionPoints": int(deformable.find("collision").get("points"))}
    return {"segments": segments, "visuals": entries}, rod, jobs


def convert_world(world_file):
    world = ET.parse(world_file).getroot().find("world")
    friction, contact = world.find("surface/friction"), world.find("surface/contact")
    statics = []
    for model in world.findall("model"):
        box = model.find("link/visual/geometry/box/size")
        if box is None:
            continue
        rgba = floats(model.find("link/visual/material/diffuse").text)
        pose = floats(model.find("pose").text)
        statics.append({"name": model.get("name"), "size": floats(box.text), "color": rgba,
                        "pose": pose7(transform(pose[:3], pose[3:]))})
    base, objects, jobs = None, [], []
    for include in world.findall("include"):
        pose = floats(include.find("pose").text)
        T, uri = transform(pose[:3], pose[3:]), os.path.basename(include.find("uri").text)
        if include.find("base") is None:
            base = T
            continue
        name = include.find("name").text
        link = ET.parse(os.path.join(ASSETS, "urdf", uri)).getroot().find("link")
        geometry = link.find("collision/geometry")
        inertia = link.find("inertial/inertia")
        entry = {"name": name, "pose": pose7(T), "mass": float(link.find("inertial/mass").get("value")),
                 "inertia": [float(inertia.get(k)) for k in ("ixx", "iyy", "izz")],
                 "color": floats(link.find("visual/material/color").get("rgba")),
                 "shape": geometry[0].tag, "visual": f"object_{name}.obj", "collision": f"collision_{name}.obj"}
        if entry["shape"] == "sphere":
            entry["radius"] = float(geometry[0].get("radius"))
        path = os.path.join(ASSETS, "urdf", os.path.basename(geometry[0].get("filename", ""))) \
            if entry["shape"] == "mesh" else None
        jobs.append((entry["visual"], [(path, ET.tostring(geometry, encoding="unicode"), np.eye(4).tolist())]))
        mesh = load_mesh(path) if path else primitive(geometry, sections=ROUND_SIDES)
        entry["volume"] = float(mesh.volume)
        mesh.export(os.path.join(OUT, entry["collision"]), include_normals=False, include_texture=False,
                    include_color=False)
        objects.append(entry)
    return base, {"statics": statics, "objects": objects,
                  "floorHeight": 0.0,
                  "friction": float(friction.find("coefficient").text),
                  # Not used by the SOFA scene (rigid contact, no rolling friction), kept for information.
                  "sourceContact": {"model": contact.find("model").text,
                                    "stiffness": float(contact.find("stiffness").text),
                                    "damping": float(contact.find("damping").text),
                                    "rollingFriction": float(friction.find("rolling").text),
                                    "spinningFriction": float(friction.find("spinning").text)},
                  "dt": float(world.find("physics/max_step_size").text)}, jobs


def main():
    os.makedirs(OUT, exist_ok=True)
    base, world, world_jobs = convert_world(os.path.join(ASSETS, "urdf", "baxter_deformable.world"))
    robot, world["rod"], robot_jobs = convert_robot(os.path.join(ASSETS, "urdf", "baxter_deformable.urdf"), base)
    with ProcessPoolExecutor(max_workers=4) as pool:
        for name, faces in pool.map(write_visual, robot_jobs + world_jobs):
            print(f"{name:45s} {faces:7d} triangles")
    for name, data in (("robot.json", robot), ("world.json", world)):
        with open(os.path.join(OUT, name), "w") as f:
            json.dump(data, f, indent=1)
    print(f"{len(robot['segments'])} segments, {len(robot['visuals'])} robot visuals, "
          f"{len(world['objects'])} objects, {len(world['statics'])} static boxes")


if __name__ == "__main__":
    main()
