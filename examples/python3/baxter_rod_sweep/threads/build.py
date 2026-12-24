"""Compiles background.cpp with the options of the Python bindings of the SOFA build. Writes only in this folder."""
import json
import os
import shlex
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
PREFIX = os.environ.get("SOFA_PREFIX", "/Users/yadagolo/travail/sofa/src/.pixi/envs/standard")
with open(os.path.join(PREFIX, "sofa-build", "compile_commands.json")) as f:
    command = next(c["command"] for c in json.load(f) if c["file"].endswith("Submodule_Simulation.cpp"))
options = shlex.split(command)
options = options[:options.index("-o")]
subprocess.run([*options, "-shared", "-undefined", "dynamic_lookup", os.path.join(HERE, "background.cpp"),
                "-o", os.path.join(HERE, "background.so")], check=True)
