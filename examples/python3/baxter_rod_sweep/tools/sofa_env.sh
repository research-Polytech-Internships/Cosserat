# Headless runs of the scene and of its checks:
#     source tools/sofa_env.sh
#     sofa_batch 4750 tools/check_robot.py
# A check is a scene: it prints its measures and a line "CHECK name: PASS|FAIL".
# (The python3 of the pixi environment cannot import Sofa: it does not share libpython with SofaPython3.)
SOFA_PREFIX="${SOFA_PREFIX:-/Users/yadagolo/travail/sofa/src/.pixi/envs/standard}"
sofa_run() {
    env -u PYTHONPATH SOFA_ROOT="$SOFA_PREFIX/sofa-build" "$SOFA_PREFIX/sofa-build/bin/runSofa" \
        --noautoload -c no --tmp "$@" 2>&1 \
        | tr '\r' '\n' | sed $'s/\033\\[[0-9;?]*[a-zA-Z]//g; s/^\\[[# -]*\\] [0-9]*\\/[0-9]*//' \
        | grep -vE '^[[:space:]]*$|Loaded plugin|to sys.path|^-+$'
}
sofa_batch() { sofa_run -l SofaPython3 -g batch -n "$1" "$2"; }
# Hidden window; with BAXTER_RECORD=<directory> the frames are saved.
sofa_offscreen() { sofa_run -l SofaPython3,SofaGLFW -g glfw --offscreen -a -n "$1" "$2"; }
