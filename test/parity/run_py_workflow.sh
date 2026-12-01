#!/usr/bin/env bash
#
# Configure and run an installation that uses the python workflow.
#
# usage: run_py_workflow.sh INSTALL_DIR RUN_DIR JOBS [configManta.py options...]
#
# MEM_GB sets the memory limit (default: whole machine)

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"

install=$(realpath "$1")
runDir=$(realpath -m "$2")
jobs=$3
shift 3

export PATH="$PY2_BIN_DIR:$PATH"
export LD_LIBRARY_PATH="$ORACLE_ZLIB_DIR"

mkdir -p "$(dirname "$runDir")"
"$install/bin/configManta.py" "$@" --runDir "$runDir" > "$runDir.config.log" 2>&1 \
    || { cat "$runDir.config.log" >&2; exit 1; }

memOpt=()
[ -z "${MEM_GB:-}" ] || memOpt=(-g "$MEM_GB")
/usr/bin/time -f "elapsed_s=%e max_rss_kb=%M" -o "$runDir.time" \
    "$runDir/runWorkflow.py" -j "$jobs" "${memOpt[@]}" > "$runDir.run.log" 2>&1 \
    || { tail -50 "$runDir.run.log" >&2; exit 1; }
cat "$runDir.time"
