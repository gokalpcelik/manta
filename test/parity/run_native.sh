#!/usr/bin/env bash
#
# Run the native manta command with a clean environment (no python on the PATH).
#
# usage: run_native.sh BUILD_DIR RUN_DIR JOBS [manta options...]
#
# MEM_GB sets the memory limit (default: whole machine)

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"

build=$(realpath "$1")
runDir=$(realpath -m "$2")
jobs=$3
shift 3

mkdir -p "$(dirname "$runDir")"
memOpt=()
[ -z "${MEM_GB:-}" ] || memOpt=(-g "$MEM_GB")
env -i PATH="$BUILD_ENV_DIR/bin:/usr/bin:/bin" HOME="$HOME" TMPDIR="$TMPDIR" REF_PATH="$REF_PATH" \
    /usr/bin/time -f "elapsed_s=%e max_rss_kb=%M" -o "$runDir.time" \
    "$build/bin/manta" "$@" --runDir "$runDir" -j "$jobs" "${memOpt[@]}" > "$runDir.run.log" 2>&1 \
    || { tail -50 "$runDir.run.log" >&2; exit 1; }
cat "$runDir.time"
