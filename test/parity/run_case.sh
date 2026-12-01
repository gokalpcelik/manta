#!/usr/bin/env bash
#
# Run one named test case with several implementations and compare each with the first.
#
# usage: run_case.sh CASE JOBS "NAME=INSTALL ..." [configManta.py / manta options...]
#
# INSTALL is either an installation with the python workflow or native:BUILD_DIR.
# Existing successful run directories are reused, so the reference is only run once;
# set RERUN=NAME to force one implementation to run again.
#
# If PRESEED_DIR is set, its contents are copied into each new run directory first.

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"
here=$(realpath "$(dirname "$0")")

case=$1; jobs=$2; impls=$3
shift 3
caseDir=$PARITY_DIR/runs/$case
mkdir -p "$caseDir"

refName=""
status=0
for impl in $impls; do
    name=${impl%%=*}; install=${impl#*=}
    run=$caseDir/$name
    runner=$here/run_py_workflow.sh
    if [ "${install#native:}" != "$install" ]; then
        install=${install#native:}
        runner=$here/run_native.sh
    fi
    if [ "${RERUN:-}" = "$name" ] || [ "$(cat "$run/workflow.exitcode.txt" 2>/dev/null)" != "0" ]; then
        rm -rf "$run"
        if [ -n "${PRESEED_DIR:-}" ]; then
            mkdir -p "$run"
            cp -a "$PRESEED_DIR/." "$run/"
        fi
        printf '== %s: running %s: ' "$case" "$name"
        if ! "$runner" "$install" "$run" "$jobs" "$@"; then
            echo "== $case: $name FAILED"
            status=1
            [ -n "$refName" ] || exit 1
            continue
        fi
    fi
    if [ -z "$refName" ]; then
        refName=$name; refInstall=$install
        continue
    fi
    echo "== $case: $refName vs $name"
    "$here/compare_runs.sh" "$caseDir/$refName" "$refInstall/libexec" "$run" "$install/libexec" || status=1
done
exit $status
