#!/usr/bin/env bash
#
# Re-run only candidate generation on the graph of an existing run, with any
# GenerateSVCandidates program, to isolate differences in this stage.
#
# usage: rerun_candidates.sh RUN_DIR PROGRAM OUT_DIR THREADS [extra options...]

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"
export LD_LIBRARY_PATH="$ORACLE_ZLIB_DIR"

run=$(realpath "$1"); program=$(realpath "$2"); out=$3; threads=$4
shift 4
mkdir -p "$out"
out=$(realpath "$out")

# the command recorded by the python workflow, with new output paths
command=$(awk -F'\t' '$1=="generateCandidateSV_0000"{print $NF}' "$run/workspace/pyflow.data/state/pyflow_tasks_info.txt")
read -r -a words <<< "$command"
args=()
index=1
while [ $index -lt ${#words[@]} ]; do
    word=${words[$index]}
    case $word in
        --threads) args+=("$word" "$threads"); index=$((index + 2)) ;;
        *-output-file|--edge-runtime-log|--edge-stats-log|--edge-stats-report)
            args+=("$word" "$out/$(basename "${words[$((index + 1))]}")"); index=$((index + 2)) ;;
        *) args+=("$word"); index=$((index + 1)) ;;
    esac
done
"$program" "${args[@]}" "$@"
for vcf in "$out"/*.vcf; do
    { grep -v "^#" "$vcf" || true; } | LC_ALL=C sort > "$vcf.sorted"
done
