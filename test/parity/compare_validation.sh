#!/usr/bin/env bash
#
# Give the reference configManta.py and the native manta command the same invalid (and a
# few valid) inputs and compare exit status and error message.
#
# usage: compare_validation.sh BUILD_DIR

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"

manta=$(realpath "$1")/bin/manta
work=$(mktemp -d "$TMPDIR/validation.XXXXXX")
trap 'rm -rf "$work"' EXIT
export PATH="$PY2_BIN_DIR:$PATH"
export LD_LIBRARY_PATH="$ORACLE_ZLIB_DIR"

data=$ORACLE_DIR/share/demo/manta/data
ref=$data/Homo_sapiens_assembly19.COST16011_region.fa
normal=$data/HCC1954.NORMAL.30x.compare.COST16011_region.bam
tumor=$data/G15512.HCC1954.1.COST16011_region.bam

# files with various defects
cp "$normal" "$work/noindex.bam"
cp "$normal" "$work/copy.bam"; cp "$normal.bai" "$work/copy.bai"
cp "$normal" "$work/wrong.sam"
cp "$ref" "$work/nofai.fa"
cp "$ref" "$work/badfai.fa"; cut -f1-4 "$ref.fai" > "$work/badfai.fa.fai"
cp "$ref" "$work/short.fa"; head -3 "$ref.fai" > "$work/short.fa.fai"
cp "$ref" "$work/length.fa"; awk 'BEGIN{OFS="\t"} $1=="8"{$2=$2+1} {print}' "$ref.fai" > "$work/length.fa.fai"
cp "$ref" "$work/extra.fa"; { cat "$ref.fai"; printf 'extra\t10\t1\t60\t61\n'; } > "$work/extra.fa.fai"
printf '8\t100\t200\n' > "$work/plain.bed"
printf '8\t100\t200\n' | "$BUILD_ENV_DIR/bin/bgzip" -c > "$work/noindex.bed.gz"
printf 'nochrom\t100\t200\n' | "$BUILD_ENV_DIR/bin/bgzip" -c > "$work/chrom.bed.gz"
"$BUILD_ENV_DIR/bin/tabix" -p bed "$work/chrom.bed.gz"

failures=0
count=0

# the first line of the error message, without the program name
message() {
    if grep -q 'CONFIGURATION ERROR' "$1"; then
        grep -A1 'CONFIGURATION ERROR' "$1" | tail -1
    else
        { grep -E '^[^ ]*: error: ' "$1" || true; } | sed -E 's/^[^ ]*: error: //' | head -1
    fi
}

check() {
    local label=$1; shift
    count=$((count + 1))
    local a=0 b=0
    "$ORACLE_DIR/bin/configManta.py" "$@" --runDir "$work/run_a_$count" > "$work/a.log" 2>&1 || a=$?
    "$manta" "$@" --runDir "$work/run_b_$count" --dryRun > "$work/b.log" 2>&1 || b=$?
    local ma mb
    ma=$(message "$work/a.log")
    mb=$(message "$work/b.log")
    if [ "$a" = "$b" ] && [ "$ma" = "$mb" ]; then
        printf 'same  %-28s %s %s\n' "$label" "$a" "${ma:0:90}"
    else
        failures=$((failures + 1))
        printf 'DIFF  %-28s\n      reference: %s %s\n      native:    %s %s\n' "$label" "$a" "$ma" "$b" "$mb"
    fi
}

base=(--referenceFasta "$ref")
check valid_germline "${base[@]}" --bam "$normal"
check valid_tumor_normal "${base[@]}" --bam "$normal" --tumorBam "$tumor"
check valid_abbreviation --referenceF "$ref" --normalB "$normal" --exo
check no_alignments "${base[@]}"
check two_tumors "${base[@]}" --tumorBam "$normal" --tumorBam "$tumor"
check two_normals_tumor "${base[@]}" --bam "$normal" --bam "$work/copy.bam" --tumorBam "$tumor"
check rna_with_tumor "${base[@]}" --rna --bam "$normal" --tumorBam "$tumor"
check unstranded_dna "${base[@]}" --bam "$normal" --unstrandedRNA
check repeated_bam "${base[@]}" --bam "$normal" --bam "$normal"
check missing_reference --referenceFasta "$work/none.fa" --bam "$normal"
check missing_fai --referenceFasta "$work/nofai.fa" --bam "$normal"
check bad_fai --referenceFasta "$work/badfai.fa" --bam "$normal"
check bad_fai_region --referenceFasta "$work/badfai.fa" --bam "$normal" --region 8
check reference_lacks_chrom --referenceFasta "$work/short.fa" --bam "$normal"
check reference_length --referenceFasta "$work/length.fa" --bam "$normal"
check bam_lacks_chrom --referenceFasta "$work/extra.fa" --bam "$normal"
check missing_bam "${base[@]}" --bam "$work/none.bam"
check bam_extension "${base[@]}" --bam "$work/wrong.sam"
check bam_without_index "${base[@]}" --bam "$work/noindex.bam"
check short_index_name "${base[@]}" --bam "$work/copy.bam"
check missing_stats "${base[@]}" --bam "$normal" --existingAlignStatsFile "$work/none.xml"
check missing_bed "${base[@]}" --bam "$normal" --callRegions "$work/none.bed.gz"
check bed_without_index "${base[@]}" --bam "$normal" --callRegions "$work/noindex.bed.gz"
check bed_unknown_chrom "${base[@]}" --bam "$normal" --callRegions "$work/chrom.bed.gz"
check region_unknown_chrom "${base[@]}" --bam "$normal" --region 99:1-10
check region_reversed "${base[@]}" --bam "$normal" --region 8:10-1
check bad_integer "${base[@]}" --bam "$normal" --scanSizeMb x
check stray_argument "${base[@]}" --bam "$normal" extra1 extra2
check unknown_option "${base[@]}" --bam "$normal" --nonsense
check ambiguous_option "${base[@]}" --bam "$normal" --r x
check missing_config "${base[@]}" --bam "$normal" --config "$work/none.ini"

echo "compared $count cases: $failures differ"
[ "$failures" -eq 0 ]
