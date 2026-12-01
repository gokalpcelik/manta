#!/usr/bin/env bash
#
# Compare two manta run directories, stage by stage in workflow order, so that the
# first reported difference points at the stage which introduced it.
#
# usage: compare_runs.sh RUN_A LIBEXEC_A RUN_B LIBEXEC_B
#
# The libexec directories are used to dump each run's SV locus graph with the program
# which wrote it, because the binary graph format depends on the Boost version.
#
# Only values which legitimately differ between any two runs are removed before the
# comparison (dates, version and command lines, timings).
#
# manta reports inversions as <INV> records in the scored DNA VCFs unless run with
# "--convertInversions 0". If only one of the two runs did so, the other run's scored VCFs
# are first converted with the convertInversion.py script of the reference release.

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"
export LD_LIBRARY_PATH="$ORACLE_ZLIB_DIR"

runA=$(realpath "$1"); libexecA=$(realpath "$2")
runB=$(realpath "$3"); libexecB=$(realpath "$4")
samtools=$BUILD_ENV_DIR/bin/samtools
work=$(mktemp -d "$TMPDIR/compare.XXXXXX")
failures=0
checks=0

# report LABEL FILE_A FILE_B
report() {
    checks=$((checks + 1))
    if cmp -s "$2" "$3"; then
        printf 'same  %-45s %s lines\n' "$1" "$(wc -l < "$2")"
    else
        failures=$((failures + 1))
        printf 'DIFF  %-45s\n' "$1"
        { diff "$2" "$3" || true; } | head -${DIFF_LINES:-8} | cut -c1-200
    fi
}

# compare_file RELATIVE_PATH NORMALIZE_FUNCTION [NORMALIZE_FUNCTION_FOR_B]
compare_file() {
    local rel=$1 normalize=$2 normalizeB=${3:-$2}
    local label=$rel
    [ "$normalize" = "$normalizeB" ] || label="$rel (one side converted)"
    local a="$runA/$rel" b="$runB/$rel"
    if [ ! -e "$a" ] && [ ! -e "$b" ]; then return 0; fi
    if [ ! -e "$a" ] || [ ! -e "$b" ]; then
        checks=$((checks + 1)); failures=$((failures + 1))
        printf 'DIFF  %-45s only present in %s\n' "$rel" "$([ -e "$a" ] && echo A || echo B)"
        return 0
    fi
    local tag=${rel//\//_}
    "$normalize" "$a" > "$work/A.$tag"
    "$normalizeB" "$b" > "$work/B.$tag"
    report "$label" "$work/A.$tag" "$work/B.$tag"
    rm -f "$work/A.$tag" "$work/B.$tag"
}

asis() { cat "$1"; }
boostxml() { sed -E 's/(<boost_serialization signature="serialization::archive" version=")[0-9]+"/\1N"/' "$1"; }
vcfbody() { grep -vE '^##(fileDate|source|startTime|cmdline)=' || true; }
vcfgz() { gzip -dc "$1" | vcfbody; }
# true if a run reported inversions as <INV> records
converts() { grep -qsx 'convertInversions = 1' "$1/manta.config.ini"; }
# a VCF as the reference converter rewrites it
converted_vcfgz() {
    "$PY2_BIN_DIR/python2" "$ORACLE_DIR/libexec/convertInversion.py" "$samtools" "$reference" "$1" | vcfbody
}
# raw candidate generation output is written in thread completion order
rawvcf() { vcfbody < "$1" | LC_ALL=C sort; }
edgetsv() { grep -vE '(wall|Hours)' "$1" || true; }
edgexml() { boostxml "$1" | grep -vE '<(wall|user|system)>' || true; }
bamrecords() { "$samtools" view "$1" | LC_ALL=C sort | md5sum; }

# The command line of every calling program, by task label. Memory and timing settings of
# the two workflow engines are not part of these.
tool_commands() {
    local run=$1 libexec=$2
    local tab=$'\t'
    local tools='(GetAlignmentStats|MergeAlignmentStats|SummarizeAlignmentStats|GetChromDepth|EstimateSVLoci|MergeSVLoci|CheckSVLoci|SummarizeSVLoci|GenerateSVCandidates)'
    if [ -e "$run/manta.config.ini" ]; then
        sed -n -E "s/^.*Launching task: '([^']*)' command: (.*)$/\1\t\2/p" "$run/workspace/workflow.data/logs/workflow_log.txt"
    else
        awk -F'\t' 'BEGIN{OFS="\t"} !/^#/ {print $1, $NF}' "$run/workspace/pyflow.data/state/pyflow_tasks_info.txt"
    fi | grep -E "^[^$tab]*$tab[^ ]*/$tools " | sed -e "s|$libexec/|LIBEXEC/|g" -e "s|$run/|RUN/|g" | LC_ALL=C sort -u
}

if [ -e "$runA/workspace/svHyGen" ] && [ -e "$runB/workspace/svHyGen" ]; then
    tool_commands "$runA" "$libexecA" > "$work/A.commands"
    tool_commands "$runB" "$libexecB" > "$work/B.commands"
    report "program command lines" "$work/A.commands" "$work/B.commands"
fi

compare_file workspace/alignmentStats.xml boostxml
compare_file results/stats/alignmentStatsSummary.txt asis
compare_file workspace/chromDepth.txt asis

if [ -e "$runA/workspace/svLocusGraph.bin" ] && [ -e "$runB/workspace/svLocusGraph.bin" ]; then
    "$libexecA/DumpSVLoci" --graph-file "$runA/workspace/svLocusGraph.bin" > "$work/A.graph"
    "$libexecB/DumpSVLoci" --graph-file "$runB/workspace/svLocusGraph.bin" > "$work/B.graph"
    report "SV locus graph (dump)" "$work/A.graph" "$work/B.graph"
    rm -f "$work/A.graph" "$work/B.graph"
fi
compare_file results/stats/svLocusGraphStats.tsv edgetsv

for name in candidateSV diploidSV somaticSV tumorSV rnaFusion; do
    compare_file "workspace/svHyGen/$name.0000.vcf" rawvcf
done
scoredA=vcfgz; scoredB=vcfgz
if converts "$runA" && ! converts "$runB"; then
    scoredB=converted_vcfgz; convertingRun=$runA
elif converts "$runB" && ! converts "$runA"; then
    scoredA=converted_vcfgz; convertingRun=$runB
fi
if [ "$scoredA" != "$scoredB" ]; then
    reference=$(sed -n 's/^referenceFasta = //p' "$convertingRun/manta.config.ini")
fi
for name in candidateSV candidateSmallIndels rnaSV; do
    compare_file "results/variants/$name.vcf.gz" vcfgz
done
for name in diploidSV somaticSV tumorSV; do
    compare_file "results/variants/$name.vcf.gz" "$scoredA" "$scoredB"
done
compare_file results/stats/svCandidateGenerationStats.tsv edgetsv
compare_file results/stats/svCandidateGenerationStats.xml edgexml

for bam in "$runA"/results/evidence/*.bam "$runB"/results/evidence/*.bam; do
    [ -e "$bam" ] || continue
    echo "results/evidence/$(basename "$bam")"
done | sort -u | while read -r rel; do echo "$rel"; done > "$work/evidence"
while read -r rel; do
    compare_file "$rel" bamrecords
done < "$work/evidence"

rm -rf "$work"
echo "compared $checks outputs: $failures differ"
[ "$checks" -gt 0 ] && [ "$failures" -eq 0 ]
