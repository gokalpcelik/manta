#!/usr/bin/env bash
#
# Verify a manta installation on a small tumor-normal data set.
#
# usage: runDemo.sh [MANTA_PROGRAM [RUN_DIR]]
#
# MANTA_PROGRAM defaults to the one installed with this script, RUN_DIR to
# ./MantaDemoAnalysis (which must not exist).

set -o nounset -o errexit -o pipefail

demoDir=$(dirname "$(realpath "$0")")
manta=${1:-$demoDir/../../../bin/manta}
runDir=${2:-MantaDemoAnalysis}

if [ -e "$runDir" ]; then
    echo "ERROR: Demo analysis directory already exists: '$runDir'. Remove or move it first." >&2
    exit 2
fi

data=$demoDir/data
"$manta" \
    --normalBam "$data/HCC1954.NORMAL.30x.compare.COST16011_region.bam" \
    --tumorBam "$data/G15512.HCC1954.1.COST16011_region.bam" \
    --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa" \
    --region=8:107652000-107655000 --region=11:94974000-94989000 --exome \
    --runDir "$runDir" -j 1 -g 4

# header lines which differ between any two runs
normalize() { gzip -dc "$1" | { grep -vE '^##(fileDate|source|startTime|reference|cmdline)' || true; }; }

status=0
for expected in "$demoDir"/expectedResults/*.vcf.gz; do
    name=$(basename "$expected")
    result=$runDir/results/variants/$name
    if [ ! -f "$result" ]; then
        echo "ERROR: missing result file: $result" >&2
        status=1
    elif ! diff <(normalize "$expected") <(normalize "$result"); then
        echo "ERROR: results differ from the expected results: $name" >&2
        status=1
    fi
done

if [ $status -eq 0 ]; then
    echo "Demo successfully completed: no differences between expected and computed results."
fi
exit $status
