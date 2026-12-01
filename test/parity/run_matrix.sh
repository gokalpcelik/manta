#!/usr/bin/env bash
#
# Run the parity cases on real data and summarize the results.
#
# usage: run_matrix.sh BUILD_DIR [CASE...]
#
# Without CASE arguments every case except the whole genome runs is executed.

set -o nounset -o pipefail
source "$(dirname "$0")/env.sh"
here=$(realpath "$(dirname "$0")")
build=$(realpath "$1"); shift

# Input data. Set these in the environment or in local.env next to this script, which git
# ignores. Every case but "demo" needs some of them.
#   GENOME   reference FASTA
#   WGS      whole genome CRAM
#   WGS_BAM  the same sample as BAM
#   WES      exome CRAM
if [ -e "$here/local.env" ]; then source "$here/local.env"; fi
EXOME_BED=${EXOME_BED:-$PARITY_DIR/inputs/kapa_primary.bed.gz}
PRIMARY_BED=${PRIMARY_BED:-$PARITY_DIR/inputs/primary_contigs.bed.gz}
JOBS=${JOBS:-16}

demo=$ORACLE_DIR/share/demo/manta/data

run() {
    local case=$1; shift
    "$here/run_case.sh" "$case" "$JOBS" "oracle=$ORACLE_DIR native=native:$build" "$@" \
        2>&1 | tee "$PARITY_DIR/logs/case_$case.log"
    local status=${PIPESTATUS[0]}
    summary+=("$case: $([ "$status" -eq 0 ] && echo PASS || echo FAIL) $(grep -E '^compared' "$PARITY_DIR/logs/case_$case.log" | tail -1)")
}

case_demo() {
    run demo_tn --bam "$demo/HCC1954.NORMAL.30x.compare.COST16011_region.bam" \
        --tumorBam "$demo/G15512.HCC1954.1.COST16011_region.bam" \
        --referenceFasta "$demo/Homo_sapiens_assembly19.COST16011_region.fa" \
        --region=8:107652000-107655000 --region=11:94974000-94989000 --exome
}
case_wgs_chr20() { run wgs_chr20 --bam "$WGS" --referenceFasta "$GENOME" --region chr20; }
case_wgs_bam_chr21() { run wgs_bam_chr21 --bam "$WGS_BAM" --referenceFasta "$GENOME" --region chr21; }
case_exome() { run exome --bam "$WES" --referenceFasta "$GENOME" --exome; }
case_exome_bed() { run exome_bed --bam "$WES" --referenceFasta "$GENOME" --exome --callRegions "$EXOME_BED"; }
case_bed_region() {
    run bed_region --bam "$WES" --referenceFasta "$GENOME" --exome --callRegions "$EXOME_BED" \
        --region chr19 --region chr2:1000000-90000000 --region chrM --scanSizeMb 7
}
case_joint() {
    run joint --bam "$WES" --bam "$WGS" --referenceFasta "$GENOME" --region chr21 --region chr22
}
case_tumor_normal() {
    run tumor_normal --bam "$WES" --tumorBam "$WGS" --referenceFasta "$GENOME" --exome \
        --callRegions "$EXOME_BED"
}
case_tumor_normal_depth() {
    run tumor_normal_depth --bam "$WES" --tumorBam "$WGS" --referenceFasta "$GENOME" --region chr22
}
case_tumor_only() { run tumor_only --tumorBam "$WES" --referenceFasta "$GENOME" --exome --callRegions "$EXOME_BED"; }
case_rna() { run rna --bam "$WGS" --referenceFasta "$GENOME" --rna --region chr20; }
case_rna_unstranded() {
    run rna_unstranded --bam "$WGS" --referenceFasta "$GENOME" --rna --unstrandedRNA --region chr21
}
case_evidence() {
    run evidence --bam "$WES" --tumorBam "$WGS" --referenceFasta "$GENOME" --region chr22 \
        --generateEvidenceBam --outputContig --retainTempFiles
}
case_overrides() {
    local ini=$PARITY_DIR/inputs/overrides.ini
    cat > "$ini" <<INI
[manta]
minCandidateVariantSize = 12
minEdgeObservations = 2
graphNodeMaxEdgeCount = 6      ; trailing comment
minCandidateSpanningCount: 4
minScoredVariantSize = 30
minDiploidVariantScore = 5
minPassDiploidVariantScore = 25
minPassDiploidGTScore = 20
enableRemoteReadRetrievalForInsertionsInGermlineCallingModes = no
useOverlapPairEvidence = 1
INI
    run overrides --bam "$WES" --referenceFasta "$GENOME" --exome --region chr19 --region chr17 \
        --config "$ini" --callMemMb 2500
}
case_default_stats() {
    local stats=$PARITY_DIR/runs/wgs_chr20/oracle/workspace/alignmentStats.xml
    run default_stats --bam "$WGS" --referenceFasta "$GENOME" --region chr22 \
        --existingAlignStatsFile "$stats"
}
case_existing_depth() {
    local seed=$PARITY_DIR/inputs/preseed_depth
    mkdir -p "$seed/workspace"
    printf 'chr21\t11.00\n' > "$seed/workspace/chromDepth.txt"
    PRESEED_DIR=$seed run existing_depth --bam "$WGS" --referenceFasta "$GENOME" --region chr21 \
        --useExistingChromDepths
}
case_exome_primary_bed() {
    # whole contigs in a BED file: exercises the BED chromosome ordering with depth estimation
    run exome_primary_bed --bam "$WES" --referenceFasta "$GENOME" --callRegions "$PRIMARY_BED"
}
case_wgs_full() { run wgs_full --bam "$WGS" --referenceFasta "$GENOME" --callRegions "$PRIMARY_BED"; }

cases=("$@")
if [ ${#cases[@]} -eq 0 ]; then
    cases=(demo wgs_chr20 wgs_bam_chr21 exome exome_bed bed_region joint tumor_normal tumor_normal_depth
           tumor_only rna rna_unstranded evidence overrides default_stats existing_depth exome_primary_bed)
fi
summary=()
for name in "${cases[@]}"; do
    "case_$name"
done
echo "################ summary"
printf '%s\n' "${summary[@]}"
