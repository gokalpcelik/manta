#!/usr/bin/env bash
#
# End to end tests of the behaviour of the manta command, using the demo data.
#
# usage: testWorkflow.sh PREFIX
#
# PREFIX is an installation or build directory holding bin/, libexec/ and
# share/manta/demo/. samtools must be on the PATH.

set -o nounset -o errexit -o pipefail

prefix=$(realpath "$1")
manta=$prefix/bin/manta
data=$prefix/share/manta/demo/data
work=$(mktemp -d "${TMPDIR:-/tmp}/manta_workflow_test.XXXXXX")
trap 'rm -rf "$work"' EXIT

inputs=(--bam "$data/HCC1954.NORMAL.30x.compare.COST16011_region.bam"
        --tumorBam "$data/G15512.HCC1954.1.COST16011_region.bam"
        --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa"
        --region=8:107652000-107655000 --region=11:94974000-94989000 --exome)
resources=(-j 2 -g 8)
export MANTA_TASK_RETRY_DELAY_SECONDS=0

fail() {
    echo "FAILED: $*" >&2
    [ ! -f "$work/out" ] || tail -30 "$work/out" >&2
    exit 1
}

# expect STATUS COMMAND... : run a command and check its exit status, output goes to $work/out
expect() {
    local wanted=$1 status=0
    shift
    "$@" > "$work/out" 2>&1 || status=$?
    [ "$status" -eq "$wanted" ] || fail "expected exit status $wanted, got $status: $*"
}

output_has() { grep -qF -- "$1" "$work/out" || fail "output lacks: $1"; }

records() { gzip -dc "$1" | { grep -v '^##' || true; }; }

same_records() {
    for name in candidateSV candidateSmallIndels diploidSV somaticSV; do
        diff <(records "$1/results/variants/$name.vcf.gz") <(records "$2/results/variants/$name.vcf.gz") \
            || fail "$name differs between $1 and $2"
    done
}

# the GenerateSVCandidates command of a run
candidate_command() {
    grep "Launching task: 'generateCandidateSV_0000'" "$1/workspace/workflow.data/logs/workflow_log.txt" | tail -1
}

launch_count() {
    grep -c "Launching task: '$2'" "$1/workspace/workflow.data/logs/workflow_log.txt" || true
}

echo "== command line basics"
expect 2 "$manta"
output_has "Usage: manta"
expect 0 "$manta" --help
output_has "--minPassSomaticScore"
expect 2 "$manta" --allHelp
output_has "--scanSizeMb"
expect 0 "$manta" --version
expect 2 "$manta" --noSuchOption
output_has "no such option"
expect 2 "$manta" "${inputs[@]}" --runDir "$work/bad" stray
output_has "unrecognized argument"
expect 2 "$manta" "${inputs[@]}" --runDir "$work/bad" --rna
output_has "RNA mode currently requires exactly one normal sample"
expect 2 "$manta" "${inputs[@]}" --runDir "$work/bad" --unstrandedRNA
expect 2 "$manta" --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa" --runDir "$work/bad"
output_has "No normal or tumor sample alignment files specified"
expect 2 "$manta" "${inputs[@]}" --region 99 --runDir "$work/bad"
output_has "not found in reference genome"
expect 2 "$manta" "${inputs[@]}" --runDir "$work/bad" --minSomaticScore ten
expect 2 "$manta" "${inputs[@]}" --runDir "$work/bad" --mode sge
[ ! -e "$work/bad" ] || fail "a rejected command created the run directory"

echo "== dry run"
expect 0 "$manta" "${inputs[@]}" --runDir "$work/dry" --dryRun "${resources[@]}"
output_has "generateCandidateSV_0000"
output_has "sort_sortSomaticSV"
[ ! -e "$work/dry" ] || fail "dry run created the run directory"

echo "== insufficient memory"
expect 1 "$manta" "${inputs[@]}" --runDir "$work/low" -j 2 -g 3
output_has "exceeds the resources"
[ ! -e "$work/low/manta.config.ini" ] || fail "a run which could not start saved its settings"

echo "== complete run, resume and rescore"
expect 0 "$manta" "${inputs[@]}" --runDir "$work/full" "${resources[@]}"
[ "$(cat "$work/full/workflow.exitcode.txt")" = 0 ] || fail "exit code file"
expect 2 "$manta" "${inputs[@]}" --runDir "$work/full" "${resources[@]}"
output_has "--resume"
expect 0 "$manta" --resume --runDir "$work/full" "${resources[@]}"
[ "$(launch_count "$work/full" generateCandidateSV_0000)" = 1 ] || fail "resume repeated completed work"
expect 2 "$manta" --resume --runDir "$work/full" --minSomaticScore 20
output_has "can't be changed"
expect 2 "$manta" --rescore --runDir "$work/full" --minEdgeObservations 2
output_has "can't be changed"
expect 2 "$manta" --rescore --runDir "$work/full" --exome
expect 2 "$manta" --resume --runDir "$work/nowhere"
cp -r "$work/full" "$work/before_rescore"
expect 0 "$manta" --rescore --runDir "$work/full" "${resources[@]}"
[ "$(launch_count "$work/full" generateCandidateSV_0000)" = 2 ] || fail "rescore did not re-run scoring"
[ "$(launch_count "$work/full" mergeLocusGraph)" = 1 ] || fail "rescore rebuilt the graph"
same_records "$work/before_rescore" "$work/full"

echo "== inversions are reported as <INV> records in the scored VCFs unless turned off"
# the number of <INV> records and of inversion breakend records of a result file
symbolic() { records "$work/full/results/variants/$1.vcf.gz" | awk -F'\t' '$5 == "<INV>" { n++ } END { print n+0 }'; }
breakends() {
    records "$work/full/results/variants/$1.vcf.gz" | awk -F'\t' '
        $5 ~ /^\[/ || $5 ~ /\]$/ { split($5, allele, /[][]/); split(allele[2], mate, ":"); if (mate[1] == $1) n++ }
        END { print n+0 }'
}
[ "$(symbolic somaticSV)" -ge 1 ] || fail "no <INV> record by default"
[ "$(breakends somaticSV)" = 0 ] || fail "inversion breakends left by default"
[ "$(symbolic candidateSV)" = 0 ] || fail "candidates were converted"
[ "$(breakends candidateSV)" -ge 2 ] || fail "candidate inversion breakends"
cp "$work/full/results/variants/candidateSV.vcf.gz" "$work/candidates.vcf.gz"
expect 0 "$manta" --rescore --runDir "$work/full" --convertInversions 0 "${resources[@]}"
grep -q '^convertInversions = 0$' "$work/full/manta.config.ini" || fail "convertInversions not saved"
[ "$(symbolic somaticSV)" = 0 ] || fail "<INV> record although conversion is off"
[ "$(breakends somaticSV)" -ge 2 ] || fail "no inversion breakends although conversion is off"
diff <(records "$work/candidates.vcf.gz") <(records "$work/full/results/variants/candidateSV.vcf.gz") \
    || fail "the setting changed the candidates"
# the separate tool turns this output into the default one
for name in diploidSV somaticSV; do
    "$prefix/bin/convertInversion" "$data/Homo_sapiens_assembly19.COST16011_region.fa" \
        "$work/full/results/variants/$name.vcf.gz" > "$work/$name.converted.vcf"
    diff <(grep -v '^##' "$work/$name.converted.vcf") \
        <(records "$work/before_rescore/results/variants/$name.vcf.gz") || fail "convertInversion differs: $name"
done
expect 0 "$manta" --rescore --runDir "$work/full" --convertInversions 1 "${resources[@]}"
same_records "$work/before_rescore" "$work/full"
expect 0 "$manta" --rescore --runDir "$work/full" --minPassSomaticScore 1000 "${resources[@]}"
candidate_command "$work/full" | grep -q -- "--min-pass-somatic-score 1000 " || fail "rescore setting not applied"
grep -q '^minPassSomaticScore = 1000$' "$work/full/manta.config.ini" || fail "rescore setting not saved"

echo "== settings: defaults, configuration file and command line"
candidate_command "$work/before_rescore" | grep -q -- "--min-somatic-score 10 --min-pass-somatic-score 30 " \
    || fail "default settings"
printf '[manta]\nminSomaticScore = 11\nminPassSomaticScore = 31\nenableEvidenceSignalFilter = 0\n' > "$work/my.ini"
expect 0 "$manta" "${inputs[@]}" --config "$work/my.ini" --runDir "$work/ini" "${resources[@]}"
candidate_command "$work/ini" | grep -q -- "--min-somatic-score 11 --min-pass-somatic-score 31 " || fail "--config"
candidate_command "$work/ini" | grep -q -- "--skip-evidence-signal-filter" || fail "evidence signal filter"
expect 0 "$manta" "${inputs[@]}" --minSomaticScore 11 --minPassSomaticScore=31 --enableEvidenceSignalFilter no \
    --runDir "$work/flags" "${resources[@]}"
strip_paths() { candidate_command "$1" | sed -e 's/^.*command: //' -e "s|$1/|RUN/|g"; }
[ "$(strip_paths "$work/ini")" = "$(strip_paths "$work/flags")" ] || fail "flags and --config differ"
expect 0 "$manta" "${inputs[@]}" --config "$work/my.ini" --minSomaticScore 12 --runDir "$work/both" \
    "${resources[@]}"
candidate_command "$work/both" | grep -q -- "--min-somatic-score 12 --min-pass-somatic-score 31 " \
    || fail "command line precedence"

echo "== every calling setting reaches its program"
expect 0 "$manta" "${inputs[@]}" --runDir "$work/all" --dryRun "${resources[@]}" \
    --minCandidateVariantSize 9 --minEdgeObservations 4 --graphNodeMaxEdgeCount 11 \
    --minCandidateSpanningCount 5 --minScoredVariantSize 51 --minDiploidVariantScore 12 \
    --minPassDiploidVariantScore 22 --minPassDiploidGTScore 16 --minSomaticScore 13 --minPassSomaticScore 33 \
    --enableRemoteReadRetrievalForInsertionsInCancerCallingModes 1 --useOverlapPairEvidence 1
for option in "--min-candidate-sv-size 9" "--min-edge-observations 4" "--max-edge-count 11" \
    "--min-candidate-spanning-count 5" "--min-scored-sv-size 51" "--min-qual-score 12" \
    "--min-pass-qual-score 22" "--min-pass-gt-score 16" "--min-somatic-score 13" "--min-pass-somatic-score 33" \
    "--enable-remote-read-retrieval" "--use-overlapping-pair" "extract-small-indels" ; do
    output_has "$option"
done
output_has "candidateSV.vcf.gz 50 "
expect 0 "$manta" --bam "$data/HCC1954.NORMAL.30x.compare.COST16011_region.bam" \
    --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa" --rna --unstrandedRNA \
    --rnaMinCandidateVariantSize 999 --runDir "$work/rna" --dryRun "${resources[@]}"
for option in "--min-candidate-sv-size 999" "--rna --unstranded" "--use-overlapping-pair" \
    "--ignore-anom-proper-pair" "--rna-output-file"; do
    output_has "$option"
done

echo "== each setting behaves the same as a flag and in a configuration file, and the flag wins"
# the tasks listed by a dry run, without the run directory and without the steps which
# record the command line in the VCF headers
tasks() {
    local run=$1
    shift
    "$manta" "${inputs[@]}" --runDir "$run" --dryRun "${resources[@]}" "$@" \
        | grep -v '^fixVcfHeader_' | sed -e "s|$run/|RUN/|g"
}
germline=(--bam "$data/HCC1954.NORMAL.30x.compare.COST16011_region.bam"
          --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa")
for setting in minCandidateVariantSize:9:10 rnaMinCandidateVariantSize:999:998 minEdgeObservations:4:5 \
    graphNodeMaxEdgeCount:11:12 minCandidateSpanningCount:5:6 minScoredVariantSize:51:52 \
    minDiploidVariantScore:12:13 minPassDiploidVariantScore:22:23 minPassDiploidGTScore:16:17 \
    minSomaticScore:13:14 minPassSomaticScore:33:34 \
    enableRemoteReadRetrievalForInsertionsInGermlineCallingModes:0:1 \
    enableRemoteReadRetrievalForInsertionsInCancerCallingModes:1:0 \
    useOverlapPairEvidence:1:0 enableEvidenceSignalFilter:0:1 estimateMemMb:1600:1700 mergeMemMb:4200:4300 \
    convertInversions:0:1; do
    IFS=: read -r key value other <<< "$setting"
    mode=("${inputs[@]:0:4}")
    case $key in
        rnaMin*) mode=("${germline[@]}" --rna) ;;
        *Germline*) mode=("${germline[@]}") ;;
    esac
    saved=("${inputs[@]}")
    inputs=("${mode[@]}" --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa")
    printf '[manta]\n%s = %s\n' "$key" "$value" > "$work/one.ini"
    printf '[manta]\n%s = %s\n' "$key" "$other" > "$work/other.ini"
    tasks "$work/s_flag" "--$key" "$value" > "$work/flag.tasks"
    tasks "$work/s_ini" --config "$work/one.ini" > "$work/ini.tasks"
    tasks "$work/s_win" --config "$work/other.ini" "--$key" "$value" > "$work/win.tasks"
    tasks "$work/s_other" "--$key" "$other" > "$work/other.tasks"
    inputs=("${saved[@]}")
    diff "$work/flag.tasks" "$work/ini.tasks" > /dev/null || fail "$key: flag and configuration file differ"
    diff "$work/flag.tasks" "$work/win.tasks" > /dev/null || fail "$key: flag does not override the file"
    # memory reservations don't appear in the commands
    case $key in
        *MemMb) ;;
        *) ! diff "$work/flag.tasks" "$work/other.tasks" > /dev/null || fail "$key has no effect" ;;
    esac
done
# which outputs the conversion applies to, by calling mode
converted_tasks() { { grep -- '--convert-inversions' "$work/out" || true; } | cut -f1 -d' ' | cut -f1 | sort | xargs; }
expect 0 "$manta" "${inputs[@]}" --runDir "$work/modes" --dryRun "${resources[@]}"
[ "$(converted_tasks)" = "sort_sortDiploidSV sort_sortSomaticSV" ] || fail "tumor-normal: $(converted_tasks)"
tumorOnly=(--tumorBam "$data/G15512.HCC1954.1.COST16011_region.bam"
           --referenceFasta "$data/Homo_sapiens_assembly19.COST16011_region.fa")
expect 0 "$manta" "${tumorOnly[@]}" --runDir "$work/modes" --dryRun "${resources[@]}"
[ "$(converted_tasks)" = "sort_sortTumorSV" ] || fail "tumor-only: $(converted_tasks)"
expect 0 "$manta" "${germline[@]}" --rna --runDir "$work/modes" --dryRun "${resources[@]}"
[ "$(converted_tasks)" = "" ] || fail "RNA: $(converted_tasks)"

expect 1 "$manta" "${inputs[@]}" --runDir "$work/mem" --mergeMemMb 9000 -j 2 -g 8
output_has "exceeds the resources"
expect 1 "$manta" "${inputs[@]}" --runDir "$work/mem" --estimateMemMb 9000 -j 2 -g 8
output_has "exceeds the resources"

echo "== unlimited resources"
expect 0 "$manta" "${inputs[@]}" --runDir "$work/unlimited" -j unlimited -g unlimited
same_records "$work/before_rescore" "$work/unlimited"

echo "== evidence BAMs"
expect 0 "$manta" "${inputs[@]}" --runDir "$work/evidence" --generateEvidenceBam --outputContig "${resources[@]}"
[ "$(ls "$work/evidence/results/evidence/" | grep -c '\.bam$')" = 2 ] || fail "evidence bam files"
[ "$(ls "$work/evidence/results/evidence/" | grep -c '\.bai$')" = 2 ] || fail "evidence bam indices"

# an installation whose candidate generation misbehaves as requested
broken=$work/broken
mkdir -p "$broken/libexec" "$broken/bin"
cp "$manta" "$broken/bin/"
for program in "$prefix"/libexec/*; do ln -s "$program" "$broken/libexec/"; done
rm "$broken/libexec/GenerateSVCandidates"
cat > "$broken/libexec/GenerateSVCandidates" <<EOF
#!/usr/bin/env bash
case \$(cat "$work/mode") in
    fail-once) [ -e "$work/failed" ] || { touch "$work/failed"; echo "induced failure" >&2; exit 3; } ;;
    fail)      echo "induced failure" >&2; exit 3 ;;
    hang)      touch "$work/hanging"; sleep 300 & echo \$! > "$work/sleep.pid"; wait ;;
esac
exec "$prefix/libexec/GenerateSVCandidates" "\$@"
EOF
chmod +x "$broken/libexec/GenerateSVCandidates"

echo "== a failing task is retried"
echo fail-once > "$work/mode"
expect 0 "$broken/bin/manta" "${inputs[@]}" --runDir "$work/retry" "${resources[@]}"
[ "$(launch_count "$work/retry" generateCandidateSV_0000)" = 2 ] || fail "retry count"
grep -q "induced failure" "$work/retry/workspace/workflow.data/logs/tasks_stderr_log.txt" || fail "stderr log"
grep -q "WARNING" "$work/retry/workflow.warning.log.txt" || fail "warning log"

echo "== a task which keeps failing stops the workflow, which can be resumed"
echo fail > "$work/mode"
expect 1 "$broken/bin/manta" "${inputs[@]}" --runDir "$work/failing" "${resources[@]}"
[ "$(launch_count "$work/failing" generateCandidateSV_0000)" = 3 ] || fail "expected two retries"
[ "$(cat "$work/failing/workflow.exitcode.txt")" = 1 ] || fail "exit code file after failure"
grep -q "induced failure" "$work/failing/workflow.error.log.txt" || fail "error log"
[ "$(launch_count "$work/failing" sort_sortCandidateSV)" = 0 ] || fail "dependent task ran after failure"
echo ok > "$work/mode"
expect 0 "$broken/bin/manta" --resume --runDir "$work/failing" "${resources[@]}"
[ "$(launch_count "$work/failing" mergeLocusGraph)" = 1 ] || fail "resume repeated completed work"
same_records "$work/before_rescore" "$work/failing"

echo "== interruption and the run directory lock"
for signal in TERM KILL; do
    run=$work/signal_$signal
    rm -f "$work/hanging" "$work/sleep.pid"
    echo hang > "$work/mode"
    "$broken/bin/manta" "${inputs[@]}" --runDir "$run" "${resources[@]}" > "$work/signal.log" 2>&1 &
    pid=$!
    for _ in $(seq 600); do
        [ -e "$work/sleep.pid" ] && break
        sleep 0.1
    done
    [ -s "$work/sleep.pid" ] || fail "workflow did not reach candidate generation"
    expect 1 "$manta" --resume --runDir "$run" "${resources[@]}"
    output_has "Another manta process"
    [ ! -e "$run/workflow.exitcode.txt" ] || fail "exit code file exists while running"
    kill -$signal $pid
    status=0
    wait $pid || status=$?
    if [ $signal = TERM ]; then
        [ $status = 1 ] || fail "exit status after SIGTERM: $status"
        [ "$(cat "$run/workflow.exitcode.txt")" = 1 ] || fail "exit code file after SIGTERM"
        sleep 0.5
        ! kill -0 "$(cat "$work/sleep.pid")" 2>/dev/null || fail "task processes survived SIGTERM"
    else
        kill "$(cat "$work/sleep.pid")" 2>/dev/null || true
    fi
    echo ok > "$work/mode"
    expect 0 "$broken/bin/manta" --resume --runDir "$run" "${resources[@]}"
    same_records "$work/before_rescore" "$run"
done

echo "All workflow tests passed."
