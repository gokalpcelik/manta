# Parity testing against manta 1.6.0

These scripts run the official manta 1.6.0 release and a build of this source on the same
inputs and compare the results stage by stage, so that the first reported difference
points at the stage which introduced it. They are development tools: neither the build
nor `ctest` needs them.

## Setup

All downloads, run directories and temporary files go under `PARITY_DIR`
(default `/mnt/E/manta_parity`). See [env.sh](env.sh) for the other locations.

1. Unpack `manta-1.6.0.centos6_x86_64.tar.bz2` from the
   [Illumina releases page](https://github.com/Illumina/manta/releases/tag/v1.6.0) into
   `$PARITY_DIR/oracle/`.
2. Create the Python 2 environment which drives the release:
   `conda create -n manta-oracle --override-channels -c conda-forge python=2.7`
3. On distributions using zlib-ng the release aborts with
   `Assertion 'compressBound(0xff00) < 0x10000' failed`. Copy a classic `libz.so.1`
   (the one in the environment above works) to `$PARITY_DIR/oracle/zlib/`.

## Scripts

| Script | Purpose |
|---|---|
| `run_matrix.sh BUILD_DIR [CASE...]` | the test cases on real data (see below) |
| `run_case.sh` | one case with any set of implementations |
| `compare_runs.sh` | compare two run directories |
| `compare_validation.sh BUILD_DIR` | exit status and error message for invalid inputs |
| `rerun_candidates.sh` | repeat only candidate generation, to narrow down a difference (e.g. with `--locus-index`) |
| `run_py_workflow.sh`, `run_native.sh` | run one implementation |
| `make_hybrid.sh` | the release's Python workflow driving newly built programs |

## Input data

`run_matrix.sh` reads the locations of its inputs from the environment, or from
`test/parity/local.env`, which git ignores:

    GENOME=/path/to/reference.fa
    WGS=/path/to/genome.cram
    WGS_BAM=/path/to/genome.bam
    WES=/path/to/exome.cram

The exome cases also read BED files from `$PARITY_DIR/inputs/` (`EXOME_BED` and
`PRIMARY_BED`).

## What is compared

Program command lines, alignment statistics, chromosome depths, the SV locus graph, raw
and final VCFs, candidate generation statistics and evidence BAM records. Only dates,
version and command line headers and timings are removed. Raw candidate generation output
is written in thread completion order, so it is compared as a sorted set.

manta reports inversions as `<INV>` records in `diploidSV`, `somaticSV` and `tumorSV` by
default, which 1.6.0 did not. For such a run the release's VCFs are first passed through
its `convertInversion.py`. To compare with the release's output as it is, run manta with
`--convertInversions 0`, for example on an existing run directory:

    manta --rescore --runDir RUN_DIR --convertInversions 0
