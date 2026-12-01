Manta Structural Variant Caller
===============================

Manta calls structural variants (SVs) and indels from mapped
paired-end sequencing reads. It is optimized for analysis of germline
variation in small sets of individuals and somatic variation in
tumor/normal sample pairs. Manta discovers, assembles and scores
large-scale SVs, medium-sized indels and large insertions within a
single efficient workflow. The method is designed for rapid analysis
on standard compute hardware: NA12878 at 50x genomic coverage is
analyzed in less than 20 minutes on a 20 core server, and most WGS
tumor/normal analyses can be completed within 2 hours. Manta combines
paired and split-read evidence during SV discovery and scoring to
improve accuracy, but does not require split-reads or successful
breakpoint assemblies to report a variant in cases where there is
strong evidence otherwise. It provides scoring models for germline
variants in small sets of diploid samples and somatic variants in
matched tumor/normal sample pairs. There is experimental support for
analysis of unmatched tumor samples as well. Manta accepts input read
mappings from BAM or CRAM files and reports all SV and indel inferences
in VCF 4.1 format. See the [user guide][UserGuide] for a full
description of capabilities and limitations.

[UserGuide]:docs/userGuide/README.md

This is a maintained fork of [Illumina Manta](https://github.com/Illumina/manta) 1.6.0,
which is no longer developed. It needs no Python and builds with current compilers,
Boost and htslib. A single `manta` command replaces `configManta.py` and
`runWorkflow.py`:

```
manta --bam sample.bam --referenceFasta genome.fa --runDir analysis -j 16
```

Variant calls are intended to be identical to those of Manta 1.6.0; see
[parity testing](test/parity/README.md). One default differs in how calls are written:
inversions are reported as `<INV>` records instead of breakend pairs in the diploid,
somatic and tumor VCFs. `--convertInversions 0` restores the 1.6.0 representation.

Methods and benchmarking details are described in:

Chen, X. *et al.* (2016) Manta: rapid detection of structural variants and
indels for germline and cancer sequencing applications. *Bioinformatics*,
32, 1220-1222. [doi:10.1093/bioinformatics/btv710][bpaper]

...and the corresponding [open-access pre-print][preprint].

[bpaper]:https://doi.org/10.1093/bioinformatics/btv710
[preprint]:https://doi.org/10.1101/024232


License
-------

Manta source code is provided under the [GPLv3 license](LICENSE.txt).
Manta includes third party code provided under other open source licenses, please see
[COPYRIGHT.txt](COPYRIGHT.txt) for additional details.


Getting Started
---------------

Manta is built from source on 64-bit Linux:

```
conda env create -f environment.yml
conda activate manta-build
cmake -G Ninja -S . -B build -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_INSTALL_PREFIX=$PWD/install
cmake --build build && cmake --install build
install/share/manta/demo/runDemo.sh
```

See the [installation instructions](docs/userGuide/installation.md) for details, including
a [static build](docs/userGuide/installation.md#static-build) whose programs run without
conda or any installed library.


Data Analysis and Interpretation
--------------------------------

After completing installation, see the [Manta user guide][UserGuide]
for instructions on how to run Manta, interpret results and estimate
hardware requirements/compute cost, in addition to a high-level methods
overview.


Manta Code Development
----------------------

For manta code development and debugging details, see the
[Manta developer guide][DeveloperGuide]. This includes details
on Manta's developement protocols, special build instructions,
recommended workflows for investigating
calls, and internal documentation details.

[DeveloperGuide]:docs/developerGuide/README.md
