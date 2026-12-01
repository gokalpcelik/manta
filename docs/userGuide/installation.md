Manta User Guide - Installation
===============================

[User Guide Home](README.md)

## Prerequisites

Manta is built from source on 64-bit Linux. Python is not required.

| Needed | Minimum version |
|---|---|
| C++17 compiler (GCC or Clang) | GCC 9 |
| CMake | 3.20 |
| Boost (date_time, filesystem, program_options, serialization, timer, chrono, unit_test_framework) | 1.74 |
| htslib and its pkg-config file | 1.15 |
| zlib | |
| samtools (only at runtime, for `--generateEvidenceBam` and the workflow tests) | |

The tested combination is GCC 16.2, CMake 4.5, Boost 1.92 and htslib 1.25.

## Build with conda

`environment.yml` in the source directory describes the tested build environment:

```
conda env create -f environment.yml
conda activate manta-build
cmake -G Ninja -S . -B build -DCMAKE_PREFIX_PATH=$CONDA_PREFIX -DCMAKE_INSTALL_PREFIX=/path/to/manta
cmake --build build
ctest --test-dir build --output-on-failure
cmake --install build
```

The installed programs use the libraries of the environment they were built in, so keep
that environment. Alternatively, copy the required shared libraries into
`/path/to/manta/lib`, which the programs also search.

## Build with system packages

Install the development packages of Boost, htslib and zlib from your distribution, then
use the same `cmake` commands without `-DCMAKE_PREFIX_PATH`.

## Installation layout

```
bin/manta                    the command which runs an analysis
bin/convertInversion         optional VCF post-processing tools; manta itself already
bin/denovo_scoring           reports inversions as <INV> in its scored VCFs
bin/updateSampleFTFilter
libexec/                     calling programs run by manta
share/manta/manta.ini        default settings (optional)
share/manta/demo/            demo data and test script
```

The installation directory can be moved: `manta` finds the other files relative to
itself.

## Demo

To verify an installation, run:

```
/path/to/manta/share/manta/demo/runDemo.sh
```

This creates a `MantaDemoAnalysis` directory under the current working directory, runs
Manta on a small demo dataset, and compares the somatic structural variant output to an
expected result. See [the demo README](../../src/demo/README.md).
