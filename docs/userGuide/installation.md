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

## Static build

A static build produces the same programs with every library linked in, including the C
library. The installed directory can be copied to another 64-bit Linux machine and run
without conda or any installed library.

The steps use conda for the compiler and the compression libraries. Boost, libdeflate
and htslib are built from source: conda-forge has no static Boost or libdeflate, and the
packaged static htslib loads plugins at run time, which a static program cannot do
reliably.

Run all steps in one `bash` shell, starting in the manta source directory.

### 1. Build environment

```
conda create -n manta-static --override-channels -c conda-forge \
    gxx_linux-64=16.2 sysroot_linux-64=2.39 cmake ninja pkg-config make \
    zlib bzip2 liblzma-devel liblzma-static
conda activate manta-static
```

### 2. Folders

```
SRC=$PWD                            # manta source directory
WORK=$HOME/manta-static-work        # downloads and intermediate files
PREFIX=$HOME/manta-static           # where manta is installed
DEPS=$WORK/deps                     # static libraries built below
JOBS=$(nproc)
mkdir -p "$WORK/src" "$DEPS"
```

### 3. Sources

```
cd "$WORK"
curl -fL -o libdeflate-1.25.tar.gz https://github.com/ebiggers/libdeflate/archive/v1.25.tar.gz
curl -fL -o htslib-1.25.tar.bz2 https://github.com/samtools/htslib/releases/download/1.25/htslib-1.25.tar.bz2
curl -fL -o boost_1_92_0.tar.bz2 https://archives.boost.io/release/1.92.0/source/boost_1_92_0.tar.bz2
sha256sum -c <<'EOF'
d11473c1ad4c57d874695e8026865e38b47116bbcb872bfc622ec8f37a86017d  libdeflate-1.25.tar.gz
158c271e4e2986bb2dd11283b640edc10c56695b293df77a109ce99480303730  htslib-1.25.tar.bz2
5c1d40cb8e19adbf740a4ec2da35b3e58f3f5804b1dce44deb53df72193cbc6c  boost_1_92_0.tar.bz2
EOF
for archive in *.tar.*; do tar -xf "$archive" -C src; done
```

Do not continue unless all three checksums are reported as `OK`.

### 4. libdeflate

```
cmake -G Ninja -S "$WORK/src/libdeflate-1.25" -B "$WORK/libdeflate-build" \
    -DCMAKE_BUILD_TYPE=Release -DCMAKE_INSTALL_PREFIX="$DEPS" -DCMAKE_INSTALL_LIBDIR=lib \
    -DLIBDEFLATE_BUILD_SHARED_LIB=OFF -DLIBDEFLATE_BUILD_GZIP=OFF
cmake --build "$WORK/libdeflate-build" -j "$JOBS"
cmake --install "$WORK/libdeflate-build"
```

### 5. htslib

Plugins and remote (HTTP, S3, Google Cloud) file access are turned off.

```
cd "$WORK/src/htslib-1.25"
./configure --prefix="$DEPS" --libdir="$DEPS/lib" --with-libdeflate \
    --disable-plugins --disable-libcurl --disable-gcs --disable-s3 \
    CPPFLAGS="$CPPFLAGS -I$DEPS/include" LDFLAGS="$LDFLAGS -L$DEPS/lib"
make -j "$JOBS"
make install
rm -f "$DEPS"/lib/libhts.so*        # leave only the static library
```

### 6. Boost

```
cd "$WORK/src/boost_1_92_0"
./bootstrap.sh
echo "using gcc : conda : $CXX ;" > "$WORK/user-config.jam"
./b2 -j "$JOBS" --user-config="$WORK/user-config.jam" toolset=gcc-conda \
    --with-date_time --with-filesystem --with-program_options --with-serialization \
    --with-timer --with-chrono --with-test \
    variant=release link=static threading=multi cxxstd=17 \
    --layout=system --prefix="$DEPS" install
```

### 7. Manta

```
cd "$SRC"
PKG_CONFIG_PATH="$DEPS/lib/pkgconfig" cmake -G Ninja -S "$SRC" -B "$WORK/manta-build" \
    -DCMAKE_PREFIX_PATH="$DEPS;$CONDA_PREFIX" \
    -DCMAKE_INSTALL_PREFIX="$PREFIX" \
    -DBoost_USE_STATIC_LIBS=ON \
    -DCMAKE_EXE_LINKER_FLAGS="-static -L$DEPS/lib -L$CONDA_PREFIX/lib" \
    -DCMAKE_CXX_STANDARD_LIBRARIES="-ldeflate -llzma -lbz2 -lz -lpthread -ldl -lm"
cmake --build "$WORK/manta-build" -j "$JOBS"
```

### 8. Test and install

One test needs `samtools`, which this environment does not include. Add a directory
holding it to the end of `PATH` (the `manta-build` environment has one), or leave that
test out with `ctest -E manta_workflow`.

```
PATH="$PATH:/directory/with/samtools" ctest --test-dir "$WORK/manta-build" --output-on-failure
cmake --install "$WORK/manta-build"
file "$PREFIX"/bin/* "$PREFIX"/libexec/*      # each should say "statically linked"
"$PREFIX"/share/manta/demo/runDemo.sh "$PREFIX/bin/manta" "$WORK/demo-run"
```

`$PREFIX` is all that needs to be copied to another machine.

### Limits of a static build

* The programs are for x86-64 and are marked as needing Linux 3.2 or later. Older
  distributions than the build machine's have not been tried.
* `--generateEvidenceBam` still needs `samtools` on the machine which runs manta.
* Input and reference files must be local: htslib is built without network access.
* The linker warns that `getaddrinfo` in a static program needs the C library of the
  build at run time. manta only uses it for `-e`, to find the mail server on
  `localhost`. A run with `-e` completes and reports when no mail server answers;
  delivery of a message from a static build has not been tested.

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
