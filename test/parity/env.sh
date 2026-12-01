# Shared settings for the parity scripts. Source this file; do not run it.
#
# Every location can be overridden from the environment.

# all downloads, builds, run directories and temporary files live under this directory
PARITY_DIR=${PARITY_DIR:-/mnt/E/manta_parity}

# official manta 1.6.0 release (the reference implementation)
ORACLE_DIR=${ORACLE_DIR:-$PARITY_DIR/oracle/manta-1.6.0.centos6_x86_64}

# directory holding a classic zlib: the 2019 htslib in the release aborts with zlib-ng
ORACLE_ZLIB_DIR=${ORACLE_ZLIB_DIR:-$PARITY_DIR/oracle/zlib}

# python 2.7, only needed to drive the reference implementation
PY2_BIN_DIR=${PY2_BIN_DIR:-$HOME/miniconda3/envs/manta-oracle/bin}

# build environment (see environment.yml)
BUILD_ENV_DIR=${BUILD_ENV_DIR:-$HOME/miniconda3/envs/manta-build}

export TMPDIR=${PARITY_TMPDIR:-$PARITY_DIR/tmp}
mkdir -p "$TMPDIR"

# never let htslib look for CRAM reference sequences on the network
export REF_PATH=${REF_PATH:-$PARITY_DIR/no-remote-reference}
