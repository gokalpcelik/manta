#!/usr/bin/env bash
#
# Create an installation made of the reference python workflow driving newly built C++
# programs. This separates compiler and library differences from workflow differences.
#
# usage: make_hybrid.sh BUILD_DIR DEST_DIR [--new-tools]
#
#   --new-tools   also replace bgzip, tabix, htsfile and samtools with those from the
#                 build environment (htslib upgrade)

set -o nounset -o errexit -o pipefail
source "$(dirname "$0")/env.sh"

build=$(realpath "$1")
dest=$2
newTools=${3:-}

[ ! -e "$dest" ] || { echo "destination already exists: $dest" >&2; exit 1; }
cp -a "$ORACLE_DIR" "$dest"
for program in "$build"/libexec/*; do
    cp "$program" "$dest/libexec/"
done
if [ "$newTools" = "--new-tools" ]; then
    for tool in bgzip tabix htsfile samtools; do
        rm -f "$dest/libexec/$tool"
        ln -s "$BUILD_ENV_DIR/bin/$tool" "$dest/libexec/$tool"
    done
fi
echo "created $dest"
