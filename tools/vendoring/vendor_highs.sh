#!/bin/bash

# Vendors HiGHS from https://github.com/ERGO-Code/HiGHS

set -o nounset
set -o errexit

REPO_URL="https://github.com/ERGO-Code/HiGHS"
COMMIT_HASH="ae2dc9ee986af5687dc9c0bf2759f3d5e8b558da"

# XXX: run this from the repo top level like `./tools/vendoring/vendor_highs.sh`
ROOT_DIR="subprojects/highs"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
# Keep Catch's include directory confined to upstream tests, so SciPy can
# omit Catch entirely.
git -C "$ROOT_DIR/.tmp" apply "$PWD/tools/vendoring/patches/highs-catch-test-only.patch"
# Disable Git revision tracking in SciPy's vendored HiGHS build.
git -C "$ROOT_DIR/.tmp" apply "$PWD/tools/vendoring/patches/highs-no-git-version.patch"
# Disable automatic loading of highspy-extras in the Python bindings.
git -C "$ROOT_DIR/.tmp" apply "$PWD/tools/vendoring/patches/highs-no-python-extras.patch"
# Keep the CPU baseline chosen by the toolchain for distributed binaries.
git -C "$ROOT_DIR/.tmp" apply "$PWD/tools/vendoring/patches/highs-no-forced-popcnt.patch"
# vendor only what is needed for the Meson build, plus licenses
mv -v $ROOT_DIR/.tmp/LICENSE.txt $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/README.md $ROOT_DIR/
# Copy only the extern/ headers used by SciPy and their licenses. The extras
# API needs declarations from amd, blas and rcm, but not their implementations.
# Catch is only used by upstream tests; zstr requires zlib, which SciPy disables.
# An explicit list also keeps new dependencies out until they are reviewed.
for file in \
  HighsExtrasApi.h \
  HighsExtrasApiBinding.h \
  HighsExtrasExternalDeps.h \
  HighsMetis.h \
  HighsQdldl.h \
  amd/amd.h \
  amd/SuiteSparse_config.h \
  amd/License.txt \
  blas/mycblas.h \
  pdqsort/pdqsort.h \
  pdqsort/license.txt \
  rcm/rcm.h \
  rcm/LICENSE; do
  mkdir -p "$ROOT_DIR/extern/$(dirname "$file")"
  mv -v "$ROOT_DIR/.tmp/extern/$file" "$ROOT_DIR/extern/$file"
done
mv -v $ROOT_DIR/.tmp/meson.build $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/meson_options.txt $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/highs $ROOT_DIR/
mkdir $ROOT_DIR/highspy
mv -v $ROOT_DIR/.tmp/highspy/highs_bindings.cpp $ROOT_DIR/highspy/
# tidy up
rm -rf $ROOT_DIR/.tmp
