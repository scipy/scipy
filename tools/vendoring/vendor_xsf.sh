#!/bin/bash

# Vendors xsf from https://github.com/scipy/xsf

set -o nounset
set -o errexit

REPO_URL="https://github.com/scipy/xsf"
COMMIT_HASH="7dc5c4fe46521a329a9eb5a045eaa383931d8afe"

# XXX: run this from the repo top level like `./tools/vendoring/vendor_xsf.sh`
ROOT_DIR="subprojects/xsf"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
# vendor the upstream Meson build file, the (header-only) library, the README
# and the licenses
mv -v $ROOT_DIR/.tmp/meson.build $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/LICENSE $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/LICENSES_bundled.txt $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/README.md $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/include/ $ROOT_DIR/include/
# tidy up
rm -rf $ROOT_DIR/.tmp
