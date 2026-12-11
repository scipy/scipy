#!/bin/bash

# Vendors Boost.Math from https://github.com/boostorg/math

set -o nounset
set -o errexit

REPO_URL="https://github.com/boostorg/math"
COMMIT_HASH="7ff2d2b4dec5a01243c215ba875bae3ba6d9aece"

# XXX: run this from the repo top level like `./tools/vendoring/vendor_boost_math.sh`
ROOT_DIR="subprojects/boost_math/math"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
# vendor only the (header-only) library, plus the README and license
mv -v $ROOT_DIR/.tmp/LICENSE $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/README.md $ROOT_DIR/
mv $ROOT_DIR/.tmp/include/ $ROOT_DIR/include/
# tidy up
rm -rf $ROOT_DIR/.tmp
