#!/bin/bash

# Vendors array-api-extra from https://github.com/data-apis/array-api-extra

set -o nounset
set -o errexit

REPO_URL="https://github.com/data-apis/array-api-extra"
COMMIT_HASH="6567d72179da3f0c851088ed4f7b8c7433cf2a20" # v0.12.0

# XXX: run this from the repo top level like `./tools/vendoring/vendor_array_api_extra.sh`
ROOT_DIR="subprojects/array_api_extra"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
mkdir $ROOT_DIR/src
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
# vendor the upstream Meson build file, dropping the test directories (which
# we don't vendor), plus the package and the license
grep -v "^subdir('" $ROOT_DIR/.tmp/meson.build > $ROOT_DIR/meson.build
mv -v $ROOT_DIR/.tmp/LICENSE $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/src/array_api_extra/ $ROOT_DIR/src/array_api_extra/
# tidy up
rm -rf $ROOT_DIR/.tmp
