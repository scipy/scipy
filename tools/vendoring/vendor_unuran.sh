#!/bin/bash

# Vendors UNU.RAN from https://github.com/scipy/unuran

set -o nounset
set -o errexit

REPO_URL="https://github.com/scipy/unuran"
COMMIT_HASH="7e2344e93eb688acc430393c12228419fa130b9b"

# XXX: run this from the repo top level like `./tools/vendoring/vendor_unuran.sh`
ROOT_DIR="subprojects/unuran"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
# upstream is already trimmed down to what SciPy needs; drop only the git metadata
rm -rf .git
popd
# vendor everything else, including the upstream Meson build file
mv -v $ROOT_DIR/.tmp/* $ROOT_DIR/
# tidy up
rm -rf $ROOT_DIR/.tmp
