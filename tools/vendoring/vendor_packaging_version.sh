#!/bin/bash

# Vendors `packaging.version` from https://github.com/pypa/packaging

set -o nounset
set -o errexit

REPO_URL="https://github.com/pypa/packaging"
COMMIT_HASH="19a13d0652ab358ac6be3f069a7fb2f1b304ac73" # 26.4 tag

# XXX: run this from the repo top level like `./tools/vendoring/vendor_packaging_version.sh`
ROOT_DIR="scipy/_external/packaging_version/src"

rm -rf $ROOT_DIR
mkdir -p $ROOT_DIR/.tmp
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
mv -v $ROOT_DIR/.tmp/src/packaging/version.py $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/src/packaging/_structures.py $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/LICENSE.BSD $ROOT_DIR/
rm -rf $ROOT_DIR/.tmp
