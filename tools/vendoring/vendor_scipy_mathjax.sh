#!/bin/bash

# Vendors scipy-mathjax from https://github.com/scipy/scipy-mathjax

set -o nounset
set -o errexit

REPO_URL="https://github.com/scipy/scipy-mathjax"
COMMIT_HASH="3d21c58225c09243d5a088b1557654d280925e02"

# XXX: run this from the repo top level like `./tools/vendoring/vendor_scipy_mathjax.sh`
ROOT_DIR="doc/source/_static/scipy-mathjax"

# start from a fresh dir
rm -rf $ROOT_DIR
mkdir $ROOT_DIR
# grab upstream into a temporary dir
git clone $REPO_URL $ROOT_DIR/.tmp
pushd $ROOT_DIR/.tmp
git checkout $COMMIT_HASH
popd
# vendor the built MathJax assets used by the docs, plus the README and
# license; the upstream build tooling is not needed
mv -v $ROOT_DIR/.tmp/LICENSE $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/README.md $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/MathJax.js $ROOT_DIR/
mv -v $ROOT_DIR/.tmp/config/ $ROOT_DIR/config/
mv -v $ROOT_DIR/.tmp/extensions/ $ROOT_DIR/extensions/
mv -v $ROOT_DIR/.tmp/jax/ $ROOT_DIR/jax/
# tidy up
rm -rf $ROOT_DIR/.tmp
