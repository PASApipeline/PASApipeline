#!/bin/bash
# Build the PASApipeline.v<VERSION>.FULL.tar.gz release asset: a recursive clone of the
# release tag (with the TransDecoder, wiki and website submodules) and no .git directories.
#
# usage: release_tools/make_full_tarball.sh <version> [out_dir]
#   e.g. release_tools/make_full_tarball.sh 2.5.5 /tmp/pasa_release
# The tag pasa-v<version> must already be pushed to GitHub.
set -euo pipefail
VERSION=${1:?usage: $0 <version> [out_dir]}
OUT=${2:-.}
TAG=pasa-v${VERSION}
NAME=PASApipeline.v${VERSION}
mkdir -p "$OUT"
cd "$OUT"
[ -e "$NAME" ] && { echo "error: $OUT/$NAME exists; remove it first" >&2; exit 1; }
git clone -q --recursive --branch "$TAG" https://github.com/PASApipeline/PASApipeline.git "$NAME"
(cd "$NAME" && echo "commit: $(git rev-parse HEAD)" && git submodule status)
find "$NAME" -name .git -prune -exec rm -rf {} +
tar czf "$NAME.FULL.tar.gz" "$NAME"
rm -rf "$NAME"
ls -l "$NAME.FULL.tar.gz"
md5sum "$NAME.FULL.tar.gz"
