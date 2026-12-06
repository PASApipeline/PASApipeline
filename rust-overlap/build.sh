#!/usr/bin/env sh
set -eu

cd "$(dirname "$0")"
source_dir=$(pwd)
build_dir=$(mktemp -d)
trap 'rm -rf "$build_dir"' EXIT
"${RUSTC:-rustc}" --edition=2021 --crate-type=lib --emit=obj -C opt-level=3 \
    -C panic=abort -C relocation-model=pic overlap.rs -o "$build_dir/overlap.o"
"${PERL:-perl}" build-xs.pl "$source_dir" "$build_dir" "$source_dir/../PerlLib" "$build_dir/overlap.o"
