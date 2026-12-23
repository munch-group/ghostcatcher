#!/usr/bin/env bash
# Compile relate_lib's Convert, and nothing else of the library.
#
# usage: build_convert.sh SOURCE OUTPUT
#
# relate_lib's own CMake build also compiles and runs its tests and examples. Convert.cpp
# holds the code of tree_sequence.cpp too, through tree_sequence.hpp.
set -euo pipefail
source=$1/include
output=$2
# the tool environment's compilers, never the machine's (gcc on Linux, clang on macOS)
find_compiler() {
  for name in "$@"; do
    if [ -x "$CONDA_PREFIX/bin/$name" ]; then echo "$CONDA_PREFIX/bin/$name"; return; fi
  done
  echo "no compiler ($*) in $CONDA_PREFIX/bin" >&2
  return 1
}
CC=$(find_compiler gcc clang)
CXX=$(find_compiler g++ clang++)
objects=$(mktemp -d)
trap 'rm -rf "$objects"' EXIT
includes=(-I"$source/src" -I"$source/src/gzstream" -I"$source/src/tskit" -I"$CONDA_PREFIX/include")
for f in core tables trees genotypes convert stats haplotype_matching kastore; do
  "$CC" -std=c99 -O2 -w "${includes[@]}" -c "$source/src/tskit/$f.c" -o "$objects/$f.o"
done
"$CXX" -std=c++14 -O2 -w "${includes[@]}" -o "$output" \
  "$source/convert/Convert.cpp" "$source"/src/{data,sample,anc,mutations}.cpp \
  "$source/src/gzstream/gzstream.cpp" "$objects"/*.o \
  -L"$CONDA_PREFIX/lib" -Wl,-rpath,"$CONDA_PREFIX/lib" -lz
