#!/bin/sh
# Compile the assembler.  Output goes next to this script.
set -e
DIR=$(cd "$(dirname "$0")" && pwd)
cd "$DIR"
if ! g++ -O3 -std=c++17 -pthread -march=native -o metamix src/asm.cpp 2>"$DIR/build.log"; then
  g++ -O3 -std=c++17 -pthread -o metamix src/asm.cpp
fi
rm -f "$DIR/build.log"
