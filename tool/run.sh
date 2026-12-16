#!/bin/sh
# Usage: run.sh <manifest.tsv> <out.fa> <threads>
DIR=$(cd "$(dirname "$0")" && pwd)
if [ ! -x "$DIR/metamix" ]; then
  sh "$DIR/build.sh" >&2
fi
exec "$DIR/metamix" "$@"
