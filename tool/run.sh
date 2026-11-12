#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 4 ]]; then
  echo "usage: run.sh <ref.fa> <manifest.tsv> <out.sam> <threads>" >&2
  exit 2
fi
here=$(cd "$(dirname "$0")" && pwd)
if [[ ! -x "$here/latticemap" ]]; then
  "$here/build.sh"
fi
exec python3 "$here/driver.py" "$here/latticemap" "$1" "$2" "$3" "$4"

