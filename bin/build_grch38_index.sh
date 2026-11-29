#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 2 ]]; then echo "Usage: bin/build_grch38_index.sh <nuclear_only.fasta> <output.mmi>" >&2; exit 2; fi
test "$(minimap2 --version)" = "2.31-r1302" || { echo "Expected minimap2 2.31-r1302" >&2; exit 1; }
minimap2 -x sr -d "$2" "$1"
