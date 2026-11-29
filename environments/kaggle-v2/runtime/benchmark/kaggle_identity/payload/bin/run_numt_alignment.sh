#!/usr/bin/env bash
set -euo pipefail
if [[ $# -ne 3 ]]; then echo "Usage: bin/run_numt_alignment.sh <nuclear_reference.fasta|mmi> <trimmed.fasta> <output.paf>" >&2; exit 2; fi
mkdir -p "$(dirname "$3")"
minimap2 -x sr -c --cs=short --secondary=yes -N 20 "$1" "$2" > "$3"
