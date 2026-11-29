#!/usr/bin/env bash
set -euo pipefail

if [[ "$#" -ne 4 ]]; then
  echo "Usage: bin/run_alignment.sh <reference.fasta> <trimmed.fasta> <output.paf> <locus_metadata.tsv>" >&2
  exit 2
fi
reference="$1"
query="$2"
output="$3"
mkdir -p "$(dirname "${output}")"

# sr is minimap2's accurate, unspliced genomic-read preset. These are
# independent single-end Sanger reads; minimap2 determines strand directly.
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)
python3 "${script_dir}/align_circular_mtdna.py" "${reference}" "${query}" "${output}" "$4" \
  "${script_dir}/../assets/regions/mtDNA_targets.tsv"
