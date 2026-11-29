#!/usr/bin/env bash
set -euo pipefail

accession="NC_012920.1"
expected_length=16569
source_url="https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=${accession}&rettype=fasta&retmode=text"
project_dir="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
reference_dir="${project_dir}/assets/reference"
fasta="${reference_dir}/${accession}.fasta"

mkdir -p "${reference_dir}"
temporary="$(mktemp "${reference_dir}/.${accession}.XXXXXX")"
trap 'rm -f "${temporary}"' EXIT
curl --fail --location --retry 3 --silent --show-error "${source_url}" --output "${temporary}"

header="$(sed -n '1p' "${temporary}")"
if [[ "${header}" != ">${accession}"* ]]; then
  echo "Unexpected FASTA identifier: ${header}" >&2
  exit 1
fi
length="$(awk '!/^>/ {gsub(/[[:space:]]/, ""); n += length($0)} END {print n + 0}' "${temporary}")"
if [[ "${length}" -ne "${expected_length}" ]]; then
  echo "Unexpected ${accession} length: ${length}; expected ${expected_length}" >&2
  exit 1
fi

mv "${temporary}" "${fasta}"
sha256="$(sha256sum "${fasta}" | awk '{print $1}')"
printf '%s  %s\n' "${sha256}" "${accession}.fasta" > "${fasta}.sha256"
printf 'accession\tlength\tsource\tretrieval_date\tsha256\n' > "${reference_dir}/reference_metadata.tsv"
printf '%s\t%s\t%s\t%s\t%s\n' "${accession}" "${length}" "${source_url}" \
  "$(date -u +%F)" "${sha256}" >> "${reference_dir}/reference_metadata.tsv"
echo "Verified ${accession}: ${length} bp; SHA256 ${sha256}"
