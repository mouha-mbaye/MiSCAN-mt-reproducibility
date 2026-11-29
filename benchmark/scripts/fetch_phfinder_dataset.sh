#!/usr/bin/env bash
set -euo pipefail
root="$(cd "$(dirname "$0")/../.." && pwd)"
base="$root/benchmark/external/phfinder"
raw="$base/raw"
mkdir -p "$raw/ab1" "$raw/supplementary" "$raw/source_metadata" "$base/reference" "$base/manifest" "$base/truth" "$base/metadata" "$base/splits" "$base/audit" "$base/reports"

download_checked() {
  local url="$1" target="$2" expected="$3"
  if [[ -f "$target" ]] && [[ "$(sha256sum "$target" | awk '{print $1}')" == "$expected" ]]; then return 0; fi
  local tmp="${target}.partial"
  rm -f "$tmp"
  curl -L --fail --silent --show-error --retry 2 --connect-timeout 20 "$url" -o "$tmp"
  [[ "$(sha256sum "$tmp" | awk '{print $1}')" == "$expected" ]] || { rm -f "$tmp"; echo "Checksum mismatch: $target" >&2; exit 1; }
  mv "$tmp" "$target"
}

zenodo_api="https://zenodo.org/api/records/8159009"
zenodo_file="https://zenodo.org/api/records/8159009/files/MSuarezMenendez/PHFinder-v1.0.0.zip/content"
archive="$raw/source_metadata/PHFinder-v1.0.0.zip"
download_checked "$zenodo_file" "$archive" "48785195cb89cb4a75e2bf99dfa5afeaf3c43aef3d36f972cd16eca91e9be559"
curl -L --fail --silent --show-error "$zenodo_api" -o "$raw/source_metadata/zenodo_record_8159009.json"

supp_pdf="$raw/supplementary/Supplementary_material.pdf"
download_checked "https://dfzljdn9uc3pi.cloudfront.net/2023/16028/1/Supplementary_material.pdf" "$supp_pdf" "ce65825157dae6be2d87b6893c29725f63cbced065628a1766043aab6b702ca9"

stage="$(mktemp -d)"; trap 'rm -rf "$stage"' EXIT
unzip -q "$archive" -d "$stage/top"
nested="$(find "$stage/top" -name Data_Repository.zip -type f -print -quit)"
[[ -n "$nested" ]] || { echo "Zenodo archive lacks Data_Repository.zip" >&2; exit 1; }
unzip -q "$nested" -d "$stage/data"
repo="$stage/data/Data_Repository"
[[ -d "$repo" ]] || { echo "Incomplete nested data archive" >&2; exit 1; }
find "$raw/ab1" -type f -name '*.ab1' -delete
while IFS= read -r -d '' file; do sample="$(basename "$(dirname "$file")")"; mkdir -p "$raw/ab1/$sample"; cp -p "$file" "$raw/ab1/$sample/$(basename "$file")"; done < <(find "$repo" -type f -iname '*.ab1' -print0)
cp -p "$repo/Mn_mt_CR.fa" "$raw/supplementary/Mn_mt_CR.fa"
find "$stage/top" -name List_HP.csv -type f -exec cp -p {} "$raw/supplementary/List_HP.csv" \;
find "$stage/top" -path '*/ExampleDataDirectory/README.md' -type f -exec cp -p {} "$raw/supplementary/ExampleDataDirectory_README.md" \;
find "$repo" -type f -name '*.sam' -print0 | while IFS= read -r -d '' file; do sample="$(basename "$(dirname "$file")")"; mkdir -p "$raw/supplementary/sam/$sample"; cp -p "$file" "$raw/supplementary/sam/$sample/$(basename "$file")"; done

ref="$base/reference/NC_006927.1.fasta"
curl -L --fail --silent --show-error 'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_006927.1&rettype=fasta&retmode=text' -o "${ref}.partial"
grep -q '^>NC_006927.1 ' "${ref}.partial" || { rm -f "${ref}.partial"; echo "NCBI returned an unexpected reference" >&2; exit 1; }
[[ "$(awk '!/^>/{n+=length($0)}END{print n}' "${ref}.partial")" == 16398 ]] || { rm -f "${ref}.partial"; echo "Unexpected NC_006927.1 length" >&2; exit 1; }
mv "${ref}.partial" "$ref"

count="$(find "$raw/ab1" -type f -iname '*.ab1' | wc -l)"
[[ "$count" -eq 189 ]] || { echo "Expected 189 AB1 files from the official Zenodo archive, found $count" >&2; exit 1; }
echo "PHFinder acquisition complete: $count AB1 files; raw files preserved byte-for-byte from Zenodo."
