#!/usr/bin/env bash
set -euo pipefail

accession=GCF_000001405.40
assembly=GRCh38.p14
base_url=https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14
out_dir=${1:-assets/reference/grch38}
archive="$out_dir/${accession}_${assembly}_genomic.fna.gz"
archive_part="$archive.part"
report="$out_dir/${accession}_${assembly}_assembly_report.txt"
nuclear="$out_dir/GRCh38.p14.primary_assembly.nuclear_only.fasta"
metadata="$out_dir/GRCh38.p14.primary_assembly.metadata.tsv"
checksums="$out_dir/GRCh38.p14.primary_assembly.sha256"
mkdir -p "$out_dir"
tmp_dir=$(mktemp -d)
trap 'rm -rf "$tmp_dir"' EXIT

curl --fail --location --retry 3 "$base_url/${accession}_${assembly}_assembly_report.txt" -o "$tmp_dir/report.txt"
if [[ ! -s "$archive" ]]; then
  curl --fail --location --retry 3 --continue-at - "$base_url/${accession}_${assembly}_genomic.fna.gz" -o "$archive_part"
  mv "$archive_part" "$archive"
fi
gzip -t "$archive" || { echo "Downloaded genomic archive failed gzip validation" >&2; exit 1; }
grep -Eq '^# RefSeq assembly accession:[[:space:]]+GCF_000001405\.40' "$tmp_dir/report.txt" || { echo "Unexpected assembly accession" >&2; exit 1; }
grep -Eq '^# Assembly name:[[:space:]]+GRCh38\.p14' "$tmp_dir/report.txt" || { echo "Unexpected assembly name" >&2; exit 1; }

awk -F '\t' '!/^#/ && $8 == "Primary Assembly" && $7 != "NC_012920.1" && $4 != "Mitochondrion" {print $7}' "$tmp_dir/report.txt" > "$tmp_dir/nuclear_accessions.txt"
grep -q '^NC_000001.11$' "$tmp_dir/nuclear_accessions.txt" || { echo "Nuclear chromosome 1 absent from selection" >&2; exit 1; }
grep -q '^NC_000022.11$' "$tmp_dir/nuclear_accessions.txt" || { echo "Nuclear chromosome 22 absent from selection" >&2; exit 1; }

gzip -dc "$archive" | awk 'NR==FNR {keep[$1]=1; next} /^>/ {id=substr($1,2); emit=(id in keep)} emit' "$tmp_dir/nuclear_accessions.txt" - > "$tmp_dir/nuclear.fasta"
test -s "$tmp_dir/nuclear.fasta" || { echo "Nuclear-only FASTA is empty" >&2; exit 1; }
grep -q '^>NC_000001.11 ' "$tmp_dir/nuclear.fasta" || { echo "Chromosome 1 missing from nuclear FASTA" >&2; exit 1; }
if grep -q '^>NC_012920.1\([[:space:]]\|$\)' "$tmp_dir/nuclear.fasta"; then echo "NC_012920.1 was not removed" >&2; exit 1; fi

mv "$tmp_dir/report.txt" "$report"
mv "$tmp_dir/nuclear.fasta" "$nuclear"
retrieval_date=$(date -u +%F)
archive_sha=$(sha256sum "$archive" | cut -d' ' -f1)
nuclear_sha=$(sha256sum "$nuclear" | cut -d' ' -f1)
sequence_count=$(grep -c '^>' "$nuclear")
total_bases=$(awk '!/^>/ {n+=length($0)} END {print n+0}' "$nuclear")
printf '%s  %s\n%s  %s\n' "$archive_sha" "$(basename "$archive")" "$nuclear_sha" "$(basename "$nuclear")" > "$checksums"
printf 'assembly_accession\tassembly_name\tassembly_unit\tsource_url\tretrieval_date\tnuclear_filter\tsequence_count\ttotal_bases\tarchive_sha256\tnuclear_only_sha256\n' > "$metadata"
printf '%s\t%s\tPrimary Assembly\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$accession" "$assembly" "$base_url" "$retrieval_date" 'Assembly-Unit=Primary Assembly; exclude RefSeq NC_012920.1 and Mitochondrion' "$sequence_count" "$total_bases" "$archive_sha" "$nuclear_sha" >> "$metadata"
echo "Validated $accession $assembly nuclear-only reference: $sequence_count sequences, $total_bases bases"
