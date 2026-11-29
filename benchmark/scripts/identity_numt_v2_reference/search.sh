#!/usr/bin/env bash
set -euo pipefail
w=${1:?working directory}
nuclear=assets/reference/grch38/GRCh38.p14.primary_assembly.nuclear_only.fasta
blast=(blastn -task blastn -word_size 7 -reward 1 -penalty -1 -gapopen 2 -gapextend 1 -dust no -soft_masking false -evalue 100 -max_target_seqs 500 -strand both -outfmt '7 qseqid sseqid qstart qend sstart send qseq sseq evalue bitscore')
local_command() {
    name=$1
    shift
    rm -f "$w/$name.done"
    printf '%q ' "$@" > "$w/$name.command"
    printf '\n' >> "$w/$name.command"
    "$@" > "$w/$name.out" 2> "$w/$name.stderr"
    printf 'exit=0\n' > "$w/$name.done"
}
case ${2:-all} in
  all|targeted|reverse-check)
    local_command controls_blast "${blast[@]}" -query "$w/control_queries.fasta" -subject "$w/control_subjects.fasta" -dbsize 3099441038
    local_command mt_blast "${blast[@]}" -query "$w/queries.fasta" -subject "$w/mt_double.fasta"
    ;;
esac
case ${2:-all} in
  all|targeted)
    local_command counter_index lastdb -u YASS -R00 "$w/counter" "$w/counter_library.fasta"
    local_command controls_index lastdb -u YASS -R00 "$w/controlcounter" "$w/control_subjects.fasta"
    last=(lastal -s2 -R00 -u0 -m1000 -r2 -q1 -a4 -b1 -e55 -D1e4 -P4)
    local_command nuc_counter "${last[@]}" "$w/counter" "$w/queries.fasta"
    local_command controls_last "${last[@]}" "$w/controlcounter" "$w/control_queries.fasta"
    ;;
esac
case ${2:-all} in
  all|genome)
    local_command makeblastdb makeblastdb -in "$nuclear" -dbtype nucl -parse_seqids -blastdb_version 4 -out "$w/grch38"
    ;;
esac
case ${2:-all} in
  all|genome|search-existing)
    local_command nuc_blast "${blast[@]}" -query "$w/queries.fasta" -db "$w/grch38" -num_threads 7
    ;;
esac
