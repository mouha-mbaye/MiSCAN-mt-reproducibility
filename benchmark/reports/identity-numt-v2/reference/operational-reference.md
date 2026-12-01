# Independent operational reference for mitochondrial sequence identity and NUMT screening

The operational reference for the synthetic, post-base-calling benchmark was established and fixed before the pipeline predictions were examined. Of the 51 reads, 46 received a unique class and five remained partially adjudicable. All 20 reads in the prospective test core, distributed across 12 dependency blocks, received a unique class: 11 `nuclear_only_detected` and nine `nuclear_preferred`.

The evaluation addresses previously unexposed nuclear NUMT contexts conditional on the fixed reference sequences and the MT-CYB and D-loop regions. Construction provenance is recorded separately from operational classification, and the ten abstract software-conformance fixtures are not part of this reference. The underlying conventions are described in the [evaluation protocol](../protocol/evaluation-protocol.md).

## Input verification and independent alignment searches

The construction checksums were verified against the input files. All 51 identifiers, lengths, sequence hashes, FASTQ qualities, declared trimming boundaries and retained sequences agreed. The retained FASTA contains 50 non-empty fragments. Four reads were classified by length alone: `D:L99` (99 bp), `D:Q_BORDS` (88 bp), `D:DEL3_FRONTIERE` (98 bp) and `D:Q_GLOBAL` (empty). The remaining 47 reads correspond to 44 canonical queries after deduplication and reverse-complement normalization. Matched experimental conditions remain separate, and orientation relative to each retained fragment is recorded. Input files and checksums are listed in the [reference freeze manifest](freeze_manifest.json).

| Search domain | Methods and reference sequences | Search results |
| --- | --- | --- |
| Mitochondrial | BLAST+ 2.12.0+ against the complete rCRS NC_012920.1 (16,569 bases), doubled to accommodate alignments across the origin; both strands. Complementary tiled dynamic programming (DP), using local and, for fragments of at most 200 bp, query-semiglobal alignment profiles. Projected paths and circular alignments were verified. | All 44 queries completed; 4,108 BLAST HSPs. Tiled DP was performed for 35 queries after applying C1-P bounds and checking resolved bases. |
| Nuclear | BLAST+ against the nuclear primary assembly of GRCh38.p14 (GCF_000001405.40), comprising 190 sequences and 3,099,441,038 bases, excluding the rCRS record; a single BLAST v4 database. Complementary LAST 1260 searches against 899 MAF and parental windows, extended by 140 bp and merged where overlapping. | All 44 queries completed; 79,093 BLAST HSPs and 25,016 LAST paths. |
| Paths independent of seed-based searches | 52 parental paths and 30 MAF projections were proposed as candidates. Alignment consumption and the bases of the fragments and references were verified. An exact parental alignment can establish support. | Archive of 23,331 verified support or anchor paths, 106 of which are directly referenced in the adjudications. |

BLAST used `blastn`, a word size of 7, a match reward of 1, a mismatch penalty of −1, gap opening and extension penalties of 2 and 1, respectively, an E-value threshold of 100 and both strands. DUST and soft masking were disabled. The limit of 500 target sequences exceeds the number of nuclear reference sequences; no explicit HSP limit per target was imposed. An initial diagnostic single-strand search omitted expected parental orientations, so the retained search covered both strands using the same database. See the [BLAST+ application options](https://www.ncbi.nlm.nih.gov/sites/books/NBK279684/table/appendices.T.blastn_application_options/).

LAST used the `YASS` seed scheme and the options `-R00 -u0 -m1000 -r2 -q1 -a4 -b1 -e55 -D1e4`. Its seed limit and restriction to selected windows constrain its search coverage. Discovery DP retained at most eight optimal paths per tile and profile; all 35 queries subjected to this search reached that limit in at least one tile. The absence certificates described below rely instead on exact bounds and exhaustive DP states within the specified domain. Versions, commands, query-level completion records, intermediate output hashes and parameters are provided in [search_evidence.json](search_evidence.json).

### Search characterization

Six sentinel cases outside the evaluation set were used to assess recovery of known loci. Counts refer to expected loci recovered with a qualifying reconstructed path. BLAST and LAST could use cropped versions of their own HSPs; DP used the local and semiglobal profiles applied to the rCRS.

| Sentinel | Expected loci | BLAST | LAST | DP |
| --- | ---: | ---: | ---: | ---: |
| 100 bp of support within a 300 bp fragment | 1 | 1 | 1 | 1 |
| 80% identity with clustered substitutions (S32 = 0) | 1 | 0 | 0 | 1 |
| 80% identity with periodic substitutions (S32 = 0) | 1 | 0 | 0 | 1 |
| Indel with S32 = −4 | 1 | 1 | 1 | 1 |
| Ambiguous bases | 1 | 1 | 1 | 1 |
| Repeated locus in reverse orientation | 3 | 3 | 3 | 3 |

The two 80% identity cases illustrate limitations of heuristic discovery or extension. Completion of BLAST and LAST searches alone was therefore not used to establish absence. Where a required negative finding depended on an insufficiently characterized nuclear search, the appropriate status would be `UNKNOWN_SEARCH`. Each of the 46 reads of interpretable length containing at least 100 resolved ACGT bases had a verified qualifying nuclear path.

Four additional sentinels for exact DP each recovered a C1-P path on the full target and demonstrated that 100 resolved base pairs could not be obtained within a 99-base subinterval. Inclusive decision boundaries were also checked using analytical examples in [freeze.py](../../../scripts/identity_numt_v2_reference/freeze.py).

## Reference classification and supporting evidence

### Alignment metrics and path selection

Alignment counts were recomputed column by column using the protocol definitions:

- `P=M+X`, `T=P+A+K_i+K_d`, `I=M/T`, `B=P+A+K_i`, `C=B/L`.
- Primary support (C1-P): `L≥100, P≥100, 5M≥4T`.
- Secondary support (C0): `B≥100, 2B≥L, 5M≥4T, L≥100`.
- Independent alignment score: `S32=2M−8X−A−Σ min(12+2k,32+k)`.

Clipped bases remain part of `L`, and gaps are reconstructed and penalized as maximal insertion or deletion runs. Native alignment scores guide discovery but do not enter reference comparisons. Local paths and cropped semiglobal paths are evaluated within the same free-clipping framework. Admissible complete paths from the search methods and their best qualifying contiguous subpaths are retained. The highest-scoring verified qualifying paths, including ties, are compared using the prespecified decision margins.

Archived coordinates are zero-based and half-open relative to the canonical query. rCRS target coordinates are unwrapped from a start position modulo 16,569, allowing at most one complete traversal and excluding combinations of incompatible HSPs.

### Certified absence of qualifying support

For any C1-P path, `5M−4T ≥ 0` and `P ≥ 100`. Local DP on the doubled rCRS in both orientations maximizes `100(5M−4T)+aP`. A maximum below `100a` excludes all qualifying paths. This bound resolved eight queries.

For six further queries, tiles with a stride of 128 and right extension of `⌊5L/4⌋` cover both orientations, since `T≤⌊5L/4⌋` for every qualifying path. In the 24 remaining tiles, DP maximizes `5M−4T` with the state variable `P` saturated at 100. All maxima were strictly negative. The certificate applies to C1-P paths in the circular rCRS under the prespecified counting conventions, independently of native search scores.

For `D:N1`, the presence of only 99 resolved ACGT bases in a 100 bp fragment excludes both `P≥100` in either compartment and two exclusive anchors of 50 bases. Its `unmapped_both` classification denotes absence of qualifying C1-P support, not necessarily absence of observable alignments.

### Nuclear preference in the prospective test core

Each of the nine comparison cases has a verified C1-P path in both compartments. A further integer bound across both orientations of the rCRS excludes paths with `P≥100` and identity of at least 0.93 or 0.98, depending on the query.

On the nuclear side, if `s` denotes the S32 score of a verified path, any better path satisfies `S32≥s`, `S32≤3M−T` and `S32≤2M`. Together with `M≤L`, these inequalities give `I≥L/(3L−s)` and `C≥s/(2L)`. The resulting bounds establish exclusive nuclear preference outside the proximity margins for all nine cases, including the possibility of a better nuclear alignment. The exact values are recorded in the test-core invariance worksheet of the [reference evidence workbook](reference_evidence.xlsx).

For secondary comparisons, invariance is assessed over relevant verified paths within the declared search domain. Search limits and potentially undiscovered paths constrain the interpretation of these comparisons.

### Structural complexity

Retained anchors have identity of at least 0.80. A qualifying anchor pair in the structural core requires at least 50 exclusive resolved ACGT-paired query positions per segment and no more than 10 bp of query overlap. Unique simple-structure classifications are supported by a verified end-to-end path or, in the case with only 99 resolved bases, by the impossibility of two exclusive contributions.

Short indels and verified crossings of the circular origin are represented as continuous paths, including `130=2I120=` for `M2:INS_CERCLE`. Two verified anchors alone do not establish topological necessity while a relevant simple explanation remains possible. Alternative explanations and supporting paths are documented in the [reference evidence workbook](reference_evidence.xlsx).

## Reference coverage and class distribution

| Evaluation panel | Reads | Unique classes | Partially adjudicable | Unique-class coverage |
| --- | ---: | ---: | ---: | ---: |
| Development core | 6 | 6 | 0 | 100% |
| Prospective test core | 20 | 20 | 0 | 100% |
| Fixed mitochondrial controls | 6 | 6 | 0 | 100% |
| Development-context challenges | 2 | 1 | 1 | 50% |
| Fixed-context challenges | 3 | 3 | 0 | 100% |
| Test-context challenges | 14 | 10 | 4 | 71.4% |
| Total | 51 | 46 | 5 | 90.2% |

Mean block-level coverage was 100% in the 12 test-core blocks and the four development-core blocks. Seven test-core blocks contained at least one `nuclear_only_detected` read and five contained at least one `nuclear_preferred` read. Of 33 distinct paired contrasts, 28 had unique classes for both reads, including all eight contrasts within the test core. There were no invalid inputs or completely non-adjudicable cases. See the [reference labels workbook](reference_labels.xlsx) for classes, blocks and contrasts.

| Class | Total with unique class | Test core |
| --- | ---: | ---: |
| `nuclear_preferred` | 18 | 9 |
| `nuclear_only_detected` | 14 | 11 |
| `mitochondrial_preferred` | 8 | 0 |
| `too_short_to_interpret` | 4 | 0 |
| `unmapped_both` | 1 | 0 |
| `uncertain` | 1 | 0 |
| `mt_only_detected` | 0 | 0 |
| `competitive_mt_nuclear` | 0 | 0 |
| `complex_alignment` | 0 | 0 |

The support states comprise 32 reads with qualifying support in both compartments, 14 with nuclear support and certified mitochondrial absence, one with certified absence in both compartments and four resolved by length. All six fixed mitochondrial controls have support in both compartments and a mitochondrial preference.

Five targeted challenges remain partially adjudicable:

| Reads | Admissible classes |
| --- | --- |
| `D:CHIMERE`, `D:CHIM_NUC_MT` | `complex_alignment` or `competitive_mt_nuclear` |
| `D:CHIM_CERCLE_RC`, `D:CHIM_MT40`, `D:Q_ANCRAGE` | `complex_alignment` or `nuclear_preferred` |

In these cases, two anchors are verified but relevant simple explanations remain insufficiently resolved. The alternatives are retained rather than forcing a unique classification. None of these cases belongs to the prospective test core, and additional human adjudication is not required for its evaluation.

## Interpretation and evaluation scope

The primary analysis assesses agreement with the operational reference for the two classes represented in the prospective test core, using equal block weighting and reporting reference coverage alongside agreement. Secondary analyses describe fixed controls, paired contrasts and targeted challenges. The [prespecified analysis plan](analysis-plan.md) defines denominators, treatment of execution failures and conventions for undefined F1 scores.

These reference assignments are conditional on the specified sequences, support conventions and search domains. They do not establish biological provenance sensitivity, clinical performance or general performance across all NUMTs. The test core alone cannot assess all nine classification categories.

## Reproducibility

The reference was constructed independently of the final pipeline predictions. To reproduce it from the repository root, use Python 3.11, Biopython 1.88, openpyxl 3.1.5, BLAST+ 2.12.0+, LAST 1260 and g++ 11 with OpenMP, together with two new working directories. To reproduce the reference freeze, copy this report and the analysis plan into the reproduction output directory before running `freeze.py`. For verification against the original historical freeze, use the original versions of both documents.

The two query selections below use canonical identifiers from the source manifest. The first addresses unresolved cases after the search and global bound; the second verifies nuclear preference in the test core.

```bash
export PYTHONDONTWRITEBYTECODE=1
s=benchmark/scripts/identity_numt_v2_reference
w=/tmp/idnumt-v2-ref01-work
out=/tmp/idnumt-v2-ref01-results
mkdir -p "$w" "$out"
python "$s/inputs.py" "$w"
blastn -version > "$w/blast.version"
lastal -V > "$w/last.version"
bash "$s/search.sh" "$w" all
g++ -std=c++17 -O3 -fopenmp "$s/mt_bound.cpp" -o "$w/mt_bound"
g++ -std=c++17 -O3 -fopenmp "$s/mt_exact.cpp" -o "$w/mt_exact"
OMP_NUM_THREADS=5 "$w/mt_bound" "$w/queries.fasta" "$w/mt_double.fasta" > "$w/mt_bound.tsv"
awk '/^>/{keep=$0 ~ /^>Q(002|008|010|018|025|026)$/} keep' "$w/queries.fasta" > "$w/mt_followup_queries.fasta"
OMP_NUM_THREADS=6 "$w/mt_bound" "$w/mt_followup_queries.fasta" "$w/mt_double.fasta" --tile > "$w/mt_followup.tsv"
OMP_NUM_THREADS=5 "$w/mt_exact" "$w/mt_followup_queries.fasta" "$w/mt_double.fasta" "$w/mt_followup.tsv" > "$w/mt_exact.tsv"
awk '/^>/{keep=$0 ~ /^>Q(005|009|012|015|016|021|022|023|024)$/} keep' "$w/queries.fasta" > "$w/mt_preference_queries.fasta"
OMP_NUM_THREADS=5 "$w/mt_bound" "$w/mt_preference_queries.fasta" "$w/mt_double.fasta" --preference-bound > "$w/mt_preference.tsv"
python "$s/reference.py" "$w" "$out"
python "$s/freeze.py" "$out" --work "$w"
```

The original frozen reference can be checked against its recorded hashes using the following command with the corresponding historical files in place:

```bash
python benchmark/scripts/identity_numt_v2_reference/freeze.py benchmark/reports/identity-numt-v2/reference --verify
```

Before evaluating pipeline predictions, verify the official code, parameters and index, the compatibility of the execution environment, query-level completion and separation of the prediction outputs from the reference. This document describes reference construction and coverage; pipeline agreement is evaluated separately.
