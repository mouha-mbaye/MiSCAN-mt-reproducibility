# Construction and verification of the mitochondrial identity and NUMT benchmark

## Dataset composition

The synthetic benchmark comprises 51 verified reads. The 38 original sequence recipes were retained, with 13 additional reads representing three rCRS controls, two mitochondrial–nuclear competition challenges, three chimeric compositions, three matched quality-profile conditions and two indels. Descendants are assigned to the dependency block of their nuclear source; mitochondrial parents use the fixed revised Cambridge Reference Sequence (rCRS).

| Evaluation subset | Reads | Context |
| --- | ---: | --- |
| Development core | 6 | 4 nuclear dependency blocks |
| Prospective test core | 20 | 12 nuclear dependency blocks |
| Mitochondrial controls | 6 | Descriptive evaluation against the fixed rCRS |
| Targeted challenges | 19 | 14 test-context, 2 development-context and 3 fixed-rCRS reads |
| Software test cases | 0 | 10 abstract cases prepared separately |

All 16 selected contexts are represented. The dataset draws on 26 source windows: 16 nuclear core windows, six extensions containing contiguous flanking sequence and four rCRS windows. The rCRS windows and their derivatives serve as fixed-context controls. There are 33 templates, 44 canonical variant identifiers and 45 distinct raw sequences when compared literally. Matched quality-profile conditions share the same sequence, and forward and reverse-complement representations of the same observable sequence share a canonical variant identifier.

Before trimming, 36 reads have nuclear provenance, nine have mitochondrial provenance and six are chimeric (`chimeric_origin`). Nuclear flanks are extracted contiguously from GRCh38.p14. Each explicit chimera contains a single nuclear parent from its assigned subset. The sequence recipes record parent sequences, segment order, coordinates, strand and junction. The benchmark represents post-base-calling sequence data and is conditional on the rCRS and GRCh38.p14 references and the MT-CYB and D-loop target regions.

## Sequence construction and verification

Sequence edits are applied on the positive reference strand. Each segment is then oriented and concatenated in the specified order, after which quality scores are assigned in final-read coordinates. Coordinates are zero-based and half-open. Insertions precede the specified position without consuming parental bases; deletions consume exactly the interval specified by `REF`. For the circular rCRS, unwrapped coordinates may exceed 16,568 and are reduced modulo 16,569 during sequence extraction. Multiple edits are interpreted in parental coordinates, with inconsistent reference alleles or incompatible intervals rejected.

Source-window checksums are verified during preparation. A separate verifier reads the reference sequences independently, removes contig line wrapping before extraction and reconstructs parental positions and edits using rules distinct from those of the generator.

All 52 event occurrences were verified in the generated sequences and against their expected effects on sequence length: 46 substitutions between ACGT bases, one substitution to N, three insertions of 1, 2 and 2 bp, and two deletions of 1 and 3 bp. The [construction verification workbook](construction_verification.xlsx) records the evidence for each read and event.

Ten abstract software test cases are stored separately from the biological sequence manifest. They specify inputs and expected behavior under the evaluation protocol or the applicable native software contract, including invalid inputs and potential differences between current and desired behavior. These cases were not executed during dataset construction (`NOT_RUN`).

## Quality profiles, trimming and retained sequence information

The deterministic Phred+33 profiles use a Q40 background, with Q10 scores assigned to selected ends, flanks or internal regions, and a uniform Q2 profile in one condition. Trimming follows [R/trimming.R](../../../../R/trimming.R), using the cutoff of 0.02 specified in [config/variant_calling.yml](../../../../config/variant_calling.yml).

The generator uses a running sum, whereas the independent verifier uses decimal prefix sums and the last minimum, with a tolerance of 2⁻²⁶ and ties resolved by length and then first occurrence. Eight independent test cases cover non-positive sums, resets to zero and ties, including tolerance boundaries.

| Quality-profile contrast | Verified outcome |
| --- | --- |
| Low-quality ends on a 100 bp read | 88 bp retained |
| Low quality in a contiguous nuclear flank | 293 → 233 bp; exactly the flank removed |
| Low quality after the first parental contribution in a chimera | 240 → 110 bp; mitochondrial parent and junction entirely removed |
| Low quality at the beginning of a reverse-oriented circular chimera | 220 → 195 bp; junction at 45 bp, with retained parental contributions of 45 and 150 bp |
| Internal Q10 base in a 100 bp control | All 100 bp retained |
| Uniform Q2 | 300 → 0 bp; read retained in the manifest and FASTQ |

The retained FASTA contains 50 non-empty sequences, three of which are shorter than 100 bp. The trimming results illustrate why construction provenance, particularly for chimeric reads, must be distinguished from the sequence information available for alignment and classification.

## Dependency assessment and partition integrity

The dependency assessment preserves the original source-selection graph and incorporates nuclear-source and sequence-alias relationships. Informative raw and retained sequences are compared by exact equality and canonical reverse complement, both against the earlier benchmark (v1) and within the new dataset. Reads with identical sequences and contrasting quality profiles remain linked.

The nuclear comparison examines modified or shortened descendants and nuclear components of chimeras against the 222 available nuclear windows and observable sequences, as well as other descendants whose relationships could change block allocation. Identical representations from the same parent share a verification result. A conservative 8-mer filter uses the bound established during source selection. Remaining candidates are evaluated on both strands using the same local alignment algorithm with two scoring schemes and the unchanged G90 and L95 dependency criteria. These searches establish the relationships detected within their defined scope, rather than certifying the absence of all possible relationships.

The final dataset required comparison of 18 distinct nuclear sequence representations, yielding 4,089 relevant pairs, of which 741 remained after filtering. The verification workbook records 18 exact-equality or reverse-complement relationships between reads or historical groups. After grouping the related sequences, the development and test cores contain four and 12 distinct nuclear dependency blocks, respectively, with no shared component.

### Sequence relationships identified before final allocation

An initial 52-read construction revealed four G90 relationships linking the additional read `D:COMP100` to v1 contexts or observable sequences, including 78 matches out of 84 positions with `V1_HIT_10` and 89 out of 98 with `V1_RAW_003`. This additional recipe was removed before finalizing the dataset. The evidence for these relationships remains in the verification workbook, and the boundary test from the same parent was retained.

An L95 relationship between `D:COMP` and `MAF_2336_Dloop_1` establishes prior exposure for a development block. All three reads in that block remain in the exposed development subset. Five reads with exact aliases in v1 belong to mitochondrial controls or challenges. No relationship requiring reassignment of the test core remained after the second verification pass. The workbook also records a correction to the parsing of a terminal empty line in the rCRS sequence file.

## Mitochondrial–nuclear competition challenges

The three retained competition recipes are based on documented candidate alignment paths. The gapped test-core sequence contains 15 substitutions. Along the model paths, the mitochondrial and nuclear S32 scores are 318 and 316, respectively, with identities of 93.67% and 93.56%. A matched flanking-sequence condition retains the same edits and adds 60 bp of contiguous nuclear sequence. The model mitochondrial path then covers 233 of 293 bp; its S32 score remains 318, whereas the nuclear score rises to 436. The recalculated alignment counts are available in the verification workbook.

These model paths characterize the intended sequence contrasts but do not establish operational reference classes. Reference construction requires a separate search for alternative paths and characterization of the scope within which negative evidence is admissible. At the construction stage, the reference status `REFERENCE_NOT_YET_ESTABLISHED` therefore indicates that reference assignment has not yet been performed, rather than that a read is non-adjudicable.

The verified sequences provide the input for independent reference construction using the primary C1-P support convention, the secondary C0 convention, S32 scoring and the structural criteria defined in the [evaluation protocol](../protocol/evaluation-protocol.md). Dataset verification does not establish classification performance.

## Reproducibility and data files

The The construction scripts (source directory unavailable in this distribution) require Python, openpyxl and Biopython 1.88. The following commands reproduce the construction and verification workflow from the repository root:

```bash
out=benchmark/reports/identity-numt-v2/construction
PYTHONDONTWRITEBYTECODE=1 python benchmark/scripts/identity_numt_v2/prepare.py "$out"
python benchmark/scripts/identity_numt_v2/generate.py "$out/recipes.jsonl" "$out"
PYTHONDONTWRITEBYTECODE=1 python benchmark/scripts/identity_numt_v2/verify.py "$out"
```

To reproduce the initial 52-read construction, use `prepare.py --include-rejected-qa` with a separate temporary output directory. The verifier identifies the blocking dependency and records the corresponding evidence.

| File | Contents |
| --- | --- |
| `provenance.json` (historical record unavailable in this distribution) | Reference and artifact checksums and software versions |
| [recipes.jsonl](recipes.jsonl) | Sequence construction recipes and events |
| [manifest.jsonl](manifest.jsonl) | Measured sequence properties and final allocation decisions |
| [raw.fastq](raw.fastq) | Raw sequences and quality scores |
| [retained_expected.fasta](retained_expected.fasta) | Non-empty sequences expected after trimming |
| [fixtures.jsonl](fixtures.jsonl) | Specifications for the ten abstract software test cases |
| [Read manifest (XLSX)](read_manifest.xlsx) | Tabular view of the read manifest |
| [Construction verification and allocation (XLSX)](construction_verification.xlsx) | Verification evidence and dependency-block allocation |

JSONL files are the canonical representation of the nested data structures; the workbooks facilitate inspection. An independent reconstruction in a temporary directory reproduced the recipes, software test case specifications and both sequence files byte for byte. The manifest generated before verification was compared field by field with the final manifest, which additionally records dependency decisions.
