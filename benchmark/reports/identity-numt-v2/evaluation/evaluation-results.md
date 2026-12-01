# Evaluation of mitochondrial sequence identity and NUMT screening

MiSCAN-mt agreed with the independent operational reference for 13 of the 20 reads in the prospective test core (65.0%). Agreement with equal weighting of the 12 dependency blocks was 66.7%. Reference coverage was 100% under both weighting schemes. All seven disagreements involved reads with a reference class of `nuclear_preferred` that the pipeline classified as `nuclear_only_detected`. Each had an independently verified mitochondrial alignment satisfying C1-P but no mitochondrial alignment record in the native PAF output.

## Evaluation integrity

The evaluation followed the [prespecified analysis plan](../reference/analysis-plan.md). The reference and analysis-plan files were verified against their original recorded hashes; existing verification evidence was used for the large nuclear reference files. The reference was fixed on 27 November 2026, before the execution outputs were sealed at `2026-11-27T18:18:25.473823+00:00`.

The Kaggle v2 archive matched its recorded SHA-256 (`1926104cc0e6a8a426ba4bc0954801c25533c00a28dd0b60735694fedee3a3be`). All 35 recorded hashes, allocations and 51 read identifiers were checked. The four execution stages completed with exit code zero, and the classification contained 51 unique identifiers without missing or invalid classes. The recorded software versions were minimap2 2.31-r1302, R 4.5.1, dplyr 1.1.4 and GNU time 1.10.

[Execution manifest](KAGGLE_EXECUTION_MANIFEST.json) · [Native output provenance](native/execution_manifest.json)

## Sequence trimming

All 51 reads matched the independently reconstructed expectations for raw length, retained interval (converted to zero-based, half-open coordinates), retained length and sequence, trimming status, retained quality scores and Mott score. One fragment was empty and three non-empty fragments were shorter than 100 bp. All four remained in their respective evaluation denominators.

| Read | Raw → retained (bp) | Observed consequence |
| --- | --- | --- |
| `D:Q_BORDS` | 100 → 88 | Correct classification as too short to interpret. |
| `D:Q_FLANC` | 293 → 233 | Complete removal of the flank; nuclear preference persists and the retained sequence matches that of the unflanked parent. |
| `D:Q_JONCTION` | 240 → 110 | Removal of the mitochondrial contribution and junction; only nuclear signal remains and the reference class is unique. |
| `D:Q_ANCRAGE` | 220 → 195 | Junction retained at offset 45; the complex classification is compatible with the partial reference. |
| `D:Q_INTERNE` | 100 → 100 | Internal Q10 base retained; the parent and its quality contrast share the disagreement concerning nuclear support. |
| `D:Q_GLOBAL` | 300 → 0 | Empty fragment retained in the classification and assigned the short-read class. |

[Read-level comparison](evaluation_results.xlsx) · [Independent construction verification](../construction/construction_verification.xlsx)

## Primary evaluation: prospective test core

All 12 nuclear dependency blocks contained uniquely adjudicated reads. Eight blocks showed complete agreement and four showed no agreement: `MAF_1900_MTCYB_1`, `MAF_2896_Dloop_1`, `MAF_4160_MTCYB_1` and `MAF_820_MTCYB_1`. Edited and flanked derivatives remained within their source blocks.

The read-level confusion matrix contains 11 correctly classified `nuclear_only_detected` reads, two correctly classified `nuclear_preferred` reads and seven `nuclear_preferred` reads classified as `nuclear_only_detected`. These cells account for 7/12, 1/12 and 4/12 of the total block weight, respectively. Each block contributes a weight of 1/12, distributed equally among its uniquely adjudicated reads. There were no execution failures and the weighted matrix sums to one.

[Data for the confusion matrix for the prospective test core](figures/test_core_confusion.tsv)

[Data on agreement by nuclear dependency block](figures/block_agreement.tsv)

| Class | Reference reads / blocks | Predicted reads / blocks | Read precision | Read recall | Read F1 | Block-weighted precision | Block-weighted recall | Block-weighted F1 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| `too_short_to_interpret` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `complex_alignment` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `unmapped_both` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `mt_only_detected` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `nuclear_only_detected` | 11 / 7 | 18 / 11 | 0.611 | 1.000 | 0.759 | 0.636 | 1.000 | 0.778 |
| `competitive_mt_nuclear` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `mitochondrial_preferred` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `nuclear_preferred` | 9 / 5 | 2 / 1 | 1.000 | 0.222 | 0.364 | 1.000 | 0.200 | 0.333 |
| `uncertain` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |
| `execution_failure` | 0 / 0 | 0 / 0 | NA | NA | NA | NA | NA | NA |

Macro-F1 was 0.561 at read level and 0.556 with equal block weighting, over the two reference classes represented. Undefined metrics follow the study-specific convention in the [analysis plan](../reference/analysis-plan.md), which differs from standard F1 calculations in certain zero-support cases. The perfect descriptive precision for `nuclear_preferred` reflects only two predictions from one of the five blocks containing this reference class; it should be interpreted alongside its low recall.

[Confusion matrices and class support](evaluation_results.xlsx) · [Confusion matrix data](figures/test_core_confusion.tsv) · [Block-level agreement data](figures/block_agreement.tsv)

## Secondary evaluations

| Panel | Enrolled | Unique reference | Agreements | Disagreements | Failures | Partial reference | Compatible | Incompatible |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Development core | 6 | 6 | 2 | 4 | 0 | 0 | 0 | 0 |
| Fixed mitochondrial controls | 6 | 6 | 3 | 3 | 0 | 0 | 0 | 0 |
| Development-context challenges | 2 | 1 | 1 | 0 | 0 | 1 | 1 | 0 |
| Test-context challenges | 14 | 10 | 7 | 3 | 0 | 4 | 3 | 1 |
| Fixed-context challenges | 3 | 3 | 2 | 1 | 0 | 0 | 0 | 0 |

Across all panels, agreement was 28/46 (60.9%) among reads with a unique reference class, with 18 disagreements and no execution failures. This pooled fraction is descriptive because the panels serve different evaluation purposes. All six mitochondrial controls had native mitochondrial alignment support: three were correctly classified as mitochondrial preferred, whereas three were classified as mitochondrial only despite independently verified nuclear support.

Four of the five partially adjudicable reads received a prediction within their reference set. Compatibility is reported separately and does not count as agreement with a unique class.

| Read | Admissible reference classes | Pipeline class | Outcome |
| --- | --- | --- | --- |
| `D:CHIMERE` | `complex_alignment`, `competitive_mt_nuclear` | `competitive_mt_nuclear` | Compatible |
| `D:CHIM_NUC_MT` | `complex_alignment`, `competitive_mt_nuclear` | `competitive_mt_nuclear` | Compatible |
| `D:CHIM_CERCLE_RC` | `complex_alignment`, `nuclear_preferred` | `complex_alignment` | Compatible |
| `D:CHIM_MT40` | `complex_alignment`, `nuclear_preferred` | `nuclear_only_detected` | Incompatible |
| `D:Q_ANCRAGE` | `complex_alignment`, `nuclear_preferred` | `complex_alignment` | Compatible |

### Paired sequence contrasts

The 33 prespecified contrasts retain their original dependency relationships and do not add independent blocks.

- **Flanking sequence and edits.** All six additions of genuine nuclear flanking sequence preserved the pipeline class of the parent. Three pairs retained the disagreement associated with undetected mitochondrial support. Both substitution contrasts also retained this disagreement. The one-base insertion and one-base deletion in the other two core pairs preserved agreement on the nuclear-only class.
- **Length boundary.** Reads of 99 and 98 bp were correctly classified as too short. Reads of 100, 101 and 102 bp from `MAF_4160_MTCYB_1` remained informative by length. Unambiguous derivatives with mitochondrial C1-P support continued to be classified as nuclear only. For `D:N1`, the native nuclear alignment persisted despite a single N in 100 bp making P ≥ 100 impossible.
- **Mitochondrial–nuclear competition.** Editing the parent `MAF_2068_Dloop_1` produced `D:COMP`, classified as nuclear preferred by both methods. The addition of a flank to `D:COMP_GAP` (`D:COMP_FLANC`) changed the class from uncertain to nuclear preferred in both methods. Because native alignment metrics changed together, this contrast cannot isolate an effect of the native AS score relative to S32.
- **Circularity and orientation.** The circular control, its reverse complement and the insertion spanning the origin retained mitochondrial preference. A linear window from the same context lacked native nuclear alignment support despite verified nuclear C1-P support. The change of window prevents attribution of the difference to circularity alone.
- **Chimeric sequences and quality.** Trimming removed the mitochondrial contribution in one junction contrast and shortened the mitochondrial anchor while retaining the junction in another. Competitive or complex classifications were compatible with the corresponding partial references; `D:CHIM_MT40` was the sole incompatible partial case.

[Paired contrasts and individual results](evaluation_results.xlsx)

## Interpretation of disagreements

| Observation | Disagreements with unique references | Incompatible partial references |
| --- | --- | --- |
| Undetected mitochondrial C1-P support | 13 | 1 |
| Undetected nuclear C1-P support | 4 | 0 |
| Native alignment without C1-P qualification | 1 | 0 |

### Undetected competing alignment support

For the seven primary disagreements, the best verified mitochondrial reference paths had identities of 80.2–84.3%, covered 8.9–100.0% of the retained fragment and had S32 scores of 2–38. All seven had native nuclear alignment records but empty mitochondrial PAF outputs. The absence of the competing support from the native alignment output is therefore established. Differences in discovery of divergent or weakly covering paths are a plausible explanation, but the specific heuristic stage responsible, such as seeding or filtering, remains undetermined. Some development paths cross the mitochondrial origin; the primary disagreements also include linear paths. The archived evidence retains tied paths and their coordinates in the applicable reference systems.

### Alignment qualification and metric definitions

For `D:N1`, the native PAF records `100M`, `nn:i:1` and 99 matches among 99 columns included in the native identity denominator. Native identity and coverage are both 1. The independent C1-P convention, however, requires at least 100 resolved ACGT pairs. This disagreement reflects the distinction between native alignment presence and independently qualified support. For the other disagreements with unique references, a missing alignment record prevents bilateral comparison of native AS scores. Independently calculated S32 scores are not native AS scores and cannot replace missing AS differences.

### Structural ambiguity

`D:CHIM_MT40` has verified mitochondrial C1-P support and a two-segment alignment whose topological necessity remains unresolved. The sole native nuclear hit and absence of a mitochondrial alignment record explain the nuclear-only classification, which falls outside the admissible reference set. Whether an alternative alignment would change the structural interpretation remains open.

No trimming disagreement contributed to these outcomes, and no causal software defect was established for the 51 reads.

[Individual disagreements and PAF evidence](classification_disagreements.xlsx) · [Independent reference evidence](../reference/reference_evidence.xlsx)

## Software conformance

The ten abstract software test cases were executed separately from the sequence benchmark. `PASS` denotes agreement with the expected behavior within the tested scope, not equivalence between the native implementation and the operational reference. SW10 revealed a departure from the proposed input-validation standard. The observable error for missing L was part of the test; none of the ten cases experienced a technical execution failure.

| Test | Outcome | Observation |
| --- | --- | --- |
| SW01 | PASS | At 99 bp, C1-P fails and the short-read class takes precedence over the complexity flag. |
| SW02 | PASS | P = 100 and I = 0.80 qualify support with S32 = 0. |
| SW03 | PASS | A one-base deletion and clipping leave P = 100, T = 101 and S32 = −4; C1-P is satisfied. |
| SW04 | PASS | C1-P is satisfied at both lengths; C0 is satisfied at 160 bp (C = 0.625) but not at 220 bp (C ≈ 0.455). |
| SW05 | PASS | A score difference of 50 yields the competitive class; 51 yields the uncertain class. S32 and AS are compared separately with the other conditions held fixed. |
| SW06 | PASS | A difference of 99 yields the uncertain class; 100 yields mitochondrial preference when the other conditions are equal. |
| SW07 | PASS | Incomplete mitochondrial search yields `UNKNOWN_SEARCH`; a characterized, completed search yields `NEGATIVE_METHOD_BOUNDED` in the tested case. With both hit flags false, the native implementation returns `unmapped_both` without receiving search-completion evidence. |
| SW08 | PASS | An exclusive anchor of 49 bases or an overlap of 11 bp leaves structure unresolved. At 50/10, a split provides supporting evidence. An admissible collinear explanation establishes simplicity in the tested case. The native implementation returns the complex class when its complexity flag is true. |
| SW09 | PASS | On both strands, the segments reconstruct alignment consumption across the origin and a single one-base deletion opening (S32 = 64). The parent AS is counted once. |
| SW10 | Nonconformance (`ÉCART`) | Both parsers accept an empty ID, L = NA and reversed coordinates. The Kaggle PAF precheck rejects all three. Missing L produces a classifier error. Missing AS leaves the competitive class when the other conditions are satisfied. |

[Software test inputs and results](evaluation_results.xlsx)

## Computational resources

Elapsed time (`%e`) and peak resident set size (`%M`) were obtained from GNU time logs. The Linux log values labelled kB were divided by 1024 to obtain MiB. Peak memory for nuclear alignment was approximately 10.65 GiB.

| Stage | Elapsed time (s) | Peak RSS (GNU time, kB) | Peak RSS (MiB) | Exit code |
| --- | --- | --- | --- | --- |
| trim | 0.41 | 75424 | 73.66 | 0 |
| mt | 0.16 | 25388 | 24.79 | 0 |
| nuclear | 29.89 | 11165764 | 10904.07 | 0 |
| classify | 1.44 | 78940 | 77.09 | 0 |

The archived v1 CPU run recorded 43.95 s and 11167596 kB for nuclear alignment of 780 queries, compared with 29.89 s and 11165764 kB for 50 v2 queries using the same index and options. Peak memory was similar in the two runs. Differences in machines, sessions and query sets may affect elapsed time; these observations do not establish a scaling relationship.

## Scope and limitations

The evaluation establishes that native nuclear alignment support was retained throughout the selected test core. The principal limitation was the distinction between nuclear-only detection and nuclear preference when a competing alignment was independently verified. The mitochondrial controls demonstrate the analogous distinction in the opposite compartment. The length-boundary ambiguity and input-validation findings concern separate aspects of implementation behavior.

The 12 test blocks were selected rather than randomly sampled. The evaluation is conditional on fixed reference sequences, MT-CYB and the D-loop, and the two reference classes represented in the prospective test core. Agreement is measured against a convention-based operational reference using synthetic post-base-calling sequences. It does not estimate biological provenance, clinical performance or general performance across all nine classes. No confidence interval or statistical hypothesis test was calculated.

## Reproducibility

The analysis script reuses verification evidence for large resources, the fixed reference paths and the archived native outputs. It generates three workbooks, the canonical TSV table and two figures in a new output directory, and executes only the abstract software test cases using the review Python environment and the validated Rscript.

From the repository root, use the Python interpreter configured for that environment (replace `python` with its actual path if necessary):

```bash
MPLCONFIGDIR=/tmp/idv2-mpl python -B \
  benchmark/scripts/identity_numt_v2_evaluation/analyze.py \
  --output /tmp/identity_numt_v2_evaluation_reproduction
```

[Canonical results table](identity_numt_evaluation.tsv) · [Figure data and vector exports](figures/)
