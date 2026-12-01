# Impact of mitochondrial identity classification on analytical eligibility

The seven classification disagreements in the prospective test core did not alter analytical eligibility. All 20 reads were excluded on the basis of nuclear alignment evidence under both the reproduced pipeline decisions and the reference-derived decisions. Agreement in eligibility status was therefore 100%, including when the 12 dependency blocks were weighted equally. This contrasts with the classification agreement of 65.0% by read and 66.7% by block reported in the [mitochondrial identity and NUMT evaluation](../identity-numt-v2/evaluation/evaluation-results.md). These measures describe distinct analytical outcomes.

## Analytical eligibility criteria

Eligibility is determined at the subject–locus level by `evaluate_subject_eligibility()`, using the read-level evidence calculated by `evaluate_read_evidence()`. Neither the mitochondrial identity class nor the alignment score (AS) directly determines the eligibility decision. Alignment scores are used upstream to select or present alignments and to identify the best reads in the output.

The `primary` scenario was applied to fragments previously trimmed using a Mott cutoff of 0.02. The historical value `trimming.primary_cutoff: 0.05` in the eligibility configuration does not cause these functions to repeat trimming or select the variant analysis set. Sequence quality is addressed upstream through trimming, while the Phred 20 threshold applies downstream during variant calling. See the [eligibility implementation](../../../R/analytical_eligibility.R#L37), [eligibility configuration](../../../config/analytical_eligibility.yml#L32) and [variant calling configuration](../../../config/variant_calling.yml#L5).

An informative read must have a retained length of at least 100 bp. Mitochondrial support requires an alignment consistent with the target locus, at least 100 aligned query bases and the following locus-specific thresholds:

| Locus | Minimum identity | Minimum query coverage |
| --- | ---: | ---: |
| D-loop | 0.95 | 0.50 |
| MT-CYB | 0.97 | 0.40 |

The eligibility function tolerates unknown locus consistency. In the cutoff-specific implementation, consistency is represented by the presence of a mitochondrial alignment. The general implementation instead incorporates a post-alignment quality-control indicator based on overlap between primary alignment intervals and the target region. All mitochondrial alignments in this benchmark overlap the declared target under the latter implementation. [Cutoff-specific implementation](../../../bin/define_analytical_set.R#L17) · [Post-alignment quality control](https://github.com/mouha-mbaye/MiSCAN-mt/blob/5ae6b20b97c9f4fb9610f70388d5c77549ea8541/bin/post_alignment_qc.R#L168) · [Target coverage](https://github.com/mouha-mbaye/MiSCAN-mt/blob/5ae6b20b97c9f4fb9610f70388d5c77549ea8541/bin/summarize_alignment.R#L137)

Credible nuclear evidence requires a retained length of at least 100 bp, at least 100 aligned bases and identity of at least 0.95. It leads to exclusion when no mitochondrial alignment is detected or when the nuclear alignment exceeds the mitochondrial alignment by at least 0.02 in identity, 0.15 in coverage **or** 100 aligned bases. Read-level mitochondrial evidence (`mt`) additionally uses mitochondrial preference margins of 0.01 in identity, 0.10 in coverage or 50 aligned bases in the presence of credible nuclear evidence. Subject–locus eligibility uses `mt_supported`; a separate downstream filter requires read-level evidence `mt` for contribution to variant calling. [Eligibility rules](../../../R/analytical_eligibility.R#L44) · [Read contribution criteria](../../../bin/call_variants.R#L73)

When no informative read is available, the status is `insufficient_information`. Otherwise, the criteria are applied in the following order: conflicting reads (when enabled), excluded alignment complexity, nuclear evidence, robust mitochondrial support, and mitochondrial alignment below the required thresholds. These correspond to `excluded_conflicting_reads`, `excluded_complex_alignment`, `excluded_nuclear_signal`, `eligible_mtDNA` and `excluded_low_mt_support`, respectively. If none applies, the status is `insufficient_information`. Conflicting-read assessment requires more than one read; each of the 51 synthetic subject–locus units examined here contains a single read. [Decision rules](../../../R/analytical_eligibility.R#L63)

### Relationship between identity classification and eligibility

The following table describes possible eligibility outcomes for identical alignment inputs under the `primary` scenario for a single read. The relationship is conditional on the eligibility criteria rather than a direct conversion of identity classes.

| Identity class | Possible eligibility status |
| --- | --- |
| `too_short_to_interpret` | `insufficient_information` when L < 100 |
| `complex_alignment` | `excluded_complex_alignment` when L ≥ 100 and the complexity indicator is active |
| `unmapped_both` | `insufficient_information` when neither alignment indicator is true |
| `mt_only_detected` | `eligible_mtDNA` if mitochondrial criteria are met; otherwise `excluded_low_mt_support` |
| `nuclear_only_detected` | `excluded_nuclear_signal` if nuclear evidence is credible; otherwise `insufficient_information` |
| `competitive_mt_nuclear` | `eligible_mtDNA` if mitochondrial criteria are met; otherwise `excluded_low_mt_support`. Identity proximity margins do not reach the nuclear dominance thresholds of the eligibility policy. |
| `mitochondrial_preferred` | `excluded_nuclear_signal` if nuclear dominance criteria are met; otherwise `eligible_mtDNA` if mitochondrial support qualifies, or `excluded_low_mt_support` |
| `nuclear_preferred` | Same conditional outcomes as `mitochondrial_preferred` |
| `uncertain` | Same conditional outcomes as `mitochondrial_preferred` |

## Post hoc evaluation design

The prespecified analysis plan, fixed operational reference and integrity records of the archived Kaggle execution were verified using existing evidence for the large reference and index files. The production functions for reconstructing cutoff-specific alignment metrics and determining eligibility were evaluated separately on the archived PAF files and metrics for all 51 reads. Eligibility decisions were thus reproduced retrospectively; the original execution produced identity classifications. Decisions reconstructed from the archived summary supplemented with the post-alignment locus consistency indicator agreed in both status and reason for all 51 reads. [Results and provenance](analytical_eligibility_results.xlsx)

For comparison, the same eligibility policy was applied to the independently established operational reference. Both approaches used the independently verified retained length and the target locus specified during construction. The best qualifying C1-P reference paths supplied identity (I = M/T), aligned query bases (B), coverage (C = B/L), their differences between compartments and target overlap on the circular rCRS. All tied paths and admissible classes were propagated. Complexity was determined by the operational class of each admissible explanation, and alignment presence by C1-P support. Native alignment metrics were not reused in the reference-derived decisions. The cutoff-specific locus convention yielded the same decisions on these paths. For fragments shorter than 100 bp, length alone determined the outcome.

This comparison distinguishes a native alignment hit from independently qualified C1-P support. The derived eligibility reference shares the decision policy and certain inputs with the reproduced decisions and is conditional on the archived evidence; it is not an independent biological provenance or clinical reference. [Operational reference and analysis plan](../identity-numt-v2/reference/analysis-plan.md)

Agreement was assessed across the six eligibility statuses. The outcome categories retained in the accompanying results are:

| Category | Interpretation |
| --- | --- |
| A | Unchanged status and recorded decision reason |
| B | Changed reason or detailed status among non-eligible outcomes |
| C | Inclusion inconsistent with the reference-derived decision |
| D | Exclusion inconsistent with the reference-derived decision |
| E | Indeterminate consequence across admissible reference explanations |

Agreement measures and confusion matrices use unique reference-derived decisions. Each adjudicable test block contributes equally, with its weight distributed across reads having unique eligibility decisions. An execution failure against a unique reference decision counts as disagreement. Sets of admissible decisions and their compatibility are reported separately.

## Eligibility agreement

All 20 reads in the prospective test core and all 12 blocks had unique reference-derived eligibility decisions. Both approaches assigned `excluded_nuclear_signal` to every read, accounting for the entire mass of both the unweighted and block-weighted confusion matrices. No inconsistent inclusion or exclusion, change of detailed eligibility status, execution failure or indeterminate decision occurred in this core.

The seven classification disagreements changed the recorded reason from `nuclear_alignment_substantially_better` to `nuclear_only_high_confidence`. The other 13 reads retained their class, eligibility status and reason. [Confusion matrices and block-level results](analytical_eligibility_results.xlsx)

| Evaluation panel | Concordant statuses / unique decisions | Inconsistent inclusions | Inconsistent exclusions | Category B |
| --- | ---: | ---: | ---: | ---: |
| Prospective test core | 20/20 | 0 | 0 | 7 |
| Development core | 6/6 | 0 | 0 | 4 |
| Fixed mitochondrial controls | 6/6 | 0 | 0 | 0 |
| Development-context challenges | 1/1 | 0 | 0 | 0 |
| Test-context challenges | 9/10 | 0 | 0 | 3 |
| Fixed-context challenges | 3/3 | 0 | 0 | 0 |
| Overall descriptive summary | 45/46 | 0 | 0 | 14 |

Across the 46 reads with unique reference classes, detailed eligibility status agreed for 45/46 (97.8%), while binary eligibility agreed for all 46. All 28 concordant identity classifications also had concordant eligibility statuses and reasons. Of the 18 classification disagreements, four belonged to category A and 14 to category B. Thirteen of the latter retained `excluded_nuclear_signal` but had a different decision reason because the competing mitochondrial alignment was absent from the native PAF.

The remaining case, `D:N1`, was the only change in detailed eligibility status. Its native nuclear alignment contained 100 aligned bases, with `nn:i:1` and 99 columns contributing to the native identity denominator. The independent convention requires 100 resolved ACGT pairs and consequently yielded `insufficient_information`. Both approaches excluded this read from the mitochondrial analysis set. [Individual outcomes](analytical_eligibility_results.xlsx) · [Alignment discrepancies](../identity-numt-v2/evaluation/classification_disagreements.xlsx)

### Undetected nuclear support

Four reads (`MT:LINEAIRE250`, `M2:CYB100`, `M2:POLYC` and `D:Q_INTERNE`) remained eligible under both approaches despite undetected competing nuclear support. Their best qualifying nuclear reference paths had identities of approximately 0.882, 0.940, 0.890 and 0.940, respectively. None of the archived nuclear paths for these reads met both the eligibility thresholds of identity ≥ 0.95 and B ≥ 100, whereas their mitochondrial support met the corresponding locus-specific criteria. Thus, the classification disagreements did not establish inappropriate inclusion relative to the eligibility policy. `M2:CYB100` and `D:Q_INTERNE` share the same retained fragment and nuclear reference path. [Projected paths and evidence](analytical_eligibility_results.xlsx)

## Eligibility under partially adjudicable reference classes

| Read | Admissible eligibility statuses | Reproduced status | Binary eligibility outcome |
| --- | --- | --- | --- |
| `D:CHIMERE` | `eligible_mtDNA`, `excluded_complex_alignment` | `eligible_mtDNA` | Indeterminate |
| `D:CHIM_NUC_MT` | `eligible_mtDNA`, `excluded_complex_alignment` | `eligible_mtDNA` | Indeterminate |
| `D:CHIM_CERCLE_RC` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_complex_alignment` | Non-eligible under both approaches |
| `D:CHIM_MT40` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_nuclear_signal` | Non-eligible under both approaches |
| `D:Q_ANCRAGE` | `excluded_nuclear_signal`, `excluded_complex_alignment` | `excluded_complex_alignment` | Non-eligible under both approaches |

All five reproduced statuses belonged to their corresponding admissible sets. None of these sets resolved to a unique detailed eligibility status, but three resolved to a unique binary decision of non-eligibility. Although the identity classification of `D:CHIM_MT40` was incompatible with its admissible reference classes, its eligibility status was compatible; its nuclear-only decision reason differed from both reference-derived reasons.

For `D:CHIMERE` and `D:CHIM_NUC_MT`, inclusion is consistent with one admissible explanation and inconsistent with the other. Neither can therefore be identified as a definite inappropriate inclusion. Both units received `eligible_mtDNA` with read-level evidence `uncertain`, illustrating the distinction between subject–locus eligibility and the separate read contribution filter.

Overall, 46 of the 51 units had a unique detailed reference-derived status and 49 had a unique binary eligibility decision. All 49 determinate binary decisions agreed. [Partial references and decision paths](analytical_eligibility_results.xlsx)

## Interpretation and implications for the ablation study

In the selected nuclear test blocks, failure to detect competing mitochondrial support obscured comparative nuclear preference but did not prevent exclusion based on nuclear evidence. The core contains no eligible reference-positive units. The mitochondrial controls further illustrate the distinction between C1-P nuclear similarity and nuclear evidence sufficient to trigger exclusion. The chimeric challenges highlight the conditional nature of eligibility when structure is unresolved and the importance of assessing read contribution separately.

These findings concern a synthetic, post-base-calling benchmark restricted to two loci and fixed reference sequences. They do not establish general NUMT detection sensitivity, absence of qualifying support from an empty PAF, clinical performance or an effect on final variant calls.

The subsequent ablation study should therefore distinguish identity class, subject–locus eligibility status, recorded decision reason and read-level `mt` evidence. It should assess paired eligibility transitions by block and changes in decision reasons while retaining the fixed denominators and admissible decision sets. Particular attention should be given to undetected mitochondrial competitors, the four nuclear competitors below the eligibility threshold, the ambiguous `D:N1` read and chimeric reads with conditional eligibility. Assessing effects on variants requires comparable outputs from the variant calling stage.

## Reproducibility

From the repository root, use the Python interpreter of the appropriate reproduction environment and a new output directory:

```bash
python -B \
  benchmark/reports/analytical-eligibility/reproduce.py \
  --output /tmp/final_01_decision_impact
```

[Canonical results table](analytical_eligibility.tsv) · [Kaggle execution manifest](../identity-numt-v2/evaluation/KAGGLE_EXECUTION_MANIFEST.json)
