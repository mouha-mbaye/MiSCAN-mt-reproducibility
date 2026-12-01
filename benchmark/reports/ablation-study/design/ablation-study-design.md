# Ablation study design for NUMT screening and position-specific callability

This study examines two components of MiSCAN-mt: the use of nuclear alignment evidence in analytical selection and the use of position-specific callability in calculating variant proportions. The design compares two read-selection procedures and, within each, two denominators applied to the same variant calls. The four configurations can be evaluated at prespecified SNV sites in the synthetic SNV and callability datasets (A/B). The mitochondrial identity and NUMT benchmark (C v2) supports a separate assessment of eligibility and read contribution, but does not provide independent variant truth.

[Machine-readable analysis plan](ablation_plan.yml) · [Study design workbook](ablation_design.xlsx)

## Analytical stages

| Stage | Implementation | Role in the comparison |
| --- | --- | --- |
| Nuclear screening | `read_table_from_pafs()`, `evaluate_read_evidence()` | Nuclear alignment credibility and dominance are assessed from PAF records and retained fragments. Identity classification labels do not determine eligibility. |
| Subject–locus eligibility | `evaluate_subject_eligibility()`, cutoff-specific procedure in `define_analytical_set.R` | Reads are grouped by subject and locus. The `primary` scenario applies mitochondrial support, length, alignment complexity and inter-read conflict criteria. |
| Read contribution | `call_variants.R`, reconstruction of `read_evidence` and selection of `contributing` reads | The variant caller reconstructs alignment metrics using its own primary-alignment selection and circularity exception. A read must have mitochondrial evidence (`mt`) and belong to an eligible subject–locus unit. Variant calling stops if an eligible unit has no contributing read. |
| SNV calling | `alignment_to_observations()`, `reconcile_position()` | Bases and qualities are projected onto the rCRS using CIGAR operations, evaluated at Q20 and reconciled by subject, locus and position. Conflicting observations remain `discordant`. |
| Callability | Target-position grid and aggregation in `call_variants.R` | The native denominator includes `reference`, `variant` and `deletion` states. Positions outside the projection are `not_callable` after successful computation. Geometric alignment coverage alone does not establish base-level callability. |

Implementation references: [Eligibility functions](../../../../R/analytical_eligibility.R#L37) · [Cutoff-specific eligibility](../../../../bin/define_analytical_set.R#L12) · [Read contribution](../../../../bin/call_variants.R#L48) · [Projection and reconciliation](../../../../R/variant_calling.R#L59) · [Denominator calculation](../../../../bin/call_variants.R#L154).

## Comparison configurations

| Configuration | Nuclear alignment evidence | Denominator |
| --- | --- | --- |
| M0 — Controlled comparator | Masked at both selection stages | Nominal |
| M1 — NUMT screening | Retained at both selection stages | Nominal |
| M2 — Position-specific callability | Masked at both selection stages | Callable |
| M3 — Combined configuration | Retained at both selection stages | Callable |

### Nuclear alignment evidence

The ablation masks `nuclear_mapped`, nuclear alignment metrics and mitochondrial–nuclear differences at both eligibility and read-contribution stages. Alignment complexity is reconstructed using the mitochondrial-only criterion specific to each procedure. Conflicts between mitochondrial and nuclear evidence across reads cannot arise when nuclear evidence is masked; exclusions based on trimming, absent or insufficient mitochondrial alignment support and mitochondrial alignment complexity remain active.

Both procedures retain the requirement for `eligible_mtDNA` and `read_evidence == "mt"`. The unmodified procedure uses complete archived PAF records and the existing functions. The masked procedure uses explicitly typed nuclear fields to represent the intervention. Missing or empty PAF records caused by execution failure are not a valid substitute for deliberate masking.

### Position-specific denominators

Native observation states are calculated for both denominator views. At a given site, within one nuclear-screening condition, the nominal denominator includes all eligible subject–locus units, including those for which the position is not callable. A unit without a reported ALT adds zero to the numerator but retains its actual observation state, such as `not_callable` or `low_quality`. The callable denominator includes only `reference`, `variant` and `deletion` states, in accordance with the variant caller. Both views use the same number of subjects carrying the reconciled SNV ALT allele.

M0 is an internal controlled comparator rather than a benchmark of an independently implemented conventional workflow. Its nominal proportion describes reported ALT alleles per eligible unit, not a biological frequency.

The trimming cutoff (0.02), `primary` scenario, Q20 threshold, loci, rCRS, mitochondrial PAF, circular alignment handling, reconciliation and SNV rules are held constant. M1−M0 and M3−M2 assess nuclear screening at a fixed denominator rule; M2−M0 and M3−M1 assess denominator choice with identical calls. Changes in selection may affect both the numerator and the eligible population across nuclear-screening conditions, so both denominators will be reported. No statistical interaction or composite score is planned.

[Variant-calling rules](../../../../config/variant_calling.yml) · [Eligibility thresholds](../../../../config/analytical_eligibility.yml#L32)

## Datasets and evaluation scope

### Synthetic SNV and callability datasets (A/B)

A and B share 800 reads and 700 synthetic subject–locus units. Five files (`metrics.tsv`, `trimmed.tsv`, `trimmed.fasta`, `mt.paf` and `alignment.tsv`) are byte-identical between the circular benchmark directory and the Kaggle v1 archive. The archived nuclear PAF has a recorded integrity seal; the execution log documents 780 non-empty queries and the complete GRCh38.p14 index.

The two configured loci account for 660 reads and 580 subject–locus units. The remaining 140 reads and 120 units, labelled `NUMT`, are retained in the historical diagnostic dataset but are not reassigned to a configured locus: the eligibility policy has no threshold for this label. Dependencies among scenario replicates and units containing two reads are preserved.

**SNV recovery (A).** The 260 qualifying events were defined before observation using construction truth, input quality and the existing audit criteria. Exact recovery of all 260 by read-level projection before contribution filtering is documented in the circular benchmark. The ablation retains this denominator to measure recovery after selection, using the prespecified read–site–REF/ALT events. Subject–locus proportions after reconciliation are descriptive and use a different analytical unit.

**Callability (B).** The prespecified evaluation set contains 701 observations: 640 expected callable and 61 expected non-callable. These can be recovered directly from the read-position table. The 60 observations labelled `NUMT` remain in the pre-selection projection assessment only; the 641 observations in configured loci are also followed after selection, distinguishing filtered reads from other observation states. The historical set of 820 observations remains diagnostic. The 701 selected observations and sentinels form a sparse evaluation set, distinct from the subject-position denominator.

[Dataset manifest](../../../results/synthetic_performance_circular/result_manifest.tsv) · the historical `identity_benchmark_results.zip` archive (not distributed) · [SNV recovery](../../../results/synthetic_performance_circular/synthetic_snv_performance.tsv) · [SNV evaluation-set audit](../../../scripts/evaluate_synthetic_level_a.py#L96) · [Callability evaluation set](../../../results/synthetic_performance_circular/native/primary_membership.tsv) · [Callability results](../../../results/synthetic_performance_circular/synthetic_primary_callability_performance.tsv)

### Mitochondrial identity and NUMT benchmark (C v2)

This dataset comprises 51 single-read subject–locus units with archived, integrity-verified PAF records, alignment metrics and identity classifications. The prospective test core contains 20 reads in 12 selected dependency blocks. The previously reproduced eligibility decisions provide a reference for verifying the unmodified selection procedure. The five partially adjudicable reference sets are retained; a binary eligibility comparison is determinate only if all admissible reference decisions agree on membership.

The archive supports reproduction of both eligibility and read-contribution criteria, but cannot establish whether NUMT–rCRS differences are false-positive SNVs or quantify variant recovery.

[Execution manifest](../../identity-numt-v2/evaluation/native/execution_manifest.json) · [Analytical eligibility assessment](../../analytical-eligibility/analytical-eligibility-results.md)

## Prespecified evaluation measures

| Measure | Definition and denominator |
| --- | --- |
| Eligibility and reasons for selection | Eligible units divided by enrolled units in each nuclear-screening condition; paired transitions in detailed status, reason and binary eligibility. Denominators: 580 subject–locus units (A/B) and 51 (C v2). For the test core, also report block-level fractions and their equally weighted mean. Comparison with the derived eligibility reference applies only to C v2. |
| Read contribution | Reads satisfying both eligibility and mitochondrial-evidence criteria divided by 660 (A/B) or 51 (C v2). Report eligible units with no contributing read and the number of reads belonging to eligible units. This measures selection of variant-calling inputs. |
| SNV recovery (A) | Exact REF/ALT substitutions recovered on contributing reads divided by 260 (140 D-loop, 120 MT-CYB). Distinguish losses due to selection from losses during projection. Read-level calls precede subject-level reconciliation. |
| Callability (B) | Expected versus observed states for all 701 prespecified observations, distinguishing `reference`, `variant`, `deletion`, ambiguity, low quality, discordance, non-callability and absence of observation. After selection, describe analytical availability separately for the 641 observations in configured loci. |
| Site-specific denominators (A) | For the ten distinct locus–position–REF/ALT combinations represented by the 260 events, compare `K/D_nom` and `K/D_call`. `K` counts subject–locus units carrying the reconciled SNV ALT; `D_nom` counts all eligible units at the target site; `D_call` counts units with native callable states. Report `K`, `D_nom − D_call`, and the reference, other callable and non-callable partitions. |

A zero denominator yields `NA`. Execution failures are recorded separately and are not interpreted as reference observations or evidence of non-callability. A successfully completed calculation without an observation at a grid position may yield `not_callable`. All enrolled A/B observations remain in their respective evaluation denominators even if their reads are filtered. Recovery estimates are accompanied by the number of failures and completeness of the corresponding procedure. All fractions are descriptive.

[Definitions, sources and missing-data rules](ablation_design.xlsx)

## Execution and integrity checks

1. Verify the relevant small artifacts and recorded integrity seals. Reconstruct the 260 qualifying SNV events using the existing truth audit and import the 701 prespecified callability observations directly. Fix the site keys before comparison and verify that all ten locus–position–REF/ALT combinations fall within the rCRS target intervals, respecting circular order in the D-loop.
2. Evaluate the existing production expressions in a separate evaluation workflow using archived PAF records for both nuclear-screening conditions. Verify agreement of unmodified C v2 subject–locus decisions with the previous eligibility assessment, then apply the actual contribution criterion from `call_variants.R`. An eligible unit without contributing reads is reported explicitly. If the native stopping criterion is triggered or no eligible units remain, subject-position measures and associated contrasts are unavailable for that condition. Read-level recovery and transition tables remain interpretable as selection diagnostics. Eligible units must not be silently removed.
3. Reuse the existing A/B projections after verifying equivalence with variant-caller inputs and the archived pre-selection states. If an additional local projection check is needed, use `alignment_to_observations()` with the archived CIGAR records and unchanged qualities. Reconcile only the prespecified sites using `reconcile_position()`. The grid may remain implicit; unprojected cells are non-callable after successful computation.
4. Report paired comparisons, dependency-block results for C v2 and separate dataset summaries. Verify that reconciled ALT counts and observation states are identical between denominator views within each nuclear-screening condition. All required PAF files are available; no new alignments or Kaggle execution are part of the study.

## Role of external datasets

PHFinder evaluates recovery of published heteroplasmic signals and candidate burden per callable base at the chromatogram level. Castillo evaluates editing sites and conditions using technical evaluability and chromatographic signals. Both provide external context for chromatographic screening, but neither offers a paired comparison with and without nuclear screening on the same reads or a joint reference for SNVs and callability under both conditions.

Existing subject-position aggregates illustrate callable denominators in production but represent only one observed selection procedure. They do not provide the paired nuclear-screening counterfactual. These external and production results are therefore not pooled with the ablation study.

[PHFinder evaluation summary](../../locked_phfinder_external_validation_summary.tsv) · [Castillo evaluation primary endpoints](../../../results/castillo/primary_endpoint.tsv)
