# Ablation study of NUMT screening and position-specific callability

The use of nuclear alignment evidence refined the reasons for exclusion and altered the contribution of two reads in the mitochondrial identity benchmark (C v2), without changing eligibility at the subject–locus level. In the synthetic SNV and callability datasets (A/B), selection and variant calls were unchanged. At the ten prespecified SNV sites, accounting for callability reduced the denominator by 40–240 subjects, depending on the site, while the numerator remained identical across all four configurations.

## Evaluation design and integrity

The analysis followed the five prespecified evaluation measures in the [study design](../design/ablation-study-design.md) and its [machine-readable analysis plan](../design/ablation_plan.yml). M0 and M2 exclude nuclear alignment evidence from analytical selection, whereas M1 and M3 retain it. M0 and M1 use nominal denominators; M2 and M3 use callable denominators. M0 is a controlled comparator specific to this study. All configurations share the `primary` scenario, Mott trimming at 0.02, the Q20 threshold, the rCRS, circular alignment handling and SNV calling rules.

The evaluation uses the original R expressions for both analytical pathways. After verification of the archived PAF files, the nuclear-masked configuration supplies an empty, appropriately typed representation of nuclear alignment data to these expressions, leaving the original PAF files intact. Mitochondrial alignment complexity is reconstructed according to the circular alignment rules of each pathway. In both configurations, a contributing read must belong to an `eligible_mtDNA` subject–locus unit and have read-level evidence classified as `mt`. The two denominator calculations use the same reconciled calls within each nuclear screening configuration. [R evaluation code](ablate_policy.R) · [Reproduction script](reproduce.py)

The five shared files from A/B and the Kaggle v1 archive were identical. The integrity of the archived nuclear PAF, generated against the complete nuclear GRCh38.p14 reference, was verified, as was the correspondence between the C v2 execution archive and its fixed reference. With nuclear evidence retained, all 51 subject–locus statuses and reasons for selection were reproduced from the [analytical eligibility assessment](../../analytical-eligibility/analytical-eligibility-results.md).

The evaluation sets comprised 260 qualified SNV events (A) and 701 callability observations (B). The ten distinct SNV keys (locus, position, REF, ALT) fell within the target regions. Reconstruction from archived CIGAR strings reproduced 11,763 observations identically across 27 reads selected by scenario. The unconfigured synthetic locus `NUMT` remained in the inventory (140 reads and 120 subject–locus units), without reassignment to either configured locus. The five partially adjudicable references in C v2 were retained as sets of admissible outcomes. [Results and supporting evidence](ablation_results.xlsx) · [A/B inventory](synthetic_dataset_inventory.tsv)

## Analytical eligibility and read contribution

### Synthetic SNV and callability datasets (A/B)

Both nuclear screening configurations selected the same 540 of 580 subject–locus units and the same 600 of 660 reads. The remaining 40 units were classified as `insufficient_information`, and their 60 reads were non-informative. Eligibility statuses, reasons, read-level evidence and contributing read identifiers were identical. Every eligible unit had at least one contributing read in both configurations.

### Mitochondrial identity and NUMT benchmark (C v2)

The same 10 of 51 units were eligible with and without nuclear alignment evidence. Including this evidence changed the detailed status and reason for 35 units: 29 previously classified as `insufficient_information` and four as `excluded_low_mt_support` became `excluded_nuclear_signal`; two others changed from `excluded_low_mt_support` to `excluded_complex_alignment`.

Read-level evidence changed for 37 of 51 reads. The 35 preceding cases acquired nuclear or complex alignment evidence, while two additional reads changed from `mt` to `uncertain`. [Individual transitions](eligibility_transitions.tsv)

| Evaluation panel | Units | Status changes | Eligible units, masked → retained | Contributing reads, masked → retained | Agreement with reference-derived status, masked → retained |
| --- | ---: | ---: | --- | --- | --- |
| Prospective test core | 20 | 20 | 0 → 0 | 0 → 0 | 0/20 → 20/20 |
| Development core | 6 | 6 | 0 → 0 | 0 → 0 | 0/6 → 6/6 |
| Fixed mitochondrial controls | 6 | 0 | 6 → 6 | 6 → 6 | 6/6 → 6/6 |
| Development-context challenges | 2 | 1 | 1 → 1 | 1 → 0 | 0/1 → 1/1 |
| Test-context challenges | 14 | 8 | 1 → 1 | 1 → 0 | 6/10 → 9/10 |
| Fixed challenges | 3 | 0 | 2 → 2 | 2 → 2 | 3/3 → 3/3 |

All 20 units in the prospective test core remained ineligible, with no contributing reads under either configuration. Retaining nuclear evidence restored the reference-derived status `excluded_nuclear_signal` in every case, whereas masking it yielded no agreement on the detailed status. Agreement with equal weighting of the 12 dependency blocks therefore increased from 0.0% to 100.0%, while binary eligibility agreement remained at 100%. Reference coverage for both detailed and binary decisions was 100% in this panel.

Across C v2, agreement on unique detailed statuses increased from 15/46 to 45/46. All 49 determinate binary eligibility decisions agreed with the reference in both configurations. Compatibility with the five partial reference sets increased from 2/5 to 5/5; these sets were not treated as unique reference labels. [Selection results and dependency blocks](identity_numt_selection.tsv)

### Consistency between eligibility and read contribution

Two chimeric reads, `D:CHIMERE` and `D:CHIM_NUC_MT`, remained eligible at the subject–locus level but lost their read-level mitochondrial evidence when nuclear alignment evidence was retained. Their native mitochondrial and nuclear alignments each covered 0.50 of the fragment with identity 1. Neither read satisfied the required mitochondrial preference over credible nuclear support, and both were classified as `uncertain` at the read level.

Consequently, the number of contributing reads decreased from 10/51 to 8/51. The two eligible units without a contributing read triggered the variant caller's consistency check, which prevents variant calling from proceeding under these conditions. Their reference-derived binary eligibility remained indeterminate. This finding documents a change in read filtering and a resulting interruption of variant calling, rather than a demonstrated correction of variant calls. No variants were called for C v2 in this study. [Consistency checks and unavailable outcomes](execution_constraints.tsv) · [Read-level evidence and contribution](read_contribution.tsv)

## SNV recovery and callability

### Recovery of qualified SNVs (A)

Both nuclear screening configurations retained all 260 exact substitutions at the read–position–REF/ALT level after analytical selection (140/140 in D-loop and 120/120 in MT-CYB). No events were lost through selection or projection, and no execution failures occurred. [Individual SNV events](snv_recovery.tsv)

### Position-specific callability (B)

Before analytical selection, all 640 expected callable observations and all 61 expected non-callable observations were classified accordingly. The observed states were distributed as follows: 360 `reference`, 280 `variant`, 40 `ambiguous`, one `low_quality` and 20 `not_callable`.

Among the 641 observations in the two configured loci, 580 were callable and retained after selection in both configurations (300 reference and 280 variant observations). Of the remaining 61, 40 were ambiguous, one was below Q20 and 20 belonged to units excluded before variant calling. The 60 observations associated with the unconfigured `NUMT` locus contributed only to the preselection assessment. Both configurations produced identical results. A non-callable observation is not equivalent to a reference call. [Individual observations and states](callability_observations.tsv)

## Effect of position-specific denominators

Both A/B configurations satisfied the variant caller's consistency requirements. Reconciliation at the ten prespecified SNV keys used identical contributing reads, yielding identical sets of calls and identical numerators (K) at all ten keys.

The nominal denominator includes all eligible subject–locus units, regardless of whether the target position is callable. The callable denominator includes only units with a `reference`, `variant` or `deletion` state at that position. Both calculations retain the same underlying observation states and the same numerator. All ten denominators were nonzero.

| Locus | Position | REF→ALT | K | Nominal denominator | Callable denominator | REF | Other callable states | Non-callable | Nominal proportion | Callable proportion |
| --- | ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| DLOOP | 1 | G→T | 20 | 300 | 60 | 40 | 0 | 240 | 6.7% | 33.3% |
| DLOOP | 16123 | T→A | 20 | 300 | 179 | 159 | 0 | 121 | 6.7% | 11.2% |
| DLOOP | 16223 | C→G | 79 | 300 | 159 | 80 | 0 | 141 | 26.3% | 49.7% |
| DLOOP | 16323 | T→A | 20 | 300 | 180 | 160 | 0 | 120 | 6.7% | 11.1% |
| DLOOP | 16569 | G→T | 20 | 300 | 60 | 40 | 0 | 240 | 6.7% | 33.3% |
| MTCYB | 14896 | C→G | 20 | 240 | 200 | 180 | 0 | 40 | 8.3% | 10.0% |
| MTCYB | 15046 | A→C | 40 | 240 | 140 | 100 | 0 | 100 | 16.7% | 28.6% |
| MTCYB | 15196 | A→C | 20 | 240 | 160 | 140 | 0 | 80 | 8.3% | 12.5% |
| MTCYB | 15664 | C→T | 20 | 240 | 60 | 40 | 0 | 180 | 8.3% | 33.3% |
| MTCYB | 15734 | G→A | 20 | 240 | 60 | 40 | 0 | 180 | 8.3% | 33.3% |

Of the 2,700 nominal subject–position cells, 1,442 (53.4%) were non-callable, leaving 1,258 callable cells. These totals aggregate multiple positions within the same subjects and do not represent independent subjects. With K unchanged, the callable proportions exceeded the nominal proportions by 1.7–26.7 percentage points. At D-loop position 1, for example, 20 reported ALT calls corresponded to 20/300 (6.7%) under the nominal denominator and 20/60 (33.3%) under the callable denominator.

For m.16223C>G, the numerator of 79 includes 19 reconciled calls from scenario D08 in addition to calls from scenarios containing the qualified events. The site-level numerator and the SNV recovery denominator describe different analytical units. The 19 calls outside the prespecified SNV recovery set are not classified as false positives. [Site-specific denominators](site_denominators.tsv) · [Subject–position states](subject_site_calls.tsv)

The denominator-effect figure is unavailable in this distribution.

[Figure data](figures/site_denominators.tsv) · vector figure unavailable in this distribution

## Comparison of configurations

| Contrast | Analytical selection and variant calls | Denominator and proportion at the ten A/B keys |
| --- | --- | --- |
| M1 − M0 | Addition of nuclear screening with nominal denominators. No changes to A/B contributors or calls. In C v2, 35 status changes, two fewer contributing reads and interruption of variant calling with nuclear evidence retained. | ΔK = 0, ΔD = 0, Δproportion = 0 for A/B. |
| M3 − M2 | Addition of nuclear screening with callable denominators. Same selection effects as M1 − M0. | ΔK = 0, ΔD = 0, Δproportion = 0 for A/B. |
| M2 − M0 | Identical selection without nuclear evidence and identical A/B calls. | Callable instead of nominal denominator; ΔK = 0 and an increase of 1.7–26.7 percentage points. |
| M3 − M1 | Identical selection with nuclear evidence and identical A/B calls. | Same denominator and proportion differences as M2 − M0. |
| M3 − M0 | Combined descriptive comparison. Identical A/B calls and recovery of qualified SNVs. | Same proportion differences because A/B selection is unchanged. |

Subject–position contrasts are restricted to A/B. Structurally unavailable outcomes (`NA`) arise from the scope of C v2, the variant caller's consistency requirement and partially adjudicable references, as detailed in the results workbook. The planned local analytical operations completed successfully; the interruption of variant calling in C v2 is a defined analytical outcome rather than an unexpected execution failure. No statistical tests were performed. [Contrast data](site_contrasts.tsv)

## Interpretation and limitations

Within the selected nuclear contexts, the main contribution of nuclear screening was more specific attribution of exclusion to nuclear alignment evidence, rather than a change in binary eligibility. The prospective test core contains no eligible units, so its agreement results do not establish general selection performance. The chimeric challenges illustrate why subject–locus eligibility and read-level contribution must be considered separately, especially when competing alignment evidence remains unresolved.

The preservation of qualified SNVs in A/B is reassuring within the tested regions and events, but does not establish that nuclear screening leaves variant calls unchanged in other datasets. Position-specific callability addresses a different issue: it makes the number of evaluable units at each site explicit. The resulting changes in proportions arise from the denominator, not from additional ALT calls, and describe this synthetic construction rather than biological variant frequencies.

These findings characterize complementary analytical functions of MiSCAN-mt. They do not estimate general NUMT sensitivity or clinical performance, or establish an effect on variant calls in C v2.

## Reproducibility

From the repository root, with the required archives in place and the appropriate Python environment activated, run the following command using a new output directory:

```bash
MPLCONFIGDIR=/tmp/idv2-f03-mpl python -B \
  benchmark/reports/ablation-study/results/reproduce.py --output /tmp/ablation_f03_reproduction
```

[Complete results workbook](ablation_results.xlsx) · [Reproduction script](reproduce.py) · [R evaluation code](ablate_policy.R)
