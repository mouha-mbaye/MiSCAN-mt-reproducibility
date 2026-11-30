# Scientific evaluation protocols

This guide describes the evaluation designs, reference criteria, analytical units and denominator definitions underlying the methodological assessment of MiSCAN-mt.

The [analysis index](../ANALYSES.tsv) identifies the corresponding result tables and reproduction scope. The [scientific result index](../MANUSCRIPT_RESULTS.tsv) links individual findings to their source tables.

## 1. Evaluation framework

The methodological evaluations examine complementary components of mitochondrial Sanger sequence analysis, from the recovery of individual nucleotide substitutions to the interpretation of subject-level variant proportions.

Each evaluation uses an analytical unit and reference criterion appropriate to its objective.

| Evaluation | Primary analytical unit | Evaluation target |
|---|---|---|
| Benchmark A | Read–position–REF/ALT | Exact SNV recovery |
| Benchmark B | Read–position | Callability agreement |
| Benchmark C v2 | Read | Identity/NUMT classification |
| Decision impact assessment | Subject–locus | Analytical eligibility |
| NUMT–callability ablation | Read, subject–locus or subject–position | Effects of nuclear evidence and denominator definition |
| PHFinder | Chromatographic trace event | Recovery of published events |
| Castillo | Treated experimental condition | Recovery at prespecified target sites |
| Tracy comparison | Endpoint-specific evaluable observation | Chromatographic screening agreement and recovery |

These units are not interchangeable. Read-level classification, subject–locus eligibility, position-specific callability and chromatographic screening address different analytical questions.

Evaluation denominators are defined within each protocol and retained in the corresponding result tables.

## 2. Benchmark A — Synthetic SNV recovery

### 2.1. Evaluation objective

Benchmark A assesses the recovery of predefined nucleotide substitutions from synthetic sequencing observations.

The evaluation compares the reported reference-relative substitutions with the expected synthetic variants after applying the established input-quality requirements.

### 2.2. Evaluation unit

The analytical unit is a unique read–position–REF/ALT combination, defined by:

- The synthetic read identifier.
- The canonical mitochondrial reference position.
- The expected reference nucleotide.
- The expected alternate nucleotide.

An exact substitution match therefore requires agreement in read identity, reference position and nucleotide change.

A detected change at the expected position with an incorrect alternate allele does not constitute exact recovery of the expected substitution.

### 2.3. Qualified evaluation universe

The original synthetic design contains 300 marked positive substitutions.

Forty observations are excluded by the predefined input-quality rule, leaving 260 qualified positive observations for the primary evaluation.

| Locus | Qualified positive observations |
|---|---:|
| D-loop | 140 |
| MT-CYB | 120 |
| **Total** | **260** |

The primary evaluation is conditional on this qualified universe.

Historical negative-space observations and diagnostics outside the primary evaluation scope are retained separately.

### 2.4. Interpretation

The benchmark quantifies recovery under the specified synthetic design and analytical qualification criteria.

Its results should not be interpreted as unconditional sensitivity across all originally generated substitutions or as a general estimate of variant detection performance in biological samples.

The distinction between the original synthetic design and the qualified evaluation universe is preserved in the archived results.

**Primary results:** [synthetic_snv_performance.tsv](../benchmark/results/synthetic_performance_circular/synthetic_snv_performance.tsv)

## 3. Benchmark B — Synthetic callability

### 3.1. Evaluation objective

Benchmark B evaluates whether reported position-level callability agrees with predefined synthetic reference labels.

Unlike Benchmark A, which assesses nucleotide substitution recovery, Benchmark B examines whether a position satisfies the requirements for an interpretable analytical observation.

### 3.2. Evaluation unit and reference labels

The analytical unit is a read–position combination.

The reference labels distinguish two expected states:

- Expected callable.
- Expected non-callable.

Agreement is evaluated against these predefined states within the established synthetic membership.

### 3.3. Primary and historical evaluation universes

The qualified primary evaluation comprises 701 read–position observations, identified by the archived membership table.

| Expected state | Number of observations |
|---|---:|
| Callable | 640 |
| Non-callable | 61 |
| **Total** | **701** |

The historical evaluation contains 820 observations and is retained as a distinct analytical universe.

Results obtained from these two universes should not be combined or interpreted as estimates based on the same denominator.

### 3.4. Configured-locus membership

The qualified 701-observation universe includes observations associated with an unconfigured synthetic NUMT locus.

| Locus membership | Observations |
|---|---:|
| Configured D-loop and MT-CYB loci | 641 |
| Unconfigured synthetic NUMT locus | 60 |
| **Total** | **701** |

The 641 observations associated with configured mitochondrial loci form the post-selection locus scope used in the ablation assessment.

This distinction separates the predefined callability evaluation universe from the observations retained after applying locus-related analytical selection.

**Primary results:** [synthetic_primary_callability_performance.tsv](../benchmark/results/synthetic_performance_circular/synthetic_primary_callability_performance.tsv)

**Primary membership:** [primary_membership.tsv](../benchmark/results/synthetic_performance_circular/native/primary_membership.tsv)

**Historical results:** [synthetic_callability_performance.tsv](../benchmark/results/synthetic_performance_circular/synthetic_callability_performance.tsv)

## 4. Circular mitochondrial alignment

The human mitochondrial reference is circular, whereas reference sequences and alignment records are represented using linear coordinates.

Consequently, a sequencing read spanning the reference origin may require a different alignment representation to preserve contiguous mitochondrial evidence.

The circular alignment procedure uses a rotated mitochondrial reference representation where required, followed by projection of the resulting coordinates onto the canonical revised Cambridge Reference Sequence (rCRS).

The representation records preserve the relationship between the alignment coordinates and canonical mitochondrial positions.

In the resulting canonical coordinate system, positions 16,569 and 1 remain distinct sites within the fixed analytical domains.

The synthetic benchmarks retain the relevant read sequences, quality values, trimming information, alignment records and projected observations required to inspect the effects of circular alignment on variant recovery and callability.

The archived representations and projection tables should be consulted when examining origin-spanning scenarios or interpreting position-specific exclusions.

## 5. Benchmark C v2 — Independent Identity/NUMT evaluation

### 5.1. Evaluation objective

Benchmark C v2 evaluates read-level Identity/NUMT classifications against independently constructed operational reference assignments.

The benchmark examines whether the mitochondrial and nuclear evidence reported by the native alignment and classification procedures supports the expected analytical classification of synthetic reads.

### 5.2. Synthetic evaluation design

The complete evaluation comprises 51 synthetic reads.

Two forms of reference assignment are distinguished:

| Reference assignment | Number of reads | Interpretation |
|---|---:|---|
| Point reference | 46 | One assigned reference class |
| Partial reference | 5 | A set of admissible reference classes |
| **Total** | **51** | |

The test core consists of 20 point-reference reads distributed across 12 nuclear source blocks.

Reads derived from a common source block may share sequence properties and analytical dependencies. The evaluation therefore distinguishes individual read-level agreement from block-level summaries.

### 5.3. Operational reference criteria

The independent C1-P reference uses mitochondrial and nuclear sequence-support criteria established separately from the native MiSCAN-mt classification.

The minimum requirements for qualifying support are:

| Criterion | Minimum requirement |
|---|---:|
| Read length | 100 bases |
| Paired alignment bases | 100 bases |
| Sequence identity | 0.80 |

These criteria define the independent operational reference used in Benchmark C v2. They are not the native MiSCAN-mt classification or eligibility thresholds.

Three sources of information must remain distinct:

- Synthetic sequence provenance.
- Independently established C1-P sequence support.
- Alignment evidence reported by the native workflow.

Synthetic provenance describes the construction of a read. The operational reference characterizes qualifying sequence support under the independent protocol. Native alignment records describe the evidence detected by the evaluated implementation.

The absence of a qualifying alignment in a particular PAF file is bounded by the detection properties of that execution. It does not establish the biological absence of homologous sequences.

The reference construction procedure and its analytical scope are documented in the [C1-P protocol](../benchmark/reports/identity_numt_v2_g1_lean_final_01/IDENTITY_NUMT_V2_G1_LEAN_PROTOCOL.md).

### 5.4. Point-reference agreement

For reads with a point reference, the predicted classification is compared with the assigned reference class.

Read-level agreement is calculated as the proportion of evaluated point-reference reads with matching classifications.

For the test core, the denominator is 20 reads.

The complete point-reference evaluation uses the corresponding 46-read universe.

### 5.5. Equal-block agreement

The test core also supports a block-based summary that assigns equal weight to each nuclear source block.

For block *b*, let:

- *nᵦ* denote the number of evaluated reads in that block.
- *aᵦ* denote the number of correctly classified reads in that block.

Within-block agreement is:

$$
p_b = \frac{a_b}{n_b}
$$

For the 12 source blocks, equal-block agreement is:

$$
A_{\mathrm{block}} = \frac{1}{12}\sum_{b=1}^{12}p_b
$$

Read-level and equal-block agreement provide complementary descriptions of classification performance.

The block-based summary limits the influence of unequal numbers of reads per source block. The blocks were selected for the evaluation design and do not constitute a random sample of nuclear genomic regions.

### 5.6. Partial-reference compatibility

For the five reads with partial references, the independent evidence supports a set of admissible classes rather than a unique class assignment.

A predicted classification is considered compatible when it belongs to the corresponding admissible set.

Partial-reference compatibility is reported separately from point-reference agreement.

### 5.7. Evaluation rules

The [analysis plan](../benchmark/reports/identity_numt_v2_reference_01/ANALYSIS_PLAN.md) defines the reference assignments, block weighting, treatment of failures and conventions for undefined class-level metrics.

Archived fixture outcomes and resource measurements provide complementary technical evidence.

**Primary results:** [IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx](../benchmark/reports/identity_numt_v2_evaluation_01/IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx)

**Read-level evaluation:** [identity_numt_v2_evaluation.tsv](../benchmark/reports/identity_numt_v2_evaluation_01/identity_numt_v2_evaluation.tsv)

## 6. Decision impact assessment

### 6.1. Evaluation objective

The decision impact assessment (F01) examines how read-level alignment evidence is translated into subject–locus analytical eligibility.

This evaluation complements Benchmark C v2 by examining the downstream consequences of the classification evidence rather than the classification labels alone.

### 6.2. Operational decision reference

The reference decisions are derived from independently established alignment evidence and admissible reference classes using the corresponding native subject–locus decision policy.

The evaluated decisions and their reference assignments therefore share analytical policy and locus definitions.

The resulting comparison measures operational agreement rather than independent confirmation of biological sequence origin.

### 6.3. Detailed and binary decisions

Two levels of decision agreement are considered.

| Decision representation | Evaluation target |
|---|---|
| Detailed decision | Agreement with the corresponding analytical eligibility status |
| Binary membership | Agreement on inclusion in or exclusion from the eligible analytical set |

The complete assessment contains 51 synthetic units.

Binary reference membership is determinate for 49 units and unresolved for two.

Unresolved reference membership is preserved explicitly rather than forced into either binary category.

### 6.4. Eligibility and read contribution

Subject–locus eligibility and individual read contribution are separate analytical decisions.

Eligibility concerns the inclusion of a subject–locus unit in the analytical set. Read contribution concerns whether an individual read provides qualifying mitochondrial evidence for downstream variant calling.

Agreement at the subject–locus decision level does not establish that every read associated with an eligible unit can contribute to variant calling.

**Primary results:** [DECISION_IMPACT_RESULTS.xlsx](../benchmark/reports/final_01_decision_impact/DECISION_IMPACT_RESULTS.xlsx)

**Decision-level results:** [decision_impact.tsv](../benchmark/reports/final_01_decision_impact/decision_impact.tsv)

## 7. NUMT–callability ablation

### 7.1. Evaluation objective

The NUMT–callability ablation (F03) examines the respective effects of nuclear alignment evidence and denominator definition on downstream analytical results.

The design distinguishes two analytical factors:

1. The nuclear evidence policy used during analytical eligibility and individual read contribution.
2. The denominator used to express variant proportions.

### 7.2. Experimental design

The established ablation design combines two nuclear policies with two denominator views.

| Configuration | Nuclear evidence policy | Denominator |
|---|---|---|
| M0 | Nuclear evidence masked at both analytical gates | Nominal |
| M1 | Native mitochondrial–nuclear competition | Nominal |
| M2 | Nuclear evidence masked at both analytical gates | Callable |
| M3 | Native mitochondrial–nuclear competition | Callable |

The two analytical gates correspond to subject–locus eligibility and individual read contribution.

Within a given nuclear evidence arm, changing the denominator does not change the variant caller or the numerator.

Thus, M0 and M2 share the same underlying analytical calls, as do M1 and M3.

This factorial organization distinguishes changes in analytical selection from changes attributable solely to denominator definition.

### 7.3. Evaluation units

The ablation preserves the A/B and C analytical resources as distinct evaluation components.

The configured-locus A/B evaluation includes:

- 580 subject–locus units.
- 660 individual reads.

The C evaluation retains 51 units.

Read-level variant recovery and callability analyses use the predefined A260 and B701 evaluation universes, respectively.

The configured-locus post-selection scope is distinguished from the initial B701 membership.

### 7.4. Nominal and callable denominators

At a predefined mitochondrial SNV key, let:

- *K* denote the number of subjects with the specified definitive variant.
- *N*ₙₒₘ denote the nominal subject count.
- *N*꜀ₐₗₗ denote the number of subjects with a callable observation at that position.

The nominal-denominator proportion is:

$$
p_{\mathrm{nominal}} =
\frac{K}{N_{\mathrm{nom}}}
$$

The callable-denominator proportion is:

$$
p_{\mathrm{callable}} =
\frac{K}{N_{\mathrm{call}}}
$$

The callable denominator includes subjects with an interpretable position-level observation under the corresponding analytical configuration.

Non-callable observations do not contribute definitive reference or variant states at that position.

For a fixed nuclear evidence arm, both denominator views use the same variant numerator.

A proportion is undefined when its corresponding denominator is zero.

### 7.5. Predefined SNV endpoints

Subject–position variant proportions are evaluated at ten predefined SNV keys.

The evaluation records:

- Variant numerators.
- Nominal subject counts.
- Callable subject counts.
- Variant proportions.
- Contrasts between analytical configurations.

Across the ten keys, the recorded denominator totals comprise 2,700 nominal and 1,258 callable subject–position cells.

These totals aggregate observations across sites. They do not represent 2,700 or 1,258 distinct individuals.

The same subjects may contribute observations at multiple SNV keys.

### 7.6. Analytical guard and unavailable outcomes

In the native nuclear evidence arm of the C evaluation, two eligible units lack a qualifying contributing read.

The native caller guard identifies this condition and prevents variant calling for that batch.

The resulting unavailable subject-position endpoints are retained as unavailable outcomes rather than converted into zero variants or reference observations.

Benchmark C does not provide a variant truth set. It therefore does not support variant recovery performance estimates analogous to Benchmark A.

**Evaluation results:** [ABLATION_FINAL_RESULTS.xlsx](../benchmark/reports/final_03_ablation/ABLATION_FINAL_RESULTS.xlsx)

**Site-specific denominators:** [denominateurs_sites.tsv](../benchmark/reports/final_03_ablation/denominateurs_sites.tsv)

**Configuration contrasts:** [contrastes_sites.tsv](../benchmark/reports/final_03_ablation/contrastes_sites.tsv)

**Analytical guard:** [gardes_et_na.tsv](../benchmark/reports/final_03_ablation/gardes_et_na.tsv)

## 8. External chromatographic screening evaluations

The external evaluations examine the Frozen v3 chromatographic screening methodology using previously published sequencing resources.

The screening configuration distinguishes a candidate tier and a more restrictive high-confidence tier.

High-confidence events constitute a subset of candidate events. Both tiers describe chromatographic evidence rather than independently confirmed molecular heteroplasmy.

### 8.1. PHFinder evaluation

The PHFinder evaluation examines the recovery of published chromatographic events using an established, locked sample-level evaluation subset.

The reference events originate from the published PHFinder dataset.

Recovery is assessed among published events that satisfy the applicable evaluability criteria.

Candidate and high-confidence recovery are reported separately.

The published event list does not provide exhaustive reference labels for all other trace positions. Additional non-listed signals therefore cannot automatically be classified as false-positive events.

The interpretation of event recovery is conditional on the published reference endpoint and the established evaluation scope.

**Primary results:** [locked_phfinder_external_validation_summary.tsv](../benchmark/reports/locked_phfinder_external_validation_summary.tsv)

### 8.2. Castillo evaluation

The Castillo evaluation uses externally generated mitochondrial editing data and predefined target sites.

The primary evaluation unit is an editor-treated experimental condition.

A condition is considered recovered when at least one prespecified target site satisfies the established condition-level recovery criteria.

The primary evaluation is restricted to conditions with complete evaluability under the corresponding protocol.

| Evaluation population | Treated conditions |
|---|---:|
| Complete-evaluable conditions | 29 |
| Technically non-evaluable conditions | 3 |
| **All treated conditions** | **32** |

The robustness analysis uses all 32 treated conditions and retains technically non-evaluable conditions in its denominator.

Condition-level recovery is distinct from the number of chromatographic candidate or high-confidence events observed at individual trace positions.

The published EditR information and recorded NGS metadata provide complementary experimental context. Their analytical scopes differ from the condition-level chromatographic recovery endpoint.

**Primary results:** [castillo_b4c_primary_endpoint.tsv](../benchmark/results/castillo/castillo_b4c_primary_endpoint.tsv)

**Screening tiers:** [castillo_b4c_high_confidence_summary.tsv](../benchmark/results/castillo/castillo_b4c_high_confidence_summary.tsv)

## 9. Chromatographic comparison with Tracy

### 9.1. Comparison objective

Tracy v0.9.1 provides a complementary chromatographic comparator for the external screening evaluations.

The comparison focuses on compatible chromatographic observables rather than equivalence between the complete analytical workflows.

### 9.2. Comparison scope

The evaluation protocol specifies:

- The representation of Tracy PASS SNV observations.
- The analytical units eligible for comparison.
- Attempted observations and technical failures.
- Native evaluability criteria.
- Common-evaluable comparison strata.

Native-evaluable summaries describe the results obtained within each method's corresponding evaluability requirements.

Common-evaluable summaries restrict the comparison to observations satisfying the applicable requirements for both methods.

These denominators must remain distinct.

### 9.3. Interpretation of additional signals

Signals absent from a published reference event list are reported as additional non-listed observations.

Without exhaustive negative reference labels or independent molecular evidence, such observations cannot be assigned a definitive false-positive status.

The comparison addresses observable-compatible chromatographic recovery and screening behaviour. It does not assess equivalence between NUMT handling, analytical eligibility or variant calling across the complete software workflows.

**Common-evaluable results:** [common_evaluable_summary.tsv](../benchmark/comparative/results/common_evaluable_summary.tsv)

**PHFinder comparison:** [phfinder_locked_test_summary.tsv](../benchmark/comparative/results/phfinder_locked_test_summary.tsv)

## 10. Interpretation of evaluation results

Scientific interpretation should remain consistent with the experimental designs and analytical endpoints defined for each evaluation.

In particular:

- Qualified synthetic variant recovery and callability agreement are conditional on their predefined evaluation universes.
- Identity/NUMT agreement uses an operational sequence-support reference rather than independent confirmation of molecular origin.
- Subject–locus decision agreement and individual read contribution address distinct analytical requirements.
- Variant proportions depend on the corresponding position-specific denominator.
- Chromatographic screening recovery does not establish molecular heteroplasmy or clinical performance.
- Results from different evaluation units or evaluability strata should not be combined without an explicitly defined analytical basis.

The [scientific result index](../MANUSCRIPT_RESULTS.tsv) identifies the numerator, denominator, analytical unit, source table and principal limitation associated with each indexed finding.

For instructions on recalculating the supported evaluations, see the [reproduction guide](reproduce.md).