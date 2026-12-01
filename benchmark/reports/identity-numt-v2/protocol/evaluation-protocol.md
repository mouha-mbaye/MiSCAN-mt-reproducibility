# Evaluation protocol for mitochondrial sequence identity and NUMT screening

## Objective and scope

This protocol defines a synthetic, post-base-calling evaluation of mitochondrial sequence identity and nuclear mitochondrial DNA segments (NUMTs). It distinguishes three complementary aspects of performance:

- **Construction provenance (A):** documented sequence origin (`mitochondrial_origin`, `nuclear_origin` or `chimeric_origin`), introduced events and the sequence information retained after trimming. Identical observable sequences may have different origins; identity classes are therefore not interpreted as predictions of biological provenance, and provenance accuracy is not estimated.
- **Operational reference (B-reference):** agreement with a convention-based reference established independently of the final pipeline predictions.
- **Software conformance (B-contract):** separate assessment of implementation behavior, robustness, upstream metric generation and downstream aggregation.

The reference conventions and classification margins are not biologically validated thresholds. The independence of the reference concerns the evidence used to construct it and its finalization before inspection of test predictions. This benchmark does not validate Sanger chromatogram processing, heteroplasmy detection or clinical NUMT detection.

The earlier benchmark (v1) comprised 800 reads, with 420 agreements (accuracy 0.525) and an undefined macro-F1. These historical results are retained without recalculation for diagnostic and regression purposes only.

The read is the observational unit. Dependency blocks are the primary units for partitioning, weighting and, where appropriate, resampling. Edits, orientations, quality profiles and copies remain linked to their sources. Synthetic subjects reuse reads and do not create an independent biological denominator. Analyses of subjects spanning multiple blocks must account for their shared dependencies; otherwise, they are restricted to descriptive summaries or deterministic tests of aggregation without independence-based confidence intervals.

## Operational reference

### Alignment metrics and sequence support

Let L denote the retained sequence length after trimming. For a reconstructed alignment path, M counts identical resolved ACGT pairs, X counts different resolved ACGT pairs, A counts pairs containing at least one ambiguous base, and K_i and K_d count inserted and deleted bases, respectively.

| Metric | Definition |
| --- | --- |
| Resolved aligned pairs | `P = M + X` |
| Alignment length | `T = P + A + K_i + K_d` |
| Identity | `I = M/T` |
| Aligned query bases | `B = P + A + K_i` |
| Query coverage | `C = B/L` |

Clipped bases remain in L but are excluded from B and T. Ratios with zero denominators are undefined. Incompatible high-scoring segment pairs must not be combined, and aligned bases must not be counted twice. Any discontinuity in target coordinates must be reconstructed as an alignment event or a structural feature.

The primary support convention (C1-P) requires **L ≥ 100, P ≥ 100 and I ≥ 0.80**, without a minimum coverage threshold. This establishes operational sequence similarity, not ancestry or provenance. The secondary convention (C0) requires L ≥ 100, B ≥ 100, C ≥ 0.50 and I ≥ 0.80. C1-M is not part of the primary protocol; any additional sensitivity analysis must address a defined scientific question before test evaluation.

### Evidence of presence and absence

A native alignment hit, documented homology, qualified support under C1-P and completion of a reference search are distinct forms of evidence.

| Evidence status | Interpretation |
| --- | --- |
| `QUALIFIED_SUPPORT` | Independent verification of the C1-P requirements. |
| `NEGATIVE_METHOD_BOUNDED` | No qualifying support identified by completed, characterized independent searches. |
| `NEGATIVE_CERTIFIED_IN_DOMAIN` | Absence established by an exhaustive proof within an explicitly defined domain. |
| `UNKNOWN_SEARCH` | Search missing, unsuccessful, truncated or insufficiently characterized. |

A method-bounded negative requires documented references, contigs and checksums; search methods, versions and parameters; relevant masking and search limits; evidence of completion; and targeted sensitivity controls. These controls must address partial and divergent alignments, repetitive sequences and low-scoring qualifying paths. Exhaustive certification is not required for a method-bounded negative.

An empty PAF file or completion of two heuristic searches does not establish universal absence. Classes indicating support in only one reference or no support in either reference are conditional on the references and methods evaluated. Evidence restricted to C1-M cannot establish a C1-P negative.

### Independent alignment score and path selection

The reference uses the following independent score:

`S32 = 2M − 8X − A − Σ_g min(12 + 2k_g, 32 + k_g)`

Here, k_g ≥ 1 is the length of each maximal insertion or deletion run. Ambiguous pairs, including N=N, receive a penalty of 1 and no match credit. The score does not use Phred weights, homopolymer discounts or terminal bonuses. Clips are unpenalized; represented gaps are penalized. A gap spanning the circular junction must be reconstructed before scoring, and distinct gap runs must remain separate.

S32 is not the native alignment score (AS). The documented discrepancy between the minimap2 2.31 manual and code (32/24) does not establish the effective gap cost of the binary used in the Kaggle execution.

Paths are first qualified under the support convention and then ranked by score within comparable alignment settings. Retain the best qualified paths, ties and alternatives relevant to the metrics or structural interpretation. Document local or semi-global alignment modes and end constraints; evaluate non-equivalent settings separately. A higher-scoring unqualified path does not invalidate a lower-scoring qualified path. A unique reference label requires invariance across admissible paths and metrics; otherwise, the reference remains partial or non-adjudicable. Missing scores must not be replaced by artificial values to force a decision.

The following analytical controls illustrate why score alone cannot establish absence of support:

| L | Alignment composition | P | I | S32 |
| ---: | --- | ---: | ---: | ---: |
| 100 | 80M + 20X | 100 | 0.80 | 0 |
| 150 | 90M + 20X | 110 | 9/11 | 20 |
| 100 | 81M + 19X + 1D | 100 | 81/101 | −4 |

All three satisfy C1-P. Additional boundary controls are described under quality assurance.

### Structural complexity

After applying the minimum-length criterion, a complex alignment requires at least two segments with I ≥ 0.80. Each segment must contribute at least 50 exclusive resolved ACGT-paired query positions, including matches and mismatches. If R_i denotes the resolved paired query positions of segment i, its exclusive contribution is `U_i = |R_i \ (union of R_j for the other retained segments)|`. In the core structural convention, U_i ≥ 50 and overlap between query intervals is ≤ 10 bp. The exclusive-position requirement is distinct from the P ≥ 100 support criterion.

Complexity also requires topological necessity after normalization: no admissible simple explanation may cover the same complementary anchors. A long collinear gap, overlapping homologous alignments or multiple primary alignments alone do not establish complexity. A constructed chimera belongs to the provenance assessment and is not automatically assigned the operational class `complex_alignment`.

A split alignment across the mitochondrial circular junction may be merged only when reference, strand, query order, unwrapped target progression and sequence consumption are compatible, without double counting or an undeclared additional traversal. Parental tags provide supporting evidence but do not determine the label. If both simple and complex explanations remain admissible, no unique structural label is assigned. Cases outside the 50/10 core convention are neither discarded nor automatically considered simple.

The native upstream rule based on multiple primary alignments, the circular exception, tags and scores is evaluated separately as software conformance.

## Classification and adjudication

For every admissible explanation, apply the criteria in the following order: retained length, structure, presence of support and comparison of mitochondrial and nuclear support. The final class must be invariant across admissible explanations. An unresolved structural interpretation cannot be bypassed to assign a presence-only class.

| Operational class | Reference criterion |
| --- | --- |
| `too_short_to_interpret` | L < 100, including L = 0; alignment searches are not required. |
| `complex_alignment` | L ≥ 100 and established topological necessity. |
| `unmapped_both` | Supported simple structure and admissible negative evidence for both references. |
| `mt_only_detected` | Mitochondrial C1-P support, supported simple structure and admissible nuclear negative evidence. |
| `nuclear_only_detected` | Nuclear C1-P support, supported simple structure and admissible mitochondrial negative evidence. |
| `competitive_mt_nuclear` | Qualified simple support in both references, satisfying all proximity criteria. |
| `mitochondrial_preferred` | Qualified simple support in both references, outside proximity, with exclusive mitochondrial preference. |
| `nuclear_preferred` | Qualified simple support in both references, outside proximity, with exclusive nuclear preference. |
| `uncertain` | Qualified simple support in both references and sufficient evidence for a stable outcome, but neither proximity nor exclusive preference. |

For paired support, let Δ denote the mitochondrial metric minus its nuclear counterpart. Proximity requires all four conditions:

`|ΔI| ≤ 0.01 AND |ΔC| ≤ 0.10 AND |ΔB| ≤ 50 AND |ΔS32| ≤ 50`.

Mitochondrial preference requires at least one of the following:

- ΔI ≥ 0.02 and ΔC ≥ −0.10;
- ΔC ≥ 0.20 and ΔI ≥ −0.01;
- ΔB ≥ 100 and ΔI ≥ −0.01;
- ΔS32 ≥ 100 and ΔI ≥ −0.01.

Nuclear preference uses the same conditions with the signs of all differences reversed. Boundaries are inclusive. Outside proximity, simultaneous preferences or absence of either preference yield `uncertain`, provided the evidence is sufficient and the outcome invariant. These conventional margins are not tuned on the test set.

Reference adjudication is recorded separately from the nine classes:

| Status | Meaning |
| --- | --- |
| `ADJUDICATED` | A unique, supported and invariant class. |
| `PARTIALLY_ADJUDICABLE` | A useful finite set of admissible classes. |
| `NON_ADJUDICABLE` | Insufficient evidence for a reference decision. |
| `INVALID_INPUT` | Deterministic construction or input defect. |

Unknown search outcomes, scores or structural explanations must not be converted into the class `uncertain`. Partial references are excluded from primary point-label agreement and assessed separately for compatibility.

## Dataset construction and separation of development and test sets

Construction uses versioned public sequences, source coordinates, orientations, parental relationships, introduced events and checksums. Dependency links include shared parents or NUMT families, overlapping source windows within the same context, edits, quality-profile copies, exact sequence aliases and reverse complements, chimera parents and verified G90 relationships. Sharing a reference assembly alone does not link all loci.

G90 identifies a coherent path on either strand with I ≥ 0.90, resolved pairing of at least 80% of the shorter sequence and at least 80 resolved pairs. For shorter sequences below 80 bp, complete resolved pairing is required. Documented relatedness takes precedence even below these thresholds.

L95 identifies local similarity with at least 50 resolved pairs and I ≥ 0.95, requiring resolution before partitioning. Supported dependency establishes a link; a short motif in demonstrably distinct contexts may remain unlinked with justification. Unresolved cases are grouped conservatively. Objective cases can be resolved automatically. An ambiguous exception affecting generalizability requires scientific justification or conservative grouping; masking cannot substitute for this assessment.

Connected components remain indivisible. Exposure to the earlier benchmark propagates transitively through these components and restricts affected material to development or regression analyses. Parent links for chimeras and sequence collisions after transformation must be checked. Identical informative retained sequences (L ≥ 100) belong to the same component; shared empty or uninformative retained sequences alone do not link otherwise unrelated parents. Raw sequence and source links remain applicable at all lengths. Renaming MT-CYB or D-loop sequences does not create independent material.

Partitioning uses stable identifiers and ordering, with a rule or seed declared before test evaluation and without pipeline predictions. Dependency thresholds must not be adjusted to achieve a desired number of components.

The initial planning target was 30 blocks (10 development and 20 test), 96 templates, 288 distinct canonical variants and 1,728 reads (576 development and 1,152 test). The nominal design included three variants, three quality profiles and two copies. These targets express the intended scale, not established feasibility, statistical power or mandatory quotas. The final scope may be reduced or evaluation deferred if independent source material is insufficient. Regional or difficulty quotas, 24 synthetic subjects and representation of all 60 candidate scenario types are not required.

Controlled quality profiles, verified events and relevant examples of length, orientation, region, indels, partial support and structure define the intended diversity. Actual instances and factors must be fixed before the reference is finalized; scenarios must not be selected on the basis of predicted classes or expected pipeline success. Keep the biological-context core, targeted challenges and software fixtures separate. Additional stochastic modeling requires a distinct scientific rationale.

## Quality assurance and reference independence

Objectively resolvable cases are reconstructed and adjudicated automatically, with a verifier independent of the sequence generator for essential invariants. The reference must be established and finalized before test predictions are inspected. A single investigator may coordinate construction, reference assessment and evaluation, provided these operations remain effectively and temporally separated. Any overlap in responsibilities should be disclosed; procedural independence does not imply independent human adjudicators.

Scientific review is reserved for material ambiguities whose resolution could affect validity or interpretation. A justified assessment supported by evidence may suffice; additional opinions are appropriate where needed. Persistent uncertainty is retained as partial or non-adjudicable rather than resolved by forced consensus.

The following checks define the minimum evidence required for evaluation.

| Area | Reproducible verification | Response to failure |
| --- | --- | --- |
| Construction | Independently reconstruct all sequences from sources and edits; verify orientation, quality-vector length, finite non-negative quality values, retained intervals and sequences, and identifiers. | Correct and recheck affected invariants before reference finalization; suspend evaluation for a major defect discovered afterward, without silent exclusion. |
| Partition | Verify dependency graph evidence, L95 resolution, raw/reverse-complement/retained collisions, propagation of prior exposure and reproducible component allocation. | Group conservatively, reduce scope or defer; do not split dependencies to meet the target size. |
| Reference search | Record references, versions and parameters; characterize independent searches for C1-P using targeted controls, query-level completion and relevant search limits. | Record `UNKNOWN_SEARCH`; withhold absence-dependent labels and restrict or defer evaluation if evidence is insufficient. |
| Classification | Verify P and L at 99/100/101, identity around 0.80, zero/negative S32, gaps, clips, ambiguities, ±50/±100 boundaries, exclusive anchors, circular junctions and decisive alternatives. | Correct the verifier or reference before finalization, or retain a non-unique reference; do not tune on test predictions. |
| Input and software conformance | Check identifiers, L, flags, I/C within [0,1], B within [0,L], coordinates, sequence consumption, required fields and missing critical inputs; distinguish missing native AS from unknown S32. | Record identifiable errors or abstentions; report native behavior separately without biological inference or implicit production-code changes. |
| Reference finalization | Preserve a versioned manifest with labels, statuses, parameters, essential evidence and checksums before inspecting test predictions; document the order of operations. | Treat contamination or prediction-informed revision as exploratory, or conduct a new independent evaluation. |
| Evaluation execution | Verify code, version, parameters, reference/index identity and completion; retain commands, return codes, errors and relevant outputs. | Defer incompatible runs, count failures against the manifest and suspend evaluation if overall integrity cannot be established. |
| Results | Reconcile enrolled reads, unique and partial references, non-adjudicable cases, failures, classes and blocks; report agreement alongside coverage and missing-value rules. | Correct calculations or reporting without altering the reference; reduce the claimed precision rather than the denominator. |

Optional checks are appropriate when they add meaningful information:

- Targeted scientific review of a consequential ambiguity, with evidence and a reasoned conclusion obtained without test predictions.
- Block bootstrap when sufficiently many independent contexts are available, retaining the seed, number of draws, support and fraction of defined metrics. Otherwise, report block-level values and descriptive limitations.
- Prespecified sensitivity or secondary analyses addressing a specific contrast, subject-level question or alternative convention. Do not pool them into the primary core or substitute the best-performing convention.
- Targeted resource feasibility checks outside the test set when memory or compatibility is uncertain, reusing existing environment evidence when applicable. Defer execution or use a compatible machine rather than opportunistically reducing reference coverage.

The retained evidence comprises code and versions, parameters and references, source sequences and edits, quality profiles, relevant verification and search records, reference labels and statuses, and the finalized manifest with its checksum. Existing evidence may be reused rather than duplicated.

## Statistical analysis and reporting

Let N be the number of reads in the finalized test manifest, including zero-length reads and execution failures; N_adju the number with unique reference labels; and J the number of agreements. Report **J/N_adju and N_adju/N together**, alongside partial and non-adjudicable references, missing outputs and their reasons. An error or invalid output for a uniquely labeled read counts as disagreement (`execution_failure`). The number of non-empty queries submitted to alignment tools does not replace N.

The primary block-weighted agreement is the arithmetic mean of `a_g = J_g/N_adju,g` across G+ blocks containing at least one uniquely adjudicated read. Block-weighted reference coverage is the mean of `q_g = N_adju,g/N_g` across all blocks, including those without unique labels (G0). Report the corresponding read-level ratios as well.

The block-weighted confusion matrix is defined as `W_ab = mean over G+ of (n_gab/N_adju,g)`, including an execution-failure column. Display all nine classes, raw reference and prediction counts, and the number of contributing blocks. Classes absent from the reference are not evaluated but remain visible.

The F1 missing-value policy is as follows:

| Reference support | Prediction support | Metric treatment |
| --- | --- | --- |
| Zero | Any | Recall and F1 undefined (NA). |
| Positive | Zero | Precision and F1 undefined; recall = 0. |
| Positive | Positive, no true positives | F1 = 0. |

Macro-F1 is undefined if any class with positive reference support has undefined F1. An average restricted to defined class-specific F1 values must not be called macro-F1. Partial references are assessed through secondary set compatibility rather than primary point-label agreement.

Reference coverage of 85% and five blocks per class are indicative planning targets, not exclusion criteria. Lower coverage or support calls for transparent reporting and a more limited descriptive interpretation, not removal of difficult cases. No precision is guaranteed by these targets.

Bootstrap and secondary stratified analyses are appropriate only when the available independent blocks support meaningful inference. If resampling is used, specify the method, seed, number of draws and handling of undefined metrics before test analysis. No fixed requirement of 2,000 draws applies. Confidence intervals must not be based on correlated copies treated as independent observations, and the analysis strategy must not be selected according to observed test agreement.

## Implementation and interpretation of the evaluation

This protocol establishes methodological conventions prior to dataset construction and evaluation. It does not itself document completed construction, reference search or execution. The exact search methods and alignment domains, available sources and blocks, instantiated quality profiles and computational resources are established in the corresponding construction, reference and evaluation records.

Before test execution, verify source material, sequences, quality profiles, dependency allocation and realized sample sizes; characterize independent C1-P searches; perform the applicable construction, partition, search, classification and input checks; and finalize reference labels, statuses and an analysis plan suited to the available blocks. Missing essential evidence is addressed through conservative grouping, unknown-search status or non-adjudicability, with deferral if an independent evaluation cannot be supported.

Execution requires verification of reference finalization, environment and input integrity, and scoring on non-test controls. A reproducible runner may reuse a verified index on a compatible machine, including a Kaggle CPU environment. Errors or abstentions must be identifiable without interpreting missing information as absent support; the protocol does not prescribe a new production error format.

Leakage, a prediction-dependent reference, major construction or reference defects, or failure to establish integrity or reference finalization invalidate the claim of independent test evaluation or require its suspension. Preserve the evidence and enrolled denominators. Low agreement with a valid operational reference is a scientific result, not a justification for retrospective relabeling.
