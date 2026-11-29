# Analysis units and protocols

## Synthetic SNV and callability benchmarks

A uses 260 qualified synthetic read–position–REF/ALT substitutions. Forty of 300 originally marked positives were excluded by the frozen input-quality rule. The qualified A table retains separate D-loop and MT-CYB strata, with 140 and 120 positives. Historical negative-space and out-of-scope diagnostics remain separate from the primary count. B uses the frozen 701 read–position rows in `native/primary_membership.tsv`, comprising 640 expected callable and 61 expected non-callable observations. The historical B table covers 820 observations. The 641 observations at the two configured loci form the post-selection scope in the ablation. Sixty qualified B rows are at the unconfigured synthetic NUMT locus.

The circular mitochondrial route realigns in a rotated representation where required and maps PAF coordinates back to canonical rCRS. Positions at 16569 and 1 are separate sites in the fixed domains. The representation JSON records the transformation. Retain the locked read qualities, trimming tables, alignment and position tables when inspecting the callability exclusions.

## Identity/NUMT and decision impact

C v2 contains 51 synthetic reads, 46 point references and five partial references. The test core comprises 20 point references in 12 non-random nuclear blocks. Read agreement and the equal-block mean use different denominators. The [locked analysis plan](../benchmark/reports/identity_numt_v2_reference_01/ANALYSIS_PLAN.md) controls the weighting, failure accounting and undefined class metrics. Compare each partial reference only with its full admissible set.

The independent C1-P reference qualifies support using length and paired bases of at least 100 and identity of at least 0.80. Native PAF observations, C1-P similarity support and the synthetic provenance labels serve distinct purposes. An absence from a PAF is bounded by what that execution detected. The [C1-P protocol](../benchmark/reports/identity_numt_v2_g1_lean_final_01/IDENTITY_NUMT_V2_G1_LEAN_PROTOCOL.md), path evidence and search evidence identify the limits of the operational reference.

The decision comparison derives its reference by applying the native subject–locus policy to archived independent evidence and admissible classes. Decision status and individual read contribution are distinct. There are 49 determinate binary decisions and two cases of unresolved membership. The comparison is operational, with shared policy and locus definitions.

## NUMT and callability ablation

The validated design specifies two nuclear policies and two denominator views. M0 and M2 mask nuclear evidence at both gates. M1 and M3 use native competition. M0 and M1 use the nominal denominator, and M2 and M3 use the callable denominator. Within one nuclear arm the views share the same caller and numerator. The tables preserve 580 A/B subject–locus units, 660 A/B reads and 51 C units separately. Read-level results use A260 and B701. Subject–position proportions use ten predefined SNV keys. The 2,700 nominal and 1,258 callable cells are sums across the same sites and subjects. The native C arm has two eligible units without a contributing read. The guard and unavailable site outputs are retained, and C lacks a variant truth set.

## External validation and Tracy

PHFinder uses a locked sample-level split on published trace events. Recovery is conditional on evaluability as recorded. The published table provides no comprehensive negative truth. Castillo uses prespecified sites and an editor-treated condition-level endpoint. A condition qualifies as recovered when at least one prespecified site meets the frozen criteria. Its robustness analysis uses all 32 treated conditions, including technical non-evaluability. The primary tabulation uses the 29 evaluable conditions. The published EditR context and recorded NGS metadata have different analytical scopes.

Tracy v0.9.1 is compared on observable-compatible chromatographic endpoints only. The locked protocol defines its PASS SNV representation, common-evaluable units, attempts and failures. Additional non-listed signals are reported as such. Candidate and high-confidence describe chromatographic tiers. Molecular confirmation and clinical performance are outside these evaluations.
