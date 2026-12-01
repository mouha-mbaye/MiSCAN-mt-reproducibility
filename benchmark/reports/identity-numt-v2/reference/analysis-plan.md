# Prespecified analysis plan for mitochondrial sequence identity and NUMT screening

## Primary evaluation population

The primary analysis assesses agreement with the operational reference in the prospective test core, comprising 20 reads from 12 nuclear dependency blocks. The evaluation is conditional on the fixed rCRS and GRCh38.p14 references and the MT-CYB and D-loop regions. Blocks were selected according to source characteristics and do not constitute a random sample of human NUMTs or mitochondrial families.

## Agreement and reference coverage

For each block \(g\), let \(N_g\) denote the number of enrolled reads, including those without a unique reference class; \(A_g\), the number with a prespecified unique reference class; and \(J_g\), the number of agreements between these classes and the pipeline predictions. The primary agreement measure and reference coverage are calculated as follows:

$$
\mathrm{Agreement}=\frac{1}{|G_+|}\sum_{g\in G_+}\frac{J_g}{A_g},
\qquad G_+=\{g:A_g>0\}.
$$

$$
\mathrm{Coverage}=\frac{1}{|G|}\sum_{g\in G}\frac{A_g}{N_g},
$$

where \(G\) is the set of all enrolled blocks. Agreement is undefined if no block contains a uniquely adjudicated read. Each contributing block receives equal weight, irrespective of its number of reads. Agreement is reported alongside reference coverage, raw counts, blocks without unique reference classes and execution failures.

An invalid or missing pipeline prediction for a read with a unique reference class counts as a disagreement. For partially adjudicable reads, compatibility with the set of admissible classes may be examined separately, without contributing to primary agreement.

## Class-level analysis

All nine classes are retained in the results tables, including those absent from the reference or predictions. Class support is reported in reads and dependency blocks, and execution failures occupy a separate prediction column. The primary confusion matrix gives equal weight to each contributing block through its uniquely adjudicated reads, as specified in the [evaluation protocol](../protocol/evaluation-protocol.md).

The study uses the following prespecified convention for undefined class-level metrics, which differs from some standard F1-score implementations:

| Condition | Reporting rule |
| --- | --- |
| No reference observations for a class | Recall and F1 are undefined (`NA`). |
| No predictions for a class | Precision and F1 are undefined; recall is zero if reference support is positive. |
| Both reference and prediction support are positive, but there are no true positives | F1 is zero. |
| Any class with positive reference support has an undefined F1 | Macro-F1 is undefined. |

Reference coverage of 85% and support from five blocks per class are indicative reporting targets, not exclusion criteria.

## Secondary analyses and uncertainty

Development reads, fixed mitochondrial controls and targeted challenges are reported separately. Contrasts involving orientation, flanking sequence, introduced edits and quality profiles retain their paired structure. Challenges derived from test contexts do not introduce additional independent blocks. The ten abstract software fixtures are evaluated separately from the sequence benchmark as software conformance cases.

Descriptive results by dependency block and mechanism take priority. No uncertainty interval is prespecified by default for the 12 selected blocks. Any additional interval must have a scientifically defensible domain and interpretation, with the method selected independently of the test predictions.

## Reference integrity

Pipeline predictions must not alter the reference classes, admissible class sets or dataset allocation. Any loss of reference or partition integrity after predictions are examined invalidates the affected version as an independent evaluation. The [reference freeze manifest](freeze_manifest.json) records the supporting evidence and the original analysis plan established before the predictions were examined.
