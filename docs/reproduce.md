# Reproduction guide

This guide explains how to verify the companion distribution, recalculate the supported methodological evaluations, and locate the resources associated with their original execution.

For evaluation designs, reference criteria and analytical denominators, see the [scientific evaluation protocols](protocols.md).

## 1. Choose a reproduction pathway

The companion supports different forms of scientific reproduction depending on the evaluation and the available resources.

| Research objective | Recommended pathway |
|---|---|
| Examine a reported scientific result | Consult the archived result tables. |
| Repeat the calculation of selected evaluation results | Use the distributed recalculation interfaces. |
| Investigate the original generation of analytical inputs | Consult the historical execution procedures and associated provenance records. |

The [analysis index](../ANALYSES.tsv) identifies the available reproduction level for each evaluation.

The [scientific result index](../MANUSCRIPT_RESULTS.tsv) provides direct references to individual results and their corresponding analytical units, denominators and source tables.

The following instructions focus primarily on recalculation from the distributed resources.

## 2. Verify package integrity

### 2.1. Obtain the companion

Download the companion from its versioned GitHub release or corresponding Zenodo archive.

Extract the archive into a dedicated directory and open a terminal at the package root.

Preserve a copy of the original distribution so that its archived results remain available for comparison.

### 2.2. Verify the distributed files

The companion includes a file-level manifest and an accompanying integrity verification script.

Run:

```bash
python3 -B scripts/verify_package.py
```

The script checks the files listed in `MANIFEST.tsv` against their recorded sizes and SHA-256 digests.

It also checks for invalid manifest paths, duplicate entries, unexpected symbolic links and missing package control files.

The verification script uses the Python standard library and does not require the scientific analysis libraries.

Alternatively, on a compatible Unix environment, run:

```bash
sha256sum -c CHECKSUMS.sha256
```

The checksum list also covers the package manifest.

Resolve any missing-file or checksum discrepancy before using the affected resources for scientific reproduction.

### 2.3. Understand the provenance records

The [file-level manifest](../MANIFEST.tsv) describes the distributed resources and their relationship to the original analytical evidence.

Where applicable, it records:

- Original resource identities and source digests.
- File-level distribution information.
- Packaging-related adaptations.
- References to members of historical archives.
- Resource-specific attribution and distribution conditions.

Some original execution archives are represented by their recorded digests and selected distributed members rather than by complete archive copies.

These records distinguish the integrity of the current distribution from the identity of the historical resources used to generate the scientific results.

## 3. Prepare the recalculation environment

### 3.1. Python environment

The recalculation interfaces require Python 3.11 or newer, together with the following scientific libraries:

| Library | Role |
|---|---|
| openpyxl | Reading and generating analytical workbooks |
| PyYAML | Reading structured analytical configurations |
| NumPy | Numerical operations |
| Matplotlib | Generation of analytical plots |

Use a dedicated Python environment to keep the companion dependencies separate from unrelated research software.

The exact versions used during recalculation verification are documented in Section 6.

### 3.2. R environment

The decision impact and NUMT–callability ablation interfaces also require:

- R 4.5.1.
- dplyr 1.1.4.

Preserve these versions when reproducing the corresponding analytical procedures.

If the required R environment is not the default environment accessible from the terminal, set the `RSCRIPT` environment variable to the appropriate executable.

For example:

```bash
export RSCRIPT="/absolute/path/to/Rscript"
```

Replace the illustrative path with the actual executable location.

Further environment information is available in the [environment guide](../environments/README.md).

### 3.3. Reference and alignment requirements

The distributed recalculation interfaces operate on archived analytical resources.

They do not require:

- Acquisition of the complete human nuclear reference assembly.
- Construction of a new GRCh38 index.
- Generation of new mitochondrial or nuclear alignments.
- Acquisition of external chromatograms.

The original MiSCAN-mt Apptainer image is not required for these recalculations.

These requirements differ from those of complete historical execution or analysis of new sequencing data.

## 4. Recalculate the supported evaluations

### 4.1. Prepare output destinations

Run the following commands from the companion package root.

Create a fresh parent directory for the recalculation results:

```bash
scratch=$(mktemp -d)
```

The recalculation launcher requires each output destination to:

- Be outside the companion package.
- Be a previously nonexistent directory.
- Have an existing parent directory.
- Not be a symbolic link.

These requirements prevent recalculated results from overwriting the archived scientific evidence.

### 4.2. Benchmarks A and B

Run:

```bash
python3 -B scripts/recalculate.py ab \
  --output "$scratch/ab"
```

This interface recalculates SNV recovery and callability results from the archived synthetic sequence projections.

It uses the original aggregation implementation and the predefined qualified callability membership.

The interface retains the distinction between the historical callability evaluation and the qualified primary evaluation.

The output directory contains:

```text
ab/
├── snv-and-historical-callability/
└── qualified-callability/
```

The first directory contains results calculated using the historical evaluation membership.

The second contains results calculated using the qualified membership associated with the primary callability analysis.

Consult the corresponding Benchmark A and B sections of the [scientific evaluation protocols](protocols.md) when interpreting these outputs.

### 4.3. Sequence-support benchmark

Run:

```bash
python3 -B scripts/recalculate.py c \
  --output "$scratch/identity"
```

This interface recalculates the Identity/NUMT evaluation from archived reference assignments and native predictions.

It reproduces the supported read-level and block-level analytical summaries using the distributed evaluation implementation.

The original fixture outcomes and resource measurements are retained as archived evidence. The interface does not rerun the corresponding fixture executions or independently regenerate the operational reference.

The primary archived evaluation is available in:

[IDENTITY_NUMT_V2_EVALUATION_RESULTS.xlsx](../benchmark/reports/identity-numt-v2/evaluation/evaluation_results.xlsx).

### 4.4. Decision impact assessment

Run:

```bash
python3 -B scripts/recalculate.py decision-impact \
  --output "$scratch/decision"
```

This interface recalculates the downstream eligibility assessment using the archived sequence-support evidence and the corresponding analytical policy.

The comparison preserves detailed eligibility statuses, binary analytical membership and unresolved reference assignments.

It does not generate new alignments.

The primary archived results are available in:

[DECISION_IMPACT_RESULTS.xlsx](../benchmark/reports/analytical-eligibility/analytical_eligibility_results.xlsx).

### 4.5. NUMT–callability ablation

Run:

```bash
python3 -B scripts/recalculate.py ablation \
  --output "$scratch/ablation"
```

This interface recalculates the nuclear-evidence and denominator ablation using the established evaluation design, archived alignment records and projected sequence observations.

It reuses the original analytical R expressions and includes the documented limited CIGAR projection check.

The recalculation covers the supported comparisons of:

- Subject–locus analytical eligibility.
- Individual read contribution.
- Qualified synthetic SNV recovery.
- Qualified position-level callability.
- Position-specific variant proportions and denominator contrasts.

The native caller guard is also evaluated. Its resulting unavailable endpoints remain part of the documented analytical outcome.

The primary archived results are available in:

[ABLATION_FINAL_RESULTS.xlsx](../benchmark/reports/ablation-study/results/ablation_results.xlsx).

### 4.6. Run all supported recalculations

The four interfaces can be executed sequentially using the same fresh parent directory:

```bash
scratch=$(mktemp -d)

python3 -B scripts/recalculate.py ab \
  --output "$scratch/ab"

python3 -B scripts/recalculate.py c \
  --output "$scratch/identity"

python3 -B scripts/recalculate.py decision-impact \
  --output "$scratch/decision"

python3 -B scripts/recalculate.py ablation \
  --output "$scratch/ablation"
```

Each interface operates on the distributed analytical resources and writes to its own output destination.

Check the exit status and execution messages of each command before proceeding to result interpretation.

These commands recalculate five methodological evaluations through four distinct interfaces.

## 5. Inspect and compare recalculated results

### 5.1. Locate the corresponding archived results

Use the [analysis index](../ANALYSES.tsv) to identify the canonical archived results associated with each recalculation.

| Recalculation | Principal archived results |
|---|---|
| `ab` | [Circular synthetic performance results](../benchmark/results/synthetic_performance_circular/) |
| `c` | [Identity/NUMT evaluation results](../benchmark/reports/identity-numt-v2/evaluation/) |
| `decision-impact` | [Decision impact assessment results](../benchmark/reports/analytical-eligibility/) |
| `ablation` | [NUMT–callability ablation results](../benchmark/reports/ablation-study/results/) |

The archived results remain in their original package locations.

The recalculated results are written exclusively to the specified output destinations.

### 5.2. Compare scientific content

Comparison should focus on the scientific content of the corresponding outputs.

Depending on the evaluation, this includes:

- Analytical observation identifiers and membership.
- Reference and predicted states.
- Eligibility decisions and associated reasons.
- Variant and callability observations.
- Numerators and denominators.
- Aggregated performance summaries.
- Site-specific proportions and analytical contrasts.
- Expected analytical guards and unavailable outcomes.

Preserve the evaluation-specific units and denominators when comparing results.

The [scientific result index](../MANUSCRIPT_RESULTS.tsv) can be used to identify the source tables underlying individual reported findings.

### 5.3. Distinguish analytical agreement from file identity

Identical scientific results do not necessarily produce byte-identical files.

For example, newly generated workbooks may contain different file-level metadata or execution paths while preserving their analytical cell values.

The interpretation of agreement should therefore distinguish:

| Comparison | Meaning |
|---|---|
| File identity | The corresponding files have identical bytes. |
| Exact analytical agreement | The scientific values, identifiers and outcomes agree exactly. |
| Non-scientific representation difference | A difference concerns formatting, execution provenance or another non-analytical field. |
| Scientific discrepancy | A difference affects an analytical value, decision, membership or outcome. |

A representation difference should only be considered non-scientific after confirming that it does not alter the relevant analytical content.

### 5.4. Figures and graphical outputs

The Identity/NUMT evaluation and ablation interfaces can generate graphical outputs during recalculation.

The companion also provides archived figure source tables.

When comparing newly generated figures with the archived evidence, examine their underlying numerical data and analytical summaries.

Graphical appearance alone is not sufficient to establish scientific agreement.

### 5.5. Expected unavailable outcomes

Some evaluation endpoints are intentionally unavailable because the corresponding analytical conditions are not satisfied.

In particular, the native-evidence arm of the sequence-support benchmark of the ablation reproduces the `eligible_without_mt_contributor` guard.

This guard identifies eligible subject–locus units that lack qualifying contributing reads and prevents variant calling for the affected batch.

Consequently, the corresponding C subject-position variant outcomes are unavailable.

This expected analytical stop must be distinguished from an unexpected execution failure, an empty variant result or a definitive reference observation.

## 6. Verification of the distributed recalculation commands

### 6.1. Verification outcomes

All four distributed recalculation interfaces were executed to verify five methodological evaluations.

| Interface | Evaluation | Recorded verification status |
|---|---|---|
| `ab` | Benchmark A | `VERIFIED_EXACT` |
| `ab` | Benchmark B | `VERIFIED_EXACT` |
| `c` | Sequence-support benchmark | `VERIFIED_EXACT` |
| `decision-impact` | Decision impact assessment | `VERIFIED_EXACT` |
| `ablation` | NUMT–callability ablation | `VERIFIED_EXACT` |

The four commands generated 37 result files.

No scientific discrepancies or missing expected outputs were identified within the compared scope.

Neither numerical tolerance nor portability modifications to the companion were required to establish the recorded analytical agreement.

### 6.2. Verified execution environment

The recalculation verification used the following environment.

| Component | Recorded version or platform |
|---|---|
| Operating system | Ubuntu 22.04.5 LTS |
| Execution platform | Linux x86_64, WSL2 |
| Python | 3.11.16 |
| R | 4.5.1 |
| dplyr | 1.1.4 |
| openpyxl | 3.1.5 |
| PyYAML | 6.0.3 |
| NumPy | 2.4.6 |
| Matplotlib | 3.11.1 |
| Execution isolation | Bubblewrap |

These versions describe the environment in which the verification was performed.

They should not be interpreted as a universally validated set of minimum compatibility requirements.

The verification environment was distinct from the original MiSCAN-mt Apptainer execution environment.

### 6.3. Execution isolation

The companion was mounted in read-only mode using Bubblewrap.

The original research repositories were inaccessible to the recalculation processes, and each interface wrote its results to a separate output destination.

No external resource acquisition was triggered during the verified executions.

An independent network namespace was unavailable. The verification therefore did not establish complete network-level isolation.

This execution arrangement protected the archived scientific inputs while allowing the supported analytical outputs to be regenerated.

### 6.4. Scope of analytical agreement

The recorded verification covers the following analytical components.

| Evaluation | Verified scope |
|---|---|
| Benchmark A | Scientific summaries derived from archived projections, including the configured loci and synthetic scenarios. Complementary unit-level checks are included in the ablation. |
| Benchmark B | Qualified callability membership and associated summaries, with the historical evaluation retained separately. Complementary unit-level checks are included in the ablation. |
| Sequence-support benchmark | Evaluation of 51 reads, including the recorded 12-block test-core summaries. Fixture outcomes and resource measurements remain archived. |
| Decision impact assessment | Detailed and binary analytical decisions within the corresponding operational reference framework. |
| NUMT–callability ablation | The five planned analytical endpoints, associated configuration contrasts, figure source data and caller guard in the native-evidence arm. |

Historical alignments were not regenerated.

The PHFinder, Castillo and Tracy evaluations were outside the distributed recalculation verification and remain available for aggregate inspection.

### 6.5. Identity of the verified snapshot

The recalculations used the original scientific companion snapshot, identified by the following manifest SHA-256 digest:

```text
dad45179048e09898e09a7b3626a3e7b515a3df0793b6bd6db3e889dd3f37706
```

A subsequent documentation revision was identified by the manifest digest:

```text
b6d925a0e4d18a62655308f32c82b37afa2a6c7d108ffa6e98a9cd6cd09b5cba
```

Later publication and documentation revisions have their own integrity records.

These revisions do not alter the identity of the snapshot actually used during the verified recalculations.

The verification report, analytical comparison table and execution manifest document the procedure and its outcomes. The detailed execution evidence is retained separately from the public companion.

The publication version and the verified execution snapshot should therefore be distinguished when reporting reproduction results.

## 7. Locate historical execution material

The companion provides historical analytical sources and execution records to support inspection of the original evaluation procedures.

These resources are distinct from the distributed recalculation interfaces.

Some historical procedures require additional data, reference resources, environment components or evaluation locks that are not included in the public distribution.

### 7.1. Circular synthetic benchmarks

The historical circular evaluation entry point is:

[benchmark/scripts/evaluate_circular_level_a.py](../benchmark/scripts/evaluate_circular_level_a.py)

The original execution requires the corresponding pre-circular preparation and observation resources, historical execution environment and a fresh results directory.

The historical mitochondrial alignment command uses the following argument structure:

```bash
bash bin/run_alignment.sh \
  "${rcrs_fasta}" \
  "${trimmed_fasta}" \
  "${output_paf}" \
  "${metadata_tsv}"
```

This command illustrates the recorded historical interface. Replace each placeholder with the corresponding actual resource before use.

The archived circular representation records document the relationship between the alignment representations and canonical mitochondrial coordinates.

For reproduction of the distributed scientific summaries, use the `ab` recalculation interface instead of attempting to regenerate the complete historical workspace.

### 7.2. Independent Identity/NUMT evaluation

The [historical execution provenance](../environments/kaggle-v2/payload-provenance.json) identifies the relevant analytical source files, input resources and environment locks.

The original evaluation runner used the following interface:

```bash
python run.py \
  "${output_dir}" \
  --reference-root "${mounted_reference_dir}" \
  --rscript "${rscript_executable}" \
  --kaggle-package "${package_dir}"
```

The historical source retains its execution arguments and environment-specific safeguards.

Complete historical reproduction requires additional resources, including the original reference mounting arrangement and the corresponding source-selection and sequence-search evidence.

The private submission receipt and cloud execution identity are not included in the public package.

The `c` recalculation interface provides the supported reproduction pathway using the archived references and predictions.

### 7.3. PHFinder evaluation

The historical PHFinder preparation procedures are associated with:

```text
benchmark/scripts/fetch_phfinder_dataset.sh
benchmark/scripts/prepare_phfinder_dataset.R
```

The locked evaluation uses:

```text
benchmark/scripts/evaluate_locked_phfinder_test.R
```

Reproducing the original evaluation requires the corresponding external sequencing resources, checksum-identified evaluation split, published reference events and trace-level alignment and projection resources.

These materials must be obtained under their applicable access and reuse conditions.

The public companion provides the corresponding aggregate evaluation results.

### 7.4. Castillo evaluation

The historical Castillo evaluation is associated with:

```text
benchmark/scripts/run_castillo_frozen_v3.R
```

Complete execution requires the pinned external sequencing resources, experimental condition definitions, prespecified target sites, evaluation locks and corresponding execution environment.

The archived procedure targets its historical results locations.

Use an isolated working copy if the necessary external resources and permissions have been obtained.

### 7.5. Tracy comparison

The original chromatographic comparison used Tracy v0.9.1.

For an acquired chromatogram, the historical command pattern included:

```bash
tracy align \
  -r "$reference" \
  -o "$run/align" \
  "$trace"

tracy decompose \
  -r "$reference" \
  -v \
  -o "$run/decompose" \
  "$trace"

bcftools view \
  --no-version \
  -Ov \
  "$run/decompose.bcf"
```

Here, the reference, trace and output variables represent the corresponding resources in the original execution arrangement.

These commands describe individual historical processing operations rather than a complete reproduction interface for the comparative evaluation.

Reconstructing the complete comparison requires the original trace-level resources, execution manifests, coordinate adaptation procedure and evaluation locks.

The aggregate comparison results alone are insufficient for complete historical re-execution.

### 7.6. Additional resources

Consult the following documents before attempting historical reproduction:

- [Data availability](../DATA_AVAILABILITY.md) for reference identities, external resources and access limitations.
- [Environment guide](../environments/README.md) for recorded execution environments and resource measurements.
- [Software and execution versions](../SOFTWARE_VERSIONS.tsv) for historical software identities and implementation correspondence.

Historical executors should be used only in isolated working copies with appropriately prepared resources and fresh output destinations.

## 8. Troubleshooting

| Observation | Recommended action |
|---|---|
| A distributed file fails integrity verification | Check the release version and obtain an intact copy of the corresponding distribution. |
| Python reports a missing scientific library | Check the active Python environment and the dependencies described in the environment guide. |
| An R-dependent recalculation fails to locate Rscript | Verify the selected R environment and the `RSCRIPT` setting. |
| The launcher rejects the output directory | Choose a new destination outside the companion package. Ensure that its parent exists and that the destination is not a symbolic link. |
| A recalculated result differs from the archived file | Compare the relevant scientific content and identify whether the difference is analytical or representational. |
| Graphical outputs differ in appearance | Compare the underlying numerical data and figure source tables before interpreting the difference. |
| The native-evidence ablation arm for the sequence-support benchmark reports the expected contributor guard | Inspect the associated eligibility and read contribution evidence. Preserve unavailable endpoints. |
| A historical execution resource is unavailable | Consult the data availability document and the recorded provenance before attempting acquisition. |
| An external evaluation cannot be recalculated from the distributed tables | Use the aggregate inspection pathway. Complete historical execution requires the additional resources identified for that evaluation. |

When documenting a reproduction attempt, record the companion version, execution environment, command, output destination and relevant execution messages.

This information facilitates comparison with the archived results and helps distinguish environmental, technical and scientific differences.

---

**Related documentation**

[Repository overview](../README.md) · [Scientific evaluation protocols](protocols.md) · [Environment guide](../environments/README.md) · [Data availability](../DATA_AVAILABILITY.md)