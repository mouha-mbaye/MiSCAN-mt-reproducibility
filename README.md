# MiSCAN-mt scientific reproducibility companion

Scientific evaluation resources for **MiSCAN-mt — Mitochondrial Sanger Callability Analysis and NUMT screening**.

[MiSCAN-mt software](https://github.com/mouha-mbaye/MiSCAN-mt) · [Analysis index](ANALYSES.tsv) · [Reproduction guide](docs/reproduce.md) · [Data availability](DATA_AVAILABILITY.md) · [Resource path migration](MIGRATION.md)

## 1. Overview

This repository provides the scientific reproducibility companion for MiSCAN-mt, a NUMT- and callability-aware workflow for mitochondrial DNA analysis from Sanger sequencing data.

The companion brings together synthetic benchmarks, methodological evaluation results, archived analytical evidence and recalculation interfaces supporting the scientific assessment of MiSCAN-mt.

It enables researchers to:

- Explore the experimental designs and evaluation criteria.
- Examine reference assignments, analytical units and denominators.
- Inspect the scientific results underlying the methodological evaluations.
- Recalculate selected analyses from the distributed resources.
- Trace the relationship between historical analytical implementations and the public software distribution.

The companion complements the [MiSCAN-mt software repository](https://github.com/mouha-mbaye/MiSCAN-mt). While the software repository provides the analytical implementation and user-facing interfaces, this repository documents the evaluation framework and scientific evidence used to assess its methodology.

## 2. Scientific evaluations

The evaluation framework addresses mitochondrial variant recovery, position-level callability, mitochondrial and nuclear alignment evidence, analytical eligibility, and chromatographic screening.

### 2.1. Synthetic benchmarks

Three complementary synthetic benchmarks examine distinct components of the analytical workflow.

| Benchmark | Evaluation objective |
|---|---|
| **A — SNV recovery** | Assess the recovery of qualified synthetic nucleotide substitutions, including scenarios involving circular mitochondrial alignment. |
| **B — Callability** | Assess the agreement between reported position-level callability states and predefined synthetic reference labels. |
| **Sequence-support benchmark** | Evaluate read-level mitochondrial and nuclear alignment classifications against independently constructed operational references. |

Benchmarks A and B use predefined synthetic sequence observations and analytical membership criteria.

The sequence-support benchmark uses synthetic reads, point-class references and partial references represented by admissible class sets. Its evaluation accounts for dependencies among reads originating from the same nuclear source block.

### 2.2. Analytical decision assessment

Two additional evaluations examine how read-level evidence is translated into downstream analytical decisions.

| Evaluation | Objective |
|---|---|
| **Downstream eligibility assessment** | Examine subject–locus eligibility decisions against operational references derived from independently established evidence and the corresponding decision policy. |
| **Nuclear-evidence and denominator ablation** | Examine the effects of nuclear evidence and denominator definition on analytical eligibility, individual read contribution, variant recovery and reported variant proportions. |

These evaluations distinguish read classification from subject–locus eligibility and individual read contribution.

The ablation also separates the effect of analytical selection from the effect of using nominal or callable denominators.

### 2.3. External chromatographic screening evaluations

External sequencing resources and a comparator tool provide complementary assessments of the quality-aware chromatographic screening module.

| Evaluation | Objective |
|---|---|
| **PHFinder** | Assess the recovery of published chromatographic events within a locked evaluation subset. |
| **Castillo dataset** | Examine chromatographic screening on externally generated mitochondrial editing data using prespecified sites and condition-level endpoints. |
| **Tracy comparison** | Compare screening outputs on compatible chromatographic endpoints and common-evaluable observations. |

The external evaluations address chromatographic evidence. Candidate and high-confidence screening tiers do not constitute independent molecular confirmation of heteroplasmy.

For the detailed evaluation units, reference criteria and denominators, see the [analysis protocols](docs/protocols.md).

The [analysis index](ANALYSES.tsv) identifies the canonical entry point and available reproduction scope for each evaluation.

## 3. Reproducibility framework

The companion distinguishes three levels of access to the scientific evidence.

| Level | Description | Available scope |
|---|---|---|
| **1. Inspection** | Examine archived results, evaluation criteria, analytical denominators and supporting evidence. | All evaluations, with aggregate inspection for the external screening evaluations and comparisons. |
| **2. Recalculation** | Recompute selected analytical results using distributed inputs and existing scoring implementations. | Benchmarks A and B, the sequence-support benchmark, downstream eligibility assessment and nuclear-evidence and denominator ablation. |
| **3. Historical execution** | Examine the original analytical procedures, recorded commands, versioned sources and execution provenance. | Historical execution material is supplied to the extent documented for each evaluation. Full re-execution requires additional resources and environments. |

These levels distinguish the availability of scientific evidence from the ability to reproduce every stage of its original generation.

The distributed recalculation interfaces begin from archived analytical inputs. They do not regenerate historical alignments or independently reconstruct every evaluation reference.

In particular, the ten fixture outcomes and resource measurements associated with the sequence-support benchmark are retained as archived evidence.

The PHFinder, Castillo and Tracy evaluations are available for aggregate inspection. Their complete historical reproduction requires additional trace-level resources, evaluation locks and execution artifacts.

## 4. Getting started

### 4.1. Verify the distribution

Obtain a copy of the companion repository or its corresponding archived release.

From the package root, verify the distributed files:

```bash
python3 -B scripts/verify_package.py
```

The accompanying checksum list can also be checked using:

```bash
sha256sum -c CHECKSUMS.sha256
```

These commands verify the integrity of the distributed files against their recorded identities.

The file-level [manifest](MANIFEST.tsv) provides additional information about resource provenance, distribution scope and packaging-related adaptations.

### 4.2. Prepare the recalculation environment

The recalculation interfaces use Python and, for selected evaluations, R.

Consult the [environment guide](environments/README.md) for the required libraries and recorded execution environments.

The [reproduction guide](docs/reproduce.md) explains the available interfaces, environment configuration and expected output organization.

The recalculation interfaces do not require a newly constructed nuclear reference index or a new mitochondrial or nuclear alignment run.

### 4.3. Recalculate the scientific results

From the companion repository root, create a fresh parent directory for the recalculation outputs:

```bash
scratch=$(mktemp -d)
```

Run the required evaluations:

```bash
python3 -B scripts/recalculate.py ab \
  --output "$scratch/ab"

python3 -B scripts/recalculate.py c \
  --output "$scratch/identity"

python3 -B scripts/recalculate.py decision-impact \
  --output "$scratch/decision"

python3 -B scripts/recalculate.py ablation \
  --output "$scratch/ablation"
```

Each interface writes its results to a separate, previously nonexistent directory outside the companion repository.

The destination's parent directory must already exist.

The original archived scientific results remain in their distributed locations, allowing comparison with the newly generated outputs.

See the [reproduction guide](docs/reproduce.md) for evaluation-specific requirements and limitations.

## 5. Verified recalculation

All four distributed recalculation interfaces were successfully executed, reproducing the archived analytical results of five evaluations exactly within the verified scope.

| Recalculation interface | Evaluation | Verification outcome |
|---|---|---|
| `ab` | Benchmark A — SNV recovery | Exact analytical agreement |
| `ab` | Benchmark B — Callability | Exact analytical agreement |
| `c` | Sequence-support benchmark | Exact analytical agreement |
| `decision-impact` | Decision impact assessment | Exact analytical agreement |
| `ablation` | NUMT–callability ablation | Exact analytical agreement |

The verification generated 37 result files.

No scientific discrepancies or missing expected outputs were identified within the compared scope. Numerical tolerance was not required to establish analytical agreement, and the distributed companion did not require modification for these executions.

The recorded verification status for each evaluation is `VERIFIED_EXACT`.

This verification establishes the reproducibility of the compared analytical outputs from the archived inputs. It does not establish full historical re-execution or independent regeneration of every original analytical input.

The [reproduction guide](docs/reproduce.md#6-verification-of-the-distributed-recalculation-commands) describes the verified environment, original execution snapshot, comparison scope and evaluation-specific limitations.

## 6. Repository organization

The companion retains the analytical resource organization required by the archived scripts, scientific references and integrity records.

The following resources provide the main entry points for exploring the distribution.

| Resource | Purpose |
|---|---|
| [ANALYSES.tsv](ANALYSES.tsv) | Index of evaluations, canonical result tables and available reproduction levels. |
| [MANUSCRIPT_RESULTS.tsv](MANUSCRIPT_RESULTS.tsv) | Scientific result index containing reported values, analytical units, denominators and corresponding source tables. |
| [SOFTWARE_VERSIONS.tsv](SOFTWARE_VERSIONS.tsv) | Recorded software versions, historical execution identities and relationships to the public software distribution. |
| [docs/protocols.md](docs/protocols.md) | Evaluation designs, reference definitions, analytical units and denominators. |
| [docs/reproduce.md](docs/reproduce.md) | Recalculation instructions, verified results and historical execution scope. |
| [environments/README.md](environments/README.md) | Environment requirements and recorded software dependencies. |
| [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md) | Distributed and externally obtainable resources, reference identities and availability limitations. |
| [THIRD_PARTY_NOTICES.md](THIRD_PARTY_NOTICES.md) | Attribution, licensing and usage conditions for third-party resources. |
| [MANIFEST.tsv](MANIFEST.tsv) | File-level provenance and distribution manifest. |
| [CHECKSUMS.sha256](CHECKSUMS.sha256) | File integrity checksums. |

Researchers interested primarily in the scientific results should begin with the analysis index and evaluation protocols.

Researchers wishing to repeat the supported recalculations should consult the environment and reproduction guides.

## 7. Relationship to the MiSCAN-mt software distribution

The scientific companion and the MiSCAN-mt software distribution serve complementary purposes.

The public software provides the analytical interfaces for mitochondrial sequence analysis and chromatographic screening.

The companion preserves scientific evidence from the corresponding methodological evaluations, including historical analytical implementations, reference criteria, evaluation inputs and results.

The relationship between these implementations and the public software is documented through version identities, source correspondence and recorded file digests.

The historical evaluation environments are not identical to the public software execution environment.

The original verified software image retains its release-candidate identity, `1.0.0-rc.1`. The Apptainer build recipe is available in the software repository, while the original prebuilt image is retained separately.

The scientific recalculation verification used a distinct local environment and the original scientific companion snapshot. Subsequent documentation revisions preserve its identity and the scope of the verified analytical results.

Consult [SOFTWARE_VERSIONS.tsv](SOFTWARE_VERSIONS.tsv) and the [reproduction guide](docs/reproduce.md) for further details.

## 8. Data availability and evaluation scope

The companion includes project-generated synthetic benchmark resources, archived analytical results, selected historical execution material and project-derived aggregate results from external evaluations.

The distribution does not include individual patient chromatograms, restricted clinical information or third-party resources whose redistribution is not authorized.

Some historical execution procedures require additional reference resources, external sequencing data, original evaluation locks or stage-specific environments.

These requirements and the corresponding resource identities are described in [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md).

The methodological evaluations address the configured analytical designs and endpoints.

Their results should be interpreted with respect to the documented evaluation units, reference criteria, denominator definitions and reproducibility scope.

## 9. Citation and licensing

### Citation

Please cite both the MiSCAN-mt software and its scientific reproducibility companion when using the corresponding analytical methods and evaluation resources.

The citation metadata for this companion are provided in [CITATION.cff](CITATION.cff).

Software citation information is available in the [MiSCAN-mt repository](https://github.com/mouha-mbaye/MiSCAN-mt).

Use the version DOI for the [MiSCAN-mt scientific reproducibility companion v1.0.2](https://doi.org/10.5281/zenodo.24730364) and the [MiSCAN-mt software v1.0.1](https://doi.org/10.5281/zenodo.24683977). The [companion concept DOI](https://doi.org/10.5281/zenodo.24658595) identifies the version series. The [companion v1.0.1 archive](https://doi.org/10.5281/zenodo.24683979) remains available for historical citations. See the [migration guide](MIGRATION.md) for paths that changed in v1.0.2.

### Licensing

Project-owned code is distributed under the MIT license.

Project-generated synthetic data, analytical results and project-authored aggregates are distributed under CC BY 4.0.

Third-party resources retain their applicable attribution requirements and usage conditions.

Consult the [third-party notices](THIRD_PARTY_NOTICES.md) and [file-level manifest](MANIFEST.tsv) for resource-specific information.
