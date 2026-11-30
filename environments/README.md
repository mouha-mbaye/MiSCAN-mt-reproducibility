# Computational environments

This guide describes the software dependencies, recorded execution environments and computational resources associated with the MiSCAN-mt scientific reproducibility companion.

Environment requirements depend on whether the objective is to inspect distributed results, repeat supported recalculations or reconstruct historical analytical procedures.

## 1. Environment selection

| Objective | Computational environment |
|---|---|
| Verify the distributed files | Python standard library or compatible SHA-256 verification utility |
| Inspect scientific results | Standard tools for reading TSV files, spreadsheets and documentation |
| Recalculate the supported evaluations | Python environment with scientific libraries, supplemented by R for selected evaluations |
| Analyse new sequencing data using MiSCAN-mt | Software execution environment described in the MiSCAN-mt installation guide |
| Reconstruct historical analytical procedures | Evaluation-specific environments and additional resources |

The distributed recalculation interfaces do not require the original MiSCAN-mt Apptainer image.

## 2. Scientific recalculation environment

### 2.1. Verified software versions

The distributed recalculation interfaces were verified using the following environment.

| Component | Verified version |
|---|---|
| Operating system | Ubuntu 22.04.5 LTS |
| Platform | Linux x86_64, WSL2 |
| Python | 3.11.16 |
| openpyxl | 3.1.5 |
| PyYAML | 6.0.3 |
| NumPy | 2.4.6 |
| Matplotlib | 3.11.1 |
| R | 4.5.1 |
| dplyr | 1.1.4 |

Python 3.11 or newer is the documented baseline for the recalculation interfaces.

The versions listed above describe the environment actually used during verification. Compatibility with other dependency combinations or execution platforms has not been systematically evaluated.

### 2.2. Prepare the Python environment

A dedicated Python environment is recommended to avoid conflicts with other analytical projects.

The following example uses Python's standard virtual environment mechanism. Begin with a compatible Python installation and choose an environment directory outside the companion package.

```bash
python3 -m venv /path/to/miscan-recalc-env

source /path/to/miscan-recalc-env/bin/activate
```

Replace the illustrative environment path with a suitable local destination.

Install the recorded versions of the principal scientific dependencies:

```bash
python -m pip install \
  openpyxl==3.1.5 \
  PyYAML==6.0.3 \
  numpy==2.4.6 \
  matplotlib==3.11.1
```

Package installation requires access to an appropriate Python package repository or locally available installation files.

Check the active Python version:

```bash
python --version
```

Inspect the installed package versions:

```bash
python -m pip show \
  openpyxl PyYAML numpy matplotlib
```

These instructions provide an example of preparing the principal Python dependencies. They do not constitute a complete operating-system or transitive-dependency lock.

### 2.3. Prepare the R environment

The decision impact assessment and NUMT–callability ablation use analytical R procedures.

For these interfaces, preserve the recorded R and dplyr versions:

- R 4.5.1.
- dplyr 1.1.4.

Check the available R version:

```bash
Rscript --version
```

Check the installed dplyr version:

```bash
Rscript --vanilla -e 'packageVersion("dplyr")'
```

If multiple R environments are installed, the appropriate executable can be selected using the `RSCRIPT` environment variable:

```bash
export RSCRIPT="/absolute/path/to/Rscript"
```

Verify the selected environment:

```bash
"$RSCRIPT" --version

"$RSCRIPT" --vanilla -e 'packageVersion("dplyr")'
```

The Python and R environments may be managed separately, provided that the recalculation interfaces can access the required executables and libraries.

### 2.4. Environment preparation and execution

Dependency installation and scientific recalculation are separate operations.

Once the required environment has been prepared, the distributed recalculation interfaces operate on the archived analytical inputs without requiring new reference acquisition, nuclear index construction or alignment generation.

For execution commands and output requirements, follow the [reproduction guide](../docs/reproduce.md).

## 3. MiSCAN-mt software environment

The public MiSCAN-mt software has its own execution environment, designed for mitochondrial sequence analysis and chromatographic screening.

The original verified Apptainer image was built for Linux x86_64 and retains its release-candidate identity, `1.0.0-rc.1`.

Principal recorded components include:

| Component | Recorded version |
|---|---|
| Apptainer | 1.5.2 |
| Python | 3.12.3 |
| R | 4.5.1 |
| dplyr | 1.1.4 |
| minimap2 | 2.31-r1302 |

The original image is retained separately and is not publicly distributed.

The corresponding Apptainer build recipe and installation instructions are available in the [MiSCAN-mt software repository](https://github.com/mouha-mbaye/MiSCAN-mt).

This software environment should be distinguished from the local Python and R environments used to verify the distributed scientific recalculations.

## 4. Historical evaluation environments

The original methodological evaluations used environment-specific analytical implementations and dependencies.

The [software and execution versions table](../SOFTWARE_VERSIONS.tsv) records their identities, associated provenance and correspondence with the public software distribution.

### 4.1. Synthetic circular benchmarks

The original circular mitochondrial evaluations used historical R and minimap2 implementations.

The corresponding execution records identify the analytical resources and source versions used during alignment, trimming, projection and variant evaluation.

The supported recalculation interfaces use the archived projections rather than reconstructing the complete historical alignment environment.

### 4.2. Independent Identity/NUMT reference

The independent operational reference construction for Benchmark C v2 used sequence-search and analytical tools that are distinct from the native MiSCAN-mt classification workflow.

Recorded principal dependencies include:

| Component | Version |
|---|---|
| BLAST | 2.12.0+ |
| LAST | 1260 |
| Biopython | 1.88 |
| Python | 3.11.16 |
| openpyxl | 3.1.5 |

These tools supported the original independent reference construction.

They are not additional requirements for recalculating Benchmark C v2 from the archived reference assignments and predictions.

### 4.3. Native Identity/NUMT evaluation

The historical native Identity/NUMT predictions were generated using a Linux x86_64 cloud execution environment.

The recorded analytical environment includes:

| Component | Version |
|---|---|
| R | 4.5.1 |
| dplyr | 1.1.4 |
| minimap2 | 2.31-r1302 |
| GNU time | 1.10 |

Explicit R and GNU time environment specifications are retained with the corresponding historical evaluation resources.

The [execution provenance record](kaggle-v2/payload-provenance.json) identifies the archived source files, environment specifications and associated input resources.

### 4.4. External chromatographic evaluations

The PHFinder and Castillo evaluations use the Frozen v3 screening methodology with the established `V2_154` configuration.

Their historical execution procedures also depend on dataset-specific preparation and coordinate projection resources.

The comparative chromatographic analysis uses Tracy v0.9.1 and bcftools under the corresponding comparison protocol.

These environments support the interpretation of the archived external evaluation results. They are not required for the distributed recalculation interfaces.

## 5. Computational resource measurements

### 5.1. Historical nuclear alignment

Computational resource measurements are available from the original Benchmark C v2 native evaluation.

The execution record uses GNU time to measure:

- Elapsed wall-clock time through `%e`.
- Peak resident set size through `%M`.

The recorded nuclear alignment stage produced the following measurements.

| Resource metric | Observed value |
|---|---:|
| Wall-clock time | 29.89 seconds |
| Peak resident set size | 11,165,764 kB |
| Approximate peak resident memory | 10.65 GiB |

These measurements characterize the recorded nuclear alignment execution.

They do not represent complete workflow execution time, minimum system requirements or expected performance on other hardware.

### 5.2. Historical reference storage

The recorded GRCh38 reference resources occupied approximately the following storage volumes.

| Reference resource | Recorded size |
|---|---:|
| Compressed assembly archive | 0.91 GiB |
| Extracted nuclear reference FASTA | 2.92 GiB |
| Nuclear minimap2 index | 8.09 GiB |

Additional storage may be required for temporary files, reference preparation and analytical outputs.

The complete reference assembly and index are required only for the corresponding alignment procedures, not for the distributed scientific recalculations.

Reference identities and acquisition information are provided in [Data availability](../DATA_AVAILABILITY.md).

### 5.3. Resource requirements for recalculation

The distributed recalculation interfaces reuse archived alignment evidence, projected observations and evaluation references.

They therefore avoid the principal computational and storage costs associated with generating a nuclear reference index and performing new sequence alignments.

The historical nuclear alignment measurements should not be interpreted as resource requirements for these recalculation interfaces.

No universal minimum memory or storage requirement has been established for the complete set of supported execution environments.

## 6. Documenting a reproduction environment

When reporting independently recalculated results, record the following information:

- Companion publication version.
- Operating system and execution platform.
- Python version and installed scientific library versions.
- R and dplyr versions, where applicable.
- Selected Rscript executable.
- Environment management or isolation mechanism.
- Any deviations from the documented verification environment.

Recording these details supports the interpretation of potential differences between reproduction attempts.

The original execution environments and their source correspondence remain documented in [SOFTWARE_VERSIONS.tsv](../SOFTWARE_VERSIONS.tsv).

---

**Related documentation**

[Reproduction guide](../docs/reproduce.md) · [Data availability](../DATA_AVAILABILITY.md) · [MiSCAN-mt software](https://github.com/mouha-mbaye/MiSCAN-mt)