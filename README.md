# MiSCAN-mt scientific reproducibility package

This package accompanies MiSCAN-mt and the analysis of mitochondrial Sanger sequencing, NUMT screening and callable denominators. It contains frozen project-generated inputs, scientific results and analytical code from the corresponding historical snapshots. The software release candidate and this package have distinct purposes. See [software and execution versions](SOFTWARE_VERSIONS.tsv) for their correspondence.

Start with the [analysis index](ANALYSES.tsv) and the [manuscript result map](MANUSCRIPT_RESULTS.tsv). Use the [protocol guide](docs/protocols.md) to find reference definitions, evaluation units and denominators. The original relative paths are retained where the frozen scripts or checksums require them.

| Level | What it means here |
| --- | --- |
| 1. Inspection | Read the authorized final tables, rules, denominators and evidence. All analyses provide this level. External evaluation and comparison data are available as aggregates. |
| 2. Recalculation | Use the archived inputs and existing scoring code for A/B, C v2, the decision comparison and the ablation. C v2 fixture outcomes are inspected from the archived workbook. The launcher does not run the fixtures. |
| 3. Historical execution | Inspect the recorded commands, contracts and versioned sources. Full replay requires reference resources, stage-specific environments or external artifacts and locks. The private cloud job and the external analyses have additional availability constraints. |

Verify the transfer from the package root with `python3 -B scripts/verify_package.py` or `sha256sum -c CHECKSUMS.sha256`. The [reproduction guide](docs/reproduce.md) states the intended analysis commands and what was checked. The [data availability](DATA_AVAILABILITY.md) and [third-party notices](THIRD_PARTY_NOTICES.md) give the distribution boundaries and accession links.

## Verified recalculation

The four distributed interfaces were executed in S04-B. All five associated evaluations matched their archived scientific results exactly within the compared scope. See the [reproduction guide](docs/reproduce.md#verification-of-the-distributed-recalculation-commands) for the verified environment, snapshot and scope.

Companion publication version: 1.0.0. The corresponding software is [MiSCAN-mt](https://github.com/mouha-mbaye/MiSCAN-mt). This distribution preserves the historical S04 snapshot identification and the scope of S04-B. Its [version DOI](https://doi.org/10.5281/zenodo.24658596) identifies these files. The corresponding [software version DOI](https://doi.org/10.5281/zenodo.24658594) identifies MiSCAN-mt 1.0.0.
