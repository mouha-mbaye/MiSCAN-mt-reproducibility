# Data availability

This document describes the scientific resources distributed with the MiSCAN-mt reproducibility companion, the external resources used in its methodological evaluations, and the conditions governing their availability and reuse.

The exact contents of the distribution are identified in the [file-level manifest](MANIFEST.tsv).

## 1. Distributed resources

The companion provides the following categories of scientific resources:

| Resource | Distributed content |
|---|---|
| Synthetic benchmarks | Project-generated inputs, reference assignments and archived analytical observations supporting Benchmarks A and B and the sequence-support benchmark. |
| Methodological evaluations | Archived results of the synthetic benchmarks, decision impact assessment and NUMT–callability ablation. |
| External evaluations | Project-generated aggregate results from the PHFinder and Castillo evaluations and the comparison with Tracy. |
| Analytical implementations | Selected historical sources and the interfaces supporting distributed recalculations. |
| Scientific provenance | Evaluation protocols, reference identities, execution records and file integrity information. |

The [analysis index](ANALYSES.tsv) identifies the resources and available reproduction scope for each evaluation.

## 2. Reference genome resources

### 2.1. Mitochondrial reference sequence

The human mitochondrial analyses use the revised Cambridge Reference Sequence (rCRS).

| Property | Reference identity |
|---|---|
| Database | NCBI RefSeq |
| Accession | `NC_012920.1` |
| Sequence length | 16,569 bases |
| Availability | Included in the distribution |

The reference FASTA and its SHA-256 checksum are supplied with the companion.

The archived acquisition procedure is implemented in `bin/fetch_reference.sh`. Any independently obtained copy should be checked against the distributed reference checksum.

**Source:** [NCBI RefSeq — NC_012920.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_012920.1)

### 2.2. Nuclear reference assembly

The historical nuclear alignment procedures use GRCh38.p14.

| Property | Reference identity |
|---|---|
| Database | NCBI RefSeq |
| Assembly | GRCh38.p14 |
| Accession | `GCF_000001405.40` |
| Assembly unit | Primary Assembly |
| Mitochondrial chromosome | Excluded during nuclear reference preparation |
| Availability | External acquisition required |

The complete nuclear reference assembly and minimap2 index are not included in the companion.

The archived acquisition procedure, `bin/fetch_grch38.sh`, selects the corresponding assembly unit and prepares the nuclear reference.

The historical index was constructed using minimap2 `2.31-r1302` and the specified `sr` index preset through `bin/build_grch38_index.sh`.

The recorded SHA-256 digests are:

**Nuclear reference FASTA**

```text
86d2b35043a66c33f9d02d13d19a322ceb9e7b759b006605fe3b71df7fb95f4d
```

**Nuclear minimap2 index**

```text
e7c2f7148a949cd1ca053839dcd17aeecdcfe41d428fba0d146ef7712ec41419
```

These digests identify the reference resources used in the corresponding historical analyses.

The distributed recalculation interfaces use archived alignment evidence and do not require acquisition of the complete nuclear assembly or construction of a new index.

**Source:** [NCBI RefSeq — GRCh38.p14](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/)

## 3. Independent Identity/NUMT reference resources

The sequence-support benchmark uses independently constructed operational references derived from synthetic sequence provenance and mitochondrial and nuclear sequence-support evidence.

The original reference construction incorporated:

- A public UCSC hg38 NUMT alignment extract.
- Three public RefSeq interval sources.
- Versioned sequence-search procedures.
- Recorded SHA-256 digests of the corresponding input resources.

The companion provides the synthetic reads, archived identified sequence-support paths and associated search evidence.

The complete UCSC alignment extract and source-selection workbooks are not distributed. Their recorded digests preserve the identity of the resources used during reference construction.

The [reference construction manifest](benchmark/reports/identity-numt-v2/reference/freeze_manifest.json) and the associated [analysis plan](benchmark/reports/identity-numt-v2/reference/analysis-plan.md) document the corresponding reference evidence and evaluation framework.

Independent regeneration of the operational reference would require the additional source-selection and sequence-search resources.

The resulting reference assignments remain bounded by the scope and detection properties of the documented search methods.

## 4. External chromatographic screening datasets

### 4.1. PHFinder

The PHFinder evaluation uses sequencing resources and published chromatographic event information associated with PHFinder v1.0.0.

| Property | Recorded identity |
|---|---|
| Dataset archive | Zenodo record `8159009` |
| Version | 1.0.0 |
| Associated publication | DOI `10.7717/peerj.16028` |
| Published event resource | PeerJ supplementary Table S1 |
| Reference sequence | `NC_006927.1` |

The reference sequence is included in the companion.

The recorded SHA-256 digests of the external source resources are:

**PHFinder archive**

```text
48785195cb89cb4a75e2bf99dfa5afeaf3c43aef3d36f972cd16eca91e9be559
```

**PeerJ supplementary Table S1**

```text
ce65825157dae6be2d87b6893c29725f63cbced065628a1766043aab6b702ca9
```

The original external resources may be obtained from their official sources, subject to the corresponding terms of use.

The companion distributes aggregate evaluation results. The exact evaluation split, individual trace alignment files, evaluation reference labels and blinded reviewer records are not included.

The archived evaluation script documents the expected identities and formats of the resources required for the original evaluation.

Obtaining the public source dataset alone is therefore insufficient to reproduce the complete historical evaluation.

**Sources:**

- [PHFinder dataset — Zenodo](https://zenodo.org/records/8159009)
- [PHFinder publication](https://doi.org/10.7717/peerj.16028)
- [Reference sequence — NC_006927.1](https://www.ncbi.nlm.nih.gov/nuccore/NC_006927.1)

### 4.2. Castillo mitochondrial editing dataset

The Castillo evaluation uses external sequencing resources associated with mitochondrial DNA editing experiments.

The corresponding source repository is identified by the following Git references.

| Property | Recorded identity |
|---|---|
| Repository | `srcastillo/DdCBEs` |
| Git commit | `382b2d34ab9f078575cb6c560546207e0b45e26b` |
| Git tree | `1745a1961d6643f8116c42f30d521fab72ea8d6a` |
| Associated publication | DOI `10.1089/hum.2024.073` |
| NGS BioProject | `PRJNA1111950` |

The original chromatograms and corresponding study metadata should be obtained from the identified source, subject to applicable access and reuse conditions.

The companion provides aggregate chromatographic screening results.

Individual trace-level observations, analytical matrices and the original AB1 inventory are not distributed. Exact historical reproduction also requires the experimental condition definitions, target-site tables and corresponding pre-execution reference records.

The NCBI BioProject identifies associated next-generation sequencing resources. However, the supplied analysis does not establish a matched numerical site-level NGS validation endpoint for the chromatographic screening results.

**Sources:**

- [DdCBEs source repository — recorded commit](https://github.com/srcastillo/DdCBEs/tree/382b2d34ab9f078575cb6c560546207e0b45e26b)
- [Associated publication](https://doi.org/10.1089/hum.2024.073)
- [NCBI BioProject — PRJNA1111950](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1111950)

## 5. Comparative chromatographic analysis

The comparative evaluation uses Tracy v0.9.1.

The recorded SHA-256 digest of the executable used in the original comparison is:

```text
df2dd5016f11aeb16d2df090e06d9fac713d4e74729b44e758165169161bc4d5
```

The corresponding software can be obtained from its upstream release.

The companion provides aggregate comparison tables and historical methodological information.

Complete reproduction of the comparative evaluation requires the applicable PHFinder and Castillo chromatograms, corresponding reference sequences, original trace-level evaluation resources and the established comparison protocol.

**Source:** [Tracy v0.9.1](https://github.com/gear-genomics/tracy/releases/tag/v0.9.1)

## 6. Historical and restricted resources

The public distribution does not include:

- Individual patient chromatograms and restricted study-specific results.
- Clinical information or subject-level metadata from internal human research datasets.
- Private cloud account and submission metadata.
- Reviewer materials containing individual trace-level linkage.
- Third-party datasets whose redistribution rights have not been established.

Some historical execution archives are represented by recorded digests, selected archive members and associated provenance information rather than complete archive copies.

The availability of historical procedures and original input resources varies between evaluations.

These restrictions distinguish the scientific evidence available for inspection and supported recalculation from the additional resources required for complete historical re-execution.

## 7. Resource integrity and reuse

The [file-level manifest](MANIFEST.tsv) records the provenance, distributed identity and applicable conditions of individual resources.

The accompanying [checksum list](CHECKSUMS.sha256) supports verification of the distributed files.

Project-owned code is released under the MIT license. Project-generated synthetic data, analytical results and project-authored aggregates are released under CC BY 4.0.

External resources retain their applicable source-specific attribution requirements, licenses and usage conditions.

Their inclusion in the scientific evaluation framework does not imply permission for unrestricted redistribution.

Consult the [third-party notices](THIRD_PARTY_NOTICES.md) for resource-specific attribution and licensing information.

For instructions on verifying the distribution and recalculating the supported evaluations, see the [reproduction guide](docs/reproduce.md).