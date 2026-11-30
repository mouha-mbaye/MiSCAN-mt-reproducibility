# Third-party resources and licensing

The MiSCAN-mt scientific reproducibility companion combines project-owned analytical code, synthetic datasets, scientific results and resources derived from external studies.

The applicable licenses and conditions depend on the origin and nature of each resource.

## 1. Project-owned resources

### Software

Project-owned analytical code is distributed under the [MIT license](LICENSES/MIT.txt).

### Scientific data and results

Project-generated synthetic data, project-authored analytical results and project-authored aggregate tables are distributed under the [Creative Commons Attribution 4.0 International license (CC BY 4.0)](https://creativecommons.org/licenses/by/4.0/).

When using these resources, cite the scientific reproducibility companion and, where applicable, the original studies underlying the external evaluations.

These licenses do not supersede the applicable terms of third-party resources.

## 2. Reference genome resources

Reference sequences obtained from NCBI RefSeq are identified by their accession numbers and recorded checksums.

The companion includes three human RefSeq sequence fragments corresponding to fixed public genomic intervals from GRCh38.p14.

The corresponding provider policies and any applicable third-party obligations remain in effect.

Reference identities and acquisition information are documented in [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md).

**Source:** [NCBI policies and guidelines](https://www.ncbi.nlm.nih.gov/home/about/policies/)

## 3. External scientific resources

### PHFinder and Castillo

The external chromatographic screening evaluations use sequencing resources associated with previously published studies.

The companion distributes project-authored aggregate results and references the original studies and source datasets through their persistent identifiers.

The original chromatogram archives, individual trace-level derived outputs and reviewer materials are not distributed with the companion. Their availability and reuse remain subject to the corresponding source-specific terms and access conditions.

Researchers wishing to obtain these resources should consult the original providers.

### Tracy

The chromatographic comparison uses Tracy v0.9.1.

The upstream executable and source code retain their respective upstream licensing terms and are obtained separately.

Source repositories, publication identifiers and resource availability are documented in [DATA_AVAILABILITY.md](DATA_AVAILABILITY.md).

## 4. Computational dependencies

The historical analytical procedures and distributed recalculation interfaces rely on established scientific software, including:

- R and associated Bioconductor and CRAN packages.
- Python and scientific Python libraries.
- minimap2.
- GNU time.
- Apptainer.

Each component retains its respective upstream license and attribution requirements.

The recorded environment specifications and [software versions table](SOFTWARE_VERSIONS.tsv) identify the principal dependencies associated with the analytical procedures.

Redistribution of a separately constructed container image or compiled executable must comply with the applicable licenses and corresponding notice requirements.

## 5. Resource-specific provenance and conditions

The [file-level manifest](MANIFEST.tsv) records the provenance, distribution conditions and applicable authorizations of individual resources.

The project licenses apply to the project-owned content covered by their respective terms. Third-party resources remain subject to their original licensing and attribution requirements.

For additional information, consult:

- [Data availability](DATA_AVAILABILITY.md).
- [Computational environments](environments/README.md).
- [Scientific reproducibility companion citation](CITATION.cff).
- [MiSCAN-mt software repository](https://github.com/mouha-mbaye/MiSCAN-mt).