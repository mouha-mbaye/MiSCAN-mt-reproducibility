# Companion resource paths

This revision organizes the scientific documentation, analytical eligibility outputs and ablation resources by evaluation. Historical evidence references remain anchored to their original version, path and digest. The [v1.0.1 tree](https://github.com/mouha-mbaye/MiSCAN-mt-reproducibility/tree/16ab64250b92254ea8ae684c3b0a5cfcad396698) and its version DOI, `10.5281/zenodo.24683979`, preserve the earlier distribution.

## Locate a resource

Use [the path crosswalk](provenance/RESOURCE_PATHS.tsv) to replace a path from the former layout. `historical_path`, `historical_commit` and `historical_sha256` identify the original. `distribution_path` identifies the current documentation or data file. A link to an old location on the default branch may now need the corresponding current path. For a historical citation, retain its version-pinned URL. The [analysis index](ANALYSES.tsv) gives the current entry tables by evaluation.

The four [recalculation commands](docs/reproduce.md) keep their names, arguments and output layout. `runtime_path` identifies the file used when an archived resource is named by its historical path. The locator matches the exact logical file name, uses the corresponding local file, and rejects symlinks, ambiguous mappings and missing inputs. Paths outside the distribution are rejected. Renamed scientific payloads are stored once.

The original Markdown files under [sealed inputs](provenance/sealed-inputs/v1.0.1/) supply the reference integrity and ablation contract checks. The operational-reference report is included because the reference freeze manifest also hashes it. Their bytes are checked against their historical SHA-256 values. The archived ablation YAML receives the same digest check. The revised documentation has separate public paths. The historical manifests and expected hashes remain intact. The v1.0.1 package control files are preserved under [historical distribution records](provenance/distributions/v1.0.1/). The root package manifest describes the current distribution.
