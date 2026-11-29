# Reproduction instructions

## Inspect and verify

From the package root run `python3 -B scripts/verify_package.py` or `sha256sum -c CHECKSUMS.sha256`. The latter also checks the transfer manifest. Both verify shipped bytes. The original freeze and selected sealed members retain their digests. The package manifest records the source digest of adapted files and ZIP member paths. The original cloud archives and receipts are represented by digest records plus transferred members. The receipt projections are identified in the manifest.

## Recalculate from the archived inputs

Use Python 3.11 or newer with the analysis libraries in [the environment notes](../environments/README.md). For decision impact and ablation, provide R 4.5.1 with dplyr 1.1.4. Set `RSCRIPT` to the executable for that environment if needed. Each command uses a new output directory outside this package.

```bash
scratch=$(mktemp -d)
python3 -B scripts/recalculate.py ab --output "$scratch/ab"
python3 -B scripts/recalculate.py c --output "$scratch/identity"
python3 -B scripts/recalculate.py decision-impact --output "$scratch/decision"
python3 -B scripts/recalculate.py ablation --output "$scratch/ablation"
```

A/B invokes the original aggregation on archived projections and reuses frozen B membership. C uses the archived fixture outcomes and sealed aligned-read results. The decision replay evaluates the original policy with archived C tables. The ablation reuses the original R expressions and archived PAFs and projections, including a limited CIGAR projection check. It evaluates the native guard. These entry points require neither new alignments nor a nuclear index. C and ablation code can produce plots when run by a reader. The transferred outputs include the existing figure source tables.

The historical results stay in their original locations inside this package.

## Verification of the distributed recalculation commands

S04-B executed four interfaces (`ab`, `c`, `decision-impact`, and `ablation`) and verified five evaluations (A, B, C v2, F01, and F03). Each received `VERIFIED_EXACT` within the compared scope. The four commands produced 37 result files. Scientific comparisons found no discrepancy or missing expected output and required neither numerical tolerance nor a portability change.

The verification used Ubuntu 22.04.5 LTS on Linux x86_64 WSL2, Python 3.11.16, R 4.5.1, dplyr 1.1.4, openpyxl 3.1.5, PyYAML 6.0.3, NumPy 2.4.6 and Matplotlib 3.11.1. Bubblewrap mounted a read-only companion copy, kept the original repositories inaccessible and wrote to separate output destinations. No external acquisition was triggered. An independent network namespace was unavailable. The verification used local environments without the software SIF. The observed versions describe that run.

A/B use archived projections and complementary unit-level checks in F03. C v2 uses archived references and predictions. Its ten fixture outcomes and resource measurements were carried forward. F03 reproduced the native `eligible_without_mt_contributor` guard for C, with no C subject-position variant calls. Figure comparisons used the underlying source tables. PHFinder, Castillo and Tracy remain available for aggregate inspection. Historical alignments were not regenerated, and full historical execution was outside the verification scope.

The executed snapshot is the original S04 companion, with manifest SHA-256 `dad45179048e09898e09a7b3626a3e7b515a3df0793b6bd6db3e889dd3f37706`. The current manifest records a subsequent documentation revision. The verification report, comparison table and execution manifest are the S04-B provenance records. The local working archive remains separate from the public companion.

## Locate historical execution material

- **A/B**. The historical circular entry point is `benchmark/scripts/evaluate_circular_level_a.py`. It requires complete pre-circular preparation and observation markers, the historical SIF and a fresh results tree. The prepared recalculation uses the final projection. The original mitochondrial CLI is `bash bin/run_alignment.sh <rCRS.fasta> <trimmed.fasta> <output.paf> <metadata.tsv>`. See the native representation record.
- **C v2**. The [archived snapshot](../environments/kaggle-v2/payload-provenance.json) identifies code, inputs and tool locks by ZIP member. The original runner exposed `python run.py <output-dir> --reference-root <mounted-reference-dir> --rscript <Rscript> --kaggle-package <package-dir>`. The packaged source retains its exact arguments and cloud guards. The original submission receipt, private mounting and original cloud identity are outside this package. Independent reference regeneration would require the full source-selection inputs, original search artifacts and runtime.
- **External validation**. Acquire the applicable access and reuse permissions. PHFinder uses `benchmark/scripts/fetch_phfinder_dataset.sh` and `benchmark/scripts/prepare_phfinder_dataset.R` for preparation. The historical locked evaluation starts at `Rscript benchmark/scripts/evaluate_locked_phfinder_test.R` after recovering the checksum-locked split, truth, scope and trace projections. Castillo uses `Rscript benchmark/scripts/run_castillo_frozen_v3.R` with the original locks, input artifacts and environment. Both commands target their historical results locations. Consult their source in an isolated working copy after obtaining the required data and locks.
- **Tracy 0.9.1**. For one acquired trace, the archived command pattern is `tracy align -r "$reference" -o "$run/align" "$trace"` and `tracy decompose -r "$reference" -v -o "$run/decompose" "$trace"`, then `bcftools view --no-version -Ov "$run/decompose.bcf"`. The cohort comparisons also required exact source metadata, the execution manifests and the coordinate adapter. Those comparisons cannot be regenerated from the aggregates alone.

See [data availability](../DATA_AVAILABILITY.md) for reference downloads, hashes and sizes. Run historical executors only in isolated working copies with fresh output directories.
