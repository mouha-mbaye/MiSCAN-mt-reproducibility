# Reproduction environments

The default MiSCAN-mt runtime and the historical environments are documented separately in [the versions table](../SOFTWARE_VERSIONS.tsv). Preserve the stated R and dplyr versions for the eligibility and ablation harnesses. The companion candidate's Apptainer recipe pins the analytical R stack. The replay uses Python 3.11+ with openpyxl, PyYAML, NumPy and Matplotlib. Python's standard library is enough to verify the package.

The C v2 payload includes explicit Linux x86_64 R and GNU time environment lists. Its native record measures wall time with GNU time `%e` and peak RSS with `%M` in Linux kB. The nuclear stage ran for 29.89 seconds and recorded 11,165,764 kB peak RSS, approximately 10.65 GiB. These are observations on the original environment. The GRCh38 archive, extracted FASTA and index occupied about 0.91, 2.92 and 8.09 GiB before temporary space. The recalculation uses archived PAFs.
