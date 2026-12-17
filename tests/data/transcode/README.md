# TransCODE MS offline test fixtures

License-clean fixtures for `tests/test_transcode.py`:

- `PXD066599_ZenoTOF8600.xlsx` and `PXD066599_OrbitrapAstral.xlsx`: unaltered
  Skyline PRM workbooks from PRIDE `PXD066599` (Creative Commons Public Domain
  CC0 1.0, <https://www.ebi.ac.uk/pride/archive/projects/PXD066599>).
- `run_counts_slice.tsv`: real run-level HLA peptide count rows for `KIILSKISV`
  (`TPST1` `c7riboseqorf56`) and `EAGGSEAATAR` (`c10norep59` / `c10norep60`)
  extracted from `VanHeeschLab/deutsch_kok_et_al_2024`
  (`raw/peptide_sample_msrun_counts.tar.bz2`, commit
  `b65ae0c09a53e9efe083d806d617581e6139bdde`; MIT License, Copyright (c) 2025
  Leron Kok).

Nature supplementary workbooks (Deutsch et al. 2026,
`doi:10.1038/s41586-026-10459-x`) are licensed under CC BY-NC-ND 4.0 and are
never redistributed here; `tests/test_transcode.py` generates minimal
schema-exact test workbooks in a temporary directory for those parsers. Full
upstream SHA-256 pins live in `orfdata/data/datasets.json`.
