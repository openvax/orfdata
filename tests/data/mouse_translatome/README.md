# Wang et al. 2021 Mouse Developmental Translatome Fixtures

Compact slices extracted from open-access primary sources:

- `e15_rna_tpm.txt.gz`, `e15_ribo_tpm.txt.gz`, `p42_rna_tpm.txt.gz`,
  `p42_ribo_tpm.txt.gz`, and `series_matrix.txt.gz` (NCBI GEO `GSE94982`,
  public domain): 4 real GENCODE M18 mouse genes (`Gnai3`, `St18`, `Klf7`,
  `Rb1cc1`) across E15.5 embryonic and P42 adult Brain and Heart (2 replicates).
- `supplemental_files.zip` (`PMC8216458`, CC-BY-4.0): `Table S7-R1.xls` slice
  with 1 mouse uORF (`St18`), 1 mouse dORF with `MS_evidence=YES` (`Klf7`),
  and 1 lncRNA-derived smORF (`Abhd1`, host gene outside the coding TPM matrix).
- `maxquant_txt.zip` and `sdrf.tsv` (PRIDE `PXD025201`, CC0 1.0 Public Domain):
  4 MaxQuant protein groups (quantified, zero-containing, reverse decoy, and
  potential contaminant) across 8 Brain LC-MS/MS runs (E15.5 and P42, 2
  biological replicates x 2 technical replicates; Heart intentionally absent).
