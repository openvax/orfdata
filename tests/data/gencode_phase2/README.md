# GENCODE Phase 2 Ribo-seq ORF fixtures

Real source slices for `tests/test_gencode_phase2.py`, extracted unaltered from
the official EMBL-EBI GENCODE Phase 2 Ribo-seq ORF release (GENCODE v45 /
GRCh38) and GENCODE v45 reference files:

- Source portal: <https://www.gencodegenes.org/pages/riboseq_orfs/>
- Phase 2 FTP: <https://ftp.ebi.ac.uk/pub/databases/gencode/riboseq_orfs/phase2/>
- Reference FTP: <https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/>
- Citation: TransCODE consortium, *Nucleic Acids Res.* 2026;54(6):gkag234
  (<https://doi.org/10.1093/nar/gkag234>).
- Terms: EMBL-EBI terms of use (<https://www.ebi.ac.uk/about/terms-of-use/>).

## Contents

- `Ribo-seq_ORFs.primary.{bed,fna,faa}`: 12 real Phase 2 Primary ORFs covering
  `uORF` (`c7riboseqorf56` on `TPST1`, `c1riboseqorf20`/`c1riboseqorf785` on
  `CENPS`, `c14riboseqorf406` on `KHNYN`), `uoORF` (`c10riboseqorf108` on
  `BBIP1`), `intORF` (`c14riboseqorf1046` on `AHNAK2`), `dORF`
  (`c1riboseqorf1526` on `GNG5`, `c1riboseqorf876` 1-aa `ATGTGA` start-stop on
  `CAMK2N1`), `doORF` (`c11riboseqorf179` on `PHLDA2`, renamed from Phase 1
  `c11norep16`), `lncRNA` (`c16riboseqorf147` on `CENPBD1P`), and raw `PT`
  (`c1riboseqorf784` on `CENPS`, `c7riboseqorf955` on `PEG10`). Includes `ATG`,
  `GTG`, `AAG`, `AGG`, and rare `TGG` starts, single- and multi-exon models on
  both strands, multi-ORF transcripts (`CENPS`, `PEG10`), multi-transcript ORFs
  (`BBIP1` on 8 transcripts, `GNG5` on 4 transcripts), Phase 1
  exact/renamed/reclassified/split lineage cases, and a 1-aa start-stop ORF.
- `Ribo-seq_ORFs.comprehensive.{bed,fna,faa}`: the same 12 Primary ORFs plus 3
  Comprehensive-only `PEG10` ORFs (`c7riboseqorf952` `CTG` `uORF`,
  `c7riboseqorf953` raw `CDS` `GTG`, and `c7riboseqorf954` `GTG` `uORF`).
- `gencode.v45.fixture.gtf.gz` and `gencode.v45.fixture.transcripts.fa.gz`: exact
  GENCODE v45 GTF and transcript FASTA slices for all 56 transcripts of the 10
  host genes (`AHNAK2`, `BBIP1`, `CAMK2N1`, `CENPBD1P`, `CENPS`, `GNG5`,
  `KHNYN`, `PEG10`, `PHLDA2`, `TPST1`).

Full source SHA-256 and MD5 pins live in `orfdata/data/catalogs.json`.
