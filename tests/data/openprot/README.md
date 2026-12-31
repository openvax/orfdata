# OpenProt mouse fixtures

Real source slices for `tests/test_openprot.py`. They are factual extracts for
testing the importer, not a catalogue release.

`mouse-openprot-2_2-altprots+isoforms-min_2_pep-GRCm39.106.{tsv,bed,fasta}.zip`
hold 16 rows, for eight accessions, from OpenProt 2.2's mouse
`altprots+isoforms-min_2_pep-GRCm39.106` downloads, with the original member
names, header and row order. They are TSV lines 2, 4, 11, 12, 69, 1992,
2981–2983, 3882, 3883 and 5277–5281, and the FASTA entries naming those
accessions. The full archives' SHA-256 are pinned in
`orfdata/data/catalogs.json` (the TSV's, `4b4f4660…`, matches the one recorded
in issue #18). The accessions cover:

- a plus-strand novel isoform (II_085990, Rab1a);
- a minus-strand isoform with 15 coding exons and translation evidence (II_912148);
- one AltProt at two chrY loci (IP_824771);
- one path on transcripts of three overlapping genes, plus RefSeq rows (IP_1064920);
- an accession whose sequence is under another FASTA entry's `PA=` alias (II_1000149);
- an accession with only RefSeq rows (IP_957586);
- an ORF on a TEC transcript that Ensembl's cDNA/ncRNA files leave out (IP_825804).

`ensembl106.gtf.gz` holds the Ensembl 106 GRCm39 GTF lines (gene, transcript,
exon, CDS, start/stop codon) for the ten Ensembl transcripts and their genes.
`ensembl106.cdna.fa.gz` holds their entries from Ensembl 106's cDNA and ncRNA
FASTAs; the TEC transcript has none in either. Sources:
<https://ftp.ensembl.org/pub/release-106/>, under Ensembl's
[data use terms](https://www.ensembl.org/info/about/legal/disclaimer.html).

[OpenProt](https://openprot.org/legal) licenses its data under
[CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The mouse, yeast
and human extracts here come from OpenProt 2.2. See
[Leblanc et al. (2024)](https://doi.org/10.1093/nar/gkad1050) for OpenProt 2.0
and [Trifiro et al. (2026)](https://doi.org/10.1093/nar/gkag1212) for OpenProt 3.0.

## Yeast and human fixtures

- `yeast_s288c-openprot-2_2-altprots+isoforms-min_2_pep-R64-1-1.106.{tsv,bed,fasta}.zip`
  contain all six rows (three Ensembl `_mRNA` and three RefSeq assignments) from OpenProt 2.2 S288c,
  paired with `yeast-ensembl106.gtf.gz` and `yeast-ensembl106.cdna.fa.gz` for `YDR176W`, `YLR328W`,
  and `YPL116W` from Ensembl 106 `R64-1-1`.
- `human-openprot-2_2-altprots+isoforms-min_2_pep-GRCh38.106.{tsv,bed,fasta}.zip`
  contain 14 rows covering five accessions: mitochondrial `IP_306399` (`ENST00000361381.2` / `MT-ND4`
  with NCBI table 2 plus non-Ensembl `ND4`), plus-strand spliced `IP_059854` (`MRTO4`), minus-strand
  spliced `IP_057533` (`SSU72`), two-locus `IP_063140` (`OXCT2` and `OXCT2P1`), and RefSeq-only
  `IP_057794` (`MORN1`), paired with `human-ensembl106.gtf.gz` and `human-ensembl106.cdna.fa.gz` from
  Ensembl 106 `GRCh38`.
