# ORFs and evidence

The bundled human catalogue is the
[GENCODE Ribo-seq ORF](https://www.gencodegenes.org/pages/riboseq_orfs/)
Phase 1 set: 7,264 GRCh38 ORFs that ribosome-profiling studies found translated
but that the reference annotation (GENCODE v35) did not annotate as proteins.
2,186 also have supporting MS peptides. "Noncanonical" is relative to an
annotation and transcript: in Ensembl 115, 34 of the 7,108 ORFs that bind encode
a protein identical to an annotated ENSP, and an ORF can be annotated in one
transcript model but not another. The catalogue is source-backed; it does not
discover every possible ORF. The larger GENCODE Phase 2 Primary (10,127) and
Comprehensive (28,359) sets on GENCODE v45 are registered as optional buildable
catalogues ([Optional ORF catalogues](catalogs.md#gencode-phase-2-ribo-seq-orfs-optional)),
keeping Phase 1 unchanged as the offline default. Most users start with a
[reference proteome](proteome.md) or `extra_orfs(genome)`; this page describes
the objects and evidence underneath. Its examples continue the Python session
from the [home page](index.md), where
`genome = EnsemblRelease(115, species="human")`.

## ORF categories

Each ORF keeps its source category verbatim as `orf_type`. The terms follow
[Mudge et al. 2022, Table 2](https://pmc.ncbi.nlm.nih.gov/articles/PMC9757701/#T2):

| `orf_type` | Position |
| --- | --- |
| `uORF` | Within the 5′ UTR of a protein-coding gene's transcript |
| `uoORF` | Begins in the 5′ UTR and overlaps the annotated coding sequence in a different frame |
| `intORF` | Entirely within the annotated coding sequence, in a different frame |
| `dORF` | Within the 3′ UTR |
| `doORF` | Begins within the annotated coding sequence and ends in the 3′ UTR, in a different frame |
| `lncRNA` | On a transcript annotated as a long noncoding RNA |
| `processed_transcript` | On a transcript annotated as `processed_transcript`, with no annotated protein |

The category, the host transcript's biotype and the evidence are separate
properties. The category describes the source's annotation; a bound ORF's
`transcript.biotype` describes the annotation you loaded. In Ensembl 115, for
example, most `processed_transcript` ORFs are on `protein_coding_CDS_not_defined`
or `retained_intron` transcripts, and 48 uORFs are on nonsense-mediated-decay
transcripts. One RNA can carry several ORFs.

## Objects and queries

A `TranscriptORF` is one ORF placed on one RNA, including its ordinary annotated
CDS, catalogue ORFs, and source-defined ORFs. It connects the coding sequence and
protein to that RNA's coordinates for variant interpretation, RNA evidence and
proteome export. The RNA may be a PyEnsembl transcript or a `SourceRNA`, and one
RNA may carry several ORFs. Canonical transcript selection is independent of the
ORF placement. `ReferenceORF` is the same class under its original name. Each has:

- `kind`: `"annotated"` for an annotated CDS, `"extra_orf"` for a catalogue or
  source-defined ORF.
- `record`: optional catalogue provenance. An annotated CDS or an ORF constructed
  with `TranscriptORF.at` has `record=None` and is still a valid `TranscriptORF`.
- `orf_id`: the source ORF ID, or the versioned protein ID of an annotated CDS.
- `start` and `end`: Python slice coordinates into the transcript's spliced
  sequence, so `transcript.sequence[orf.start:orf.end] == orf.coding_sequence`.
  The coding sequence includes the stop codon when there is one. The genomic
  path is in `coding_blocks`, 1-based and inclusive.
- `transcript`, `transcript_id`, `gene`, `gene_id` and `gene_name`: the
  transcript carrying the ORF and its gene in the annotation you loaded.
- `source_transcript_id`, `source_gene_id` and `source_gene_name`: what the ORF's
  source says, and `on_source_transcript`: whether this is that transcript.
- `protein_sequence`, `orf_type`, `model` and `evidence`. An annotated CDS has
  no `orf_type`, `model` or evidence of its own.
- `start_complete` and `stop_complete`: independent `True`, `False` or `None`
  (unknown) boundary states. `coding_phase` is the number of leading bases before
  the first complete codon, or `None` if the frame is unknown. For an annotated CDS,
  `equivalent_ids`: other annotated proteins with the identical placement.

A catalogue ORF is checked strictly: the assembly, available species information,
the full spliced coding path, the protein sequence and the terminal stop must
all match. An annotated CDS is taken as the annotation defines it, with the
annotation's protein. Annotations include selenoproteins and CDSs without
marked start or stop codons, so translation is not re-checked;
`start_complete` and `stop_complete` report what the annotation marks.

For a source-defined fragment, `TranscriptORF.at(rna, start, end=end, phase=phase,
start_complete=False, ...)` retains its exact interval on the parent RNA. Phase
is 0, 1 or 2 leading bases (INSDC `codon_start - 1`). Leading and trailing partial
codons remain in `coding_sequence` and `coding_positions`; the protein contains
only translated complete codons. A known local frame does not imply a known
initiation site. Pass `None` for an unknown start or stop boundary. Supplied
protein sequences and known stop declarations are checked against the interval.

`TranscriptORF.from_dict(orf.to_dict(), rna)` restores the placement against an
explicitly supplied RNA, checking its identity, reference, coding path and
sequence fingerprints. It preserves source evidence and optional catalogue
provenance.

Every `to_dict()` export includes `resolved_transcript.contig` and
`resolved_transcript.strand`, including annotated CDSs and `TranscriptORF.at`
placements whose `model` and `record` are `null`. These fields describe the RNA
actually carrying the ORF, preserving its contig spelling and `+`/`-` strand;
they do not substitute the original source model's locus. Unknown `SourceRNA`
locus values remain `null`, so unknown orientation is explicit. Saved results can be
interpreted without reloading a reference sequence.

These are additive fields in `orfdata.transcript_orf.v1` as of 0.42.1. The reader
accepts older v1 exports where they are absent. If a field is present, including
an explicit `null`, it must match the supplied carrier RNA during replay.

```python
from orfdata import extra_orfs

orfs = extra_orfs(genome)  # Every catalogue ORF, on every transcript carrying it.
tpst1 = genome.transcript_by_id("ENST00000304842")
for orf in orfs.for_transcript(tpst1, include_annotated=True):
    print(orf.kind, orf.orf_id, orf.orf_type, orf.start, orf.end, len(orf.equivalent_ids))
```

```text
extra_orf c7riboseqorf56 uORF 149 269 0
annotated ENSP00000302413.5 None 290 1403 21
```

Results come in RNA order: the uORF ends 21 bases before the annotated CDS
starts, and 21 other proteins share TPST1's annotated placement exactly.
Another transcript's CDS is listed only when this RNA encodes the same ORF. A
CDS without a marked start or stop codon, such as a fragment on a truncated
transcript, is listed only when this RNA continues identically beyond that end;
otherwise translation would read on. Two such TPST1 fragments are not listed here. `annotated_orfs(transcript)` gives just the annotated ones;
`TranscriptORF.from_annotation(transcript)` gives one transcript's own CDS.

`orfs.overlapping(contig, start, end, genome_build=...)` finds ORFs whose coding
path overlaps a 1-based inclusive genomic interval; introns between coding
blocks don't count. Add `include_initiation_context=True` to include an ORF's
spliced start flanks, for example for a Kozak-position variant. Flanks come
from the transcript each placement is on (`orf.initiation_context`), since
transcripts sharing a coding path can differ upstream of the start codon.

### Transcripts carrying an ORF

An ORF is placed on every transcript that contains its exact spliced coding path
and translates to its protein, not only on the transcript its source names. In
Ensembl 115 the bundled ORFs have 67,529 such placements; only 1,314 ORFs are
carried by a single transcript. `on_source_transcript` marks the one the source
names. Another carrying transcript is not evidence that the ORF is translated
from it, and the ORF's `evidence` is the same on every placement.

`orfs.source_failures` lists ORFs whose source transcript is absent from this
annotation or no longer carries them, with the reason. Most are still placed
elsewhere: of 156 such ORFs in Ensembl 115, only the 25 in `orfs.excluded` are
carried by no transcript. `record.bind(transcript)` still binds strictly to
the source's transcript.

Annotated CDSs can also lie in other transcripts. MIURF's CDS sits in the
"5′ UTR" of MIEF1's mRNA, for example, and SNURF's in SNRPN's:

```python
mief1 = genome.transcript_by_id("ENST00000325301")
for orf in orfs.for_transcript(mief1, include_annotated=True):
    print(orf.kind, orf.orf_id, orf.source_gene_name, orf.start, orf.end, orf.on_source_transcript)
```

```text
extra_orf c22riboseqorf42 MIEF1 72 132 True
annotated ENSP00000490747.1 MIURF 176 389 False
annotated ENSP00000327124.2 MIEF1 487 1879 True
extra_orf c22norep69 MIEF1 527 677 True
```

MIURF's protein keeps its own ID and gene while sitting on MIEF1's RNA, so it is
not mistaken for a new protein. The [examples](examples.md) cover non-AUG starts,
recoded stop codons, frameshifts, circular RNAs, precursor products and IRES
elements.

### Catalogue records

`load_catalog()` loads the bundled human records offline using only the Python
standard library; like PyEnsembl, it defaults to `species="human"`.
`catalog.for_transcript(transcript)` binds the catalogue ORFs on one
transcript. To inspect source records without a genome:

```python
from orfdata import load_catalog

catalog = load_catalog()
records = catalog.query(gene="TPST1", evidence="ms")
```

## Score a start codon

Given the zero-based offset of a proposed start in transcript-oriented DNA
or RNA, `score_start_codon_context` evaluates that site. The default model
uses an offline table of measured AUG contexts.

```python
from orfdata.translation_initiation import annotate_initiation_context, score_start_codon_context

score = score_start_codon_context("AACAUCAUGUG", 6)
assert (score.value, score.lower_bound, score.upper_bound) == (101, 93, 110)
context = annotate_initiation_context("AACATCATGTG", 6)
assert context.initiation_efficiency.efficiency == score.value

cug = score_start_codon_context("AACAUCCUGUG", 6)
assert cug.value is None
assert cug.unavailable_reason == "non_aug_codon"
```

CUG (CTG in DNA) can be a candidate start even though the Noderer assay
used AUG. The default scorer also reports a missing value when fewer than
six bases upstream or two downstream are available, or when the window
contains ambiguous bases. A missing score carries no evidence against
initiation at that position. An offset outside the sequence or an incomplete
codon raises `ValueError`.

To use [another model](initiation-models.md#compare-optional-start-site-scores),
pass it as `scorer=`. Each model determines which codons it supports.
Custom scorers receive the full sequence in the DNA alphabet, the offset,
the DNA codon and the genetic code number. They can return a `SiteScore` or
abstain by returning `None`. The CLI command `orfdata initiation AACAUCAUGUG 6`
uses the same default table.

The `noderer2014` model uses all 65,536 entries from
[Noderer et al., Supplementary Table S2](https://doi.org/10.15252/msb.20145136).
Estimates and 95% bounds are relative mammalian reporter units and may
exceed 100. They describe local sequence preferences. The model does not
resolve competition between starts, measure translation in the provided
sample or establish applicability to other species or organelles. To compare
competing initiation sites, non-AUG starts, uORFs, and paired allele changes
across a mature transcript, see
[Transcript-wide initiation models](initiation-models.md) (`orfdata.translation_initiation`).

## Identifiers

Bundled ORF IDs are the source's GENCODE Phase I IDs. They start with the
chromosome: `c7riboseqorf56` is on chromosome 7. The 3,085 `c…riboseqorf…`
ORFs were detected in two or more ribosome-profiling studies, and the 4,179
`c…norep…` ORFs in one. They are not Ensembl stable IDs.

Each record names one host transcript (`transcript_id`, an unversioned ENST)
and that transcript's gene (`gene_id`, an ENSG), as validated against Ensembl
101. For an ORF on an mRNA, this is the gene of the transcript's annotated
protein. Later releases can change both: of the 7,108 ORFs that bind to Ensembl
115, 87 host transcripts now belong to a different ENSG and 796 gene symbols
changed. A bound ORF's `gene_id`, `gene_name` and `transcript` describe the
genome you loaded; `orf.model` keeps the source's labels. In
`extra_orfs(genome)`, `for_gene` matches genes in the loaded annotation, or the
source's labels with `source=True`. `for_transcript` and `for_gene` reject a
transcript or gene from another reference, and a versioned Ensembl ID must match
the loaded version.

The host is one of possibly several transcripts that carry the same ORF; see
[transcripts carrying an ORF](#transcripts-carrying-an-orf).

## Evidence

Use `orf.evidence.has_evidence("ribosome")` (or `"riboseq"`), `"proteomics"` (peptides from
digested cellular proteins), `"immunopeptidomics"` (peptides eluted from MHC
molecules; HLA in human), or `"ms"` (any supporting MS observation). Source
observations whose MS assay type is unspecified remain labelled
`"ms_unclassified"`. Catalogues from before 0.28.0 say `"shotgun"`, `"mhc"`
and `"hla"`; they load with the current names.

```python
orf.evidence.has_evidence("ms", require_unique=True, require_reviewed=True)
```

This requires a supporting spectrum review and a single protein mapping
**within that source's search scope**. It does not imply uniqueness across every
possible protein. Inspect `orf.evidence.peptides` for peptide sequences, source
accessions, matching intervals, mapping counts and review quality. Missing counts
remain unknown; low or mixed spectrum reviews do not count as supporting MS.

`has_evidence` and `catalog.query(evidence=...)` also take rules that set
Ribo-seq and MS stringency separately, such as
`RiboSeq(min_studies=2) & MS(min_peptides=2)`; see
[Build a reference proteome](proteome.md#separate-ribo-seq-and-ms-stringency).

Some sources provide only aggregate support counts. `EvidenceSummary` keeps the
native metric, definition, value, source/release, source checksum and explicitly
scoped entity. For example, [OpenProt's native metrics](https://api.openprot.org/api/2.0/SC/downloads/yeast_s288c-openprot-2_2-altprots+isoforms-min_2_pep-R64-1-1.106.tsv.readme.html)
include an MS score that sums study-specific unique-peptide
counts; it is neither global peptide uniqueness nor protein abundance. Its
translation score counts studies with significant translation detection.
`None` means unknown and remains distinct from a reported zero.

Positive summaries in `orf.evidence.summaries` can satisfy general evidence
queries. To require actual peptide records or named ribosome studies, use:

```python
orf.evidence.has_evidence("ms", require_resolved=True)
catalog.query(evidence="ribosome", require_resolved=True)
```

The CLI uses `--evidence ms --require-resolved`. The `orfdata` query command
also takes the Ribo-seq and MS requirements of
[`orfdata proteome`](proteome.md#command-line):

```sh
orfdata query --min-ribo-seq-studies 2 --min-ms-peptides 2 --format tsv
orfdata query --gene TPST1 --min-ribo-seq-studies 2 --min-ms-peptides 1 --either
```

Uniqueness and review filters
always require resolved peptide observations. Summaries never create peptide
sequences, residue coverage, retained variant peptides or mutant-translation
evidence. Their protein checksum and species/reference checks prevent attaching
them to a different protein or incompatible source context.

A sequence-level summary may have several transcript assignments. Those records
share the summary's `key`; `catalog.evidence_summaries` returns each native metric
once and rejects conflicting facts for the same identity. Native accession
aliases must be resolved explicitly by the source adapter. Counts from different
metrics and sources are not summed, and a later peptide-resolved snapshot is not
an additional independent experiment merely because it has more detail.

The [OpenProt catalogues](catalogs.md#mouse-orfs-from-openprot) use these
summaries across mouse, human (`openprot-human`), and budding yeast
(`openprot-yeast`).

The distinction between translation, peptide detection and functional protein
evidence follows the [TransCODE study](https://www.nature.com/articles/s41586-026-10459-x).
For the full curated 2026 TransCODE non-HLA digest tables (516 peptides / 183 ORFs),
un-pooled run/sample-level HLA observations (51,179 run observations linked to
3,116 pooled HLA peptides and 1,785 ORFs), synthetic-peptide validation (Table S4),
annotation and `peptidein` outcomes (Table S12, 121 peptideins), and PRIDE
`PXD066599` targeted PRM light-transition areas, build the local `transcode-human-ms-evidence`
dataset (`orfdata datasets build transcode-human-ms-evidence`; built locally from
pinned sources because the Nature supplementary workbooks are CC BY-NC-ND 4.0 and
not redistributed; inspect offline counts via `transcode_source_coverage()` in
`orfdata.sources.transcode`).
Source evidence stays at its declared ORF or protein-sequence scope. It is not
automatically evidence for another isoform, a mutant protein, a fusion or
another species.

For human smORF RNA-seq, Ribo-seq, and translation-efficiency context across
primary human tissues and cell types, build `chothani-human-smorf-translation`
(`build_chothani()` in `orfdata.sources.chothani`; inspect offline counts via
`chothani_source_coverage()`). It pairs 57 same-specimen GEO RNA-seq/Ribo-seq
replicate libraries (79 Ribo-seq total across 20,423 Ensembl 92 genes) separately
from 11 tissue/cell-type TPM aggregates covering all 7,767 translated smORFs
(retaining all 3,889 non-AUG starts and FANTOM-CAT annotations verbatim), and
keeps externally integrated MS PSMs (614 smORFs, 5,763 PSMs) strictly unpaired
and distinct from whole-cell protein abundance.

For mouse developmental RNA-seq, Ribo-seq, ncORFs, and linked proteomics, build
`wang-mouse-developmental-translatome` (`build_mouse_translatome()` in
`orfdata.sources.mouse_translatome`; inspect offline counts via
`mouse_translatome_coverage()`). It imports `GSE94982` exon-level TPMs across
six C57BL/6 tissues at E15.5 and P42 (22,055 GENCODE M18 / GRCm38 genes, 24
same-specimen RNA/Ribo pairs), 9,555 Ribo-TISH mouse ncORFs from `PMC8216458`
Table S7 (6,702 uORFs, 830 dORFs, 2,023 lncRNA smORFs; 827 with MS flags), and
PRIDE `PXD025201` MaxQuant proteomics covering Brain and Liver only (6,453
protein groups across 16 LC-MS/MS runs, paired at `biological_replicate` with
explicit missing-mate pairings for Heart, Kidney, Lung, and Retina).

## Variants and RNA products

Varcode keeps the reference object alongside its modification:

```python
from pyensembl import EnsemblRelease
from orfdata import load_catalog
from varcode import Variant, annotate_orf_variants

genome = EnsemblRelease(95, species="human")  # already downloaded and indexed
transcript = genome.transcript_by_id("ENST00000304842")
orf, = load_catalog().for_transcript(transcript)
variant = Variant("7", 66205486, "C", "G", genome=genome)
annotation = annotate_orf_variants([variant], orf)
assert annotation.reference is orf
print(annotation.effect)  # P2A in the TPST1 upstream ORF
result = annotation.to_dict()  # reference, evidence and altered products
```

Isovar's `annotate_sv_orf_evidence` attaches the same reference annotations to
reconstructed RNA products and preserves each candidate's RNA support. For
example, the native TPST1 peptide KIILSKISV is absent from the Sid TPST1–CRCP
alternatives, so its MS evidence does not support those altered products.

The reference integration, including strict reference-context validation, is
available in Varcode 10.13.0 and Isovar 1.51.0.

## Data and limits

The bundled human GRCh38 catalogue, dataset `2026-10-11.1`, draws on the
[GENCODE Phase I reference](https://www.nature.com/articles/s41587-022-01369-0),
[TransCODE author exports](https://www.nature.com/articles/s41586-026-10459-x),
and the [community microprotein spectrum benchmark](https://www.nature.com/articles/s41467-025-68002-x).
All 7,264 ORF paths and proteins were checked against Ensembl 101 GTF, coding RNA
and noncoding RNA FASTAs. The 2,186 models with supporting MS observations use
the packaged source-specific filters; this is not a count of proven functional
proteins. Packaged manifests retain source accessions, checksums, licenses,
processing rules and dataset version.

Catalogue models bind as complete ORFs with a terminal stop under NCBI tables
1, 2 or 3 and their initiation codons, or a start codon the model declares with
`start_codon`; see [genetic codes](species.md#genetic-codes). All bundled models
use table 1 and start at ATG. Transcript-boundary contexts can be partial;
initiation efficiency and effects on the main coding region are not established
by these data.

ORFs that a source defines on an RNA rather than in genomic coordinates use
`TranscriptORF.at`: non-AUG starts, fragments without a known start, stop codons
read through, programmed frameshifts (`frameshifts=`), ribosome skipping or
cis-elements (`RecodingEvent`), linked IRES elements (`RNAFeature`,
`import_ires_entries`), precursor products (`ProteinProduct`, `with_products`,
`map_products`, `products_from_genbank`), and ORFs on circular, retained-intron,
edited (`RNAEdit`), fusion (`GenomicSegment`), or sequence-only RNAs
(`SourceRNA`). See the [examples](examples.md). The bundled human GENCODE
catalogue contains none of these non-standard paths, and de novo ORF discovery
remains outside the current API.

`load_uorf_catalog()` preserves Isovar's upstream-only `UORFCatalog` view (3,771
`uORF` and `uoORF` models filtered from the single bundled `orf-evidence`
catalogue, while still reading user-supplied legacy `isovar.uorf_evidence.v1`
files via `load_uorf_catalog(path)`). Both `load_uorf_catalog()` and the
`UORFCatalog` / `UORFRecord` / `UORFPeptide` aliases are deprecated and
scheduled for removal in `orfdata 1.0.0`. Use `ORFCatalog`, `ORFRecord` and
`PeptideEvidence`. When constructing records, supply the species, taxon and source
explicitly. Use `TranscriptORF` for the type previously called `ReferenceORF`.

`load_catalog()` includes other ORF classes. To keep the upstream-only selection
and the original record order, filter both upstream biotypes explicitly.

```python
from orfdata import ORFCatalog, load_catalog

catalog = load_catalog()
upstream = ORFCatalog(
    [record for record in catalog.records if record.biotype in ("uORF", "uoORF")],
    catalog.metadata,
)
```

For optional catalogues, import `CatalogRegistry` from `orfdata.catalogs`.
Use `orfdata.datasets` for `DatasetRegistry` and `orfdata.rna` for `SourceRNA`.
Specialized imports from the package root are deprecated through 0.x.

## Other species

[ReferenceContext and ScopedTarget](species.md) keep taxa, strains, assemblies
and annotation versions separate. Custom genomes without species/taxonomy need
an explicit context when binding; source-pinned contexts require an exact match
for `record.bind(transcript)`. With `any_transcript=True`, as `extra_orfs` uses
to place ORFs by their exact coding path and protein, a record pinned to
another annotation release of the same species, strain and assembly is also
accepted. ORFs on another assembly can be
[lifted over](catalogs.md#every-assembly-of-a-species).

`load_catalog(species="mouse")` returns a species' ORFs: the bundled
catalogue, or those downloaded or built through
[`CatalogRegistry`](catalogs.md), merged when there are several, as mouse's
[three](catalogs.md#mouse) are. `genome_build=` chooses the assembly. It never downloads, and for a
species without a catalogue the error lists the catalogues that exist.

`load_catalog(path)` reads a custom versioned JSON catalogue. Each catalogue is
scoped to one species and assembly; each model records its NCBI taxon, scientific
name, assembly, translation table and source. Human evidence is never transferred
to a mouse ortholog. Mouse ORFs come from OpenProt, Chang et al. and Yang et
al., and each importer is tested with real source rows on real Ensembl
transcripts.

To build a catalogue, create `ORFModel` objects from source coordinates and
sequences, attach source observations with `ORFRecord.from_model(model, evidence)`,
and construct `ORFCatalog(records, metadata)`. Its `to_dict()` produces the
`orfdata.catalog.v1` JSON representation. Genomic coding blocks are 1-based,
inclusive, sorted by genomic position, and include the terminal stop codon.

The mouse catalogues come from pinned importers that check every row's
coordinates and protein; see [Mouse](catalogs.md#mouse). OpenProt 2.2 human and
yeast build-only catalogues are also registered in `CatalogRegistry`.

## Rebuild and verify

From a development checkout with the PyEnsembl dependency installed:

```sh
./develop.sh   # python -m pip install -e '.[dev,docs]'
python -m orfdata.build --source-dir /path/to/sources --prepare-sources \
    --all-orfs --output orfdata/data/orf-evidence
./lint.sh
./test.sh
```

Source preparation downloads pinned public inputs and needs Rscript to extract
the author export. Ordinary queries need neither R nor spreadsheet libraries.
