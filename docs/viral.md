# Viral coding references for human analysis

This page covers ORFdata's GDC viral coding references for human tumour samples: panel coverage, downloading genomes/transcripts/proteins, annotation completeness, and cancer-specific subsets. For adding viral proteins to a host proteome, see [Build a reference proteome](proteome.md#viral-proteomes); for Varcode/Vaxrank integration, see [Downstream tools](downstream.md).

## GDC panel coverage

`gdc-viruses` is ORFdata's default 200-reference human viral collection following the [published `GRCh38.d1.vd1` viral inventory](https://gdc.cancer.gov/system/files/public/file/GRCh83.d1.vd1_virus_decoy.txt) (189 HPV + 11 other viruses; the source URL spells `GRCh83` and is pinned verbatim). Query the bundled offline inventory (`pandas.DataFrame` with provenance in `.attrs`):

```python
from orfdata.viral import viral_panel_coverage

coverage = viral_panel_coverage()            # one row per screened reference
available = viral_panel_coverage(available=True)
missing = viral_panel_coverage(available=False)
print(len(coverage), len(available), len(missing))  # 200 1 199
print(available.iloc[0]["abbreviation"], available.iloc[0]["bundled_reference_id"])
# HPV16 GRCh38.d1.vd1:HPV16
```

Without an installed collection, only bundled HPV16 is available (`200 1 199`); after `orfdata setup --species human` installs `gdc-viruses`, installed rows report `source_cds_installed` (`200 200 0`, first row `CMV ( HHV-5) AY446894.2`; pass `installed=False` for packaged-only). Filter with `available=`, `virus="HPV18"`, or `search="NC_001357"`, or via CLI:

```sh
orfdata viral coverage --available
orfdata viral coverage --missing --virus HPV18
orfdata viral coverage --json
orfdata viral coverage --format tsv > gdc-viral-coverage.tsv
```

- **Audit download (optional):** `orfdata viral inventory download` (Python: `download_viral_inventory(cache_root=...)`) caches the published inventory metadata under DataCache; the inventory itself is bundled offline.
- **Provenance & scope:** preserves GDC names, abbreviations, accessions (often unversioned), and PaVE notes verbatim. `source_cds_bundled` indicates bundled source CDS models (not all possible ORFs/UTRs); `not_bundled` reflects ORFdata coverage only and does not make rows selectable in `viral_references()` or `viral="all"`.

Alongside the inventory, ORFdata packages two offline **source summaries** (checksums and CDS counts, no sequences; rebuilt via `tools/build_reference_ledger.py --source NAME`):

| source summary | rows | records |
| --- | --- | --- |
| [`gdc-grch38-d1-vd1-genbank.tsv`](https://github.com/openvax/orfdata/blob/main/orfdata/data/viral/gdc-grch38-d1-vd1-genbank.tsv) | 200 | the versioned NCBI record behind each inventory accession |
| [`gdc-grch38-d1-vd1-pave.tsv`](https://github.com/openvax/orfdata/blob/main/orfdata/data/viral/gdc-grch38-d1-vd1-pave.tsv) | 189 | the PaVE reference the inventory names for each papillomavirus row |

```python
from orfdata.viral import viral_collection

summary = viral_collection("gdc-viruses").source_summary("pave")
print(summary.at["HPV16", "sequence_md5"], int(summary.at["HPV16", "coding_features"]))
# f2463721818c29998ef5ab917e6df74a 10
```

### What each frame contains

Frame schemas are fixed and tested against `orfdata.viral_coverage.COVERAGE_COLUMNS`, `orfdata.viral_coverage.CONTEXT_COLUMNS`, and `orfdata.reference_ledger.FRAME_COLUMNS`.

`viral_panel_coverage()` — one row per screened reference, default integer index:

| column | dtype | meaning |
| --- | --- | --- |
| `index` | Int64 | the row's 1-based position in the published inventory |
| `name` | str | the virus name as the panel publishes it |
| `abbreviation` | str | the panel's short label, unique within a collection |
| `refseq` | str | the RefSeq accession the panel lists, or `""` |
| `genbank` | str | the GenBank accession the panel lists, or `""` |
| `pave_id` | str | the PaVE reference the panel lists, or `""` |
| `pave_notes` | str | the panel's own note about that PaVE reference |
| `bundled_reference_id` | str | the ORFdata coding reference for this row, or `""` |
| `coding_models` | Int64 | how many source CDS models that reference carries |
| `status` | str | `source_cds_bundled` or `not_bundled` |
| `available` | bool | whether `bundled_reference_id` is set |
| `contexts` | object | tuple of context names this row belongs to |

`collection.source_summary(source)` — one row per entry, indexed by `abbreviation` (only `published` rows populate molecule measurements `length_nt`, `sequence_md5`, `sequence_sha256`, `coding_features`, `taxon_id`):

| column | dtype | meaning |
| --- | --- | --- |
| `index` | Int64 | that entry's position in the inventory |
| `source` | str | which source this row speaks for, e.g. `genbank` |
| `identifier` | str | what the source publishes the entry under, versioned |
| `state` | str | `published`, `unavailable` or `inconsistent` |
| `length_nt` | Int64 | bases in the molecule the source serves |
| `sequence_md5` | str | MD5 of the uppercased sequence |
| `sequence_sha256` | str | SHA-256 of the same bases |
| `coding_features` | Int64 | how many CDS features the source annotates on it |
| `taxon_id` | Int64 | the NCBI taxon the record cross-references, if any |
| `title` | str | the source's own one-line description of the record |

`viral_contexts()` carries `name`, `title`, `description`, `source` (`str`), `references` (row count), and `aliases` (tuple of shorter names).

## Download viral genomes, coding transcripts and proteins

```sh
orfdata download viral --species human
```

- **Install & cache:** included in standard `pip install orfdata` (also installed by `orfdata setup --species human`; skip with `--collections none`). Stores the verified collection under `ORFDATA_CACHE` / OpenVax DataCache (override with `--cache-root DIRECTORY`; refresh/repair with `--force`, which installs a new generation atomically and keeps old copies until `prune_viral_references()`). Look up the active directory via `orfdata data path gdc-viruses`.
- **Target species & collection:** `--species human` names the target analysis species (not an assertion that every record declares a human host). `--collection gdc-viruses` is the default (currently the only published collection; its `cancer-transcriptome-screening` / `cancer` context is descriptive metadata, not a carcinogenicity label).

## How complete is the annotation?

`orfdata viral completeness` (Python: `viral_annotation_survey()`) audits the installed collection offline against the packaged source summary (comparing coding feature counts only where the alternate source publishes the identical molecule):

```sh
orfdata viral completeness                 # the whole collection
orfdata viral completeness --incomplete    # only genomes with a gap
orfdata viral completeness --subset cancer-causing --json
```

```text
gdc-viruses (GRCh38.d1.vd1): 200 genomes, 1758 coding transcripts
fully annotated: 33
with an unnamed gene: 40
with an incomplete transcript: 49
with a spliced transcript: 40
behind the alternate source: 155 genomes, 235 coding features
initiation: alternative 3, atg 1686, declared 1, non_canonical 2, partial 66
```

- **GenBank submission noise:** across GDC papillomaviruses, 42 gene labels describe 8 genes (e.g. `E1^E4`/`E1-E4`/`E1/E4 fusion protein`, `E5_ALPHA`–`E5_BETA`, `X`/`Y`/`Z`, `HpV126gp1`…`gp7`), and 216/1,367 CDS features lack `/gene` (putting names in prose, e.g. HPV42).
- **Curated PaVE alternate:** across 187 published types, PaVE uses 15 gene labels, annotates `E1^E4` and `E8^E2` everywhere, and all 1,582 CDS features start with `ATG` and reproduce their published proteins (184/187 carry `E6 E7 E1 E2 E1^E4 L2 L1`; HPV101/103/108 naturally carry `E10` instead of `E6`). See [Whose annotation each molecule carries](#whose-annotation-each-molecule-carries).

## Reading the source records

`orfdata.genbank` parses GenBank flat files natively and is regression-checked against `gb-io` across the entire downloaded corpus:

```sh
pip install 'orfdata[dev]'
ORFDATA_GENBANK_CORPUS="$(orfdata data path gdc-viruses)/records" \
  pytest tests/test_genbank_equivalence.py
```

Both agree on all 200 records and 1,678 CDS features; ORFdata keeps `order(...)` distinct from `join(...)`, parses EBV's `complement(order(>104408,...))`, and raises on unsupported location forms (`123^124`, `(1.5)`, cross-record coordinates) instead of guessing.

## Cancer subsets

```sh
orfdata viral subsets
orfdata download viral --subset cancer-integrated-driver  # 15 references
orfdata download viral --subset cancer-causing            # 20 references
orfdata download viral --subset cancer-associated         # 37 references
```

- **`cancer-causing` (20):** [IARC Group 1](https://monographs.iarc.who.int/agents-classified-by-the-iarc/) agents.
- **`cancer-associated` (37):** `cancer-causing` + HPV68 (Group 2A), CMV, HIV-2, and 14 Group 2B HPVs.
- **`cancer-integrated-driver` (15):** 12 Group 1 HPVs + HBV, HTLV-1, and MCV.
- **Excluded 163:** 162 other HPVs + SV40; exclusion or IARC Group 3 means unclassifiable, not noncarcinogenic. Unfiltered downloads keep all 200 references.

Installed references keep three separate layers (`genbank/` retains verbatim gzipped NCBI records covered by `SHA256SUMS`; `metadata.json` holds schema, collection, counts, and timestamp):

| Layer | Molecule | Files |
| --- | --- | --- |
| `genome` | DNA | `genomes.fasta`, `genomes.tsv` |
| `transcriptome` | RNA | `transcripts.fasta`, `transcripts.tsv`, `annotation.gtf` |
| `proteome` | protein | `proteins.fasta` |

- **Identifiers:** genome IDs are `accession.version` (also GTF seqname); transcript IDs are `<accession.version>_cds<N>` (one per CDS feature, since the 200 records carry 1,678 CDSs vs only 39 explicit `mRNA` features across 5 records); protein IDs are unique GenBank protein accessions or `<transcript_id>.p`. `transcripts.tsv` records `codon_start`, translation table, exon count, `annotation_complete`, and `partial`.
- **Partial transcripts (78/1,703, omitted start/stop codon rows so effect predictors do not translate them):**
  - **HPV E4/E5:** lack their own ATG (E4 translates from spliced **E1^E4**, `<3332..3619` in GenBank; annotated completely in PaVE).
  - **HIV-1 `pol` (`<1631..4642`):** translated via −1 ribosomal frameshift as Gag-Pol.
  - **EBV repeats (`AJ507799.2`):** BWRF1 and repeat-region genes truncated at collapsed repeat boundaries.
  - **3'-truncated records:** e.g. HPV56 E6 (`102..>566`).
- **Circular-origin repair:** **HBV polymerase** (`2307..>3215` + `<1..1623`) is joined into `join(2307..3215,1..1623)` (2,532 nt / 843 aa, `annotation_source="genbank:origin_join"`) only after verifying whole codons, start/stop codons, no internal stops, and exact end-to-end protein match so PyEnsembl/Varcode handle variants across the origin.
- **Annotation gap fill (`annotation sources: genbank 1678, pave 26`):** three GenBank records annotate zero CDSs — HPV2 (`X55964.1`), HPV8 (`M12737.1`), and IARC Group 1 HPV51 (`M62877.1`). ORFdata fills their 26 CDSs from [PaVE](https://pave.niaid.nih.gov/) only when sequence MD5/SHA-256 and translated proteins match identically (recording `annotation_source`). If PaVE is unreachable or changed, the genome remains unannotated with a summary reason; pass `--no-annotation-fill` (`fill_annotation_gaps=False`) for strict GenBank-only.

### Which molecule a collection carries

When an inventory lists both GenBank and PaVE for a row, ORFdata carries the molecule that `GRCh38.d1.vd1` actually uses — PaVE's sequence for 24/189 HPV rows where GenBank differs (including IARC Group 1 HPV16, HPV18, HPV56, HPV59; 18 marked `Revised` in `PaVE Notes`; the other 163 are identical). For HPV16, PaVE `HPV16REF` (7,906 nt, 10 complete CDSs including spliced **E1^E4**, **E8^E2**, **E6\***, and canonical 83-aa E5) matches the pinned GDC MD5 (`f2463721818c29998ef5ab917e6df74a`), whereas `K02718.1` is 7,904 nt with partial E4/E5 — ensuring `GRCh38.d1.vd1` variant coordinates align.

Decisions are made offline from the source summary and verified by checksum before writing (`genome_source`, `alternate_source`, `alternate_id`, `alternate_sequence`; reported by `orfdata viral summary`):

```text
annotation sources: genbank 1520, genbank:origin_join 1, pave 237
genome sources: genbank 176, pave 24
```

Pass `--inventory-molecules` to keep every row on its first-listed inventory accession; unreachable or mismatched alternates fall back to the inventory record with a recorded reason.

### Whose annotation each molecule carries

By default ORFdata keeps each inventory submission's own CDS annotations (filling only the 3 unannotated records from PaVE; only 3/189 GenBank HPV records annotate a spliced product). Pass `--alternate-annotations` to substitute PaVE's CDS features wherever PaVE publishes the *identical* molecule with more coding features — keeping the genome FASTA unchanged while updating 155 genomes (+235 coding features, mostly spliced **E1^E4**/**E8^E2**) under PaVE gene naming. Preview changes offline with `orfdata viral completeness`. (Using PaVE genomes for a different molecule is a separate registry collection.)

### How translation starts, and where it is not straightforward

`transcripts.tsv` records `codon_start` (matching GTF frame), `start_codon`, and `initiation`:

| `initiation` | meaning |
| --- | --- |
| `atg` | the canonical initiation codon |
| `alternative` | another initiation codon of the same genetic code, such as `CTG` |
| `declared` | neither, and the source declares the initiator with `transl_except` |
| `non_canonical` | not an initiation codon, and nothing declares it |
| `partial` | the 5' end runs past the record, so there is no start codon to read |
| `unknown` | the source names a genetic code ORFdata does not carry |

- **GDC counts:** `atg` 1,686, `partial` 66, `alternative` 3, `non_canonical` 2 (HPV63/HPV65, noted by submitters as conceptual-translation conflicts), `declared` 1 (CMV `UL30A` `ACG` start with `/transl_except=(pos:complement(38131..38133),aa:Met)`).
- **Initiator residue & IRES:** `proteins.fasta` is authoritative for the N-terminal methionine (`agrees_with` enforces this when checking translations). IRES recruitment is orthogonal to CDS boundaries (no GDC record annotates an IRES).
- **Recoding:** `recoding` flags `ribosomal_slippage` on HTLV-1 `gag-pro` and `gag-pro-pol` (reused slippage base in joined exons; proteins are exact, though a variant on the reused base reports exon loss under non-overlapping GTF exon rules).

Python API for cached downloads, offline opens, subsets, PyEnsembl integration, summaries, and unified discovery:

```python
from orfdata.viral import (
    ViralReferenceFiles,
    download_viral_references,
    open_viral_references,
    select_viral_references,
)

references: ViralReferenceFiles = open_viral_references(
    download_if_missing=True,
    species="human",
)
print(references.genome_fasta)
print(references.transcript_fasta, references.protein_fasta, references.annotation_gtf)
print(references.genome_count, references.protein_count)  # 200 1758
print(references.collection, references.contexts)

for layer in references.layers:  # genome, transcriptome, proteome
    print(layer.name, layer.molecule, layer.records, layer.fasta)

# Later, reopen the verified cached files without a network request.
references = open_viral_references(species="human")

# The explicit downloader is equivalent to download_if_missing=True.
references = download_viral_references(species="human")

# A named subset reuses the installed collection and can fetch it on demand.
cancer = select_viral_references(
    subsets=["cancer-causing"],
    species="human",
    download_if_missing=True,
)
print(cancer.protein_fasta)
```

```python
from orfdata.viral import viral_genome

genome = viral_genome(references)
print(genome.transcript_by_id("AY446894.2_cds1").protein_sequence)
```

```sh
orfdata viral summary
orfdata viral summary --subset cancer-causing --json
```

```python
from orfdata.viral import viral_reference_summary

summary = viral_reference_summary(subsets=["cancer-causing"])
print(summary["genome_count"], summary["transcript_count"])
print(summary["complete_transcript_count"])
```

```sh
orfdata download list
orfdata download list --kind viral --species human
orfdata download status
orfdata download list --missing
```

Use `--json` / `--verify` or Python `list_data()`. Downloading the GDC collection makes all 200 installed GDC references discoverable through `viral_references()`, enriched by exact genome SHA-256 with the curated host, ICTV taxonomy, alias, cancer-evidence, and INSDC polyprotein product tables below.

## Curated host associations, ICTV taxonomy, and non-GDC HDV

`viral_taxonomy()` returns offline curated host-association, ICTV species, genus, cancer-evidence, alias, and source-caveat metadata for all 200 historical `GRCh38.d1.vd1` GDC entries plus separately qualified non-GDC references such as **HDV** (`NC_001653.2`, IARC Group 1, absent from the historical GDC inventory):

```python
from orfdata.viral import viral_orfs, viral_reference, viral_references, viral_taxonomy

# Curated offline metadata for all 200 GDC entries + non-GDC HDV (201 rows)
tax = viral_taxonomy()
print(viral_taxonomy(host="macaque")[["virus_type", "ictv_species", "host_taxon_ids"]])
# SV40  Betapolyomavirus macacae  9544 (natural host Macaca mulatta; NOT human)
print(viral_taxonomy(host="chimpanzee")[["virus_type", "host_taxon_ids", "panel"]])
# HBV (9606,9598), HTLV-1 (9606,9598), HDV (9606,9598, non-GDC)

# Bundled offline coding references: HPV16 (NC_001526.4 & GDC) and non-GDC HDV (NC_001653.2)
references = viral_references(host="human", group="HPV", virus_type="HPV16")
print([(r.id, r.coding_models) for r in references])
# [('NC_001526.4', 9), ('GRCh38.d1.vd1:HPV16', 9)]

hdv = viral_reference("NC_001653.2")  # circular minus-sense RNA: S-HDAg + ADAR1-edited L-HDAg
for orf in hdv.orfs:
    print(orf.orf_id, orf.transcript.gene_name, len(orf.protein_sequence), orf.recoding_events)
```

```python
from pyensembl import EnsemblRelease
from orfdata import Proteome

genome = EnsemblRelease(115, species="human")  # Already installed with pyensembl install.
combined = Proteome.build(genome, nc_orf_sources="all", viral=["HPV16", "HDV"])
combined.write_fasta("human-hpv16-hdv.fasta")
```

- **Lazy immutable models:** `viral_references()` returns `ViralReference` objects (`.dna` and `.orfs` load lazily; `ref.to_dict()` serializes metadata without loading DNA/ORFs; `viral_reference_sequence(id)` returns forward T-alphabet DNA or raises `ValueError`). Select by exact ID (not index), since placements have different coordinates. `viral="all"` chooses the native ID per distinct human-associated bundled viral protein set ([Build a reference proteome](proteome.md#viral-proteomes)). Curated installed GDC references with verified source hashes and curated `HostAssociation` entries can also be passed to `Proteome.build(..., viral=ref)` while uncurated, unknown-host (`HPV-mRTRX7`), or non-human-host (`SV40`) references fail closed.
- **Taxonomy, hosts, and cancer evidence:** `host` accepts species names (`"human"`, `"macaque"`, `"chimpanzee"`) or positive NCBI taxon IDs (`9606`, `9544`, `9598`). Each `HostAssociation` records `evidence_kind` (`documented_curated`, `isolation_host`, or `experimental`) separately from the virus's `taxon_id`, ICTV `species`, `genus`, convenience `group`, `aliases` (such as `chrEBV` for EBV), and `cancer_evidence` (preserving IARC Group 1 vs Group 2B CMV vs Group 3 SV40, and direct viral drivers such as HTLV-1 vs HIV immunosuppression). Pending `HPV-m*` isolates remain `taxonomy_status="pending_classification"`, and `HPV-mRTRX7` keeps `host_taxon_ids=()` rather than guessing human from its name or GDC inclusion.
- **Polyprotein processed products:** Installed GDC HCV-1, HCV-2, HIV-1, and HTLV-1 precursor ORFs attach verified INSDC `ProteinProduct` slices matched by exact `(genome_sha256, protein_sha256)` (`orf.products` and `orf.map_products(...)`).
- **Exact BAM binding:** bind against the actual alignment-reference DNA (hash- and coordinate-checked; raises `ValueError` on mismatch rather than transferring by contig name):

```python
orfs = viral_orfs(alignment_reference_dna, contig="HPV16")
```

- **Model semantics & boundaries:** `viral_orfs()` returns `SourceRNA`/`TranscriptORF` models (`orf_type="reference_CDS"`, internal `kind="extra_orf"` meaning external to PyEnsembl, validated by `TranscriptORF.at()`, CDS-only without UTR assertions or inferred Ribo-seq/MS evidence). Isovar owns sample RNA reconstruction and read evidence; ORFdata does not assemble RNA, infer abundance, or claim viral tumour causality. See [`orfdata/data/viral/NOTICE.md`](https://github.com/openvax/orfdata/blob/main/orfdata/data/viral/NOTICE.md) for attribution and rebuild steps.
