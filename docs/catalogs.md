# Optional ORF catalogues

The bundled human catalogue opens offline via `load_catalog()`. `CatalogRegistry` manages additional versioned catalogues with the same discovery, download, build, and offline-open workflow as `DatasetRegistry`. Once installed, `load_catalog(species=...)`, `extra_orfs(genome)`, and `Proteome.with_nc_orfs("all")` automatically merge every catalogue for that species (native on the requested assembly, or lifted via pinned chains; see [details](#every-assembly-of-a-species) and [merging catalogues](proteome.md#merging-catalogues)). Pass `load_catalog(species=..., registry=...)` as `nc_orf_sources=` for a custom registry; query results still bind to PyEnsembl transcripts via `ReferenceORF`.

| Species | Catalogues | ORFs |
| --- | --- | ---: |
| Mouse | [OpenProt's MS-supported ORFs](#mouse-orfs-from-openprot), [Chang et al.'s](#mouse-ribo-seq-orfs-chang-et-al) and [Yang et al.'s](#mouse-riborf-orfs-yang-et-al) Ribo-seq ORFs | 60,707 merged |
| Human | the bundled GENCODE Phase 1 set; optionally [GENCODE Phase 2 Primary/Comprehensive](#gencode-phase-2-ribo-seq-orfs-optional), [OpenProt's MS-supported ORFs](#openprot-human-and-yeast), [Chang et al.'s, and Yang et al.'s Ribo-seq ORFs](#human-ribo-seq-orfs-optional) | 7,264 default (10,127 Phase 2 Primary / 28,359 Comprehensive; 113,055 OpenProt; 69,286 with Chang+Yang) |
| Zebrafish | [Yang et al.'s Ribo-seq ORFs](#zebrafish-c-elegans-and-yeast) | 15,491 |
| C. elegans | [Yang et al.'s Ribo-seq ORFs](#zebrafish-c-elegans-and-yeast) | 4,035 |
| Yeast | [OpenProt's MS-supported ORFs](#openprot-human-and-yeast) and [Yang et al.'s Ribo-seq ORFs](#zebrafish-c-elegans-and-yeast) | 3 OpenProt + 1,369 RibORF |
| Dog | [none exists](#dog) | 0 |

Run `orfdata setup --species mouse` (or `zebrafish`, `worm`, `yeast`) to install a species' catalogues and chains, and `orfdata catalogs status` (Python: `catalog_status()`) to inspect installed and active catalogues:

```sh
orfdata catalogs status
```

Caller-supplied registry workflow:

```python
import json
from orfdata.catalogs import CatalogRegistry

with open("catalog-registry.json") as handle:
    registry = CatalogRegistry(json.load(handle))
releases = registry.list(species="yeast")
for manifest in releases:
    print(manifest.catalog_id, manifest.version, manifest.coverage)

# Select an entry from your populated registry.
name = releases[0].catalog_id
registry.download(name)             # Explicit, checksum-verified acquisition.
catalog = registry.open(name)       # Offline; no implicit download or repair.
records = catalog.query(evidence="ms", require_resolved=True)
orfs = catalog.for_transcript(transcript)  # An already loaded PyEnsembl transcript.
```

- `info(name)` returns provenance, `download_metadata(name)` returns URLs/checksums/terms, and `inspect(name)` checks local files. Species, strain, assembly, and annotation contexts stay attached; accessions alone never transfer evidence.
- CLI equivalents share the standard gene, transcript, genomic-position, evidence, and JSON/TSV/FASTA options (cannot be combined with `--catalog`; use `orfdata --catalog FILE` for standalone files):

```sh
orfdata catalogs --registry catalog-registry.json list --species yeast
orfdata catalogs --registry catalog-registry.json download NAME
orfdata catalogs --registry catalog-registry.json query NAME --evidence ms --require-resolved
```

## Mouse

```sh
pip install "orfdata"
orfdata setup --species mouse --accept-terms   # Three catalogues and the chains
```

`orfdata setup` downloads Chang et al. and RibORF, builds OpenProt from pinned sources, and downloads chains (`--accept-terms` for UCSC's non-commercial GRCm38/GRCm39 chains), reporting each status (`built`, `downloaded`, `already installed`, `repaired`, `skipped`). Partial failures still install the rest and exit 1 (Python `install_species` raises `InstallError` with `.result`).

`load_catalog(species="mouse")` merges OpenProt (2,976 MS-supported ORFs), Chang et al. (16,484 ORFs), and Yang et al. (51,831 validated target placements) in that order, merging identical coding paths/proteins while preserving evidence. GRCm38 and NCBIM37 are [lifted automatically](#every-assembly-of-a-species).

### Mouse Ribo-seq ORFs (Chang et al.)

`ncorf-mammals-mouse` holds mouse ncORFs from Chang et al. (eLife 2025, [doi:10.7554/eLife.109128](https://doi.org/10.7554/eLife.109128)): 16,484/16,485 ORFs called by ≥2 of PRICE/RiboCode/Ribo-TISH in ≥2 libraries on Ensembl 107 (starts: ATG, CTG, GTG, TTG). Types: uORF (8,294), lncORF (3,576), uoORF (1,950), iORF (1,749), dORF (741), doORF (174).

- **Download & rebuild:** `orfdata data fetch ncorf-mammals-mouse` (2.22 MB; [data release](https://github.com/openvax/orfdata/releases/tag/data-ncorf-mammals-mouse-1)), `orfdata data path ncorf-mammals-mouse`, or Python `fetch_data("ncorf-mammals-mouse")` / `CatalogRegistry().open("ncorf-mammals-mouse")`. Rebuild from ~40 MB of pinned sources (MIT BED/FASTA, CC BY 4.0 Table S3, Ensembl 107 GTF) with `orfdata catalogs build ncorf-mammals-mouse` and query with `catalogs query ncorf-mammals-mouse --built`.
- **Coding paths & starts:** reconstructed from Ensembl 107 transcript coordinates (since the BED garbles multi-exon block sizes) and verified against genomic start/stop, BED span, and protein length (1 without a stop is unresolved; all 16,484 bind on Ensembl 107, 16,470 on Ensembl 115). GTG-initiated proteins are corrected from V to initiator M with declared GTG start (CTG/TTG are already standard starts).
- **Evidence:** aggregate library/caller summaries, so `RiboSeq()` matches all, while `MS()` and `RiboSeq(min_studies=2)` match none.

### Mouse RibORF ORFs (Yang et al.)

`riborf-mouse` generation 3 reconstructs Yang et al. (Nat Commun 2024, [doi:10.1038/s41467-024-46240-9](https://doi.org/10.1038/s41467-024-46240-9)) against native GENCODE M25/GRCm38 before placing onto Ensembl 107/GRCm39. All 54,128 non-skipped rows reconstruct from RNA intervals and BED blocks against pinned native RNA with full version, length, start/stop, and block validation. Source categories `ouORF`/`odORF`/`noncoding` normalize to `uoORF`/`doORF`/`lncORF`; canonical CDSs, likely sequencing errors, and stop-codon readthrough rows are excluded.

- **Download & sources:** `orfdata data fetch riborf-mouse` (24.9 MB) or rebuild from ~198 MB of pinned sources (Supplementary Data 3 CC BY 4.0, GENCODE M25 GTF/RNA, Ensembl 107 GTF/cDNA/ncRNA; the 32 MB Ensembl 107 GTF is shared with Chang et al.).
- **Target placement & coverage:** requires exact full RNA, coding nucleotide, and protein matches across all target cDNA/ncRNA (including duplicate loci and renamed transcripts; surviving IDs or matching lengths alone never transfer evidence). 51,831 rows place uniquely (41,882 distinct proteins); 118 match multiple exact targets and 2,179 lack an unchanged full target RNA — all 2,297 stay in `catalog.metadata["unresolved"]` and `extra_orfs(...).unlifted` with native models and explicit reasons.
- **Provenance:** placed records retain their native `ORFRecord` in `record.lifted_from` and a typed `record.reference_mapping` (references, original row ID, RNA interval, native CDS, pins, coordinate/sequence checks; `record.liftover` is `None`). JSON/TSV exports preserve both; manifests separate target `references` from native `source_references`.
- **Evidence, length & generations:** aggregate RibORF presence across 224 samples / 26 GEO series (`RiboSeq()` matches all; `MS()` and `RiboSeq(min_studies=2)` match none). Retains 11,858 ORFs <5 aa for consumer-side filtering. IDs use `riborf_<original_row_id>`. Unvalidated generations 1/2 are blocked from new builds (archived files remain historical).

## Mouse ORFs from OpenProt

`openprot-mouse` holds [OpenProt 2.2](https://openprot.org) mouse AltProts and novel isoforms with ≥2 unique MS peptides on Ensembl 106 GRCm39. Build it locally from OpenProt's pinned downloads (3.4 MB, ~5 s) via `orfdata setup --species mouse` or `orfdata catalogs build openprot-mouse`. `load_catalog(species="mouse")`, `extra_orfs(genome)`, and `Proteome.build(genome, nc_orf_sources="ms")` use all three mouse catalogues on any GRCm39 release:

```python
from pyensembl import EnsemblRelease
from orfdata import Proteome

proteome = Proteome.build(EnsemblRelease(115, species="mouse"), nc_orf_sources="ms")
print(proteome.summary()["kinds"], len(proteome.excluded))
```

```text
{'annotated': 66668, 'extra_orf': 2854} 122
```

- **Records & unresolved:** 4,074 Ensembl rows (out of 8,645 rows / 2,913 proteins) yield 2,976 records (`IP_` AltProts, `II_` isoforms; `orf_type` = OpenProt protein type). 32 multi-locus proteins split into 96 `accession@transcript` records sharing one evidence summary (queryable by bare ID, e.g. `IP_824771`). The 4,571 RefSeq rows go to `metadata["unresolved"]` (the sole RefSeq-only accession `IP_957586` matches imported `II_957586`).
- **Genes & coordinates:** OpenProt supplies Ensembl gene IDs only (`--gene ENSMUSG00000020149`); proteomes take gene names from PyEnsembl. Coding blocks come from the BED file; every TSV coordinate is checked against its documented −1 offset relative to BED/Ensembl ([#55](https://github.com/openvax/orfdata/issues/55)), transcript span, and protein length.
- **Binding & evidence:** 2,864/2,976 bind on Ensembl 106 (112 lack cDNA/ncRNA sequence); 2,854 bind on Ensembl 115 (109 lack sequence, 10 retired transcripts, 3 changed paths). OpenProt MS and translation scores are aggregates, so `MS()` selects all and `RiboSeq()` selects 137 placed on Ensembl 115, while `MS(min_peptides=2)` and `RiboSeq(min_studies=2)` select none.
- **Other assemblies & dog:** lifts automatically to GRCm38/NCBIM37 once chains are downloaded (`--accept-terms` for UCSC's GRCm39→GRCm38 chain; [details](#every-assembly-of-a-species)). OpenProt has no dog data and mouse evidence is never transferred to dog.

[OpenProt](https://openprot.org/legal) licenses its data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
All three catalogues use version 2.2. See [Leblanc et al. (2024)](https://doi.org/10.1093/nar/gkad1050) for OpenProt 2.0 and [Trifiro et al. (2026)](https://doi.org/10.1093/nar/gkag1212) for OpenProt 3.0.

The pinned source manifests preserve the licence information recorded at build time because orfdata verifies them against installed catalogues. For current terms, use `CatalogRegistry().download_metadata("openprot-mouse")["distribution"]` or `openprot_species_coverage()`.

### OpenProt human and yeast

The same build-only OpenProt 2.2 adapter (`openprot-v1`, verified coordinate convention from [#55](https://github.com/openvax/orfdata/issues/55), never redistributed) also registers human and S288c yeast catalogues. Inspect per-species availability (including explicit absence of dog and cat from OpenProt 2.2) via `openprot_species_coverage()` in `orfdata.sources.openprot`.

- **`openprot-human` (optional, priority 10):** 557,913 source rows (GRCh38 Ensembl 106, `min_2_pep`) yield 113,055 records (112,183 accessions, 112,171 distinct protein sequences, 224,366 aggregate evidence summaries) and 320,243 unresolved non-Ensembl rows. The single Ensembl mitochondrial assignment (`IP_306399` on `ENST00000361381.2`, `MT-ND4`, `ATA` start / `AGG` stop) explicitly declares NCBI Vertebrate Mitochondrial translation table 2; its parallel non-Ensembl `ND4` row stays unresolved. Build with `orfdata catalogs build openprot-human` and select via `catalogs=["openprot-human"]` or `catalogs="all"`.
- **`openprot-yeast` (default for yeast, priority 10):** 6 source rows on S288c (`R64-1-1` Ensembl 106, `GCA_000146045.2`, `min_2_pep`) yield 3 Ensembl records (`IP_003019`, `IP_010839`, `IP_015446` on `YDR176W_mRNA`, `YLR328W_mRNA`, `YPL116W_mRNA`) and 3 unresolved RefSeq rows. Installed alongside `riborf-yeast` by `orfdata setup --species yeast`.

### Rebuild a human OpenProt 2.2 catalogue during an outage

If the publisher returns HTTP 500 or times out, check for an existing build
with `orfdata catalogs inspect openprot-human --built`. A working build remains
usable offline. With a copy of the three original ZIP archives you can build
in a fresh cache. Keep their names and leave them compressed.

```sh
orfdata catalogs build openprot-human --version 2.2-1 --source-path /path/to/openprot-2.2
orfdata catalogs inspect openprot-human --built
```

The Python equivalent is `CatalogRegistry().build("openprot-human", "2.2-1",
source_paths="/path/to/openprot-2.2")` from `orfdata.catalogs`. A directory
requires all three files. For files with different names use separate
`--source-path tsv=PATH`, `--source-path bed=PATH` and `--source-path fasta=PATH`
options. Omitted individual assets can trigger a download.

Each filename starts with `human-openprot-2_2-altprots+isoforms-min_2_pep-GRCh38.106.`
and ends in `tsv.zip`, `bed.zip` or `fasta.zip`. See `orfdata catalogs info
openprot-human --json` for the sizes and SHA-256 values checked before import.
The short test archives and later releases cannot replace these files. If no
originals or previous build are available, the bundled GENCODE catalogue covers
a different set of ORFs. ORFdata never substitutes it for OpenProt.

## Human Ribo-seq ORFs (optional)

`load_catalog(species="human")` defaults to the bundled GENCODE catalogue (7,264 ORFs, offline, ~1 s). Two larger human Ribo-seq catalogues are opt-in because loading all three takes ~1 min and several GB of memory (69,286 merged ORFs; 69,162 place on Ensembl 115):

```sh
orfdata setup --species human --catalogs all   # Builds both; about 225 MB of sources
```

```python
from orfdata import Proteome, extra_orfs, load_catalog

catalog = load_catalog(species="human", catalogs="all")   # Bundled, Chang et al. and Yang et al., merged
orfs = extra_orfs(genome, "ribosome", catalogs="all")
proteome = Proteome.build(genome, nc_orf_sources="all")
load_catalog(species="human", catalogs=["ncorf-mammals-human"])   # Just one
```

Merge order is bundled → Chang et al. → Yang et al. (first ID wins). Neither optional catalogue adds MS evidence, so `"ms"` selects the same ORFs; `nc_orf_sources="bundled"` restricts to bundled-only, while `catalogs` accepts `None` (species default), `"all"`, or explicit names (`"bundled"` included; `orfdata catalogs status` marks optional catalogues; all non-human catalogues are in their species' default set).

- **`ncorf-mammals-human`:** [Chang et al.](#mouse-ribo-seq-orfs-chang-et-al) (174 libraries, Table S1, Ensembl 107 GRCh38): 11,621/11,623 ORFs (2 length mismatches excluded); uORF (6,178), lncORF (2,231), uoORF (1,633), iORF (773), dORF (694), doORF (112); 997 GTG starts.
- **`riborf-human`:** [Yang et al.](#mouse-riborf-orfs-yang-et-al) (136 samples, 30 GEO series, GENCODE V39 / Ensembl 105): 62,853/62,962 non-skipped rows (109 missing FASTA sequence); 11,679 <5 aa; uORF (28,981), lncORF (12,938), iORF (5,990), dORF (4,907), uoORF (4,679), N-terminal truncation (3,574), extension (1,046), doORF (738).

### GENCODE Phase 2 Ribo-seq ORFs (optional)

Two optional human catalogues import the expanded [GENCODE Phase 2 Ribo-seq ORF release](https://www.gencodegenes.org/pages/riboseq_orfs/) (TransCODE consortium, *Nucleic Acids Res.* 2026, [doi:10.1093/nar/gkag234](https://doi.org/10.1093/nar/gkag234)) against pinned GENCODE v45 / GRCh38 annotations and transcript sequences (`gencode-riboseq-v2`), keeping the bundled Phase 1 catalogue (`7,264` ORFs on GENCODE v35 / Ensembl 101) untouched as the offline default:

- **`gencode-riboseq-phase2-primary` (optional, priority 15):** 10,127 Primary ORFs (9,352 distinct proteins, 2,178 non-table-1 starts; uORF 6,437, lncRNA 2,108, dORF 657, processed_transcript/raw `PT` 538, uoORF 267, intORF 107, doORF 13).
- **`gencode-riboseq-phase2-comprehensive` (optional, priority 18):** 28,359 Comprehensive ORFs (26,898 distinct proteins, 7,485 non-table-1 starts; uORF 15,089, lncRNA 5,277, intORF 2,542, uoORF 2,128, processed_transcript/raw `PT` 1,598, dORF 1,492, doORF 232, raw `CDS` 1 on `PEG10`).

Primary is a strict subset of Comprehensive, and both overlap Phase 1 (`1,999` exact locus matches in Primary; `7,092` in Comprehensive with `0` reused-ID conflicts); never sum Primary, Comprehensive, and Phase 1 counts as if disjoint. Phase 2 `.faa` sequences are computational translations of spliced coding DNA for MS search, not protein-detection evidence: both catalogues carry aggregate Ribo-seq membership summaries only (`MS()` returns empty). Use `reconcile_phase1_phase2()` and `gencode_phase2_coverage()` in `orfdata.sources.gencode_riboseq` to inspect exact matches, renamed aliases, splits/merges, retirements, and cross-release biotype reclassifications without overwriting Phase 1 records. Build with `orfdata catalogs build gencode-riboseq-phase2-primary` (or `-comprehensive`) and select with `load_catalog(species="human", catalogs=["gencode-riboseq-phase2-primary"])`.

## Zebrafish, C. elegans and yeast

```sh
orfdata setup --species zebrafish   # or worm, or yeast
```

Yang et al.'s RibORF 2.0 ORFs ([same method](#mouse-riborf-orfs-yang-et-al), retaining valid short models) from Supplementary Data 3:

| Catalogue | Samples (GEO series) | Placed through | ORFs | Below 5 aa |
| --- | --- | --- | ---: | ---: |
| `riborf-zebrafish` | 20 (2) | Ensembl 115 GRCz11 transcripts | 15,491 | 5,732 |
| `riborf-worm` | 39 (1) | Ensembl 105 WBcel235 transcripts | 4,035 | 1,186 |
| `riborf-yeast` | 5 (1) | the R64-1-1 genome (sacCer3) | 1,369 | 241 |

- **Zebrafish:** transcript lengths are unchanged across Ensembl 100–115 (18 rows with ambiguous bases excluded). Types: uORF (6,168), N-terminal truncation (3,816), iORF (2,696), dORF (1,623), lncORF (501), uoORF (343), extension (224), doORF (120).
- **C. elegans:** uses Ensembl 105 (pre-WormBase model changes; all 4,035 place; dotted names like `F45H11.11.1` stay intact). Types: iORF (1,525), uORF (725), truncation (614), extension (556), lncORF (158), uoORF (249), doORF (121), dORF (87).
- **Yeast:** because Ensembl yeast transcripts omit UTRs and CUTs/SUTs, ORFs are placed and translated from the pinned R64-1-1 genome (4 two-exon ORFs reconstructed across GT-AG introns from outer block sizes; Ty1 frameshift `YNL284C-B` excluded). Records name the Ensembl transcript (`YNL046W_mRNA`) when it carries the coding path, else the source transcript (`YNR004W`, `CUT808`) plus Ensembl gene when known. 171 ORFs place on PyEnsembl; UTR/CUT ORFs stay queryable by region/gene until source-defined RNAs are supported (#66). Types: uORF (393), dORF (267), lncORF (260), iORF (139), truncation (138), extension (67), uoORF (58), doORF (47).

## Dog

No public dog ORF-level translation resource exists as of October 2026:

- **Ribo-seq:** absent from GEO/SRA/ENA, OpenProt, RiboSeq.org (147 organisms), RPFdb, SmProt, and GWIPS-viz; Pfeffer et al. 2015 deposited no reads.
- **Mass spectrometry:** all public dog datasets searched canonical proteins only — Canine PeptideAtlas (PXD052932, 149,546 peptides), dog tumour DLA immunopeptidome (PXD074485, 12,948 ligands), Pfizer TMT atlas (PXD070290), and dog brain proteome (PXD033420, PXD034449). The first two are packaged as [dog peptide datasets](dog-peptides.md) for known proteins.

Dog ncORF evidence requires re-searching spectra against dog ORF sequences (human/mouse ORFs are never transferred by orthology). Dog proteomes contain PyEnsembl proteins; dog RNA, protein abundance, and peptides are available as [measurements](measurements.md).

## Every assembly of a species

Catalogues on other assemblies lift automatically once pinned chain files are downloaded:

```sh
orfdata chains download --accept-terms   # Every pinned chain; without --accept-terms, UCSC's mouse ones are skipped
```

```python
from pyensembl import EnsemblRelease
from orfdata import Proteome

Proteome.build(EnsemblRelease(75), nc_orf_sources="ms")  # GRCh37: the GRCh38 catalogue, lifted
```

With `evidence=None` (all catalogue ORFs):

| Genome | ORF source | Records | Placed | Not placed: main reasons |
| --- | --- | ---: | ---: | --- |
| Human Ensembl 115, GRCh38 | bundled | 7,264 | 7,239 | 24 splice paths changed |
| Human Ensembl 75, GRCh37 | lifted, 1 hop | 7,247 | 6,857 | 270 transcripts absent, 108 paths changed, 1 on a transcript with a different protein |
| Human Ensembl 54, NCBI36 | lifted, 1 hop | 7,253 | 4,195 | 2,708 transcripts absent, 2 on a transcript with a different protein |
| Human Ensembl rapid 2022_07, T2T-CHM13v2.0 | lifted, 1 hop | 7,208 | 6,767 | 383 on a transcript with a different protein, 58 on no transcript, 56 not lifted |
| Mouse Ensembl 115, GRCm39 | OpenProt, Chang et al. and Yang et al. | 60,707 | 60,475 | 232 fail transcript/path/sequence binding checks |

Unplaced and unlifted ORFs are always reported with reasons, never silently dropped.

- **Selection & merge order:** uses every species catalogue (native release if present, else default lifted via fewest hops; bundled first, then registry `priority`, deduplicated by source across assemblies). Selection depends only on the registry and pinned chains, never on what happens to be installed; missing items raise together with install commands (`cache_root` / `--cache-root` governs both).
- **Custom catalogues & names:** `extra_orfs(genome, catalog=...)` and `Proteome.build(genome, nc_orf_sources=catalog)` also lift supplied catalogues. Assemblies use Ensembl names (`hg38`, `GRCh38.p14`, `mm39`, etc. raise with the canonical name; custom genomes must set `reference_name`).
- **Routes, cost & unlifted:** `chain_routes(species, build)` finds fewest-hop paths (e.g. GRCm39→GRCm38→NCBIM37), `lift_to(catalog, build)` lifts along them, and `catalog_status()` shows reachable assemblies and chain status. Lifting takes ~2 s (human→GRCh37/CHM13) and is memoized in-process. `ExtraORFs.unlifted` tracks selected unlifted ORFs (counted as `unlifted` in proteome exclusions; `ExtraORFs.excluded` holds catalogue-present records only for Varcode).

### T2T-CHM13

Because PyEnsembl's `EnsemblRelease` has no T2T-CHM13 annotation, orfdata pins Ensembl rapid-release 2022_07 (checksum-verified) alongside the public-domain (CC0) T2T GRCh38→CHM13 chain:

```sh
orfdata genomes install t2t-chm13          # 143 MB of Ensembl files, plus about 1.1 GB of PyEnsembl index
orfdata chains download GRCh38 T2T-CHM13v2.0
orfdata proteome --genome t2t-chm13 --nc-orf-sources ms --output chm13.fasta
```

```python
from orfdata import Proteome, load_genome

genome = load_genome("t2t-chm13")          # A PyEnsembl Genome named T2T-CHM13v2.0, offline
proteome = Proteome.build(genome, nc_orf_sources="ms")  # 104,970 reference proteins (13 mitochondrial) + 2,039 MS-supported ORFs
```

7,208/7,264 bundled GRCh38 ORFs lift and 6,767 place by exact coding path and protein on CHM13 (383 encode a different protein due to CHM13 alleles, including 15 changed start codons; 58 lie on no transcript). `genome` preserves species and assembly accession across pickling. Custom CHM13 genomes also work with `reference_name="T2T-CHM13v2.0"` and `species` (or `context=`; `hs1` raises with guidance).

#### Names, contigs and mitochondria

`orfdata genomes names` (`orfdata.genomes.reference_names()`) lists all exact case-insensitive aliases accepted by `load_genome`, `install_genome`, and `genomes` commands (so `load_genome("hs1")` opens `t2t-chm13`; Varcode matches these in FASTA paths and VCF `##reference` lines):

| Name | Files | Mitochondrion |
|---|---|---|
| `T2T-CHM13v2.0`, `GCA_009914755.4` | NCBI GenBank FASTA; Ensembl's DNA is this assembly | CHM13's own, `CP068254.1` |
| `GCF_009914755.1` | NCBI RefSeq FASTA | none |
| `hs1` | UCSC | `CP068254.1` |
| `chm13v2.0`, `chm13v2.0_maskedY`, `chm13v2.0_noY` | T2T Consortium analysis sets; `_noY` has no chrY | `CP068254.1` |
| `chm13v2.0_maskedY_rCRS`, `chm13v2.0_maskedY.rCRS` | The analysis set the T2T README recommends for short-read variant calling | the rCRS, `NC_012920.1` |
| `T2T-CHM13v1.1`, `GCA_009914755.3`, `chm13.draft_v1.1` | v2.0 without chrY | `CP068254.1` |

- **Mitochondria:** both `CP068254.1` and rCRS (`NC_012920.1`) are 16,569 bp, offset by 576–577 bp (`CP068254.1` starts at rCRS 577), so only the assembly name distinguishes them. Because Ensembl rapid-release lacks mitochondrial genes, `t2t-chm13` bundles Ensembl GRCh38 release 115's rCRS annotation (37 genes / 13 protein-coding, ~12 KB, rebuilt and verified by `tools/build_rcrs_mitochondrion.py`) on contig `NC_012920.1`, leaving CHM13's `MT` unannotated.
- **Unmapped drafts:** `T2T-CHM13v1.0` (`GCA_009914755.2`, `chm13.draft_v1.0`, differing in 23/24 contig lengths), v0.7/v0.9 drafts, and bare `chm13` map to no genome and explain why.
- **Contig aliases:** `orfdata genomes contigs hs1` (`orfdata.genomes.contig_aliases("hs1")`) returns Ensembl, UCSC, GenBank (`CP068277.2`), RefSeq (`NC_060925.1`), and length values from NCBI's assembly report for only the contigs present in that alias (no `Y` for `_noY`, no `MT` for `GCF_009914755.1`, `chrM`→`NC_012920.1` for `_rCRS`; chr1 is 248,387,328 bp vs GRCh38's 248,956,422 bp).

## Lifting a catalogue by hand

```sh
orfdata lift --species human --to GRCh37 --output orfs-grch37.json.gz
```

```text
  "lifted": "orfdata-catalog:2026-10-11.1@GRCh37",
  ...
  "lifted_records": 7247,
  "unmapped": 17,
  "unmapped_reasons": {
    "A coding block crosses an alignment gap or edge": 2,
    "A coding block is not aligned": 15
  },
```

`orfdata lift` prints a summary to stderr (`--json` to stdout, `--summary FILE` to file) and accepts `--catalog FILE` and `--chain FILE`; feed the output back to `orfdata proteome --nc-orf-sources`. In Python:

```python
from orfdata import load_catalog
from orfdata.liftover import download_chain, lift_catalog, load_chain

download_chain("GRCh38", "GRCh37")  # Once; checksum-verified. download_chains() gets them all.
grch37 = lift_catalog(load_catalog(), load_chain("GRCh38", "GRCh37"))
grch37.save("orfs-grch37.json.gz")
print(len(grch37.records), len(grch37.metadata["liftover"]["unmapped"]), grch37.source)
```

```text
7247 17 orfdata-catalog:2026-10-11.1@GRCh37
```

- **Pinned chains (`orfdata chains list`, 10 total):** T2T GRCh38↔[T2T-CHM13v2.0](https://github.com/marbl/CHM13) (CC0); Ensembl human GRCh38↔[GRCh37/NCBI36](https://ftp.ensembl.org/pub/assembly_mapping/homo_sapiens/) and mouse GRCm38↔[NCBIM37](https://ftp.ensembl.org/pub/assembly_mapping/mus_musculus/) (unrestricted); UCSC mouse [`mm10ToMm39`](https://hgdownload.soe.ucsc.edu/goldenPath/mm10/liftOver/README.txt)/[`mm39ToMm10`](https://hgdownload.soe.ucsc.edu/goldenPath/mm39/liftOver/README.txt) (non-commercial only, requires `--accept-terms` / `accept_terms=True`; `--source-path FILE` verifies a local copy). No dog chain is pinned.
- **Custom chains:** `ChainFile(path, source_build=..., target_build=..., contig_names=...)` reads any UCSC/Ensembl chain (plain/gzip); pinned files validate direction/species, custom chains trust caller declarations (pass `contig_names=` from NCBI's assembly report for GCF chains like `canFam3ToGCF_014441545.1.over.chain.gz`).
- **Lifting rules:** every coding block must fall inside one ungapped alignment block on one contig/strand in order (preferring the same-named chromosome over patches/haplotypes). Failures record reasons and ambiguous `contigs` in `metadata["liftover"]["unmapped"]`. UCSC random scaffolds normalize to Ensembl names (`GL456210.1`); `chrM` maps to `MT` except GRCh37 hg19 `chrM` (16,571 bp, NC_001807), where only 16,569 bp rCRS `chrM` maps to `MT`. Round-tripping the 7,247 GRCh37 records back to GRCh38 recovers exact coordinates for all 7,246 that lift back.
- **Provenance, placement & size:** lifted records retain `record.lifted_from`, chain name/SHA-256 in `record.liftover`, unchanged ID/protein/evidence, mapped initiation flanks, strain pin, and `metadata["liftover"]["input"]` (~2× file size, 33 MB JSON for bundled; deterministic `ORFCatalog.save`). `extra_orfs` re-validates exact coding path and protein on the target genome (no annotation release pin; on Ensembl 75 `"ms"` places 2,097/2,186, with 3/89 exclusions unlifted). Unreachable assemblies (e.g. HG002) raise with the exact `orfdata lift --chain` and Python calls.

## Source builds

`registry.build(name, source_paths={"source.json": path})` rebuilds an allowlisted source adapter atomically (`force=True` creates a fresh bundle without disturbing active readers), `registry.open_build(name)` opens it, and `inspect_build(name)` checks pins/transform/receipt offline (`verified` stays false for local receipts vs published pins). CLI: `catalogs build NAME --source-path source.json=PATH` and `catalogs query NAME --built`. Cache roots follow `ORFDATA_CACHE`, `OPENVAX_DATA_CACHE`, or `cache_root` (catalogues, datasets, and local builds occupy separate directories).

## Defining a release

A registry entry maps a name to `default_version`, `versions`, and optional integer `priority` (default 100; lower wins IDs during merges). Each version contains a `CatalogManifest` (references, `SourceAsset` inputs, citations, processing, `coverage.records`, original assignment/unresolved counts, separate distinct-protein and evidence-summary counts), `distribution` terms, and checksum/size-pinned `catalog.json.gz` `assets`.

- **Format & validation:** managed files use `orfdata.catalog.v1` JSON with the full manifest embedded in `metadata.catalog_manifest`; opening validates manifest, species/assembly, references, and output counts.
- **Adapters & builders:** `catalog-copy-v1` wraps a pinned unmanaged catalogue (`processing.catalog_asset`) without overwriting an existing managed manifest or inventing biological models. Python callers can use `build_catalog(manifest, builder)` where `builder(inputs, output_path)` writes the file under DataCache input/output verification (metadata importer paths are never executed). [OpenProt source qualification](https://github.com/openvax/orfdata/issues/18) and its [coordinate discrepancy](https://github.com/openvax/orfdata/issues/55) remain separate.

Optional chromosome DNA for `t2t-chm13` (pinned annotation assets contain only transcript/protein sequences; for intronic/structural sequence install the matching [Ensembl CHM13v2.0 chromosome FASTA](https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/genome/) or a local path with `1`..`22`, `X`, `Y` contig names — consortium `chr1` FASTAs require explicit contig remapping, which is not liftover):

```bash
orfdata genomes install t2t-chm13 --genome-fasta https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/genome/Homo_sapiens-GCA_009914755.4-unmasked.fa.gz
```

```python
from orfdata import load_genome

dna = "https://ftp.ensembl.org/pub/rapid-release/species/Homo_sapiens/GCA_009914755.4/ensembl/genome/Homo_sapiens-GCA_009914755.4-unmasked.fa.gz"
genome = load_genome("t2t-chm13", genome_fasta_path_or_url=dna)
sequence = genome.sequence("1", 1, 100)  # 1-based inclusive; offline after install
```

DNA is caller-selected, optional (~1 GB compressed, several GB installed/indexed), never downloaded on load (missing DNA raises on access), and retains species taxonomy and nuclear/mitochondrial genetic codes in PyEnsembl metadata.
