# Discover and download data

Run `orfdata` or `orfdata data` for subcommands. `data`, `downloads`, and `download` are aliases for the unified OpenVax acquisition interface (`list`/`info`/`fetch`/`path`/`status`):

```sh
orfdata data list
orfdata data list --species dog
orfdata data info pfizer-atlas-dog-peptide-evidence
orfdata data fetch pfizer-atlas-dog-peptide-evidence
orfdata data fetch peptideatlas-dog-peptides openprot-mouse
orfdata data path pfizer-atlas-dog-peptide-evidence
orfdata data status
```

- **`list` & `status`:** inspect bundled, downloadable, or buildable resources (`--all-versions`, `--kind`, `--species`, `--installed`, `--missing`, `--verify`, `--json`, `--cache-root DIR`) without downloading or repairing. Human tables preview 25 rows evenly across resource kinds (`--limit 0` for all; `--json` always returns all). `ACQUIRE` shows `download` or `build`. See the [CLI guide](cli.md).
- **`info` & `path`:** `info NAME` shows version, manifest, sizes, and terms offline; `path NAME` prints the installed path (errors if missing; never downloads).
- **`fetch`:** accepts explicit resource names (no implicit download-all), validates all names/terms upfront, downloads or builds from checksum-pinned sources, reuses valid installs, repairs damaged ones (`repaired`), and creates a fresh generation with `--force` (unreadable installs require permission fixes or `--force`).
- **Kinds & options:** disambiguate with `--kind` (`viral`, `inventory`, `catalog`, `dataset`, `reference`, `genome`, `chain`, `records`). For single resources, use `--version VERSION` or `--source-path ASSET=PATH` (or bare `PATH` for single-asset resources; still checksum-checked). `data fetch` accepts kind-specific options (`--genome-fasta`, `--inventory-molecules`, `--no-annotation-fill`, `--alternate-annotations`) and `--accept-terms` for restricted chains.
- **Verbatim source records & inventory:** `orfdata data fetch gdc-viruses-records` installs the 227 pinned GenBank/PaVE documents (1.8 MB; read offline via `orfdata.source_records.read_records`, verified by `pytest tests/test_full_collection.py --real-data`). The GDC viral screening inventory is also a `data` resource (`gdc-viruses-inventory`, kind `inventory`):

```sh
orfdata data list --kind inventory
orfdata data info gdc-viruses-inventory
orfdata data fetch gdc-viruses-inventory
```

Python API and compatibility aliases (`data viral/catalog/dataset/reference/genome/chains`, `catalogs download/build`, `datasets download/build/download-reference`, `genomes install`, `chains download`, `viral inventory download` all delegate to `fetch_data`):

```python
from orfdata.data_resources import data_info, data_path, fetch_data
from orfdata.downloads import DataStatus, list_data

details = data_info("openprot-mouse")  # Offline; shows the build route and terms.
result = fetch_data("openprot-mouse")  # Explicit source download and processing.
path = data_path("openprot-mouse")    # Offline file/directory lookup.

all_resources: tuple[DataStatus, ...] = list_data()
all_versions: tuple[DataStatus, ...] = list_data(all_versions=True)
human_missing: tuple[DataStatus, ...] = list_data(species="human", installed=False)
installed: tuple[DataStatus, ...] = list_data(installed=True)
machine_record: dict[str, object] = all_resources[0].to_dict()
```

```sh
orfdata download list --kind viral --species human
orfdata download list --all-versions
orfdata download list --missing
orfdata download status --json
orfdata download viral --species human
orfdata download catalog NAME
orfdata download dataset NAME
orfdata download reference DATASET
orfdata download genome NAME
orfdata download chains --species human
```

Each `DataStatus` reports kind, name, version, default flag, species, download/installed sizes, contexts, local state (`RESOURCE_STATES`: `available`, `bundled`, `missing`, `damaged`, `inaccessible`), raw `datacache_status`, acquisition method/command, and cache path. `data fetch` and `setup` share `ACQUISITION_ACTIONS` (`downloaded`, `built`, `repaired`, `replaced`, `already installed`, `skipped`, `failed`). Unknown kinds, species, or contexts raise rather than returning empty results.

## Interrupted downloads and shared source cache

Pass `--resume` to `orfdata data fetch`, `orfdata setup`, or focused aliases (`resume=True` in `fetch_data`/`install_species`, or `resume="auto"` in registry download options) to resume partial downloads on unreliable networks for:

- published catalogues, genomes, chains, search references, source-record archives, and viral inventories;
- split archives (e.g. the four parts of `pfizer-atlas-dog-peptide-evidence`);
- all eleven compressed single-file datasets (including `pfizer-atlas-mouse-rna`, `pfizer-atlas-dog-rna`, and `wang-human-tissue-abundance`): downloads `.gz` with range resume, verifies compressed SHA-256/size, then atomically decompresses and verifies `dataset.sqlite`;
- shared build sources across catalogues, datasets, and `orfdata setup`.

Why `--resume` is opt-in (disk & concurrency tradeoffs):

- Partial staging (`.staging-*`, `.datacache-resume-*`) remains until a subsequent `--resume` install succeeds (delete manually if abandoned).
- Split archives retain all parts until install completes (+6.9 GB peak above ~32 GB for `pfizer-atlas-dog-peptide-evidence`); single resumed files briefly need 2× size during copy-out.
- Archive resumable staging is not per-user, so an abandoned `--resume` install in a shared cache blocks another user's `--resume` install of the same dataset (non-resumed installs are unaffected).
- Live record-by-record viral builds do not resume, and `--resume` is ignored with `--source-path`. Checksum mismatches discard the bad partial so rerunning `--resume` re-downloads only that file.

### Content-addressed source store and pruning

Catalogue/dataset builds and `orfdata setup` cache verified pinned inputs under `<orfdata-cache>/sources/<sha256>/` (`orfdata.SourceStore`), re-verifying SHA-256 on every lookup and seeding offline from matching local PyEnsembl caches when available.

```sh
orfdata data prune                     # Dry-run: stale bundle generations
orfdata data prune --yes               # Delete stale bundle generations
orfdata data prune --sources           # Dry-run: include cached build sources
orfdata data prune --sources --yes     # Delete stale generations and sources/
```

In Python: `orfdata.prune_source_store(cache_root=..., apply=True)`.

## Viral collections and contexts

`ViralCollection` unifies discovery, inventories, source summaries, downloads, and offline opens (`viral_collection()` resolves collection names, panel names, and aliases; unknown names raise):

```python
from pandas import DataFrame

from orfdata.viral import ViralCollection, viral_collection, viral_collections

human_collections: tuple[ViralCollection, ...] = viral_collections(species="human")
collection: ViralCollection = viral_collection("gdc-viruses")
assert viral_collection(collection.panel) is collection

inventory: DataFrame = collection.inventory()
genbank: DataFrame = collection.source_summary()       # primary source
pave: DataFrame = collection.source_summary("pave")    # another declared source
```

| Property | Value | Meaning |
| --- | --- | --- |
| Species | `human` | Current target analysis species, NCBI taxon 9606 |
| Collection | `gdc-viruses` | Default 200-reference GDC viral screen (`GRCh38.d1.vd1`) for human analysis |
| Contexts | `cancer-transcriptome-screening` (`cancer`) | GDC human cancer-transcriptome screening context |

```sh
orfdata download viral --species human
orfdata viral contexts
orfdata download viral --context cancer  # all 200 GDC screening references
# Once another listed context is published, select its union or intersection:
orfdata download viral --context cancer-transcriptome-screening --context <another-listed-context>
orfdata download viral --context cancer-transcriptome-screening --context <another-listed-context> --context-match all
orfdata download viral --subset cancer-integrated-driver
orfdata download viral --subset cancer-causing
orfdata download viral --subset cancer-associated
```

- **Separate facts:** versioned accession/CDS identifies the product; collection/context (`--context`, repeatable; `--context-match all` for intersection) records selection; `--species` records target analysis species (not source-host claim); source-host taxon is populated only when established by the source.
- **Subsets (`orfdata viral subsets`):** `cancer-causing` (20 IARC Group 1), `cancer-associated` (37 Group 1/2A/2B), `cancer-integrated-driver` (15: 12 Group 1 HPVs + HBV, HTLV-1, MCV). The remaining 163 (162 HPVs + SV40) are outside those tiers (IARC Group 3 = unclassifiable, not noncarcinogenic). See [Viral coding references](viral.md#cancer-subsets) for full details.

## Three layers, named separately

| Layer | Molecule | Files | What it is |
| --- | --- | --- | --- |
| `genome` | DNA | `genomes.fasta`, `genomes.tsv` | Viral genomic DNA: the same molecules a DNA reference such as `GRCh38.d1.vd1` carries as extra contigs |
| `transcriptome` | RNA | `transcripts.fasta`, `transcripts.tsv`, `annotation.gtf` | One coding transcript per source-annotated CDS feature, spliced, placed on the genome |
| `proteome` | protein | `proteins.fasta` | The source translation of each coding transcript |

```python
from orfdata.viral import open_viral_references

references = open_viral_references(species="human")
for layer in references.layers:
    print(layer.name, layer.molecule, layer.records, layer.fasta)
transcriptome = references.layer("transcriptome")
print(transcriptome.annotation)  # annotation.gtf
```

```sh
orfdata viral summary
orfdata viral summary --subset cancer-causing --json
orfdata viral completeness --incomplete
```

Shared IDs across the GTF, transcript FASTA, and protein FASTA allow opening directly as a PyEnsembl genome ([Downstream tools](downstream.md)).

## Cache output

Downloads write to canonical, versioned paths under `ORFDATA_CACHE`, `OPENVAX_DATA_CACHE`, or the OpenVax cache (`--cache-root` overrides; `--json` prints structured paths). `orfdata.cache.get_data_dir(cache_root)` returns the `orfdata` cache directory without creating it; resource stores live under `catalogs/`, `datasets/`, `references/`, `genomes/`, and `chains/`, keyed by the SHA-256 of their release pins.

## Python acquisition convention

Explicit acquisition and offline lookup are separate (`download_if_missing=False` by default across APIs):

```python
from orfdata.viral import ViralReferenceFiles, download_viral_references, open_viral_references, select_viral_references

download_viral_references(collection="gdc-viruses")
references: ViralReferenceFiles = open_viral_references(collection="gdc-viruses")

# Opt-in convenience form:
references = open_viral_references(collection="gdc-viruses", download_if_missing=True)

# Derived subset selections reuse the cached collection:
cancer = select_viral_references(
    subsets=["cancer-causing"],
    species="human",
    download_if_missing=True,
)
integrated_drivers = select_viral_references(
    subsets=["cancer-integrated-driver"],
    download_if_missing=True,
)
```

- **Atomic refresh & generations:** repeated acquisition reuses valid installs; `force=True` (`--force`) builds a new DataCache generation beside the existing one and switches atomically (refusing to touch directories lacking `.datacache-store.json` or non-directories). Always look up the current path via `orfdata data path gdc-viruses`.
- **Derived selections:** `select_viral_references(force=True)` rebuilds locally without network access (auto-rebuilding damaged selections; `download_if_missing=True` also repairs the source collection). After a collection refresh, requesting a selection rebuilds against the new generation.
- **Pruning viral generations (~10 MB per collection):** replaced copies (including pre-0.43 installs) remain for active readers until pruned:

```python
from orfdata.viral import prune_viral_references

prune_viral_references(species="human", collection="gdc-viruses", keep=1)
```

Keeps the newest `keep` copies of the collection and each selection, removes older copies plus their PyEnsembl indexes, skips unreadable/invalid stores safely, and returns `{"deleted": (...), "skipped": {path: reason}}`.
