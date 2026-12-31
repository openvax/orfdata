# Build a reference proteome

A `ReferenceTranscriptome` names the transcript models in one installed PyEnsembl annotation. A `Proteome` selects protein products from those models: reference CDS translations (`reference_cds`), catalogue ncORFs bound to those transcripts, and optional host-associated viral proteins. Each builder method returns a new `Proteome`; `proteome.layers` records every step (`host`, `viral`, `component`, `external`, `derived`, or `filter`) with its source, selection, and counts, and every protein lists all transcripts encoding it.

```python
from pyensembl import EnsemblRelease
from orfdata import Proteome, ReferenceTranscriptome

genome = EnsemblRelease(115, species="human")  # Installed with pyensembl install.
transcriptome = ReferenceTranscriptome.from_genome(genome)
reference_cds = transcriptome.proteome()                  # Default: all reference CDS isoforms.
one_per_gene = transcriptome.proteome(isoforms="longest")
proteome = transcriptome.proteome(nc_orf_sources="ms")            # Add MS-supported ncORFs.
```

The examples below continue this session. Defaults are `nc_orf_sources=()` and `viral=()`, so a reference-only build loads no ncORF datasets. `nc_orf_sources` accepts a string, an `EvidenceRule`, an `ORFCatalog`, or a list (union; combine rules with `&` for intersection):

| Selection | Included ncORFs |
| --- | --- |
| `[]` or `None` | None |
| `"all"` | Every compatible registered dataset, including optional ones |
| `"bundled"` | Every ORF in the bundled human dataset |
| `["bundled", "ncorf-mammals-human"]` | The union of these datasets |
| `"ms"` | MS-supported ORFs across all compatible datasets |
| `["proteomics", "ribosome"]` | ORFs with either kind of evidence across all compatible datasets |
| `["bundled", "ms"]` | Every bundled ORF, plus MS-supported ORFs from the other datasets |

Species and assembly come from the transcriptome; required datasets and liftover chains must already be installed (`orfdata setup --species human --catalogs all` for all human datasets, or `"bundled"` for bundled-only). `proteome()` and `Proteome.build()` use only `nc_orf_sources` (loader/setup commands keep their own catalogue selectors).

## Reference CDS proteins

`transcriptome.proteome()` and `Proteome.from_genome(genome)` include every transcript with a reference CDS protein sequence (matching Ensembl's protein FASTA: 245,535 human proteins / 160,811 distinct sequences in Ensembl 115, including NMD, Ig/TCR segments, and 11,540 patch/haplotype/unplaced entries; 66,668 in mouse Ensembl 115). Filter explicitly using each entry's accession, gene, transcript, contig, and transcript biotype:

```python
primary = {str(n) for n in range(1, 23)} | {"X", "Y", "MT"}
chromosomes = reference_cds.filter(lambda e: e.contig in primary, description="primary chromosomes")
print(len(chromosomes))
```

```text
233995
```

- **`filter`:** records its `description` and removed-entry count as a layer.
- **`isoforms="longest"`:** selects one reference CDS protein per gene by amino-acid length (excluding terminal stop), breaking ties lexically by accession then transcript ID. Original IDs/occurrences are preserved; this is a length representative (not Ensembl canonical or MANE). Missing gene IDs raise. `layers[0]` records `isoforms`, `available`, and `added`.
- **Scope:** isoform selection applies only to reference CDS proteins; ncORFs keep all matching transcripts, viral/derived entries keep their own identities, and identical sequences from different genes stay separate.
- **Uninstalled genomes:** orfdata never downloads or indexes PyEnsembl data; an uninstalled genome raises with the `pyensembl install` command.

## RefSeq proteins (experimental)

Build directly from NCBI's protein FASTA and genome-download feature table with pinned SHA-256 checksums and an explicit `ReferenceContext` (no indexing or downloads):

```python
from orfdata import ReferenceContext

context = ReferenceContext(9615, "dog", "UU_Cfam_GSD_1.0", "NCBI RefSeq", "106",
                           assembly_accession="GCF_011100685.1")
reference = Proteome.from_refseq(
    "protein.faa.gz", "feature_table.txt.gz", reference=context,
    expected_sha256={"protein": protein_sha256, "feature_table": feature_table_sha256},
)
reference.save("dog.proteome.json.gz")
```

- Preserves NCBI Gene IDs, versioned RNA/protein accessions, every mapped occurrence, and all FASTA proteins; mismatches, wrong assemblies, missing proteins, or conflicting assignments fail.
- `layers[0]` retains both asset hashes, identifier namespaces, `cds_without_protein` counts, and `genomic_spans` (genomic envelopes per accession in occurrence order; spliced CDS offsets/blocks and transcript biotypes remain unknown).

## Pinned Ensembl proteins

`Proteome.from_ensembl()` provides the same offline inventory and provenance contract for local plain or gzipped Ensembl GTF, peptide, cDNA, and ncRNA files from the same [Ensembl release](https://www.ensembl.org/info/data/ftp/index.html) (any species; `ReferenceContext.from_genome()` is also accepted, with case-insensitive `Ensembl`/`ensembl` matching preserving caller spelling):

```python
context = ReferenceContext(9606, "human", "GRCh38", "Ensembl", "115",
                           assembly_accession="GCA_000001405.29")
reference = Proteome.from_ensembl(
    "Homo_sapiens.GRCh38.pep.all.fa.gz",
    "Homo_sapiens.GRCh38.115.chr_patch_hapl_scaff.gtf.gz",
    "Homo_sapiens.GRCh38.cdna.all.fa.gz",
    "Homo_sapiens.GRCh38.ncrna.fa.gz",
    reference=context,
    expected_sha256={"protein": protein_sha256, "gtf": gtf_sha256,
                     "rna": rna_sha256, "ncrna": ncrna_sha256},
)
reference.save("human.proteome.json.gz")
```

- **Strict validation:** hashes the exact parsed bytes; checks GTF assembly accession, versioned gene/transcript/protein IDs, and requires every peptide FASTA accession to have a GTF assignment and exact RNA record (missing coding sequences or conflicting duplicates fail; identical duplicates are counted in the layer manifest).
- **Exact sequences:** identical proteins at different accessions/genes stay separate; internal stops and ambiguous residues are preserved verbatim without repair.
- **Layer metadata:** stores all four source hashes, identifier namespaces, protein inventory checksum, `transcript_spans` (genomic envelopes in occurrence order; occurrence `start`, `end`, and `coding_blocks` remain unknown), and `untranslated_transcripts_without_rna` (noncoding transcripts lacking RNA bytes, never emitted as proteins).
- **Boundaries:** reference membership does not establish RNA abundance, translation, protein abundance, or tissue restriction, and does not compare translations or transfer evidence across assemblies.

## Add ncORFs with selected evidence

Pass `nc_orf_sources="ms"`, `"ribosome"`, `"all"`, or an evidence rule to `proteome()`, or call `with_nc_orfs(...)` on an existing proteome. Evidence presets query all compatible registered datasets (including optional ones) and add every selected ORF whose exact spliced coding path and translation match a transcript of this genome. Counts below use the bundled human catalogue (`2026-10-11.1`) on Ensembl 115, shown in `load_catalog().query(evidence=...)` notation (`nc_orf_sources=None` means no ncORFs):

| Selection | Human ORFs | Encoded in Ensembl 115 |
| --- | ---: | ---: |
| `evidence=None` or `"all"`: every catalogue ORF | 7,264 | 7,239 |
| `evidence="ribosome"` or `"riboseq"`: translated in ribosome profiling | 7,264 | 7,239 |
| `evidence="ms"`: any supporting MS peptide | 2,186 | 2,181 |
| `evidence="immunopeptidomics"`: peptides eluted from MHC (in human, HLA) molecules | 1,881 | 1,879 |
| `evidence="ms_unclassified"`: MS with an unreported assay type | 537 | 535 |
| `evidence="proteomics"`: peptides from digested cellular proteins | 73 | 72 |
| `"ms"` with `require_unique=True` | 1,623 | 1,621 |
| `"ms"` with `require_reviewed=True` | 44 | 44 |

- All bundled ORFs come from Ribo-seq catalogues (`"ribosome"` selects all); an MS-supported ORF may have peptides across multiple assay types.
- `require_unique` keeps peptides unique *within the MS source's search* (only author HLA ligand mappings report this in the bundled set); `require_reviewed` keeps community-reviewed spectra (no bundled peptide has both); `require_resolved` excludes aggregate-count-only support. See [ORFs and evidence](reference.md#evidence).
- A list takes the union (e.g. `nc_orf_sources=["proteomics", "immunopeptidomics"]` excludes `ms_unclassified`, unlike `"ms"`).
- **Length filtering:** consumer policy, never an import rule (RibORF retains valid short ORFs for variant annotation). Apply via `catalog.query(min_protein_length=5)`, `extra_orfs(..., min_protein_length=5)`, `--min-protein-length 5`, or:

```python
search_reference = transcriptome.proteome(
    nc_orf_sources="ribosome", min_protein_length=5
)
```

The ncORF layer records both the threshold and `length_filtered` (affecting cache identity); reference CDS proteins are unaffected.

### Separate Ribo-seq and MS stringency

Use `RiboSeq(min_studies=n)` (at least `n` independent named studies) and `MS(min_peptides=n, unique=..., reviewed=..., mhc=..., methods=...)` (`mhc=True` for immunopeptidomics, `mhc=False` for digested proteomics, `MS()` for all MS including unclassified, `methods=` for explicit subsets). Combine with `&` (both) and `|` (either):

```python
from orfdata import MS, RiboSeq

reference_cds.with_nc_orfs(RiboSeq(min_studies=2))                        # replicated Ribo-seq
reference_cds.with_nc_orfs(RiboSeq(min_studies=2) & MS())                 # Ribo-seq and MS
reference_cds.with_nc_orfs(RiboSeq(min_studies=2) | MS())                 # either
reference_cds.with_nc_orfs(RiboSeq() & MS(mhc=True))                     # Ribo-seq and an MHC ligand
reference_cds.with_nc_orfs(MS(methods=("proteomics", "ms_unclassified")))  # not immunopeptidomics-only
```

| Rule | Human ORFs | Encoded in Ensembl 115 |
| --- | ---: | ---: |
| `RiboSeq(min_studies=2)` | 3,085 | 3,072 |
| `RiboSeq(min_studies=3)` | 1,675 | 1,671 |
| `MS(min_peptides=2)` | 682 | 681 |
| `MS(methods=("proteomics", "ms_unclassified"))` | 610 | 607 |
| `RiboSeq(min_studies=2) & MS()` | 1,296 | 1,293 |
| `RiboSeq(min_studies=2) & MS(min_peptides=2)` | 457 | 456 |
| `RiboSeq(min_studies=2) \| MS()` | 3,975 | 3,960 |

- **Aliases:** GENCODE's `c…riboseqorf…` IDs are the 3,085 `RiboSeq(min_studies=2)` ORFs. String shortcuts map directly: `"ms"` -> `MS()`, `"immunopeptidomics"` -> `MS(mhc=True)`, `"proteomics"` -> `MS(mhc=False)`, `"ribosome"`/`"riboseq"` -> `RiboSeq()`. Pre-0.28 names (`"shotgun"`, `"mhc"`, `"hla"`) still work with a deprecation warning.
- **Peptide counting:** peptides count once across assay types and I/L-equivalent sequences. Nested peptides (e.g. MHC length variants) count as one (maximum non-nested antichain, so stricter rules always select subsets; 234 of 916 multi-peptide ORFs have <2 non-nested peptides).
- **Composition & aggregates:** each side of `&` is evaluated independently (`MS(mhc=False) & MS(unique=True)` requires a proteomics peptide plus a unique peptide, not one peptide with both). Aggregate counts satisfy `RiboSeq()`/`MS()` once but never `min_studies > 1`, `min_peptides > 1`, `unique`, `reviewed`, or `resolved=True`.
- **Serialization:** layers store canonicalized rules (readable via `EvidenceRule.from_dict`), so equivalent rules produce the same proteome identity. Note: translation or peptide detection does not prove a stable functional protein, and absent evidence does not prove non-translation.

## Every transcript, and excluded ORFs

Each extra ORF emits one protein regardless of transcript multiplicity. `entry.occurrences` lists all encoding transcripts (source transcript first); each `Occurrence` holds transcript, gene, transcript `start`/`end`, genomic `coding_blocks`, and `on_source_transcript`. Annotated entries have one occurrence on their own transcript.

```python
from collections import Counter

ms_orfs = [e for e in proteome if e.kind == "extra_orf"]
print(Counter(min(len(e.occurrences), 5) for e in ms_orfs))
print(Counter(e.reason for e in proteome.excluded))
```

```text
Counter({5: 1253, 1: 345, 2: 254, 3: 184, 4: 145})
Counter({'ORF splice path mismatch': 5})
```

- Over half of MS-supported ORFs (1,253/2,181) map to ≥5 Ensembl 115 transcripts. Because the bundled models were validated on Ensembl 101, retired/changed source transcripts may bind via another transcript (`entry.source_binding` gives the reason; 41 MS ORFs counted as `not_on_source_transcript`). Five bind to no Ensembl 115 transcript and appear in `proteome.excluded`.
- `identical_to_annotated` counts extra ORFs matching an annotated protein; both entries remain separate (use `proteome.by_sequence()` to group identical sequences).
- Source names resolve against the genome's species/assembly (using installed liftover chains where needed); missing datasets/chains raise with install commands. Loaded `ORFCatalog` objects (or lists of them) also work directly as `nc_orf_sources`.

### Merging catalogues

Pass multiple catalogues for one species and assembly to combine them:

```python
from orfdata import load_catalog, merge_catalogs

catalogs = [load_catalog(), load_catalog("study-orfs.json.gz")]  # The bundled one and a local file.
proteome = reference_cds.with_nc_orfs(catalogs)  # Or pass merge_catalogs(catalogs).
```

Records from different catalogues merge when they share spliced coding path, protein, genetic code, and declared start codon (redundant starts like ATG change nothing); records within one catalogue stay untouched, and a record prefers an ORF on its own transcript.

- **IDs & collisions:** merged ORFs keep the first catalogue's ID, retain all source records in `record.members`, and list others in `equivalent_ids` as `source:id` (accepted by `catalog.get` and `ExtraORFs.for_orf`). Colliding IDs for *different* ORFs become `source:id` and bare IDs raise (same rule for direct `ORFCatalog(records, metadata)` construction; IDs must be unique per source). Punctuation collisions are percent-escaped; use explicit `catalog.get("native-id", source="study")` or `orfs.for_orf("native-id", source="study")` to disambiguate.
- **Evidence:** evidence unions across sources; peptides count once per sequence, and Ribo-seq studies sharing a PMID in `ribosome_study_pmids` count once toward `RiboSeq(min_studies=...)` (without PMIDs, differently labeled studies count separately).
- **Lookups & pins:** transcript/gene/biotype queries, `for_transcript`, and `ExtraORFs.for_gene(..., source=True)` match all member labels, and `on_source_transcript` holds if any member matches. Differing annotation pins leave the merged ORF unpinned while members retain their pins.
- **Validation & conflicts:** catalogues must share a strain (unknown is its own value) and have distinct sources; merged catalogues can be merged again. `catalog.metadata["conflicts"]` records shared coding paths with differing protein, genetic code, or start codon. Layer `source` joins catalogue releases (e.g. `orfdata-catalog:2026-10-11.1+orfdata-catalog:study-v1`); on the CLI, repeat `--nc-orf-sources FILE`.

## Viral proteomes

Combine reference CDS proteins, every bound catalogue ncORF, and every distinct bundled viral protein set associated with the host:

```python
combined = transcriptome.proteome(nc_orf_sources="all", viral="all")
proteins_by_id = combined.by_accession()
combined.write_fasta("human-all-proteins.fasta")
combined.save("human-all-proteins.proteome.json.gz")
```

- `combined.by_accession()` maps each unique accession to its `ProteinSequence` (`protein_source`, taxon, source); `by_sequence()` groups identical sequences while preserving separate identities. Unbound ncORFs go to `combined.excluded`.
- **Viral selection:** opt-in (`viral="all"` chooses the native RefSeq placement when bundled references share a protein set, as with HPV16, and raises if the host has no bundled viruses). Select specific viruses with `"HPV16"`, an exact reference ID (`"NC_001526.4"`), a `ViralReference` from `viral_reference(...)`, or a list (`viral=[first, second]`). `with_viral(...)` accepts the same inputs; viruses without a recorded host association are rejected. (HPV16 is currently the only released biological viral reference; multi-virus support is tested with synthetic viruses.)
- **Provenance & host extraction:** viral entries live in the same `Proteome` as `ProteinSequence` objects, keeping the virus taxon and a source label like `viral:HPV16@NC_001526.4`; their layer records accession, checksum, and host-range source. `proteome.host()` returns host proteins without viral entries.

For unbundled viral sequences, wrap a FASTA in `ProteinSet` (a sequence-only input container with no built-in host/virus semantics) and pass host association to `with_viral`:

```python
from orfdata import ProteinSet

# Template: substitute your FASTA, the virus taxon and your host-range source.
hpv16: ProteinSet = ProteinSet.from_fasta(
    "hpv16-proteins.fasta",
    name="HPV16",
    taxon_id=333760,
    source="Source database and release",
)
with_virus: Proteome = proteome.with_viral(
    hpv16,
    host_taxon_ids={9606},
    host_source="Host range source and date",
)
```

Use `with_protein_set` for a selected donor, transgene, or custom component (keeping its source reference separate from the target proteome assertion):

```python
from orfdata import ProteinSet, Proteome, ReferenceContext

human: ReferenceContext = ReferenceContext(
    9606, "human", "GRCh38", "Ensembl", "115"
)
mouse_reference: ReferenceContext = ReferenceContext(
    10090, "mouse", "GRCm39", "Ensembl", "115"
)
mouse: Proteome = Proteome(mouse_reference, ())
insert: ProteinSet = ProteinSet.from_fasta(
    "selected-human-insert.fasta",
    name="selected-human-insert",
    reference=human,
    source="Construct manifest 7",
)
chimera: Proteome = mouse.with_protein_set(
    insert,
    role="donor",
    target_taxon_ids={10090},
    target_source="Mouse line manifest 3",
)
```

- Adds only the listed sequences (retaining the source reference and target assertion without inferring placement or expression); target assertions are optional when `ProteinSet.reference` matches the proteome's. Re-adding identical content is idempotent; changed content under the same name fails.
- Use `ProteinSet` only for coordinate-free sequences; ncORFs with transcripts, coding paths, initiation context, or evidence belong in `ORFCatalog`/`ORFRecord`.

### ncORFs with or without an installed transcriptome

With a PyEnsembl transcriptome, build an ncORF-only proteome bound to its transcripts (checks exact spliced paths without reading reference CDSs or whole-genome DNA; unbound ORFs go to `nc_only.excluded`):

```python
nc_only = transcriptome.proteome(reference_cds=False, nc_orf_sources="all")
nc_only.write_fasta("reference-ncorfs.fasta")
```

```sh
orfdata proteome --species human --release 115 --no-reference-cds --nc-orf-sources all --output reference-ncorfs.fasta
```

Without an installed transcriptome, read the source ncORF catalogue or bundled viral records directly (source metadata stays attached, with no reference-transcriptome binding claimed):

```python
from orfdata import load_catalog

catalog = load_catalog(species="human")
nc_orfs_by_id = {record.orf_id: record for record in catalog.query(evidence="all")}
```

```sh
orfdata query --species human --evidence all --format fasta > nc-orfs.fasta
```

```python
from orfdata.viral import viral_reference

ref = viral_reference("NC_001526.4")
viral_by_id = {orf.orf_id: orf for orf in ref.orfs}
```

Use `viral_references(host="human")` (each exposing `.products` and `.orfs`) to browse bundled viral references (currently HPV16 in two coordinate placements). `viral=` in `Proteome.build` applies only to host proteomes; filter a combined proteome by `kind` to isolate subsets while retaining `write_fasta`, `by_accession`, and `save`:

```python
nc_only = combined.filter(lambda entry: entry.kind == "extra_orf")
virus_only = combined.filter(lambda entry: entry.kind == "viral")
```

## Sample-derived proteins

Keep protein origin separate from sample-specific sequence changes by supplying altered amino acids as `DerivedProtein` (orfdata does not infer sequences from VCFs or assert expression):

```python
from orfdata.proteome import DerivedProtein

altered = DerivedProtein(
    accession="sample-A:protein-1",
    sequence=altered_amino_acids,
    parent_accessions=("ENSP00000269305.4",),
    sample_id="sample-A",
    change_ids=("source-variant-id",),
    source="variant-caller-and-translation-release",
)
sample_proteome = combined.with_derived_proteins(altered)
sample_proteome.write_fasta("sample-A-proteins.fasta")
```

- **Parent rules:** parents must already be in the proteome (viral parents are unsupported). Entries get `kind="derived"`, inherit host `protein_source` (`mixed` across differing parent sources), and store parents, genes/transcripts, sample, changes, and optional source SHA-256 in `entry.derivation` (preserved in snapshots).
- **Disambiguation & coordinates:** for multi-transcript parents, pass `parent_transcript_ids=(...,)` (omitting an ambiguous choice raises). Reference coordinates and measurements are not copied onto derived sequences. FASTA headers include `sample`, `derived_from`, `parent_genes`, `parent_transcripts`, `changes`, and `source`.

## Proteins supplied by other tools

Adapters for RNA assembly or DNA prediction can attach sequences without naming an included parent via `ProducerInfo` (creating no genomic `Occurrence` mappings):

```python
from orfdata import ProducerInfo, ProteinSequence

reference = transcriptome.proteome()
rna_product: ProteinSequence = ProteinSequence.from_producer(
    "MPEPTIDE",
    producer=ProducerInfo(
        origin="nc_orf", method="rna_assembly", tool="isovar",
        tool_version="2.0", native_id="ASM42", sample_id="sample-A",
        gene_names=("GENE1",), reference=reference.reference,
        start_complete=False, stop_complete=None,
    ),
)
joint = reference.with_proteins([rna_product])
joint.save("joint.proteome.json.gz")
```

- **Identity & provenance:** `origin` gives the protein/ORF category; `method` and `tool` record production. `accession` qualifies `native_id` by producer and sample so samples can reuse native IDs; equal amino-acid sequences stay distinct. Re-adding identical records is idempotent; changing content under the same identity raises.
- **Exporters:** export wrappers are provenance, not identity. Use `exporters=("isovar",)` (merging direct and wrapped copies yields `exporters == ("isovar", "vaxrank")`; legacy singular `exporter=` from 0.35 remains readable).
- **Standalone collections & compatibility:** build standalone collections with `Proteome.from_proteins(proteins, reference=reference.reference)` (or `compatibility="mixed"` for mixed/unknown references) and combine via `reference.merge(producer_collection)`. Adding unknown references or `taxon_id=None` fragments (`taxon=unknown` in FASTA) to a known host requires `compatibility="allow_unknown"` (stored separately without rewriting source metadata); conflicting known species/references/taxa always fail.

### Producer records and evidence

Attach versioned non-sequence records (translations, evidence, events, outcomes) without importing the producer package or interpreting its namespaced `payload`:

```python
from orfdata import ProducerLink, ProducerRecord

translation = ProducerRecord(
    namespace="isovar", schema_version="export.v2", kind="translation",
    native_id="T1", sample_id="sample-A", payload={"cdna_id": "C1"},
)
evidence = ProducerRecord(
    namespace="isovar", schema_version="export.v2", kind="evidence",
    native_id="reads-1", sample_id="sample-A", support="rna_sequence",
    scope={"sample": "sample-A", "read_set": "R1"},
    payload={"read_count": 7},
)
unresolved = ProducerRecord(
    namespace="isovar", schema_version="export.v2", kind="event",
    native_id="E2", sample_id="sample-A", status="capped",
    complete=False, limits={"max_hypotheses": 4},
)
joint = joint.with_records(
    [translation, evidence, unresolved],
    links=[
        ProducerLink(translation.key, rna_product.accession, "protein", "translates_to"),
        ProducerLink(evidence.key, translation.key, "record", "supports_translation"),
    ],
)
```

- **Evidence semantics:** an `rna_sequence` record linked to a translation does not claim protein observation (emit a separate typed evidence record for protein observations). Many-to-many links are supported, and re-merging an identical record does not double-count reads.
- **Events & integrity:** events may record `zero_product`, `unknown`, `filtered`, `incomplete`, or `capped` with `complete`/`limits` and no protein link. Unknown namespaces/versions are preserved verbatim; native IDs stay separate from qualified `key`s; all links must resolve within the proteome; changes to records or links update `proteome.identity`.

## Save and reload

```python
identity = proteome.save("human-e115.proteome.json.gz")
same = Proteome.load("human-e115.proteome.json.gz")  # Offline: no genome or catalogue needed.
assert same.identity == identity
```

- **Schema & determinism:** saves deterministic bytes in snapshot schema v5 (`load` reads v1–v5, normalizing v4 exporter-specific keys to shared source identity while preserving export paths).
- **Content & verification:** stores all proteins, occurrences, evidence, layers, catalogue identities, and exclusions. `identity` is the content SHA-256 (independent of compression/formatting); `load` rejects identity mismatches, foreign-species host proteins, viral proteins without a matching host layer, or mismatched layer references.
- **Scale:** human Ensembl 115 + MS-supported ncORFs produces a ~57 MB snapshot (~8 s save, ~11 s load).

### Cache a built proteome

`ReferenceTranscriptome.proteome` delegates to `Proteome.build` (equivalent to `from_genome(isoforms=...)`, `with_nc_orfs(nc_orf_sources)`, and `with_viral(viral)`). Pass `cache=True` to store verified snapshots under the OpenVax DataCache root (`ORFDATA_CACHE`, `OPENVAX_DATA_CACHE`, or `cache_root=`; `cache_root` also sets catalogue lookup even when `cache=False`):

```python
proteome = transcriptome.proteome(nc_orf_sources=RiboSeq(min_studies=2) & MS(), cache=True)
```

- **Cache key:** hashes reference (custom local annotation files fingerprinted by size and SHA-256), isoform selection, evidence rule, catalogue/viral identities, snapshot schema, and orfdata version, stored beside `recipe.json`. Never downloads.
- **Performance & notes:** bundled-only Ensembl 115 takes ~30 s on first build and ~7 s on cache hit (DataCache checksum skips re-serialization; optional datasets add load time before lookup). Cached/loaded proteins omit `.orf` (use `extra_orfs(genome)` for ORF objects).
- **Removed/compatibility args:** `nc_orfs`, `catalog`, `catalogs`, `evidence`, `nc_orf_evidence`, `extra_orf_evidence`, `annotated`, `extra_orfs`, and `host_sources` are removed from constructors; lower-level `with_extra_orfs(evidence, catalog=...)` remains for callers querying a supplied catalogue with a separate rule.

## Lower-level ORF lookup

`extra_orfs(genome, evidence=None)` returns every bound catalogue ORF as [`TranscriptORF`](reference.md#objects-and-queries) objects (with `source_failures` and `excluded`), defaulting to all evidence levels for variant annotation. Query via `for_transcript` (`include_annotated=True` adds annotated CDSs), `for_gene`, and `overlapping(...)`; see [identifiers](reference.md#identifiers).

## An annotation for the ncORFs

`write_annotation` exports the proteome's ncORFs as a GTF plus matching transcript and protein FASTAs so PyEnsembl-based tools can annotate and translate variants inside ncORFs:

```python
written = combined.write_annotation("ncorfs")
print(written["annotation_gtf"], written["transcript_count"])
```

```sh
orfdata proteome --species human --release 115 --nc-orf-sources ms \
  --output proteins.fasta --annotation ncorfs/
```

Each ncORF becomes one coding transcript on its host gene named by `orf_id` with its spliced CDS and translation. Reference CDS and viral entries are omitted (reference annotations already carry CDSs; viral entries have no host genomic placement). See [Downstream tools](downstream.md).

## FASTA headers

`write_fasta` writes 60-column sequences and (by default) one record per source protein using a uniform first whitespace-delimited token across reference CDS, ncORF, viral, and producer proteins:

```text
>origin=nc_orf|orf=uORF|method=rna_assembly|tool=isovar|gene=GENE1|aa=8|taxon=9606|source=producer%3Aisovar|sample=T1|id=ASM42|key=... kind=external protein_source=nc_orf ...
```

- **First token:** combines readable metadata (`origin`, `orf`, `method`, `tool`, `gene`, `aa`, `taxon`, `source`, `sample`, `id`, plus optional `run`/`gene_count` and producer version/provider/export-paths/reference/`start`/`stop`) with a 16-character `key` digest of the source-qualified accession. Unset gene/ORF labels serialize as `gene=unknown` / `orf=unknown` (set `ProducerInfo.orf_kind` e.g. `uORF`); multiple genes are comma-separated with `gene_count`. All token and description values are UTF-8 percent-escaped (`|`, `=`, commas, spaces, newlines).
- **Indexing & deduplication:** `proteome.fasta_index()` maps each FASTA first token to a tuple of its source protein(s) (token collisions raise before writing). `write_fasta(..., deduplicate=True)` merges *exact* amino-acid duplicates (never substrings) under a neutral count/length/group-key token listing all source accessions, `protein_source`s, and taxa; `fasta_index(deduplicate=True)` maps back to every contributing protein.
- **Description fields (`key=value`):** `protein_source` is `reference_cds`, `nc_orf`, `protein_set`, `viral`, or the producer's declared origin; legacy `kind` (`annotated`, `extra_orf`, etc.) remains for compatibility.
  - *Extra ORFs:* native accession (`orf_id`), first host `transcript`, `gene`, `gene_name`, `transcript_biotype`, verbatim `orf_type` ([ORF categories](reference.md#orf-categories)), `evidence`, `transcripts` count (when >1), and `source_transcript` when different from `transcript` ([identifiers](reference.md#identifiers)).
  - *Bundled viral:* exact reference `source`, `gene_name`, and `product` (may be absent on external FASTAs).
  - *Derived:* `derived_from`, `parent_genes`, `parent_transcripts`, `sample`, `changes`, and `source` (without claiming parent reference coordinates still apply).
  - *Producer:* tool version, provider, export paths, native ID, exact reference, source checksum, and start/stop completeness.
- **Snapshots:** FASTA headers show only the first occurrence and omit full evidence records, checksums, host-range attributions, and no-sequence outcomes; save a `.proteome.json.gz` snapshot alongside FASTA to preserve full provenance.

## Command line

```sh
orfdata proteome --species human --release 115 --output human-e115.fasta
orfdata proteome --species human --release 115 --isoforms longest --output human-one-per-gene.fasta
orfdata proteome --species human --release 115 --nc-orf-sources all
orfdata proteome --species human --release 115 --nc-orf-sources all --viral all --output human-all-proteins.fasta --snapshot human-all-proteins.proteome.json.gz
orfdata proteome --species human --release 115 --viral HPV16 --output human-hpv16.fasta
orfdata proteome --species mouse --release 115
orfdata proteome --species human --release 115 --no-reference-cds --nc-orf-sources all
orfdata proteome --species human --release 115 --no-reference-cds --viral HPV16
```

- **Defaults & isoforms:** reference CDS proteins with all isoforms; pass `--isoforms longest` for one per gene.
- **`--nc-orf-sources`:** accepts the same string selectors as Python or a local `.json`/`.json.gz` file; repeat or comma-separate to combine (legacy `--catalog`, `--catalogs`, and separate evidence flags were removed; use Python for composed rules like `RiboSeq(min_studies=2) & MS()`):

```sh
orfdata proteome --species human --release 115 --nc-orf-sources bundled,ncorf-mammals-human
orfdata proteome --species human --release 115 --nc-orf-sources ms --nc-orf-sources ribosome
orfdata proteome --species human --release 115 --nc-orf-sources my-orfs.json.gz
```

- **`--viral`:** `--viral all` adds every distinct host-associated bundled viral set (native placement); pass an exact reference ID for a specific placement or repeat `--viral` for multiple viruses.
- **Output & caching:** FASTA writes to `--output` or stdout; `--snapshot FILE` writes a snapshot; `--cache` reuses/stores builds under `--cache-root DIR` (also used for catalogues). A human summary prints to stderr; use `--summary FILE` or `--json` (with `--output`) for the full JSON summary.

## Not yet included

Mouse ncORFs come from Chang et al., Yang et al., and OpenProt once installed ([Mouse](catalogs.md#mouse)). Dog ncORFs and translated ERV ORFs without annotated transcripts need new source data ([data roadmap](https://github.com/openvax/orfdata/issues/3)). Circular-RNA, stop-codon readthrough, and non-AUG products can be modeled with `TranscriptORF.at` and `SourceRNA` ([examples](examples.md)), but no bundled catalogue supplies them yet.
