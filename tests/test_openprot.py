"""OpenProt mouse ORFs from real source rows, bound to real Ensembl 106 transcripts (#18, #55)."""

import gzip
import hashlib
import io
import zipfile
from dataclasses import replace
from pathlib import Path

import pytest

from orfdata import MS, RiboSeq, catalog_status, extra_orfs, load_catalog
from orfdata.catalogs import CatalogRegistry
from orfdata.data_resources import fetch_data
from orfdata.source_store import SourceStore

FIXTURES = Path(__file__).parent / "data/openprot"
STEM = "mouse-openprot-2_2-altprots+isoforms-min_2_pep-GRCm39.106"
# Sixteen rows for eight accessions: 10 on Ensembl transcripts, 6 on RefSeq ones.
COVERAGE = dict(records=8, distinct_protein_sequences=7, evidence_summaries=14, source_rows=16, resolved_rows=10,
                unresolved_rows=6, accessions=8, resolved_accessions=7)


def fixture_registry(tmp_path, paths=None, **coverage):
    """The packaged release, with the fixture archives in place of OpenProt's."""
    paths = paths or {kind: FIXTURES / f"{STEM}.{kind}.zip" for kind in ("tsv", "bed", "fasta")}
    packaged = CatalogRegistry().info("openprot-mouse")
    sources = tuple(replace(s, url=f"https://example.invalid/{STEM}.{s.asset_id}.zip",
                            sha256=hashlib.sha256(paths[s.asset_id].read_bytes()).hexdigest(),
                            size=paths[s.asset_id].stat().st_size) for s in packaged.sources)
    manifest = replace(packaged, sources=sources, coverage=dict(COVERAGE, **coverage))
    release = dict(manifest=manifest.to_dict(), distribution=dict(access_terms="fixture", redistributable=False),
                   assets={})
    registry = CatalogRegistry({manifest.catalog_id: dict(default_version=manifest.version,
                                                          versions={manifest.version: release},
                                                          priority=CatalogRegistry().priority(manifest.catalog_id))},
                               cache_root=tmp_path / "cache")
    return registry, {k: str(v) for k, v in paths.items()}


@pytest.fixture
def catalog(tmp_path):
    registry, paths = fixture_registry(tmp_path)
    registry.build("openprot-mouse", source_paths=paths)
    return registry.open_build("openprot-mouse")


@pytest.fixture
def ensembl106(tmp_path):
    """Real Ensembl 106 GTF lines and cDNA/ncRNA sequences for the fixture's transcripts."""
    from pyensembl import Genome
    from pyensembl.species import find_species_by_name

    gtf, fasta = tmp_path / "e106.gtf", tmp_path / "e106.fa"
    gtf.write_bytes(gzip.decompress((FIXTURES / "ensembl106.gtf.gz").read_bytes()))
    fasta.write_bytes(gzip.decompress((FIXTURES / "ensembl106.cdna.fa.gz").read_bytes()))
    genome = Genome("GRCm39", "ensembl", "106", gtf_path_or_url=str(gtf),
                    transcript_fasta_paths_or_urls=[str(fasta)], cache_directory_path=str(tmp_path / "pyensembl"))
    genome.species = find_species_by_name("mouse")
    genome.index()
    yield genome
    genome.close()


def test_rows_become_records_from_their_bed_blocks(catalog):
    assert sorted(r.orf_id for r in catalog.records) == [
        "II_085990", "II_1000149", "II_912148", "IP_1064920", "IP_824214",
        "IP_824771@ENSMUST00000187264.2", "IP_824771@ENSMUST00000188314.2", "IP_825804"]
    rab1a = catalog.get("II_085990")
    # The TSV says 20151629-20174844; the BED blocks, and Ensembl, put the ORF one base later (#55).
    assert rab1a.coding_blocks == ((20151630, 20151652), (20165630, 20165702), (20168813, 20168908),
                                   (20174648, 20174845))
    assert (rab1a.transcript_id, rab1a.gene_id, rab1a.biotype, rab1a.strand) == (
        "ENSMUST00000109601.8", "ENSMUSG00000020149", "Isoform", "+")
    assert rab1a.reference_context.key == catalog.records[0].reference_context.key
    assert (rab1a.reference_context.annotation_name, rab1a.reference_context.annotation_version) == ("ensembl", "106")
    # One protein on transcripts of three overlapping genes is one record, on the first transcript.
    assert catalog.get("IP_1064920").transcript_id == "ENSMUST00000167713.2"
    # RefSeq rows are listed, not dropped silently; IP_957586 has only RefSeq rows.
    unresolved = catalog.metadata["unresolved"]
    assert len(unresolved) == 6 and {u["protein"] for u in unresolved} == {"IP_957586", "II_1000149", "IP_1064920"}
    assert catalog.metadata["unresolved_reasons"] == {
        "RefSeq transcript assignment; no RefSeq annotation is pinned": 6}
    with pytest.raises(KeyError):
        catalog.get("IP_957586")


def test_scores_are_aggregate_counts_for_the_protein(catalog):
    copies = [catalog.get(f"IP_824771@ENSMUST0000018{n}.2") for n in ("7264", "8314")]
    assert copies[0].protein_sequence == copies[1].protein_sequence and copies[0].contig == "Y"
    assert copies[0].evidence.summaries == copies[1].evidence.summaries  # One count, not two.
    ms, te = catalog.get("II_912148").evidence.summaries
    assert (ms.metric, ms.value, te.metric, te.value) == ("MS score", 3, "TE Translation Event score", 6)
    assert ms.scope == "protein_sequence" and ms.target.identifier == "II_912148"
    assert len(catalog.evidence_summaries) == 14

    def selected(rule):
        return sorted(r.orf_id.split("@")[0] for r in catalog.query(evidence=rule))

    assert len(selected(MS())) == 8
    # A sum of per-study unique peptides is not two distinct peptides, nor six studies.
    assert selected(MS(min_peptides=2)) == [] and selected(RiboSeq(min_studies=2)) == []
    assert selected(RiboSeq()) == selected(RiboSeq() & MS()) == ["II_912148", "IP_825804"]


def test_records_bind_to_their_native_ensembl_106_transcripts(catalog, ensembl106):
    for record in catalog.records:
        transcript = ensembl106.transcript_by_id(record.transcript_id.split(".")[0])
        if record.orf_id == "IP_825804":  # A TEC transcript: in Ensembl's GTF, absent from its cDNA/ncRNA files.
            with pytest.raises(ValueError, match="sequence unavailable"):
                record.bind(transcript)
            continue
        bound = record.bind(transcript)
        assert bound.protein_sequence == record.protein_sequence and bound.on_source_transcript
    found = extra_orfs(ensembl106, catalog=catalog, evidence=None)
    assert sorted({o.orf_id for o in found}) == sorted(r.orf_id for r in catalog.records if r.orf_id != "IP_825804")
    assert [(e.orf_id, e.reason) for e in found.excluded] == [("IP_825804", "ORF transcript sequence unavailable")]
    # IP_1064920's path is on three transcripts of three genes.
    assert sorted(o.transcript.id for o in found.for_orf("IP_1064920")) == [
        "ENSMUST00000167713", "ENSMUST00000232739", "ENSMUST00000233672"]
    assert len(found.for_orf("II_912148")) == 1 and len(catalog.get("II_912148").coding_blocks) == 15


def test_load_catalog_opens_the_build_and_status_reports_it(catalog, tmp_path):
    registry, paths = fixture_registry(tmp_path)  # Same cache root as the fixture's build.
    assert registry.published("openprot-mouse") is False
    mouse = load_catalog(species="mouse", registry=registry)
    assert mouse.records == catalog.records and mouse.source == "openprot-mouse:2.2-1"
    built = next((tmp_path / "cache").rglob("catalog.json.gz"))
    assert load_catalog(species="mouse", registry=registry,
                        expected_sha256=hashlib.sha256(built.read_bytes()).hexdigest()).records == catalog.records
    with pytest.raises(ValueError, match="checksum mismatch"):
        load_catalog(species="mouse", registry=registry, expected_sha256="0" * 64)
    status = {s.name: s for s in catalog_status(registry=registry)}
    assert (status["openprot-mouse"].installed, status["openprot-mouse"].acquire) == ("built", "build")
    assert status["openprot-mouse"].selected and status["bundled"].installed == "bundled"


def rewrite(tmp_path, kind, change):
    path = tmp_path / f"{STEM}.{kind}.zip"
    with zipfile.ZipFile(FIXTURES / path.name) as source:
        text = change(source.read(f"{STEM}.{kind}").decode())
    buffer = io.BytesIO()
    with zipfile.ZipFile(buffer, "w") as target:
        target.writestr(f"{STEM}.{kind}", text)
    path.write_bytes(buffer.getvalue())
    return path


def test_sources_that_disagree_fail_the_build(tmp_path):
    paths = {kind: FIXTURES / f"{STEM}.{kind}.zip" for kind in ("tsv", "bed", "fasta")}
    # A BED row moved one base, whole, no longer matches its TSV row's convention.
    moved = rewrite(tmp_path, "bed", lambda text: text.replace("chr11\t20151629\t20174845\t",
                                                               "chr11\t20151630\t20174846\t", 1))
    registry, sources = fixture_registry(tmp_path, dict(paths, bed=moved))
    with pytest.raises(ValueError, match=r"line 2 \(II_085990 on ENSMUST00000109601.8\) disagrees with its BED row"):
        registry.build("openprot-mouse", source_paths=sources)
    assert registry.inspect_build("openprot-mouse").status == "missing"
    mito = rewrite(tmp_path, "tsv", lambda text: text.replace("\t11\t20151629\t", "\tMT\t20151629\t", 1))
    registry, sources = fixture_registry(tmp_path, dict(paths, tsv=mito))
    with pytest.raises(ValueError, match="line 2 .II_085990. is mitochondrial"):
        registry.build("openprot-mouse", source_paths=sources)
    registry, sources = fixture_registry(tmp_path, source_rows=17)
    with pytest.raises(ValueError, match="source_rows is 16, but the manifest declares 17"):
        registry.build("openprot-mouse", source_paths=sources)


def test_the_packaged_mouse_release_is_built_from_openprot_never_downloaded():
    registry = CatalogRegistry()
    manifest = registry.info("openprot-mouse")
    tsv = next(s for s in manifest.sources if s.asset_id == "tsv")
    # The pin recorded when the source was first qualified (#18).
    assert tsv.sha256 == "4b4f466084224d4796a68d77913997eace60a31b43e1c9497d85f5af5e62c1b0"
    assert tsv.url.startswith("https://api.openprot.org/api/2.0/MM/downloads/") and not tsv.redistributable
    assert manifest.coverage["records"] == 2976 and manifest.coverage["unresolved_rows"] == 4571
    with pytest.raises(ValueError, match="no published artifact; build it"):
        registry.download("openprot-mouse")
    row = next(s for s in catalog_status() if s.name == "openprot-mouse")
    assert (row.species, row.genome_build, row.installed, row.acquire, row.selected) == (
        "mus_musculus", "GRCm39", None, "build", True)


def test_a_built_release_opens_inspects_and_queries_like_a_download(catalog, tmp_path, capsys):
    import json

    from orfdata.cli import run

    registry, _ = fixture_registry(tmp_path)
    assert registry.open("openprot-mouse").records == catalog.records
    assert registry.inspect("openprot-mouse").status == "available"
    definitions = tmp_path / "registry.json"
    definitions.write_text(json.dumps(registry._definitions))
    run(["catalogs", "--registry", str(definitions), "--cache-root", str(tmp_path / "cache"), "query",
         "openprot-mouse", "--orf-id", "II_085990", "--json"])
    assert [r["orf_id"] for r in json.loads(capsys.readouterr().out)["records"]] == ["II_085990"]
    # A split accession's bare ID names its records.
    with pytest.raises(ValueError, match=r"IP_824771 names several ORFs: IP_824771@ENSMUST00000187264.2, "
                                         r"IP_824771@ENSMUST00000188314.2"):
        catalog.get("IP_824771")
    with pytest.raises(ValueError, match="build it from its pinned sources .*'openprot-mouse', '2.2-1'"):
        registry.download("openprot-mouse")


def test_a_damaged_build_says_to_rebuild(catalog, tmp_path):
    registry, paths = fixture_registry(tmp_path)
    built = next((tmp_path / "cache").rglob("catalog.json.gz"))
    built.chmod(0o644)
    built.write_bytes(built.read_bytes() + b"x")
    assert next(s for s in catalog_status(registry=registry) if s.name == "openprot-mouse").installed == "damaged"
    for expected in (None, "0" * 64):
        with pytest.raises(ValueError, match=r"catalogue, which is damaged: build it again .*force=True.* --force\."):
            load_catalog(species="mouse", registry=registry, expected_sha256=expected)
    registry.build("openprot-mouse", source_paths=paths, force=True)
    assert load_catalog(species="mouse", registry=registry).records == catalog.records


def test_missing_build_requests_data_without_an_installation_extra(monkeypatch, tmp_path):
    monkeypatch.setenv("ORFDATA_CACHE", str(tmp_path))
    with pytest.raises(ValueError, match="need the openprot-mouse 2.2-1 catalogue, which is not "
                         "installed: build it.*the ncorf-mammals-mouse 1 catalogue.*orfdata setup --species mus_musculus"):
        load_catalog(species="mouse")
    row = next(s for s in catalog_status() if s.name == "openprot-mouse")
    assert (row.installed, row.acquire) == (None, "build")


def test_a_build_only_default_leaves_published_releases_working(tmp_path):
    registry, _ = fixture_registry(tmp_path)
    definitions = registry._definitions
    release = definitions["openprot-mouse"]["versions"]["2.2-1"]
    older = dict(release, manifest=dict(release["manifest"], version="2.2-0"),
                 assets={"catalog.json.gz": dict(url="https://example.invalid/c.json.gz", sha256="a" * 64, size=1)})
    definitions["openprot-mouse"]["versions"]["2.2-0"] = older
    registry = CatalogRegistry(definitions, cache_root=tmp_path / "cache")
    assert registry.inspect("openprot-mouse", "2.2-0").status == "missing"
    assert registry.inspect("openprot-mouse").status == "missing"  # The build-only default, not yet built.
    assert {s.version for s in catalog_status(registry=registry) if s.name == "openprot-mouse"} == {"2.2-0", "2.2-1"}


def _species_fixture_registry(tmp_path, catalog_id, stem, coverage, *, processing_override=None):
    paths = {kind: FIXTURES / f"{stem}.{kind}.zip" for kind in ("tsv", "bed", "fasta")}
    packaged = CatalogRegistry().info(catalog_id)
    sources = tuple(replace(s, url=f"https://example.invalid/{stem}.{s.asset_id}.zip",
                            sha256=hashlib.sha256(paths[s.asset_id].read_bytes()).hexdigest(),
                            size=paths[s.asset_id].stat().st_size) for s in packaged.sources)
    processing = dict(packaged.processing, **(processing_override or {}))
    manifest = replace(packaged, sources=sources, coverage=coverage, processing=processing)
    release = dict(manifest=manifest.to_dict(), distribution=dict(access_terms="fixture", redistributable=False),
                   assets={})
    registry = CatalogRegistry({manifest.catalog_id: dict(default_version=manifest.version,
                                                          versions={manifest.version: release},
                                                          priority=CatalogRegistry().priority(manifest.catalog_id),
                                                          optional=CatalogRegistry().optional(manifest.catalog_id))},
                               cache_root=tmp_path / "cache")
    return registry, {k: str(v) for k, v in paths.items()}


def test_openprot_yeast_builds_and_binds_to_ensembl_106_s288c(tmp_path):
    from pyensembl import Genome
    from pyensembl.species import find_species_by_name

    stem = "yeast_s288c-openprot-2_2-altprots+isoforms-min_2_pep-R64-1-1.106"
    coverage = dict(records=3, distinct_protein_sequences=3, evidence_summaries=6, source_rows=6,
                    resolved_rows=3, unresolved_rows=3, accessions=3, resolved_accessions=3)
    registry, paths = _species_fixture_registry(tmp_path, "openprot-yeast", stem, coverage)
    registry.build("openprot-yeast", source_paths=paths)
    yeast_catalog = registry.open("openprot-yeast")
    assert sorted(r.orf_id for r in yeast_catalog.records) == ["IP_003019", "IP_010839", "IP_015446"]
    assert len(yeast_catalog.metadata["unresolved"]) == 3
    ip = yeast_catalog.get("IP_003019")
    assert ip.coding_blocks == ((816206, 816322),)
    assert ip.reference_context.strain == "S288c" and ip.reference_context.strain_taxon_id == 559292

    gtf, fasta = tmp_path / "y106.gtf", tmp_path / "y106.fa"
    gtf.write_bytes(gzip.decompress((FIXTURES / "yeast-ensembl106.gtf.gz").read_bytes()))
    fasta.write_bytes(gzip.decompress((FIXTURES / "yeast-ensembl106.cdna.fa.gz").read_bytes()))
    genome = Genome("R64-1-1", "ensembl", "106", gtf_path_or_url=str(gtf),
                    transcript_fasta_paths_or_urls=[str(fasta)], cache_directory_path=str(tmp_path / "pyensembl"))
    genome.species = find_species_by_name("saccharomyces_cerevisiae")
    genome.index()
    try:
        for record in yeast_catalog.records:
            transcript = genome.transcript_by_id(record.transcript_id)
            bound = record.bind(transcript, context=record.reference_context)
            assert bound.protein_sequence == record.protein_sequence and bound.on_source_transcript
    finally:
        genome.close()


def test_openprot_human_builds_with_mitochondrial_table_and_binds_ensembl_106(tmp_path):
    from pyensembl import Genome
    from pyensembl.species import find_species_by_name

    stem = "human-openprot-2_2-altprots+isoforms-min_2_pep-GRCh38.106"
    coverage = dict(records=5, distinct_protein_sequences=4, evidence_summaries=8, source_rows=14,
                    resolved_rows=6, unresolved_rows=8, accessions=5, resolved_accessions=4)
    registry, paths = _species_fixture_registry(tmp_path, "openprot-human", stem, coverage)
    fetch_data(
        "openprot-human", kind="catalog", source_paths=str(FIXTURES),
        options={"registry": registry, "build": True},
    )
    human_catalog = registry.open("openprot-human")
    assert sorted(r.orf_id for r in human_catalog.records) == [
        "IP_057533",
        "IP_059854",
        "IP_063140@ENST00000327582.5",
        "IP_063140@ENST00000447263.1",
        "IP_306399",
    ]
    assert len(human_catalog.metadata["unresolved"]) == 8
    assert any(u["protein"] == "IP_306399" and u["transcript"] == "ND4" for u in human_catalog.metadata["unresolved"])
    mt = human_catalog.get("IP_306399")
    assert (mt.contig, mt.transcript_id, mt.translation_table) == ("MT", "ENST00000361381.2", 2)

    # Without an explicit mitochondrial translation table, the Ensembl MT row must fail closed.
    bad_registry, bad_paths = _species_fixture_registry(
        tmp_path / "no-mt", "openprot-human", stem, coverage, processing_override={"translation_tables": {}},
    )
    with pytest.raises(ValueError, match="IP_306399.*is mitochondrial"):
        bad_registry.build("openprot-human", source_paths=bad_paths)

    gtf, fasta = tmp_path / "h106.gtf", tmp_path / "h106.fa"
    gtf.write_bytes(gzip.decompress((FIXTURES / "human-ensembl106.gtf.gz").read_bytes()))
    fasta.write_bytes(gzip.decompress((FIXTURES / "human-ensembl106.cdna.fa.gz").read_bytes()))
    genome = Genome("GRCh38", "ensembl", "106", gtf_path_or_url=str(gtf),
                    transcript_fasta_paths_or_urls=[str(fasta)], cache_directory_path=str(tmp_path / "pyensembl"))
    genome.species = find_species_by_name("human")
    genome.index()
    try:
        for record in human_catalog.records:
            transcript = genome.transcript_by_id(record.transcript_id.split(".")[0])
            bound = record.bind(transcript)
            assert bound.protein_sequence == record.protein_sequence and bound.on_source_transcript
        mt_bound = mt.bind(genome.transcript_by_id("ENST00000361381"))
        assert (mt_bound.start_codon, mt_bound.stop_codon, mt_bound.translation_table) == ("ATA", "AGG", 2)
    finally:
        genome.close()


def test_openprot_disambiguates_multiple_paths_on_same_transcript(tmp_path):
    # Regression test for tandem-repeat proteins (e.g. human IP_2280416 on ENST00000184956.11)
    # placed at two distinct genomic spans on the same transcript.
    paths = {kind: FIXTURES / f"{STEM}.{kind}.zip" for kind in ("tsv", "bed", "fasta")}
    with zipfile.ZipFile(paths["tsv"]) as z:
        tsv_lines = z.read(f"{STEM}.tsv").decode().splitlines()
    with zipfile.ZipFile(paths["bed"]) as z:
        bed_lines = [line for line in z.read(f"{STEM}.bed").decode().splitlines() if line.strip()]
    # Duplicate row 2 (single-exon or multi-exon II_085990) shifted +1000 bp on the same transcript.
    row_cols = tsv_lines[1].split("\t")
    bed_cols = bed_lines[0].split("\t")
    row_cols[9] = str(int(row_cols[9]) + 1000)
    row_cols[10] = str(int(row_cols[10]) + 1000)
    bed_cols[1] = str(int(bed_cols[1]) + 1000)
    bed_cols[2] = str(int(bed_cols[2]) + 1000)
    bed_cols[6] = bed_cols[1]
    bed_cols[7] = bed_cols[2]
    dup_tsv = rewrite(tmp_path, "tsv", lambda text: text.rstrip("\n") + "\n" + "\t".join(row_cols) + "\n")
    dup_bed = rewrite(tmp_path, "bed", lambda text: text.rstrip("\n") + "\n" + "\t".join(bed_cols) + "\n")
    registry, sources = fixture_registry(
        tmp_path, dict(paths, tsv=dup_tsv, bed=dup_bed),
        records=9, source_rows=17, resolved_rows=11,
    )
    registry.build("openprot-mouse", source_paths=sources)
    built = registry.open("openprot-mouse")
    repeat_ids = sorted(r.orf_id for r in built.records if r.orf_id.startswith("II_085990@"))
    assert repeat_ids == [
        "II_085990@ENSMUST00000109601.8:20151630-20174845",
        "II_085990@ENSMUST00000109601.8:20152630-20175845",
    ]
    with pytest.raises(ValueError, match="II_085990 names several ORFs"):
        built.get("II_085990")


def test_openprot_species_coverage_and_packaged_human_yeast_releases():
    from orfdata.sources.openprot import openprot_species_coverage

    coverage = openprot_species_coverage()
    assert coverage["release"] == "2.2" and coverage["redistributable"] is True
    assert "CC BY 4.0" in coverage["access_terms"]
    assert "10.1093/nar/gkag1212" in coverage["citation"]
    species = coverage["species"]
    assert species["homo_sapiens"]["status"] == "available_build_only"
    assert species["mus_musculus"]["status"] == "available_build_only"
    assert species["saccharomyces_cerevisiae"]["status"] == "available_build_only"
    assert species["canis_lupus_familiaris"]["status"] == "unavailable_in_source"
    assert species["felis_catus"]["status"] == "unavailable_in_source"
    registry = CatalogRegistry()
    assert registry.optional("openprot-human") is True
    assert registry.optional("openprot-yeast") is False
    assert registry.info("openprot-human").coverage["records"] == 113055
    assert registry.info("openprot-yeast").coverage["records"] == 3
    for name in ("openprot-mouse", "openprot-human", "openprot-yeast"):
        metadata = registry.download_metadata(name)
        assert "CC BY 4.0" in metadata["distribution"]["access_terms"]
        assert not registry.published(name)
        with pytest.raises(ValueError, match="no published artifact; build it"):
            registry.download(name)


def test_openprot_human_directory_must_have_all_original_files(tmp_path, monkeypatch):
    import datacache

    def offline(*args, **kwargs):
        pytest.fail("A directory build must not try a network download")

    monkeypatch.setattr(SourceStore, "acquire", offline)
    registry = CatalogRegistry(cache_root=tmp_path / "cache")
    with pytest.raises(FileNotFoundError, match="human-openprot-2_2.*tsv.zip"):
        registry.build("openprot-human", source_paths=tmp_path)
    # The shipped test files have the correct names but are only small extracts.
    with pytest.raises(datacache.FileValidationError):
        registry.build("openprot-human", source_paths=FIXTURES)
    assert registry.inspect_build("openprot-human").status == "missing"


def test_openprot_outage_reports_the_version_and_offline_recovery(tmp_path, monkeypatch):
    from urllib.error import HTTPError

    def unavailable(self, url, *args, **kwargs):
        raise HTTPError(url, 500, "File missing", None, None)

    monkeypatch.setattr(SourceStore, "acquire", unavailable)
    registry = CatalogRegistry(cache_root=tmp_path)
    with pytest.raises(OSError, match="500.*catalogs build openprot-human --version 2.2-1 --source-path DIR") as exc:
        registry.build("openprot-human")
    assert isinstance(exc.value.__cause__, HTTPError)
    assert registry.inspect_build("openprot-human").status == "missing"
