"""GENCODE Phase 2 Ribo-seq ORF importer, lineage reconciliation, and binding tests."""

import gzip
import hashlib
from dataclasses import replace
from pathlib import Path

import pytest

from orfdata import (
    MS,
    ORFCatalog,
    ORFModel,
    ORFRecord,
    RiboSeq,
    TranscriptORF,
    extra_orfs,
    load_catalog,
    merge_catalogs,
)
from orfdata.catalogs import CatalogRegistry
from orfdata.sources.gencode_riboseq import (
    GENCODE_ORF_GLOSSARY,
    gencode_phase2_coverage,
    normalize_phase2_biotype,
    parse_phase2_bed,
    reconcile_phase1_phase2,
)

FIXTURES = Path(__file__).parent / "data/gencode_phase2"

FIXTURE_COVERAGE = {
    "gencode-riboseq-phase2-primary": dict(
        records=12,
        distinct_protein_sequences=12,
        evidence_summaries=12,
        source_rows=12,
        resolved_rows=12,
        unresolved_rows=0,
        non_standard_start_rows=5,
    ),
    "gencode-riboseq-phase2-comprehensive": dict(
        records=15,
        distinct_protein_sequences=15,
        evidence_summaries=15,
        source_rows=15,
        resolved_rows=15,
        unresolved_rows=0,
        non_standard_start_rows=7,
    ),
}


def fixture_files(tier):
    return dict(
        bed=FIXTURES / f"Ribo-seq_ORFs.{tier}.bed",
        fna=FIXTURES / f"Ribo-seq_ORFs.{tier}.fna",
        faa=FIXTURES / f"Ribo-seq_ORFs.{tier}.faa",
        gtf=FIXTURES / "gencode.v45.fixture.gtf.gz",
        transcripts=FIXTURES / "gencode.v45.fixture.transcripts.fa.gz",
    )


def fixture_registry(tmp_path, *catalog_names, overrides=None, coverage_overrides=None):
    packaged = CatalogRegistry()
    definitions = {}
    for name in catalog_names:
        tier = "primary" if name.endswith("-primary") else "comprehensive"
        files = dict(fixture_files(tier))
        if overrides and name in overrides:
            files.update(overrides[name])
        manifest = packaged.info(name)
        sources = tuple(
            replace(
                asset,
                url=f"https://example.invalid/{Path(files[asset.asset_id]).name}",
                sha256=hashlib.sha256(Path(files[asset.asset_id]).read_bytes()).hexdigest(),
                size=Path(files[asset.asset_id]).stat().st_size,
            )
            for asset in manifest.sources
        )
        by_id = {asset.asset_id: asset for asset in sources}
        ref = replace(
            manifest.references[0],
            source_sha256=by_id["gtf"].sha256,
            sequence_sha256=by_id["transcripts"].sha256,
        )
        coverage = dict(FIXTURE_COVERAGE[name])
        if coverage_overrides and name in coverage_overrides:
            coverage.update(coverage_overrides[name])
        manifest = replace(manifest, references=(ref,), sources=sources, coverage=coverage)
        release = dict(
            manifest=manifest.to_dict(),
            distribution=dict(access_terms="fixture", redistributable=True),
            assets={},
        )
        definitions[name] = dict(
            default_version=manifest.version,
            versions={manifest.version: release},
            priority=packaged.priority(name),
            optional=packaged.optional(name),
        )
    registry = CatalogRegistry(definitions, cache_root=tmp_path / "cache")
    return registry


def build_fixture_catalog(tmp_path, name, *, overrides=None, coverage_overrides=None):
    tier = "primary" if name.endswith("-primary") else "comprehensive"
    files = dict(fixture_files(tier))
    if overrides:
        files.update(overrides)
    registry = fixture_registry(
        tmp_path,
        name,
        overrides={name: files},
        coverage_overrides={name: coverage_overrides} if coverage_overrides else None,
    )
    return registry.build(name, source_paths={k: str(v) for k, v in files.items()})


def build_gencode_v45_genome(tmp_path):
    from pyensembl import Genome
    from pyensembl.species import find_species_by_name

    tmp_path.mkdir(parents=True, exist_ok=True)
    gtf_path = tmp_path / "gencode.v45.fixture.gtf"
    gtf_path.write_bytes(gzip.decompress((FIXTURES / "gencode.v45.fixture.gtf.gz").read_bytes()))
    fa_path = tmp_path / "gencode.v45.fixture.transcripts.fa"
    cleaned = []
    for line in gzip.decompress((FIXTURES / "gencode.v45.fixture.transcripts.fa.gz").read_bytes()).decode().splitlines():
        if line.startswith(">"):
            cleaned.append(">" + line[1:].split("|", 1)[0])
        else:
            cleaned.append(line)
    fa_path.write_text("\n".join(cleaned) + "\n")
    genome = Genome(
        "GRCh38",
        "gencode",
        "45",
        gtf_path_or_url=str(gtf_path),
        transcript_fasta_paths_or_urls=[str(fa_path)],
        cache_directory_path=str(tmp_path / "pyensembl"),
    )
    genome.species = find_species_by_name("human")
    genome.index()
    return genome


def test_registry_pins_phase2_optional_and_keeps_phase1_default():
    registry = CatalogRegistry()
    primary = registry.info("gencode-riboseq-phase2-primary")
    comprehensive = registry.info("gencode-riboseq-phase2-comprehensive")
    assert registry.optional("gencode-riboseq-phase2-primary") is True
    assert registry.optional("gencode-riboseq-phase2-comprehensive") is True
    assert registry.priority("gencode-riboseq-phase2-primary") < registry.priority("gencode-riboseq-phase2-comprehensive")
    assert primary.coverage["records"] == 10127
    assert comprehensive.coverage["records"] == 28359
    assert primary.references[0].annotation_name == "gencode"
    assert primary.references[0].annotation_version == "45"
    # Default bundled human catalogue remains reproducible Phase 1 (7,264 ORFs).
    bundled = load_catalog()
    assert len(bundled.records) == 7264
    assert bundled.metadata["dataset_version"] == "2026-10-11.1"
    coverage = gencode_phase2_coverage()
    assert coverage["releases"]["phase1_bundled"]["portal_peptidein_subset"] == 121
    assert coverage["releases"]["phase2_primary"]["records"] == 10127
    assert coverage["releases"]["phase2_comprehensive"]["records"] == 28359
    assert "not protein-detection evidence" in coverage["protein_evidence_boundary"]
    assert set(GENCODE_ORF_GLOSSARY) >= {
        "uORF", "uoORF", "intORF", "dORF", "doORF", "lncRNA", "processed_transcript", "CDS"
    }


def test_phase2_primary_and_comprehensive_import_categories_starts_and_evidence(tmp_path):
    primary = build_fixture_catalog(tmp_path / "p", "gencode-riboseq-phase2-primary")
    comp = build_fixture_catalog(tmp_path / "c", "gencode-riboseq-phase2-comprehensive")

    assert len(primary.records) == 12
    assert len(comp.records) == 15
    assert primary.metadata["raw_biotype_counts"] == {
        "PT": 2,
        "dORF": 2,
        "doORF": 1,
        "intORF": 1,
        "lncRNA": 1,
        "uORF": 4,
        "uoORF": 1,
    }
    assert primary.metadata["normalized_biotype_counts"] == {
        "dORF": 2,
        "doORF": 1,
        "intORF": 1,
        "lncRNA": 1,
        "processed_transcript": 2,
        "uORF": 4,
        "uoORF": 1,
    }
    assert primary.metadata["raw_source_labels"] == {
        "c1riboseqorf784": "PT",
        "c7riboseqorf955": "PT",
    }
    # Raw CDS label on PEG10 is preserved verbatim without coercion.
    peg10_cds = comp.get("c7riboseqorf953")
    assert peg10_cds.biotype == "CDS"
    assert peg10_cds.start_codon == "GTG"
    # Table-1 CTG start requires no non-standard start declaration.
    peg10_ctg = comp.get("c7riboseqorf952")
    assert peg10_ctg.biotype == "uORF"
    assert peg10_ctg.start_codon is None
    assert peg10_ctg.initiation_context is not None
    assert peg10_ctg.initiation_context.start_codon == "CTG"
    # Near-cognate and rare starts are declared explicitly on ORFModel.
    assert primary.get("c1riboseqorf1526").start_codon == "AAG"
    assert primary.get("c1riboseqorf784").start_codon == "AGG"
    assert primary.get("c1riboseqorf785").start_codon == "GTG"
    assert primary.get("c14riboseqorf406").start_codon == "TGG"
    # Host transcript biotype is tracked separately from normalized ORF category.
    assert "protein_coding" in primary.metadata["host_transcript_biotype_counts"]
    assert "lncRNA" in primary.metadata["host_transcript_biotype_counts"]
    assert primary.metadata["gene_name_discrepancies"] == []
    # Phase 2 .faa translations are computational MS-search sequences, never MS evidence.
    assert primary.query(evidence=MS()) == ()
    assert comp.query(evidence=MS()) == ()
    assert len(primary.query(evidence=RiboSeq())) == 12
    assert primary.query(evidence=RiboSeq(min_studies=2)) == ()
    assert normalize_phase2_biotype("PT") == "processed_transcript"
    assert normalize_phase2_biotype("novel_custom_label") == "novel_custom_label"


def test_one_aa_start_stop_orf_initiation_context_and_snv(tmp_path):
    primary = build_fixture_catalog(tmp_path, "gencode-riboseq-phase2-primary")
    short = primary.get("c1riboseqorf876")
    assert short.protein_sequence == "M"
    assert sum(b - a + 1 for a, b in short.coding_blocks) == 6
    ctx = short.initiation_context
    assert ctx is not None
    assert ctx.start_codon == "ATG"
    assert ctx.downstream.startswith("TGA")
    # Position +1 (start A) is coding; position +7 (first base past TGA stop) is initiation-only, not coding.
    pos_plus1 = ctx.genomic_positions[ctx.relative_positions.index(1)]
    pos_plus7 = ctx.genomic_positions[ctx.relative_positions.index(7)]
    ann1 = short.map_initiation_position(pos_plus1, genome_build="GRCh38")
    ann7 = short.map_initiation_position(pos_plus7, genome_build="GRCh38")
    assert ann1["coding_annotation"] is not None
    assert ann7["coding_annotation"] is None
    ref7 = ann7["genomic_ref"]
    alt7 = "A" if ref7 != "A" else "G"
    snv7 = short.annotate_initiation_snv(pos_plus7, ref7, alt7, genome_build="GRCh38")
    assert snv7["codon_consequence"] is None
    assert snv7["coding_annotation"] is None


def test_phase2_binds_on_gencode_v45_genome_multi_orf_and_multi_transcript(tmp_path):
    comp = build_fixture_catalog(tmp_path / "cat", "gencode-riboseq-phase2-comprehensive")
    genome = build_gencode_v45_genome(tmp_path / "genome")
    try:
        placed = extra_orfs(genome, None, catalog=comp)
        assert placed.excluded == ()
        assert placed.source_failures == ()

        # Multiple-transcript ORF: BBIP1 uoORF sits on 8 GENCODE v45 transcripts with one source transcript.
        bbip1_orfs = placed.for_orf("c10riboseqorf108")
        assert len(bbip1_orfs) == 8
        assert sum(o.on_source_transcript for o in bbip1_orfs) == 1
        assert len({o.transcript_id for o in bbip1_orfs}) == 8
        assert len({o.evidence for o in bbip1_orfs}) == 1
        assert all(o.orf_type == "uoORF" and o.source == "gencode_phase2_comprehensive" for o in bbip1_orfs)

        # Multiple-ORF transcripts: CENPS and PEG10 transcripts carry multiple distinct ORFs natively.
        cenps_by_tx = {}
        for orf in placed.for_gene("CENPS"):
            cenps_by_tx.setdefault(orf.transcript_id, []).append(orf)
        multi_cenps = [orfs for orfs in cenps_by_tx.values() if len(orfs) >= 2]
        assert multi_cenps
        assert len({o.orf_id for o in multi_cenps[0]}) >= 2

        peg10_by_tx = {}
        for orf in placed.for_gene("PEG10"):
            peg10_by_tx.setdefault(orf.transcript_id, []).append(orf)
        multi_peg10 = [orfs for orfs in peg10_by_tx.values() if len(orfs) >= 2]
        assert multi_peg10
        assert {"uORF", "CDS"} <= {o.orf_type for o in multi_peg10[0]}

        # Native TranscriptORF serialization round-trip preserves provenance and coordinates.
        sample = placed.for_orf("c7riboseqorf56")[0]
        roundtripped = TranscriptORF.from_dict(sample.to_dict(), sample.transcript)
        assert roundtripped.orf_id == sample.orf_id
        assert roundtripped.coding_sequence == sample.coding_sequence
        assert roundtripped.transcript_id == sample.transcript_id
    finally:
        genome.close()


def test_phase1_phase2_merge_and_reconciliation_preserve_aliases_and_flag_conflicts(tmp_path):
    primary = build_fixture_catalog(tmp_path / "p", "gencode-riboseq-phase2-primary")
    comp = build_fixture_catalog(tmp_path / "c", "gencode-riboseq-phase2-comprehensive")

    # Primary is a strict subset of Comprehensive: merging yields 15 unique ORFs, never 12 + 15 = 27.
    merged_pc = merge_catalogs([primary, comp])
    assert len(merged_pc.records) == 15
    assert merged_pc.metadata["conflicts"] == []
    assert merged_pc.get("c7riboseqorf56").source_ids == (
        "gencode_phase2_primary:c7riboseqorf56",
        "gencode_phase2_comprehensive:c7riboseqorf56",
    )
    assert merged_pc.get("c7riboseqorf953").source_ids == ("gencode_phase2_comprehensive:c7riboseqorf953",)

    # Reconcile a focused Phase 1 slice (exact match, renamed alias, reclassified biotype, split, retired)
    # against Phase 2 Primary.
    bundled = load_catalog()
    subset_p1 = ORFCatalog(
        [
            bundled.get("c7riboseqorf56"),   # exact_same_id
            bundled.get("c11norep16"),       # exact_renamed_id -> c11riboseqorf179
            bundled.get("c10riboseqorf108"), # exact_same_id + biotype reclassification uORF -> uoORF
            bundled.get("c16riboseqorf147"), # exact_same_id + biotype reclassification uORF -> lncRNA
            bundled.get("c1riboseqorf20"),   # exact_same_id + 1-to-3 split at stop (with c1riboseqorf784/785)
            bundled.get("c10norep15"),       # retired (no Phase 2 counterpart)
        ],
        bundled.metadata,
    )
    lineage = reconcile_phase1_phase2(subset_p1, primary)
    assert lineage["summary"]["exact_same_id"] == 4
    assert lineage["summary"]["exact_renamed_id"] == 1
    assert lineage["summary"]["retired"] == 1
    assert lineage["summary"]["reused_id_conflict"] == 0
    assert lineage["summary"]["splits"] == 1
    assert lineage["summary"]["biotype_reclassifications"] == 2
    by_p1 = {entry["phase1_orf_id"]: entry for entry in lineage["entries"]}
    assert by_p1["c11norep16"]["status"] == "exact_renamed_id"
    assert by_p1["c11norep16"]["phase2_qualified_ids"] == ["gencode_phase2_primary:c11riboseqorf179"]
    assert by_p1["c10norep15"]["status"] == "retired"
    assert lineage["splits"][0]["phase2_orf_ids"] == ["c1riboseqorf20", "c1riboseqorf784", "c1riboseqorf785"]

    # Merging Phase 1 + Phase 2 Primary retains both source records without overwriting Phase 1 classification or MS evidence.
    merged_p12 = merge_catalogs([subset_p1, primary])
    assert merged_p12.metadata["conflicts"] == []
    reclass = merged_p12.get("c10riboseqorf108")
    assert reclass.biotype == "uORF"
    assert {m.source: m.biotype for m in reclass.members} == {
        "gencode_phase1": "uORF",
        "gencode_phase2_primary": "uoORF",
    }
    renamed = merged_p12.get("c11riboseqorf179")
    assert renamed.orf_id == "c11norep16"
    assert renamed.source_ids == ("gencode_phase1:c11norep16", "gencode_phase2_primary:c11riboseqorf179")
    assert merged_p12.get("c7riboseqorf56").evidence.has_evidence("ms")

    # A reused source ID pointing to different coordinates/protein is flagged as an explicit conflict.
    tpst1_p1 = bundled.get("c7riboseqorf56")
    other = primary.get("c14riboseqorf1046")
    conflicting_model = ORFModel(
        orf_id=tpst1_p1.orf_id,
        transcript_id=other.transcript_id,
        gene_id=other.gene_id,
        gene_name=other.gene_name,
        contig=other.contig,
        strand=other.strand,
        coding_blocks=other.coding_blocks,
        protein_sequence=other.protein_sequence,
        orf_type=other.biotype,
        genome_build=other.genome_build,
        taxon_id=other.taxon_id,
        species=other.species,
        source="gencode_phase2_conflict_test",
        reference_context=other.reference_context,
    )
    conflicting_cat = ORFCatalog([ORFRecord.from_model(conflicting_model)], primary.metadata)
    conflict_lineage = reconcile_phase1_phase2(subset_p1, conflicting_cat)
    assert conflict_lineage["summary"]["reused_id_conflict"] == 1
    assert conflict_lineage["conflicts"][0]["orf_id"] == "c7riboseqorf56"


def test_phase2_importer_records_unresolved_models_and_rejects_malformed_bed(tmp_path):
    # Replace one ORF's terminal stop codon with a sense codon -> must land in unresolved, never alter biology.
    bad_fna = tmp_path / "bad.fna"
    lines = (FIXTURES / "Ribo-seq_ORFs.primary.fna").read_text().splitlines()
    mutated = []
    for i, line in enumerate(lines):
        if i == 1:
            mutated.append(line[:-3] + "GCT")
        else:
            mutated.append(line)
    bad_fna.write_text("\n".join(mutated) + "\n")
    built = build_fixture_catalog(
        tmp_path / "unres",
        "gencode-riboseq-phase2-primary",
        overrides={"fna": bad_fna},
        coverage_overrides={
            "records": 11,
            "distinct_protein_sequences": 11,
            "evidence_summaries": 11,
            "resolved_rows": 11,
            "unresolved_rows": 1,
            "non_standard_start_rows": 4,
        },
    )
    assert len(built.records) == 11
    assert len(built.metadata["unresolved"]) == 1
    assert "stop codon" in built.metadata["unresolved"][0]["reason"]

    # Malformed BED12 (wrong column count) fails early.
    bad_bed = tmp_path / "bad.bed"
    bad_bed.write_text("chr1\t10\t20\tbad_name\n")
    with pytest.raises(ValueError, match="12 tab-separated fields"):
        parse_phase2_bed(bad_bed)
