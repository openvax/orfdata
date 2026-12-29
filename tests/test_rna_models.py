"""Tests for IRES import (#63), recoded translation paths (#65), source/circular/fusion RNAs (#66),
and precursor/polyprotein processed products (#67).

All core fixtures use real pinned Ensembl 115 human transcripts, UniProt P01189 (POMC),
Rfam 15.1 human IRES seeds, and real viral GenBank records (HTLV-1 AF033817.1).
"""

import gzip
import json
from pathlib import Path

import pytest
from test_orf_cases import SOURCES
from test_orf_cases import genome as genome

from orfdata import ReferenceContext, TranscriptORF, annotated_orfs, extra_orfs, read_orf_path
from orfdata.genbank import parse as parse_genbank
from orfdata.rna import (
    IRES,
    GenomicSegment,
    IRESRecord,
    RecodingEvent,
    RNAEdit,
    RNAFeature,
    SourceRNA,
    import_ires_entries,
    products_from_genbank,
    products_from_uniprot,
    rfam_ires,
)
from orfdata.sequence import genetic_code
from orfdata.source_cds import source_cds_orf
from orfdata.viral_annotation import exon_blocks

VIRAL_DATA = Path(__file__).parent / "data" / "viral_records"


# ---------------------------------------------------------------------------
# #63 — IRES-supported extra ORFs and linked RNA initiation elements
# ---------------------------------------------------------------------------


def test_ires_import_reconciles_extra_orf_existing_cds_reporter_and_unresolved(genome):
    vegfa = genome.transcript_by_id("ENST00000672860")
    myc = genome.transcript_by_id("ENST00000621592")
    hspa5 = genome.transcript_by_id("ENST00000324460")
    vegfa_ires, = rfam_ires(vegfa)
    myc_ires, = rfam_ires(myc)
    hspa5_ires, = rfam_ires(hspa5)
    myc_cds = TranscriptORF.from_annotation(myc)

    entries = (
        # 1. Endogenous IRES-supported extra ORF: VEGFA internal AUG-initiated isoform
        #    (downstream of the annotated CTG start) linked to VEGFA's internal IRES.
        IRESRecord(
            entry_id="IRES-VEGFA-AUG",
            source="VEGFA-study",
            transcript_id="ENST00000672860.1",
            evidence_kind="endogenous_translation",
            element_sequence=vegfa_ires.sequence,
            evidence="Endogenous VEGFA IRES supporting internal AUG isoform",
            orf_id="VEGFA-AUG-ORF",
            orf_start=1036,
            orf_type="ires_orf",
            ribosome_studies=("Huez_1998",),
            assay_type="endogenous_immunoblot",
            condition="hypoxia",
            publication="PMID:9786919",
            minimal_span=(vegfa_ires.start + 20, vegfa_ires.end - 10),
        ),
        # 2. IRES supporting an already annotated CDS (MYC): attach evidence, do not duplicate.
        IRESRecord(
            entry_id="IRES-MYC-CDS",
            source="MYC-study",
            transcript_id="ENST00000621592",
            evidence_kind="annotated_cds_support",
            element_sequence=myc_ires.sequence,
            evidence="MYC 5' UTR IRES supporting annotated CTG CDS",
            orf_start=myc_cds.start,
            start_codon="CTG",
            assay_type="bicistronic_and_endogenous",
            publication="PMID:10891502",
        ),
        # 3. Reporter-only assay on minus-strand HSPA5: retained as element_only, never invents an ORF.
        IRESRecord(
            entry_id="IRES-HSPA5-REPORTER",
            source="IRESbase-reporter",
            transcript_id="ENST00000324460",
            evidence_kind="reporter_only",
            element_sequence=hspa5_ires.sequence,
            evidence="Bicistronic luciferase reporter assay only",
            orf_start=250,  # Must be ignored because reporter_only never creates an endogenous ORF.
            assay_type="bicistronic_reporter",
        ),
        # 4. Unresolved row: transcript absent from loaded annotation.
        IRESRecord(
            entry_id="IRES-MISSING-TX",
            source="IRESbase-test",
            transcript_id="ENST00009999999",
            evidence_kind="endogenous_translation",
            element_start=10,
            element_end=50,
            orf_start=60,
        ),
    )

    report = import_ires_entries(entries, genome)
    assert report.counts == {
        "total": 4,
        "new_orfs": 1,
        "existing_cds_evidence": 1,
        "element_only": 1,
        "unresolved": 1,
    }
    (vegfa_orf,) = report.orfs
    assert vegfa_orf.orf_id == "VEGFA-AUG-ORF"
    assert vegfa_orf.start == 1036 and vegfa_orf.start_codon == "ATG"
    assert vegfa_orf.cds_relation == "N_terminal_truncation"
    assert len(vegfa_orf.initiation_features) == 1
    linked = vegfa_orf.initiation_features[0]
    assert linked.linked_orf_ids == ("VEGFA-AUG-ORF",)
    assert linked.assay_type == "endogenous_immunoblot"
    assert linked.condition == "hypoxia"
    assert linked.publication == "PMID:9786919"
    assert linked.minimal_span == (vegfa_ires.start + 20, vegfa_ires.end - 10)

    # Imported extra ORF flows through the ordinary extra_orfs(genome, catalog=...) consumer contract.
    placed = extra_orfs(genome, catalog=report.catalog)
    (from_extra,) = placed.for_transcript("ENST00000672860")
    assert from_extra.orf_id == "VEGFA-AUG-ORF"
    assert from_extra.protein_sequence == vegfa_orf.protein_sequence
    # Existing MYC CDS was NOT duplicated in the extra-ORF catalogue.
    assert placed.for_transcript("ENST00000621592") == ()
    assert report.existing_cds_evidence[0]["annotated_orf_id"] == myc_cds.orf_id
    # Reporter-only HSPA5 element created zero endogenous ORFs and links to no ORF IDs.
    assert placed.for_transcript("ENST00000324460") == ()
    hspa5_feat = next(f for f in report.features if f.feature_id == "IRES-HSPA5-REPORTER")
    assert hspa5_feat.evidence_kind == "reporter_only" and hspa5_feat.linked_orf_ids == ()
    assert hspa5_feat.overlaps("9", *hspa5_feat.genomic_blocks[0], genome_build="GRCh38")

    # Coding variant on the imported ORF vs IRES-only variant outside the imported ORF.
    ires_only_pos = linked.genomic_blocks[0][0]
    assert linked.overlaps("6", ires_only_pos, ires_only_pos, genome_build="GRCh38")
    assert vegfa_orf.map_genomic_position(ires_only_pos, genome_build="GRCh38") is None
    coding_only_pos = vegfa_orf.coding_positions[-4]
    assert not linked.overlaps("6", coding_only_pos, coding_only_pos, genome_build="GRCh38")
    coding_hit = vegfa_orf.map_genomic_position(coding_only_pos, genome_build="GRCh38")
    assert coding_hit is not None and coding_hit["role"] == "body"
    # Overlap with both the IRES element and the imported ORF start codon.
    shared_pos = vegfa_orf.coding_positions[0]
    assert linked.overlaps("6", shared_pos, shared_pos, genome_build="GRCh38")
    assert vegfa_orf.map_genomic_position(shared_pos, genome_build="GRCh38")["role"] == "start_codon"

    # Wrong-reference rejection on RNAFeature.overlaps and reporter_only invariant.
    with pytest.raises(ValueError, match="GRCh38"):
        linked.overlaps("6", ires_only_pos, ires_only_pos, genome_build="GRCh37")
    with pytest.raises(ValueError, match="reporter_only"):
        RNAFeature("bad", *IRES, hspa5, 2, 20, "test", linked_orf_ids=("fake",), evidence_kind="reporter_only")

    # Lossless serialization of an ORF with linked initiation features.
    snapshot = json.loads(json.dumps(vegfa_orf.to_dict()))
    restored = TranscriptORF.from_dict(snapshot, vegfa)
    assert len(restored.initiation_features) == 1
    assert restored.initiation_features[0].to_dict() == linked.to_dict()


# ---------------------------------------------------------------------------
# #65 — Recoded translation paths, frameshifts, RNA editing, ribosome skipping
# ---------------------------------------------------------------------------


def test_oaz1_plus_one_frameshift_without_fake_exon_deletion_matches_ensembl(genome):
    oaz1_tx = genome.transcript_by_id("ENST00000602676")
    ensembl_oaz1 = TranscriptORF.from_annotation(oaz1_tx)
    # Restore the actual 1-nt genomic 'T' at chr19:2271443 skipped during OAZ1's +1 frameshift.
    native_rna = SourceRNA.from_retained_intron(
        oaz1_tx, 1, "T", id="OAZ1-native-mRNA", source="GRCh38-unmodified-mRNA",
    )
    assert len(native_rna.sequence) == len(oaz1_tx.sequence) + 1
    # In the native mRNA, offset 79 + 204 = 283 is the 'T' of the in-frame TGA stop codon.
    assert native_rna.sequence[283:286] == "TGA"
    recoded_oaz1 = TranscriptORF.at(
        native_rna, 79, orf_id="OAZ1-fs", source="GRCh38-frameshift",
        frameshifts=((204, 1),), protein=ensembl_oaz1.protein_sequence,
    )
    assert recoded_oaz1.protein_sequence == ensembl_oaz1.protein_sequence
    assert recoded_oaz1.coding_positions == ensembl_oaz1.coding_positions
    assert recoded_oaz1.coding_blocks == ensembl_oaz1.coding_blocks
    assert recoded_oaz1.frameshifts == ((204, 1),)
    (event,) = recoded_oaz1.recoding_events
    assert (event.kind, event.coding_offset, event.shift, event.genomic_positions) == (
        "programmed_frameshift", 204, 1, (2271443,),
    )
    # Variants before, at (skipped base), and after the +1 frameshift.
    before = recoded_oaz1.map_genomic_position(2271442, genome_build="GRCh38")
    after = recoded_oaz1.map_genomic_position(2271444, genome_build="GRCh38")
    assert before["coding_nucleotide_offset"] == 203 and before["recoding_events"] == []
    assert after["coding_nucleotide_offset"] == 204
    assert recoded_oaz1.map_genomic_position(2271443, genome_build="GRCh38") is None
    assert recoded_oaz1.recoding_events_at(2271443, genome_build="GRCh38") == (event,)
    # Lossless JSON round-trip replays the frameshifted translation.
    snapshot = json.loads(json.dumps(recoded_oaz1.to_dict()))
    restored = TranscriptORF.from_dict(snapshot, native_rna)
    assert restored.frameshifts == ((204, 1),)
    assert restored.protein_sequence == ensembl_oaz1.protein_sequence
    assert restored.recoding_events == recoded_oaz1.recoding_events


def test_gpx1_selenocysteine_and_vegf_ax_readthrough_expose_recoding_events(genome):
    # Minus-strand spliced selenoprotein GPX1.
    gpx1 = TranscriptORF.from_annotation(genome.transcript_by_id("ENST00000419783"))
    (sec,) = gpx1.recoding_events
    assert (sec.kind, sec.codon_index, sec.codon, sec.residue) == ("selenocysteine", 48, "TGA", "U")
    assert len(sec.genomic_positions) == 3
    hit = gpx1.map_genomic_position(sec.genomic_positions[1], genome_build="GRCh38")
    assert hit["reference_amino_acid"] == "U" and len(hit["recoding_events"]) == 1
    assert gpx1.map_genomic_position(gpx1.coding_positions[0], genome_build="GRCh38")["recoding_events"] == []

    # Plus-strand stop-codon readthrough VEGF-Ax alongside ordinary terminated VEGFA.
    vegfa_tx = genome.transcript_by_id("ENST00000672860")
    ordinary = TranscriptORF.from_annotation(vegfa_tx)
    vegf_ax = TranscriptORF.at(
        vegfa_tx, ordinary.start, orf_id="VEGF-Ax", source="Eswarappa2014",
        recoded={len(ordinary.protein_sequence): "S"},
    )
    assert ordinary.recoding_events == ()
    (rt,) = vegf_ax.recoding_events
    assert (rt.kind, rt.codon_index, rt.codon, rt.residue) == ("stop_readthrough", 395, "TGA", "S")
    # Variant after the readthrough stop is coding in VEGF-Ax and non-coding in ordinary VEGFA.
    ext_pos = vegf_ax.coding_positions[-6]
    assert ordinary.map_genomic_position(ext_pos, genome_build="GRCh38") is None
    assert vegf_ax.map_genomic_position(ext_pos, genome_build="GRCh38")["role"] == "body"


def test_minus_one_frameshift_reread_base_and_wrong_event_rejection():
    ref = ReferenceContext(9606, "human", "GRCh38", "synthetic", "1")
    # Sequence (11 nt): ATG (0..2) AAA (3..5) | -1 reread offset 5 ('A') -> AAA (5..7) TAA (8..10)
    rna = SourceRNA("fs-neg1", "ATGAAAAATAA", ref, "synthetic", contig="1", strand="+", exons=((100, 110),))
    orf = TranscriptORF.at(rna, 0, orf_id="fs-neg1-orf", source="synthetic", frameshifts=((6, -1),))
    assert orf.coding_sequence == "ATGAAAAAATAA"
    assert orf.protein_sequence == "MKK"
    assert orf.ordered_coding_blocks == ((100, 105), (105, 110))
    assert orf.coding_blocks == ((100, 110),)
    # Genomic position 105 is reread across two consecutive coding offsets and two codons.
    hits = orf.map_genomic_positions(105, genome_build="GRCh38")
    assert [(h["coding_nucleotide_offset"], h["amino_acid_position"], h["reference_amino_acid"]) for h in hits] == [
        (5, 2, "K"),
        (6, 3, "K"),
    ]
    assert all(h["recoding_events"][0]["shift"] == -1 for h in hits)
    # Round-trip through JSON preserves frameshift and ordered_coding_blocks.
    restored = TranscriptORF.from_dict(json.loads(json.dumps(orf.to_dict())), rna)
    assert restored.ordered_coding_blocks == orf.ordered_coding_blocks
    assert restored.frameshifts == ((6, -1),)
    # Wrong-event rejections: invalid shift, frameshift beyond stop, out-of-bounds offset.
    with pytest.raises(ValueError, match="shift"):
        read_orf_path("ATGAAATAA", 0, code=genetic_code(1), frameshifts=((3, 3),))
    with pytest.raises(ValueError, match="beyond the ORF's stop"):
        TranscriptORF.at(rna, 0, orf_id="late", source="synthetic", frameshifts=((20, -1),))


def test_rna_editing_and_ribosome_skipping_stay_distinct_from_proteolysis():
    # HDV-like ADAR1 A-to-I(G) RNA editing converting UAG stop to UGG (Trp), extending ORF.
    ref = ReferenceContext(12475, "hepatitis_delta_virus", "NC_001653.2", "RefSeq", "NC_001653.2")
    edit = RNAEdit(position=7, reference_base="A", edited_base="G", source="ADAR1", evidence="amber/W site")
    # Reference unedited: ATG AAA TAG CCC TAA (stops at codon 2 -> MK)
    # Edited RNA:         ATG AAA TGG CCC TAA (base 7 A->G -> reads through Trp -> MKWP)
    edited_rna = SourceRNA(
        "hdv-edited", "ATGAAATGGCCCTAA", ref, "RefSeq",
        contig="NC_001653.2", strand="+", exons=((100, 114),), edits=(edit,),
    )
    assert edited_rna.reference_sequence == "ATGAAATAGCCCTAA"
    l_hdag = TranscriptORF.at(edited_rna, 0, orf_id="L-HDAg", source="RefSeq", protein="MKWP")
    (edit_event,) = l_hdag.recoding_events
    assert (edit_event.kind, edit_event.coding_offset, edit_event.codon, edit_event.residue) == (
        "rna_editing", 7, "TGG", "W",
    )
    assert edit_event.genomic_positions == (107,)
    assert l_hdag.map_genomic_position(107, genome_build="NC_001653.2")["recoding_events"][0]["kind"] == "rna_editing"

    # Explicit ribosome skipping (2A peptide) is recorded as a RecodingEvent, distinct from proteolytic ProteinProduct.
    skip_event = RecodingEvent(
        kind="ribosome_skipping", coding_offset=9, codon_index=3, codon="CCC", residue="P",
        genomic_positions=(109, 110, 111), cis_element="2A_D_V_EXNPGP", source="curated",
    )
    skip_orf = TranscriptORF.at(
        edited_rna, 0, orf_id="2A-poly", source="curated", recoding_events=(skip_event,),
    )
    assert any(e.kind == "ribosome_skipping" for e in skip_orf.recoding_events)
    assert skip_orf.products == ()
    restored = TranscriptORF.from_dict(json.loads(json.dumps(skip_orf.to_dict())), edited_rna)
    assert restored.recoding_events == skip_orf.recoding_events


# ---------------------------------------------------------------------------
# #66 — Source-defined, circular, retained-intron, fusion, ambiguous, unmapped RNAs
# ---------------------------------------------------------------------------


def test_source_rna_serialization_circular_linearize_and_stopless_traversal(genome):
    facts = SOURCES["circZNF609"]
    linear = genome.transcript_by_id("ENST00000326648")
    circ = SourceRNA.from_transcript(
        linear, *facts["circ_transcript_slice"], id="circZNF609",
        source=facts["paper"]["citation"], topology="circular", origin_label="exon2_backsplice",
    )
    assert circ.host_gene_id == linear.gene_id
    assert circ.related_gene_ids == (linear.gene_id,)
    assert circ.mapping_status == "mapped"
    # Reversible linearization from arbitrary origin.
    lin_seq, lin_offsets = circ.linearize(origin=127)
    assert len(lin_seq) == len(circ.sequence)
    assert all(lin_seq[i] == circ.sequence[lin_offsets[i]] for i in range(len(lin_seq)))
    # Lossless SourceRNA JSON round-trip.
    restored_rna = SourceRNA.from_dict(json.loads(json.dumps(circ.to_dict())))
    assert restored_rna == circ

    # Explicit stopless circular traversal: rejected by default, allowed with stop_complete=False.
    stopless = SourceRNA(
        "circ-infinite", "ATGAAAGCC", circ.reference, "synthetic",
        topology="circular", contig="15", strand="+", exons=((64499293, 64499301),),
    )
    with pytest.raises(ValueError, match="one traversal"):
        TranscriptORF.at(stopless, 0, orf_id="loop", source="synthetic")
    unbounded = TranscriptORF.at(
        stopless, 0, orf_id="loop-open", source="synthetic", stop_complete=False,
    )
    assert unbounded.unbounded_circular is True
    assert unbounded.stop_complete is False
    assert unbounded.protein_sequence == "MKA"
    restored_unbounded = TranscriptORF.from_dict(json.loads(json.dumps(unbounded.to_dict())), stopless)
    assert restored_unbounded.unbounded_circular is True and restored_unbounded.stop_complete is False


def test_fusion_retained_intron_ambiguous_and_sequence_only_source_rnas(genome):
    ref = ReferenceContext(9606, "human", "GRCh38", "curated-fusion", "1")
    # Multi-gene, trans-contig, cross-strand fusion RNA (chr9 + fused to chr22 -).
    seg_a = GenomicSegment("9", "+", 130854000, 130854005, gene_id="ENSG00000097007", gene_name="ABL1", transcript_id="ENST00000318560")
    seg_b = GenomicSegment("22", "-", 23290410, 23290415, gene_id="ENSG00000186716", gene_name="BCR", transcript_id="ENST00000305877")
    fusion = SourceRNA.from_segments(
        (seg_a, seg_b), "ATGAAAGGGTAA", ref, id="BCR-ABL1-fusion", source="curated", biotype="fusion_transcript",
    )
    assert fusion.mapping_status == "fusion"
    assert fusion.contig is None and fusion.strand is None
    assert fusion.related_gene_ids == ("ENSG00000097007", "ENSG00000186716")
    assert fusion.map_genomic_position("chr9", 130854000) == (0,)
    assert fusion.map_genomic_position("22", 23290415) == (6,)
    assert SourceRNA.from_dict(json.loads(json.dumps(fusion.to_dict()))) == fusion

    fusion_orf = TranscriptORF.at(fusion, 0, orf_id="fusion-orf", source="curated", protein="MKG")
    assert fusion_orf.coding_positions == ()  # Never mixes two contigs into bare ints.
    assert len(fusion_orf.coding_loci) == 12
    assert fusion_orf.coding_loci[0] == ("9", "+", 130854000)
    assert fusion_orf.coding_loci[6] == ("22", "-", 23290415)
    # Multi-contig fusion requires explicit contig for genomic position mapping.
    with pytest.raises(ValueError, match="explicit contig"):
        fusion_orf.map_genomic_position(130854000, genome_build="GRCh38")
    hit_chr9 = fusion_orf.map_genomic_position(130854000, genome_build="GRCh38", contig="chr9")
    hit_chr22 = fusion_orf.map_genomic_position(23290415, genome_build="GRCh38", contig="chr22")
    assert hit_chr9["role"] == "start_codon" and hit_chr22["reference_amino_acid"] == "G"

    # Unmapped (sequence-only) and ambiguous RNAs stay representable but fail loudly on genomic mapping.
    seq_only = SourceRNA("seq-only", "ATGAAATAA", ref, "de-novo-assembly")
    assert seq_only.mapping_status == "unmapped"
    seq_orf = TranscriptORF.at(seq_only, 0, orf_id="seq-only-orf", source="de-novo")
    assert seq_orf.protein_sequence == "MK"
    with pytest.raises(ValueError, match="unmapped"):
        seq_only.map_genomic_position("1", 100)
    with pytest.raises(ValueError, match="unmapped"):
        seq_orf.map_genomic_position(100, genome_build="GRCh38")

    ambiguous = SourceRNA(
        "multi-map", "ATGAAATAA", ref, "alignment",
        contig="1", strand="+", exons=((100, 108),), mapping_status="ambiguous",
    )
    amb_orf = TranscriptORF.at(ambiguous, 0, orf_id="amb-orf", source="alignment")
    with pytest.raises(ValueError, match="ambiguous"):
        ambiguous.map_genomic_position("1", 100)
    with pytest.raises(ValueError, match="ambiguous"):
        amb_orf.map_genomic_position(100, genome_build="GRCh38")


# ---------------------------------------------------------------------------
# #67 — Precursor / polyprotein processed protein products
# ---------------------------------------------------------------------------


def test_pomc_precursor_products_cleavage_boundaries_and_serialization(genome):
    pomc_tx = genome.transcript_by_id("ENST00000395826")
    pomc = TranscriptORF.from_annotation(pomc_tx)
    entry = SOURCES["pomc_entry"]
    products = products_from_uniprot(entry)
    attached = pomc.with_products(products)
    assert len(attached.products) == 12
    assert all(p.precursor_id == "P01189" and p.start_certain and p.end_certain for p in attached.products)

    # ACTH is residues 137..176 (0-based slice); nested alpha-MSH (137..150) & CLIP (155..176) overlap it.
    # Map a genomic base in the interior of alpha-MSH / ACTH (precursor residue 142 -> 0-based index 141).
    res141_pos = attached.coding_positions[3 * 141]
    mapped = attached.map_products(res141_pos, genome_build="GRCh38")
    names = {m["product_name"]: m for m in mapped}
    assert "Corticotropin" in names and "Melanocyte-stimulating hormone alpha" in names
    assert names["Corticotropin"]["product_amino_acid_position"] == 141 - 137 + 1
    assert names["Corticotropin"]["region"] == "interior"
    assert not names["Corticotropin"]["cleavage_overlap"]

    # Cleavage-boundary base: first residue of ACTH (precursor 0-based index 137).
    acth_n_pos = attached.coding_positions[3 * 137]
    cleavage = attached.map_products(acth_n_pos, genome_build="GRCh38", cleavage_flank=1)
    by_name = {m["product_name"]: m for m in cleavage}
    assert by_name["Corticotropin"]["region"] == "N_terminal_cleavage"
    assert by_name["Corticotropin"]["cleavage_overlap"] is True

    # Uncertain boundary flag preserved when include_uncertain=True.
    uncertain_entry = {
        "primaryAccession": "P01189",
        "entryAudit": {"entryVersion": 1},
        "features": [
            {
                "type": "Peptide",
                "featureId": "PRO_UNCERTAIN",
                "description": "Approximate fragment",
                "location": {
                    "start": {"value": 138, "modifier": "EXACT"},
                    "end": {"value": 150, "modifier": "UNCERTAIN"},
                },
            }
        ],
    }
    assert products_from_uniprot(uncertain_entry) == ()
    (uncertain_prod,) = products_from_uniprot(uncertain_entry, include_uncertain=True)
    assert uncertain_prod.start_certain is True and uncertain_prod.end_certain is False

    # True bicistronic two-ORF control (MIEF1 / MIURF): two separate ORFs, NOT processed products of one precursor.
    mief1_orfs = annotated_orfs(genome.transcript_by_id("ENST00000325301"))
    assert len(mief1_orfs) == 2
    assert all(o.products == () for o in mief1_orfs)

    # Lossless JSON round-trip of annotated precursor with attached ProteinProducts.
    snapshot = json.loads(json.dumps(attached.to_dict()))
    restored = TranscriptORF.from_dict(snapshot, pomc_tx)
    assert restored.products == attached.products


def test_genbank_viral_polyprotein_products_across_slippage_cds():
    record = parse_genbank(gzip.open(VIRAL_DATA / "AF033817.1.gb.gz", "rt").read())
    gag_pro_pol_feat = next(
        f for f in record.features if f.kind == "CDS" and dict(f.qualifiers).get("gene") == "gag-pro-pol"
    )
    quals = dict(gag_pro_pol_feat.qualifiers)
    blocks = tuple((a, b) for a, b, _ in exon_blocks(gag_pro_pol_feat.location))
    ctx = ReferenceContext(11908, "htlv_1", "AF033817.1", "GenBank", "AF033817.1")
    orf = source_cds_orf(
        record.sequence, blocks, "+", context=ctx, label="AF033817.1",
        accession="AF033817.1", protein_id=quals["protein_id"], gene="gag-pro-pol",
        source="GenBank AF033817.1", protein=quals["translation"],
        translation_table=1, start_complete=True,
    )
    products = products_from_genbank(record, gag_pro_pol_feat)
    assert len(products) == 1
    (poly_prod,) = products
    assert poly_prod.name == "p15NC-p14PR-p95RT/IN"
    assert (poly_prod.start, poly_prod.end) == (345, 1462)
    attached = orf.with_products(products)
    # Product crosses BOTH -1 slippage reread bases (1718 and 2245); coding_positions accounts for every base.
    prod_positions = poly_prod.coding_positions(attached)
    assert len(prod_positions) == 3 * (poly_prod.end - poly_prod.start)
    assert prod_positions.count(1718) == 2 and prod_positions.count(2245) == 2
    # Mapping reread genomic base 1718 into mature products returns both frame hits inside p15NC-p14PR-p95RT/IN.
    hits = attached.map_products(1718, genome_build="AF033817.1")
    assert len(hits) == 2
    assert hits[0]["product_name"] == hits[1]["product_name"] == "p15NC-p14PR-p95RT/IN"
    assert hits[1]["product_amino_acid_position"] == hits[0]["product_amino_acid_position"] + 1
    # Lossless JSON round-trip of the slippage precursor ORF + mature peptide.
    restored = TranscriptORF.from_dict(json.loads(json.dumps(attached.to_dict())), attached.transcript)
    assert restored.products == attached.products
    assert restored.ordered_coding_blocks == ((450, 1718), (1718, 2245), (2245, 4836))
