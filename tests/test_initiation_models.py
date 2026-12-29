"""Offline unit and real-transcript tests for orfdata.translation_initiation (#258)."""

import json
from pathlib import Path

import pytest

from orfdata import ReferenceContext, TranscriptORF
from orfdata.cli import run
from orfdata.initiation_context import predict_initiation_efficiency
from orfdata.rna import SourceRNA
from orfdata.sequence import genetic_code
from orfdata.translation_initiation import (
    CoordinateMap,
    SiteScore,
    StartEvidence,
    TranscriptInput,
    compare_start_sites,
    evidence_from_transcript_orfs,
    find_stop_offsets_by_frame,
    predict_start_sites,
    score_noderer,
    score_start_codon_context,
)

FIXTURE_PATH = Path(__file__).parent / "data" / "initiation" / "curated_controls.json"


def load_controls():
    return json.loads(FIXTURE_PATH.read_text())


def test_start_codon_context_uses_noderer_table_by_default():
    score = score_start_codon_context("AACAUCAUGUG", 6)
    assert score == score_noderer("AACATCATGTG", 6)
    assert (score.value, score.lower_bound, score.upper_bound) == (101, 93, 110)


@pytest.mark.parametrize("sequence", ["AACATCCTGTG", "aacauccugug"])
def test_cug_is_a_candidate_even_when_the_default_scorer_abstains(sequence):
    candidate = predict_start_sites(sequence).candidate_at(6)
    assert (candidate.codon, candidate.rna_codon) == ("CTG", "CUG")
    score = score_start_codon_context(sequence, 6)
    assert score.value is None
    assert score.unavailable_reason == "non_aug_codon"

    def score_cug(dna, offset, codon, table):
        assert (dna, offset, codon, table) == ("AACATCCTGTG", 6, "CTG", 2)
        return SiteScore("example", 0.25, "test units")

    assert score_start_codon_context(sequence, 6, scorer=score_cug, translation_table=2).value == 0.25


@pytest.mark.parametrize("offset", [-5, True, 9, 11])
def test_noderer_rejects_invalid_site_even_when_inapplicable(offset):
    for table in (1, 2):
        with pytest.raises(ValueError, match="complete codon"):
            score_noderer("GCCACCATGAA", offset, translation_table=table)
        with pytest.raises(ValueError, match="complete codon"):
            score_start_codon_context("GCCACCATGAA", offset, scorer=lambda *args: None, translation_table=table)


def test_cds_end_cannot_split_the_start_codon():
    for end in (7, 8):
        with pytest.raises(ValueError, match="complete start codon"):
            TranscriptInput("GCCACCATGAA", cds_start=6, cds_end=end)
    assert TranscriptInput("GCCACCATGAA", cds_start=6, cds_end=9).cds_end == 9


@pytest.mark.parametrize("leader, strength", [
    ("ATGNNNTAA", "unscored"),
    ("ATGCCCTAA", "unscored"),
    ("CCCATGCCCTAA", "weak"),
])
def test_upstream_weak_call_requires_observed_kozak_bases(leader, strength):
    assessment = predict_start_sites(leader + "ATGCCCTAA", cds_start=len(leader))
    route = assessment.candidate_at(len(leader)).route
    assert route.upstream_blockers[0].strength_class == strength


def test_dna_rna_alphabet_equivalence_and_determinism():
    dna = "CCCACCATGGGCTGAACCATGAAATAA"
    rna = dna.replace("T", "U").lower()
    first = predict_start_sites(dna, cds_start=6, five_prime_complete=True, three_prime_complete=True)
    second = predict_start_sites(rna, cds_start=6, five_prime_complete=True, three_prime_complete=True)
    assert first == second
    assert first.transcript.sequence == dna
    assert first.annotation_anchor == 6
    cand = first.candidate_at(6)
    assert cand is not None
    assert cand.codon == "ATG" and cand.rna_codon == "AUG"
    assert cand.noderer_score is not None and cand.noderer_score.is_scored
    assert cand.noderer_score.value == predict_initiation_efficiency(dna, 6).efficiency
    # Lazy protein materialization matches translation (ATG GGC TGA -> MG).
    assert first.translate(cand) == "MG"


def test_supported_non_aug_starts_and_codon_separation():
    # Contains ATG, CTG, GTG, TTG, plus ACG explicitly supported by evidence.
    seq = "GCCACCACGAAAGGGCTGAAAGTGGGGTAAACCATGCCCAAATAA"
    acg_offset = 6
    atg_offset = seq.index("ATG")
    ev = StartEvidence(
        start_offset=acg_offset,
        evidence_type="initiation_footprint",
        source="QTI-seq",
        codon="ACG",
        assay="QTI-seq",
    )
    # Without evidence: ACG is excluded unless requested, and CTG/GTG/TTG never beat reachable ATG.
    seq_only = predict_start_sites(seq, five_prime_complete=True, three_prime_complete=True)
    assert seq_only.candidate_at(acg_offset) is None
    ctg_cand = seq_only.candidate_at(seq.index("CTG"))
    gtg_cand = seq_only.candidate_at(seq.index("GTG"))
    assert ctg_cand is not None and ctg_cand.codon_class == "near_cognate"
    assert ctg_cand.code_eligible is True  # Table 1 start codon
    assert gtg_cand is not None and gtg_cand.codon_class == "near_cognate"
    assert gtg_cand.code_eligible is False  # Not in Table 1 start_codons
    assert ctg_cand.noderer_score is not None
    assert ctg_cand.noderer_score.value is None
    assert ctg_cand.noderer_score.unavailable_reason == "non_aug_codon"
    assert seq_only.leading_initiation.primary_offset == atg_offset

    # With supported_non_aug_offsets: ACG is retained with weak sequence-only status.
    retained = predict_start_sites(
        seq,
        supported_non_aug_offsets=(acg_offset,),
        five_prime_complete=True,
        three_prime_complete=True,
    )
    acg_cand = retained.candidate_at(acg_offset)
    assert acg_cand is not None and acg_cand.codon == "ACG" and acg_cand.code_eligible is False
    assert retained.leading_initiation.primary_offset == atg_offset

    # With start-specific experimental evidence: ACG is prioritized in Tier 1.
    ev_run = predict_start_sites(
        seq,
        evidence=(ev,),
        five_prime_complete=True,
        three_prime_complete=True,
    )
    assert ev_run.leading_initiation.status == "evidence_supported"
    assert ev_run.leading_initiation.primary_offset == acg_offset
    assert ev_run.translate(acg_offset).startswith("M")


def test_ambiguous_bases_in_flanks_start_and_body():
    # Ambiguous flank base N before ATG, ambiguous coding base N inside body, and TAN (potential stop).
    seq = "CCCNCCATGCCNTANCCCAAATAA"
    result = predict_start_sites(seq, cds_start=6, five_prime_complete=True)
    cand = result.candidate_at(6)
    assert cand is not None
    assert cand.noderer_score is not None
    assert cand.noderer_score.value is None
    assert cand.noderer_score.unavailable_reason == "ambiguous_base_in_window"
    assert cand.has_ambiguous_coding_bases is True
    assert cand.stop_ambiguous is True
    assert cand.stop_offset == 21
    assert result.translate(cand) is None

    # Ambiguous annotated start codon is preserved without crashing.
    ambig_start = predict_start_sites("CCCCCCATNAAATAA", cds_start=6)
    c_amb = ambig_start.candidate_at(6)
    assert c_amb is not None and c_amb.codon == "ATN" and c_amb.code_eligible is False
    assert c_amb.noderer_score is not None
    assert c_amb.noderer_score.unavailable_reason == "ambiguous_start_codon"


def test_clipped_ends_and_missing_annotations():
    # Clipped 5' end (start at offset 2 -> insufficient upstream flank) and clipped 3' end (no stop).
    clipped = predict_start_sites(
        "CCATGGGGCCCGAA",
        five_prime_complete=False,
        three_prime_complete=False,
    )
    assert clipped.annotation_anchor is None
    assert clipped.frame_preserving.status == "no_reference_frame"
    assert clipped.provisional_main_offsets == (2,)
    assert clipped.leading_initiation.uncertain_access is True
    cand = clipped.candidate_at(2)
    assert cand is not None
    assert cand.stop_complete is False and cand.stop_offset is None
    assert cand.aa_length == 4
    assert cand.noderer_score is not None
    assert cand.noderer_score.unavailable_reason == "insufficient_upstream_flank"
    assert cand.route.five_prime_uncertain is True
    assert cand.route.three_prime_uncertain is True

    # Insufficient downstream flank near 3' end.
    short_tail = predict_start_sites("GCCACCATGA", three_prime_complete=False)
    tail_cand = short_tail.candidate_at(6)
    assert tail_cand is not None and tail_cand.noderer_score is not None
    assert tail_cand.noderer_score.unavailable_reason == "insufficient_downstream_flank"


def test_nonstandard_translation_tables():
    # NCBI table 2 (Vertebrate Mitochondrial): TGA is Trp (not stop!), AGA is stop, ATT/ATA/GTG are starts.
    mt_seq = "CCCACCATTTGACCCAGA"
    mt = predict_start_sites(mt_seq, cds_start=6, translation_table=2, five_prime_complete=True)
    att = mt.candidate_at(6)
    assert att is not None
    assert att.codon == "ATT" and att.code_eligible is True
    assert att.stop_offset == 15 and att.aa_length == 3
    assert mt.translate(att) == "MWP"
    assert att.noderer_score is not None
    assert att.noderer_score.value is None
    assert att.noderer_score.unavailable_reason == "nonstandard_translation_table"

    # Same sequence under standard table 1 stops at TGA (offset 9) and marks ATT ineligible.
    std = predict_start_sites(mt_seq, cds_start=6, translation_table=1, five_prime_complete=True)
    att_std = std.candidate_at(6)
    assert att_std is not None and att_std.code_eligible is False and att_std.stop_offset == 9

    # Unsupported translation table fails loudly.
    with pytest.raises(ValueError, match="Unsupported ORF translation table"):
        predict_start_sites("GCCACCATGAAATAA", translation_table=99)


def test_source_rna_and_transcript_orf_evidence_integration():
    ref = ReferenceContext(
        taxon_id=9606,
        species="homo_sapiens",
        genome_build="GRCh38",
        annotation_name="test",
        annotation_version="1",
    )
    rna = SourceRNA(
        id="custom_rna_1",
        sequence="AAAAAAATGAAATAGCCCCCCCCATGCCCGGGAAATAA",
        reference=ref,
        source="unit_test",
    )
    orf = TranscriptORF.at(rna, 23, orf_id="orf1", source="unit_test")
    ev = evidence_from_transcript_orfs([orf], include_annotated=False)
    # Without evidence on TranscriptORF, empty tuple is returned cleanly.
    assert ev == ()
    assessed = predict_start_sites(rna, cds_start=23, five_prime_complete=True)
    assert assessed.transcript.transcript_id == "custom_rna_1"
    assert assessed.candidate_at(6).orf_class == "upstream"
    assert assessed.candidate_at(23).orf_class == "annotated_cds"


def test_very_short_competing_orfs_preserved():
    # 1-aa uORF (ATGTAA) immediately upstream of main AUG, plus 2-aa overlapping ORF.
    seq = "GCCACCATGTAAGCCACCATGCCCAAATAA"
    result = predict_start_sites(seq, cds_start=18, cds_end=30, five_prime_complete=True)
    uorf = result.candidate_at(6)
    assert uorf is not None
    assert uorf.aa_length == 1 and uorf.stop_offset == 9 and uorf.end_offset == 12
    assert uorf.orf_class == "upstream"
    assert result.translate(uorf) == "M"


def test_paired_gained_lost_stop_changed_extension_and_join_starts():
    # 1. Near-cognate GTG -> ATG gain creating an overlapping uoORF.
    ref_seq = "CCCCCCGTGGCCCCCCATGCCCGGGAAATAA"
    alt_seq = "CCCCCCATGGCCCCCCATGCCCGGGAAATAA"
    cmp_gain = compare_start_sites(
        TranscriptInput(ref_seq, cds_start=16, cds_end=31, five_prime_complete=True),
        TranscriptInput(alt_seq, five_prime_complete=True),
        CoordinateMap.identity(len(ref_seq)),
    )
    gained = cmp_gain.gained_candidates(aug_only=True)
    assert len(gained) == 1 and gained[0].alt_offset == 6 and gained[0].start_gained is True
    assert gained[0].alt_candidate.orf_class == "upstream_overlapping"
    assert cmp_gain.canonical_output.direction == "decreased"
    assert "overlapping_uorf_gained" in cmp_gain.canonical_output.mechanisms

    # 2. Retained upstream start whose stop changes from overlapping -> upstream terminating.
    ref_ov = "GCCACCATGCCCCCCCATGCCCGGGAAATAA"
    alt_term = "GCCACCATGTAGCCCCATGCCCGGGAAATAA"
    cmp_stop = compare_start_sites(
        TranscriptInput(ref_ov, cds_start=16, cds_end=31, five_prime_complete=True),
        TranscriptInput(alt_term, five_prime_complete=True),
        CoordinateMap.identity(len(ref_ov)),
    )
    pair_u = cmp_stop.pair_for_ref(6)
    assert pair_u is not None and pair_u.status == "retained"
    assert pair_u.stop_changed is True and pair_u.orf_class_changed is True
    assert pair_u.ref_candidate.orf_class == "upstream_overlapping"
    assert pair_u.alt_candidate.orf_class == "upstream"
    assert cmp_stop.canonical_output.direction == "increased"
    assert "uorf_overlap_resolved" in cmp_stop.canonical_output.mechanisms

    # 3. Gained in-frame N-terminal extension does NOT trigger uORF repression.
    ref_ext = "GCCACCAGGCCCACCATGCCCGGGAAATAA"
    alt_ext = "GCCACCATGCCCACCATGCCCGGGAAATAA"
    cmp_ext = compare_start_sites(
        TranscriptInput(ref_ext, cds_start=15, cds_end=30, five_prime_complete=True),
        TranscriptInput(alt_ext, five_prime_complete=True),
        CoordinateMap.identity(len(ref_ext)),
    )
    ext_pair = cmp_ext.pair_for_alt(6)
    assert ext_pair is not None and ext_pair.alt_candidate.orf_class == "N_terminal_extension"
    assert ext_pair.preserves_reference_frame is True and ext_pair.residue_delta_n_term == 3
    assert cmp_ext.canonical_output.direction == "unknown"
    assert "in_frame_extension_gained" in cmp_ext.canonical_output.mechanisms

    # 4. Deletion creating a start crossing a join, and insertion creating a novel start.
    ref_j = "CCCCCCATCCCCCCGGCCCCCCATGCCCAAATAA"
    alt_j = "CCCCCCAT" + "GCCCCCCATGCCCAAATAA"  # deletes CCCCCC (8..14), creating ATG across join!
    cm_j = CoordinateMap.from_edits(len(ref_j), [(8, 15, 0)])
    cmp_j = compare_start_sites(
        TranscriptInput(ref_j, cds_start=22, cds_end=34, five_prime_complete=True),
        TranscriptInput(alt_j, five_prime_complete=True),
        cm_j,
    )
    cross_pair = cmp_j.pair_for_alt(6)
    assert cross_pair is not None and cross_pair.status == "gained"
    assert cross_pair.origin_kind == "crosses_join"

    alt_ins = ref_j[:10] + "ATGCCC" + ref_j[10:]
    cm_ins = CoordinateMap.from_edits(len(ref_j), [(10, 10, 6)])
    cmp_ins = compare_start_sites(
        TranscriptInput(ref_j, cds_start=22, cds_end=34, five_prime_complete=True),
        TranscriptInput(alt_ins, five_prime_complete=True),
        cm_ins,
    )
    ins_pair = cmp_ins.pair_for_alt(10)
    assert ins_pair is not None and ins_pair.status == "gained"
    assert ins_pair.origin_kind == "novel_insertion"


def test_mlh1_and_brca2_site_selection_vs_frame_preservation_and_titer_conflict():
    controls = load_controls()["transcripts"]

    # MLH1 c.1A>G (Ensembl 87 ENST00000231790.6): c.89 (5 aa, Noderer 51) vs c.103 (722 aa Δ34, Noderer 92).
    mlh1 = controls["MLH1"]
    st, end, s_wt = mlh1["cds_start"], mlh1["cds_end"], mlh1["sequence"]
    s_mut = s_wt[:st] + "G" + s_wt[st + 1 :]
    ref_mlh1 = TranscriptInput(
        s_wt,
        transcript_id=mlh1["transcript_id"],
        gene_name="MLH1",
        cds_start=st,
        cds_end=end,
        five_prime_complete=True,
        three_prime_complete=True,
    )
    alt_mlh1 = TranscriptInput(
        s_mut,
        transcript_id=mlh1["transcript_id"] + ":c.1A>G",
        gene_name="MLH1",
        five_prime_complete=True,
        three_prime_complete=True,
    )
    cmp_mlh1 = compare_start_sites(ref_mlh1, alt_mlh1, CoordinateMap.identity(len(s_wt)))
    assert cmp_mlh1.lost_annotated_start is not None
    assert cmp_mlh1.lost_annotated_start.ref_codon == "ATG"
    assert cmp_mlh1.lost_annotated_start.alt_codon == "GTG"
    # Noderer-only prefers c.103 (offset 318) over c.89 (offset 304) for BOTH site and frame.
    assert cmp_mlh1.leading_initiation.status == "provisional_sequence_lead"
    assert cmp_mlh1.leading_initiation.primary_offset == st + 102
    assert (st + 88) in cmp_mlh1.leading_initiation.alternative_offsets
    assert cmp_mlh1.frame_preserving.best_offset == st + 102
    assert cmp_mlh1.frame_preserving.residue_delta_n_term == -34
    assert cmp_mlh1.canonical_output.fold_change is None

    # Adding TITER scores from #257 (0.596 at c.89 vs 0.271 at c.103) causes explicit model conflict abstention.
    def titer_mlh1(_seq, off, codon, _table):
        if codon != "ATG":
            return None
        if off == st + 88:
            return SiteScore("titer", 0.596, "titer_context_score", provenance="issue257")
        if off == st + 102:
            return SiteScore("titer", 0.271, "titer_context_score", provenance="issue257")
        return None

    cmp_mlh1_titer = compare_start_sites(
        ref_mlh1, alt_mlh1, CoordinateMap.identity(len(s_wt)), extra_scorers=(titer_mlh1,)
    )
    assert cmp_mlh1_titer.leading_initiation.status == "unresolved_alternatives"
    assert cmp_mlh1_titer.leading_initiation.primary_offset is None
    assert cmp_mlh1_titer.leading_initiation.model_conflicts

    # BRCA2 c.67+3A>G exon 2 skipped (Ensembl 87 ENST00000380152.7):
    # Site selection favors out-of-frame c.323 (12 aa, Noderer 100),
    # while frame preservation independently selects c.370 (3,295 aa Δ123, Noderer 78).
    brca2 = controls["BRCA2"]
    e1_len, e2_len = brca2["exon_lengths"][0], brca2["exon_lengths"][1]
    s_b2_wt = brca2["sequence"]
    s_b2_alt = s_b2_wt[:e1_len] + s_b2_wt[e1_len + e2_len :]
    ref_b2 = TranscriptInput(
        s_b2_wt,
        transcript_id=brca2["transcript_id"],
        gene_name="BRCA2",
        cds_start=brca2["cds_start"],
        cds_end=brca2["cds_end"],
        five_prime_complete=True,
        three_prime_complete=True,
    )
    alt_b2 = TranscriptInput(
        s_b2_alt,
        transcript_id=brca2["transcript_id"] + ":skip_ex2",
        gene_name="BRCA2",
        five_prime_complete=True,
        three_prime_complete=True,
    )
    cmp_b2 = compare_start_sites(
        ref_b2, alt_b2, CoordinateMap.from_edits(len(s_b2_wt), [(e1_len, e1_len + e2_len, 0)])
    )
    c323_ref = brca2["cds_start"] + 322
    c370_ref = brca2["cds_start"] + 369
    c323_alt = c323_ref - e2_len
    c370_alt = c370_ref - e2_len

    assert cmp_b2.lost_annotated_start is not None
    assert cmp_b2.lost_annotated_start.status == "lost_deleted"
    # Local Noderer scores are identical, yet route_changed is True because canonical start vanished.
    p323 = cmp_b2.pair_for_ref(c323_ref)
    p370 = cmp_b2.pair_for_ref(c370_ref)
    assert p323 is not None and p323.noderer_delta.delta == 0 and p323.route_changed is True
    assert p370 is not None and p370.noderer_delta.delta == 0 and p370.route_changed is True
    # Site selection != frame preservation!
    assert cmp_b2.leading_initiation.status == "provisional_sequence_lead"
    assert cmp_b2.leading_initiation.primary_offset == c323_alt
    assert cmp_b2.frame_preserving.best_offset == c370_alt
    assert cmp_b2.frame_preserving.residue_delta_n_term == -123
    assert cmp_b2.canonical_output.direction == "likely_abolished_or_severely_reduced"

    # Adding TITER scores from #257 (0.223 at c.323 vs 0.325 at c.370) causes explicit model conflict abstention.
    def titer_brca2(_seq, off, codon, _table):
        if codon != "ATG":
            return None
        if off == c323_alt:
            return SiteScore("titer", 0.223, "titer_context_score", provenance="issue257")
        if off == c370_alt:
            return SiteScore("titer", 0.325, "titer_context_score", provenance="issue257")
        return None

    cmp_b2_titer = compare_start_sites(
        ref_b2,
        alt_b2,
        CoordinateMap.from_edits(len(s_b2_wt), [(e1_len, e1_len + e2_len, 0)]),
        extra_scorers=(titer_brca2,),
    )
    assert cmp_b2_titer.leading_initiation.status == "unresolved_alternatives"
    assert cmp_b2_titer.leading_initiation.primary_offset is None
    assert cmp_b2_titer.leading_initiation.model_conflicts


def test_elane_ifngr2_cdkn2a_hr_gata4_f8_ncf1_brca1_and_tmprss2_erg():
    controls = load_controls()["transcripts"]

    # ELANE: start disruption preserves multiple shorter in-frame products (Met44, Met66, Met154);
    # c.-3A>T retains full-length canonical protein while weakening Kozak context.
    elane = controls["ELANE"]
    st, end, seq = elane["cds_start"], elane["cds_end"], elane["sequence"]
    ref_el = TranscriptInput(seq, gene_name="ELANE", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    cmp_el_loss = compare_start_sites(
        ref_el,
        TranscriptInput(seq[:st] + "G" + seq[st + 1 :], gene_name="ELANE", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    in_frame_all = {cmp_el_loss.frame_preserving.best_offset, *cmp_el_loss.frame_preserving.alternative_offsets}
    assert {st + 129, st + 195, st + 459} <= in_frame_all  # Met44, Met66, Met154

    cmp_el_m3 = compare_start_sites(
        ref_el,
        TranscriptInput(seq[: st - 3] + "T" + seq[st - 2 :], gene_name="ELANE", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    assert cmp_el_m3.frame_preserving.status == "canonical_retained"
    assert cmp_el_m3.frame_preserving.best_offset == st
    assert cmp_el_m3.canonical_output.direction == "decreased"

    # IFNGR2 c.1A>G: preserves unresolved proximal in-frame non-AUG candidates allowing residual expression.
    ifngr2 = controls["IFNGR2"]
    st, end, seq = ifngr2["cds_start"], ifngr2["cds_end"], ifngr2["sequence"]
    cmp_if = compare_start_sites(
        TranscriptInput(seq, gene_name="IFNGR2", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[:st] + "G" + seq[st + 1 :], gene_name="IFNGR2", five_prime_complete=True, three_prime_complete=True, supported_non_aug_offsets=(st + 9,)),
        CoordinateMap.identity(len(seq)),
    )
    assert st in cmp_if.frame_preserving.proximal_non_aug_offsets  # mutated GTG
    assert (st + 9) in cmp_if.frame_preserving.proximal_non_aug_offsets  # ACG codon 4
    assert "residual_non_aug_possible_unresolved" in cmp_if.canonical_output.mechanisms
    assert cmp_if.canonical_output.direction == "decreased"

    # CDKN2A c.-34G>T: gains overlapping AUG and reduces p16 translation.
    cdkn2a = controls["CDKN2A"]
    st, end, seq = cdkn2a["cds_start"], cdkn2a["cds_end"], cdkn2a["sequence"]
    cmp_cd = compare_start_sites(
        TranscriptInput(seq, gene_name="CDKN2A", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[: st - 34] + "T" + seq[st - 33 :], gene_name="CDKN2A", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    assert cmp_cd.canonical_output.direction == "decreased"
    assert "overlapping_uorf_gained" in cmp_cd.canonical_output.mechanisms

    # HR U2HR 2T>C: loss of inhibitory 34-aa U2HR uORF increases HR translation.
    hr = controls["HR"]
    st, end, seq = hr["cds_start"], hr["cds_end"], hr["sequence"]
    cmp_hr = compare_start_sites(
        TranscriptInput(seq, gene_name="HR", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(seq[:303] + "C" + seq[304:], gene_name="HR", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    assert cmp_hr.canonical_output.direction == "increased"
    assert "uorf_lost" in cmp_hr.canonical_output.mechanisms

    # F8 c.-3G>C vs c.-1C>T relative Kozak reductions.
    f8 = controls["F8"]
    st, end, seq = f8["cds_start"], f8["cds_end"], f8["sequence"]
    ref_f8 = TranscriptInput(seq, gene_name="F8", cds_start=st, cds_end=end, five_prime_complete=True)
    cmp_f8_m3 = compare_start_sites(ref_f8, TranscriptInput(seq[: st - 3] + "C" + seq[st - 2 :], five_prime_complete=True), CoordinateMap.identity(len(seq)))
    cmp_f8_m1 = compare_start_sites(ref_f8, TranscriptInput(seq[: st - 1] + "T" + seq[st:], five_prime_complete=True), CoordinateMap.identity(len(seq)))
    assert cmp_f8_m3.canonical_output.direction == "decreased"
    assert cmp_f8_m1.canonical_output.direction == "decreased"
    assert cmp_f8_m3.pair_for_ref(st).noderer_delta.delta < cmp_f8_m1.pair_for_ref(st).noderer_delta.delta < 0

    # NCF1 Var 2 & Var 4: coding-flank edits stay unknown rather than asserting a decrease.
    ncf1 = controls["NCF1"]
    st, end, seq = ncf1["cds_start"], ncf1["cds_end"], ncf1["sequence"]
    ref_ncf = TranscriptInput(seq, gene_name="NCF1", cds_start=st, cds_end=end, five_prime_complete=True)
    cmp_v2 = compare_start_sites(ref_ncf, TranscriptInput(seq[: st + 4] + "AAA" + seq[st + 7 :], five_prime_complete=True), CoordinateMap.identity(len(seq)))
    cmp_v4 = compare_start_sites(ref_ncf, TranscriptInput(seq[: st + 5] + "AA" + seq[st + 7 :], five_prime_complete=True), CoordinateMap.identity(len(seq)))
    assert cmp_v2.pair_for_ref(st).noderer_delta.ref_value == 103
    assert cmp_v2.pair_for_ref(st).noderer_delta.alt_value == 81
    assert cmp_v4.pair_for_ref(st).noderer_delta.alt_value == 103
    assert cmp_v2.canonical_output.direction == "unknown"
    assert cmp_v4.canonical_output.direction == "unknown"
    assert "coding_sequence_altered_near_start" in cmp_v2.canonical_output.mechanisms
    assert "coding_sequence_altered_near_start" in cmp_v4.canonical_output.mechanisms

    # BRCA1 c.68_69delAG: early frameshift stop at codon 39, Met128 & Met297 retain reference frame.
    brca1 = controls["BRCA1"]
    st, end, seq = brca1["cds_start"], brca1["cds_end"], brca1["sequence"]
    s_del = seq[: st + 67] + seq[st + 69 :]
    cmp_b1 = compare_start_sites(
        TranscriptInput(seq, gene_name="BRCA1", cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True),
        TranscriptInput(s_del, gene_name="BRCA1:c.68_69delAG", five_prime_complete=True, three_prime_complete=True),
        CoordinateMap.from_edits(len(seq), [(st + 67, st + 69, 0)]),
    )
    met128 = st + 127 * 3 - 2
    met297 = st + 296 * 3 - 2
    assert cmp_b1.pair_for_alt(met128).preserves_reference_frame is True
    assert cmp_b1.pair_for_alt(met128).residue_delta_n_term == -127
    assert cmp_b1.pair_for_alt(met297).preserves_reference_frame is True
    assert cmp_b1.pair_for_alt(met297).residue_delta_n_term == -296
    assert "frameshift_with_reinitiation_opportunity" in cmp_b1.canonical_output.mechanisms

    # TMPRSS2-ERG T1:E4: junction upstream of M4a; mutating M4a abolishes expression.
    tm1 = controls["TMPRSS2_EX1"]["sequence"]
    erg = controls["ERG"]
    erg_e4_off = sum(erg["exon_lengths"][:3])
    fusion = tm1 + erg["sequence"][erg_e4_off:]
    m4a = len(tm1) + 78
    cm_fus = CoordinateMap.from_aligned_blocks(
        len(erg["sequence"]), len(fusion), [(erg_e4_off, len(tm1), len(erg["sequence"]) - erg_e4_off)]
    )
    cmp_fus = compare_start_sites(
        TranscriptInput(erg["sequence"], gene_name="ERG", cds_start=erg["cds_start"], cds_end=erg["cds_end"], five_prime_complete=True),
        TranscriptInput(fusion, gene_name="TMPRSS2-ERG", junction_offsets=(len(tm1),), five_prime_complete=True),
        cm_fus,
    )
    assert cmp_fus.leading_initiation.primary_offset == m4a
    assert cmp_fus.frame_preserving.best_offset == m4a
    assert len(tm1) < m4a


def test_linear_boundary_discovery_on_long_transcript():
    # 45,000-nt transcript with dense overlapping starts across all 3 frames.
    unit = "GCCACCATGGCCATGCTGGTGGTGCCCTAA"  # 30 nt: contains 2 ATGs, 1 CTG, 2 GTGs, 1 TAA
    long_seq = unit * 1500
    assert len(long_seq) == 45000
    code = genetic_code(1)
    stop_offsets, has_ambig, stop_ambig = find_stop_offsets_by_frame(long_seq, code)
    assert len(stop_offsets) == len(long_seq) - 2
    assert not any(has_ambig) and not any(stop_ambig)

    assessment = predict_start_sites(long_seq, include_near_cognate=False, five_prime_complete=True)
    augs = assessment.aug_candidates()
    assert len(augs) == 3000
    # Verify exact boundaries against direct forward stop search on sampled positions across all frames.
    stops = {"TAA", "TAG", "TGA"}
    for cand in (augs[0], augs[1], augs[500], augs[1501], augs[-2], augs[-1]):
        expected_stop = None
        for j in range(cand.start_offset + 3, len(long_seq) - 2, 3):
            if long_seq[j : j + 3] in stops:
                expected_stop = j
                break
        assert cand.stop_offset == expected_stop
        expected_aa = (
            (expected_stop - cand.start_offset) // 3
            if expected_stop is not None
            else (len(long_seq) - cand.start_offset) // 3
        )
        assert cand.aa_length == expected_aa


def test_compact_per_site_tables_and_cli_transcript_mode(capsys):
    seq = "GCCACCATGGGCTGAACCATGCCCAAATAA"
    assessment = predict_start_sites(seq, cds_start=18, cds_end=30, five_prime_complete=True)
    table = assessment.format_table()
    assert "OFFSET" in table and "NODERER" in table and "upstream" in table and "annotated_cds" in table
    rows = assessment.to_rows()
    assert len(rows) == 2

    cmp = compare_start_sites(
        TranscriptInput(seq, cds_start=18, cds_end=30, five_prime_complete=True),
        TranscriptInput(seq[:6] + "G" + seq[7:], five_prime_complete=True),
        CoordinateMap.identity(len(seq)),
    )
    cmp_table = cmp.format_table()
    assert "STATUS" in cmp_table and "codon_changed" in cmp_table

    # CLI transcript-wide mode (both table and JSON) while preserving single-site mode.
    run(["initiation", seq, "--cds-start", "18", "--five-prime-complete"])
    out = capsys.readouterr().out
    assert "Annotated coding start:      offset 18 (reference annotation anchor)" in out
    assert "Predicted translation start: provisional_sequence_lead (predicted=6, alternatives=[18]; model prediction)" in out
    assert "Best frame-preserving start: canonical_retained (best=18, dN=0)" in out
    assert "annotated_cds" in out

    run(["initiation", seq, "--cds-start", "18", "--json"])
    payload = json.loads(capsys.readouterr().out)
    assert payload["annotation_anchor"] == 18
    assert len(payload["candidates"]) >= 2

    # Unresolved case stays explicitly unresolved in CLI summary (#274).
    unresolved_seq = "GCCACCATGGGCTGA" + ("C" * 54) + "ACCATGCCCAAATAA"
    run(["initiation", unresolved_seq, "--cds-start", "72", "--five-prime-complete"])
    unresolved_out = capsys.readouterr().out
    assert "Annotated coding start:      offset 72 (reference annotation anchor)" in unresolved_out
    assert "Predicted translation start: unresolved_alternatives (unresolved, alternatives=[6, 72]; model prediction)" in unresolved_out
    assert "Best frame-preserving start: canonical_retained (best=72, dN=0)" in unresolved_out

    # Existing single-site mode preserves units while labeling output as a model prediction,
    # and rejects transcript-wide flags loudly.
    run(["initiation", "AACAUCAUGUG", "6"])
    single_out = capsys.readouterr().out
    assert "Model prediction (noderer2014):" in single_out
    assert "101 relative reporter units (95% CI 93–110)" in single_out
    with pytest.raises(SystemExit) as exc:
        run(["initiation", "AACAUCAUGUG", "6", "--cds-start", "6"])
    assert exc.value.code == 2


def test_initiation_guide_example_help_and_tis_docstrings():
    """Regression for #273 and #274: guide table, help text, and TIS terminology stay in sync."""
    from orfdata.cli import command_guide
    from orfdata.command_parsers import initiation_parser
    from orfdata.translation_initiation import (
        InitiationContext,
        format_initiation_summary,
        score_start_codon_context,
    )

    # Reconcile docs/initiation-models.md example directly against the live model.
    guide_text = (Path(__file__).resolve().parents[1] / "docs/initiation-models.md").read_text()
    transcript = TranscriptInput(
        "GCCACCATGGGCTGAACCATGCCCAAATAA",
        gene_name="EXAMPLE",
        cds_start=18,
        cds_end=30,
        five_prime_complete=True,
        three_prime_complete=True,
    )
    assessment = predict_start_sites(transcript)
    assert assessment.annotation_anchor == 18
    assert assessment.leading_initiation.primary_offset == 6
    assert assessment.frame_preserving.best_offset == 18
    rendered_summary = format_initiation_summary(assessment)
    rendered_table = "\n".join(line.rstrip() for line in assessment.format_table().splitlines())
    assert rendered_summary in guide_text
    assert rendered_table in guide_text

    # Executable Varcode-alignment example from docs/initiation-models.md.
    alt_tx = TranscriptInput(
        "GCCACCGTGGGCTGAACCATGCCCAAATAA",
        five_prime_complete=True,
        three_prime_complete=True,
    )
    paired = compare_start_sites(transcript, alt_tx, CoordinateMap.identity(len(transcript.sequence)))
    assert paired.leading_initiation.primary_offset == 18
    assert paired.frame_preserving.best_offset == 18

    # Command guide and `orfdata initiation --help` identify TIS, both modes, and zero-based offsets.
    top_help = command_guide("orfdata").format_help()
    assert "translation initiation site (TIS)" in top_help
    init_help = initiation_parser("orfdata initiation").format_help()
    assert "translation initiation site (TIS)" in init_help
    assert "START_OFFSET" in init_help
    assert "zero-based" in init_help.lower()
    assert "TSS" in init_help

    # Public API docstrings identify translation initiation site (TIS).
    for obj in (
        InitiationContext,
        score_start_codon_context,
        predict_start_sites,
        compare_start_sites,
    ):
        doc = obj.__doc__ or ""
        assert "translation initiation site" in doc and "(TIS)" in doc, (
            f"Missing TIS wording in {obj!r}"
        )


def test_plassmeyer_hpr_nsd2_smc5_and_coordinate_map_validation():
    plass = load_controls()["plassmeyer_controls"]

    # HPR short construct: C>T simultaneously gains an AUG and shortens a previous overlap.
    hpr = plass["HPR"]
    cmp_hpr = compare_start_sites(
        TranscriptInput(
            hpr["short_ref_sequence"],
            gene_name="HPR",
            cds_start=hpr["short_atg_pos_0based"],
            five_prime_complete=False,
            three_prime_complete=False,
        ),
        TranscriptInput(
            hpr["short_alt_sequence"],
            gene_name="HPR",
            five_prime_complete=False,
            three_prime_complete=False,
        ),
        CoordinateMap.identity(len(hpr["short_ref_sequence"])),
    )
    assert "uorf_overlap_resolved" in cmp_hpr.canonical_output.mechanisms
    assert "overlapping_uorf_gained" in cmp_hpr.canonical_output.mechanisms
    assert "multiple_conflicting_mechanisms" in cmp_hpr.canonical_output.mechanisms
    assert "missing_5prime_flank_uncertain" in cmp_hpr.canonical_output.mechanisms

    # NSD2 short construct: G>A converts GTG -> ATG (start_gained=True), native main AUG outside window.
    nsd2 = plass["NSD2"]
    cmp_nsd2 = compare_start_sites(
        TranscriptInput(nsd2["short_ref_sequence"], gene_name="NSD2", five_prime_complete=False),
        TranscriptInput(nsd2["short_alt_sequence"], gene_name="NSD2", five_prime_complete=False),
        CoordinateMap.identity(len(nsd2["short_ref_sequence"])),
    )
    gained_nsd2 = cmp_nsd2.gained_candidates(aug_only=True)
    assert len(gained_nsd2) == 1 and gained_nsd2[0].ref_codon == "GTG" and gained_nsd2[0].alt_codon == "ATG"

    # CoordinateMap length mismatch fails loudly.
    with pytest.raises(ValueError, match="ref_length"):
        compare_start_sites("GCCACCATGAAATAA", "GCCACCATGAAATAA", CoordinateMap.identity(10))
    with pytest.raises(ValueError, match="alt_length"):
        compare_start_sites("GCCACCATGAAATAA", "GCCACCATGAAATAAG", CoordinateMap.identity(15))


def test_destroyed_annotated_start_mutated_to_stop_has_zero_aa_and_empty_translation():
    """Regression for #280: ATG -> TAA/TAG/TGA at cds_start cannot translate as 'M'."""
    for stop in ("TAA", "TAG", "TGA"):
        seq = "CCCCCC" + stop + "GCTGAGTTTAAAGATGGGTTTAAA" + "TGA"
        assessment = predict_start_sites(seq, cds_start=6, cds_end=33, five_prime_complete=True)
        ann = assessment.candidate_at(6)
        assert ann is not None
        assert ann.codon == stop
        assert ann.stop_offset == 6
        assert ann.end_offset == 9
        assert ann.stop_complete is True
        assert ann.aa_length == 0
        assert ann.translate(seq) == ""


def test_assess_routes_not_reinitiation_permissive_across_intervening_long_uorf():
    """Regression for #278: an intervening long moderate uORF invalidates earlier short uORF."""
    # Short 4-aa uORF (offset 6..21), then moderate 45-aa uORF (offset 51..189),
    # then target AUG 9 nt later (offset 198).
    short_uorf = "CCCCCC" + "ATG" + "GCT" * 3 + "TAA"  # len 21 (ends at 21)
    spacer = "C" * 30  # len 30 -> offset 51
    # Weak/moderate Kozak ("TTT...ATG...T") + 44 codons + TAA -> 45 aa, ends at 51 + 138 = 189
    long_uorf = "ATG" + "TTT" + "GCT" * 43 + "TAA"  # len 138
    gap = "C" * 9  # 9 nt intercistronic spacing -> target at 198
    main_orf = "ATG" + "GCT" * 20 + "TGA"
    seq = short_uorf + spacer + long_uorf + gap + main_orf
    assessment = predict_start_sites(seq, cds_start=198, five_prime_complete=True)
    target = assessment.candidate_at(198)
    assert target is not None
    assert target.route.nearest_upstream_terminator_aa_length == 45
    assert target.route.nearest_upstream_intercistronic_nt == 9
    assert target.route.reinitiation_permissive_upstream is False


def test_layout_blocks_rejects_out_of_bounds_offsets():
    """Regression for #279: layout_blocks must raise ValueError for out-of-bounds offsets."""
    from orfdata.model import layout_blocks

    layout = ([(100, 109)], [0], 10)
    assert layout_blocks(layout, "+", [0, 9]) == ((100, 100), (109, 109))
    for bad in (-1, 10, 50, True):
        with pytest.raises(ValueError, match="out of bounds"):
            layout_blocks(layout, "+", [bad])

