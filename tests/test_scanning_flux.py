"""Unit tests for the exploratory sequential/competing-ORF scanning-flux prototype (#263)."""

from __future__ import annotations

import gzip
import json
from pathlib import Path

import pytest

from orfdata.translation_initiation import (
    ScanningFluxParams,
    compare_scanning_flux,
    predict_start_sites,
    simulate_scanning_flux,
)
from orfdata.translation_initiation.benchmarks import evaluate_sample_multi_uaug_flux

CONTROLS_PATH = Path(__file__).parent / "data" / "initiation" / "curated_controls.json"


def test_flux_conservation_leaky_scanning_overlap_and_reinitiation_physics():
    # Single strong AUG: incoming=1.0, initiation + leaky == incoming, residual == leaky.
    single = "CCCCCCCCCCGCCACCATGGCGGCGGCGTAA"
    res = simulate_scanning_flux(single, cds_start=16, cds_end=31, five_prime_complete=True)
    assert res.model == "exploratory_scanning_flux"
    assert res.units == "relative_scanning_flux"
    assert res.five_prime_uncertain is False
    assert res.used_fallback_capture is False
    assert len(res.sites) == 1
    s0 = res.sites[0]
    assert s0.incoming_flux == pytest.approx(1.0)
    assert s0.initiation_flux + s0.leaky_flux == pytest.approx(1.0)
    assert res.canonical_cds_flux == pytest.approx(s0.initiation_flux)
    assert res.canonical_frame_flux == pytest.approx(s0.initiation_flux)
    assert res.residual_scanning_flux == pytest.approx(s0.leaky_flux)

    # Overlapping uORF terminates AFTER main AUG -> zero reinitiation returned before main AUG.
    # Short terminating uORF ends BEFORE main AUG -> positive reinitiation that grows with spacing.
    main_tail = "GCCACCATGGCCGCCGCCGCCGCCGCCTAA"
    overlap_seq = "CCCCCCCCCCGCCACCATGAAC" + "CC" + main_tail  # uATG at 16, out of frame, crosses main ATG at 28
    short_near = "CCCCCCCCCCGCCACCATGAAATAAC" + main_tail  # uORF (2 aa) ends right before main
    short_far = "CCCCCCCCCCGCCACCATGAAATAA" + ("CCC" * 25) + main_tail  # 75 nt extra spacing for eIF2 reloading

    f_ov = simulate_scanning_flux(overlap_seq, cds_start=overlap_seq.rfind("ATG"), five_prime_complete=True)
    f_near = simulate_scanning_flux(short_near, cds_start=short_near.rfind("ATG"), five_prime_complete=True)
    f_far = simulate_scanning_flux(short_far, cds_start=short_far.rfind("ATG"), five_prime_complete=True)

    m_ov = f_ov.flux_at(overlap_seq.rfind("ATG"))
    m_near = f_near.flux_at(short_near.rfind("ATG"))
    m_far = f_far.flux_at(short_far.rfind("ATG"))
    assert m_ov is not None and m_near is not None and m_far is not None
    assert m_ov.reloaded_flux == pytest.approx(0.0)
    assert m_near.reloaded_flux > 0.0
    assert m_far.reloaded_flux > m_near.reloaded_flux
    assert m_far.initiation_flux > m_near.initiation_flux > m_ov.initiation_flux

    # Longer terminating uORF (30 aa vs 2 aa at identical spacing) gives lower reinitiation.
    long_uorf = "CCCCCCCCCCGCCACCATG" + ("GCT" * 29) + "TAA" + ("CCC" * 25) + main_tail
    f_long = simulate_scanning_flux(long_uorf, cds_start=long_uorf.rfind("ATG"), five_prime_complete=True)
    m_long = f_long.flux_at(long_uorf.rfind("ATG"))
    assert m_long is not None
    assert 0.0 < m_long.reloaded_flux < m_far.reloaded_flux

    # Very long uORF (>40 aa) contributes zero reinitiation.
    too_long = "CCCCCCCCCCGCCACCATG" + ("GCT" * 45) + "TAA" + ("CCC" * 25) + main_tail
    f_too_long = simulate_scanning_flux(too_long, cds_start=too_long.rfind("ATG"), five_prime_complete=True)
    m_too_long = f_too_long.flux_at(too_long.rfind("ATG"))
    assert m_too_long is not None and m_too_long.reloaded_flux == pytest.approx(0.0)


def test_in_frame_extension_flux_and_clipped_flank_fallback():
    # Upstream in-frame AUG sharing canonical stop contributes to canonical_frame_flux, not canonical_cds_flux.
    ext_seq = "CCCCCCCCCCGCCACCATGGCGGCGGCCACCATGGCGGCGGCGTAA"
    # ext ATG at 16, main ATG at 31 (in frame: 31-16=15), shared stop at 43
    res = simulate_scanning_flux(ext_seq, cds_start=31, cds_end=46, five_prime_complete=True)
    assert res.canonical_cds_flux is not None and res.canonical_frame_flux is not None
    s_ext = res.flux_at(16)
    s_main = res.flux_at(31)
    assert s_ext is not None and s_main is not None
    assert s_ext.in_reference_frame and s_main.in_reference_frame
    assert res.canonical_cds_flux == pytest.approx(s_main.initiation_flux)
    assert res.canonical_frame_flux == pytest.approx(s_ext.initiation_flux + s_main.initiation_flux)
    assert res.canonical_frame_flux > res.canonical_cds_flux

    # Clipped 5' end (<6 nt upstream) uses Kozak fallback explicitly and marks five_prime_uncertain.
    clipped = "CCATGGCCGCCGCCTAA"
    res_clip = simulate_scanning_flux(clipped, cds_start=2, cds_end=17, five_prime_complete=False)
    assert res_clip.five_prime_uncertain is True
    assert res_clip.used_fallback_capture is True
    assert res_clip.sites[0].used_fallback_capture is True

    # Invalid parameter validation fails early and loudly.
    with pytest.raises(ValueError, match="capture_scale"):
        ScanningFluxParams(capture_scale=0.0)
    with pytest.raises(ValueError, match="reinit_max"):
        ScanningFluxParams(reinit_max=1.5)


def test_scanning_flux_on_curated_clinical_controls():
    tx = json.loads(CONTROLS_PATH.read_text())["transcripts"]

    # MLH1 c.1A>G: leaky scanning past weak c.89 slightly favors strong in-frame c.103.
    mlh1 = tx["MLH1"]
    st = mlh1["cds_start"]
    mlh1_mut = mlh1["sequence"][:st] + "G" + mlh1["sequence"][st + 1 :]
    f_mlh1 = simulate_scanning_flux(mlh1_mut, five_prime_complete=True, three_prime_complete=True)
    s89 = f_mlh1.flux_at(st + 88)
    s103 = f_mlh1.flux_at(st + 102)
    assert s89 is not None and s103 is not None
    assert s103.initiation_flux > s89.initiation_flux

    # BRCA2 exon 2 skip: strong upstream c.323 captures far more flux than tight-spacing c.370.
    brca2 = tx["BRCA2"]
    e1, e2 = brca2["exon_lengths"][0], brca2["exon_lengths"][1]
    brca2_skip = brca2["sequence"][:e1] + brca2["sequence"][e1 + e2 :]
    f_b2 = simulate_scanning_flux(brca2_skip, five_prime_complete=True, three_prime_complete=True)
    s323 = f_b2.flux_at(brca2["cds_start"] + 322 - e2)
    s370 = f_b2.flux_at(brca2["cds_start"] + 369 - e2)
    assert s323 is not None and s370 is not None
    assert s323.initiation_flux > 3.0 * s370.initiation_flux

    # CDKN2A c.-34G>T gained overlapping uORF strongly represses canonical CDS flux.
    cd = tx["CDKN2A"]
    cst = cd["cds_start"]
    cd_wt = cd["sequence"]
    cd_mut = cd_wt[: cst - 34] + "T" + cd_wt[cst - 33 :]
    cmp_cd = compare_scanning_flux(
        predict_start_sites(cd_wt, cds_start=cst, cds_end=cd["cds_end"], five_prime_complete=True),
        predict_start_sites(cd_mut, cds_start=cst, cds_end=cd["cds_end"], five_prime_complete=True),
    )
    assert cmp_cd.canonical_frame_flux_delta is not None and cmp_cd.canonical_frame_flux_delta < -0.3
    assert cmp_cd.canonical_frame_flux_ratio is not None and cmp_cd.canonical_frame_flux_ratio < 0.3

    # HR U2HR 2T>C lost short 34-aa uORF derepresses canonical CDS flux.
    hr = tx["HR"]
    hst = hr["cds_start"]
    hr_wt = hr["sequence"]
    a_hr = predict_start_sites(hr_wt, cds_start=hst, cds_end=hr["cds_end"], five_prime_complete=True)
    u2hr = next(c for c in a_hr.aug_candidates() if c.start_offset < hst and c.aa_length == 34)
    hr_mut = hr_wt[: u2hr.start_offset + 1] + "C" + hr_wt[u2hr.start_offset + 2 :]
    cmp_hr = compare_scanning_flux(
        a_hr,
        predict_start_sites(hr_mut, cds_start=hst, cds_end=hr["cds_end"], five_prime_complete=True),
    )
    assert cmp_hr.canonical_frame_flux_delta is not None and cmp_hr.canonical_frame_flux_delta > 0.0
    assert cmp_hr.canonical_frame_flux_ratio is not None and cmp_hr.canonical_frame_flux_ratio > 1.5

    # COLO829 SV3: start1 (37 aa) captures substantially more flux than start2 (162 aa).
    sv3 = tx["COLO829_SV3"]
    f_sv3 = simulate_scanning_flux(sv3["sequence"], five_prime_complete=False)
    sv1 = f_sv3.flux_at(sv3["start1_offset"])
    sv2 = f_sv3.flux_at(sv3["start2_offset"])
    assert sv1 is not None and sv2 is not None and sv1.initiation_flux > 3.0 * sv2.initiation_flux
    assert f_sv3.top_sites(1)[0].start_offset == sv3["start1_offset"]


def test_evaluate_sample_multi_uaug_flux_offline_fixture(tmp_path):
    # Real human 5' UTR rows from Sample et al. (GSE114002 / GSM3130443, GEO public domain)
    # spanning 0, 1, 2, and 3 uAUGs with their measured mean ribosome loads (rl).
    csv_path = tmp_path / "sample_human_utrs.csv.gz"
    utrs = [
        ("ENSG00000152520", "GCGGCGGCGGCTCCTCGGGCGGCGGCGGAAGACGAGGCTGCGGCGTTGCC", 4.857, 664),
        ("ENSG00000174586", "AGGCTCCCCTGGGCCCCTTCCAGGCCCCACCTCCAGGTCACAGGCGCGAG", 6.279, 887),
        ("ENSG00000187871", "AGAAACGCATCTGCCTTTTTTTCCAGGTGAACTGCCGTGAGTTGTCCAGC", 7.154, 1264),
        ("ENSG00000115694", "TCACCCGCTACTTTGGCTCCTACCTAAAGAGCACCAAGCTATGGATCATC", 2.840, 654),
        ("G_u1_mid", "CGGTCAAAACCAAAGAAGTTATCTTCAGTGTGGAGGATGGCTCCGTGAAA", 4.400, 1072),
        ("ENSG00000115290", "TTCCTGACAGCAATTATATTTTACATTCTGTTTTATGTAAATTACATCCT", 6.153, 851),
        ("G_u2_low", "CCAACTGCAGAAAATGCTTCACATTTTAAGGATGTCGGCAACCTAAATTC", 2.570, 1994),
        ("ENSG00000166450", "CTCACGGAGAAGTTCCTATTAAGGTCACATGGTTGAAAAATGGAGCAAAA", 3.744, 1119),
        ("ENSG00000198216", "AGGCGCACAAGATGCAGAGCACCCCGCAGGCCCGGCGCAAGGAATGGGAG", 5.640, 795),
        ("ENSG00000163374", "AACTGTGAGTAATGATCCTCAAGTGAGAACATGGGATTTTCCAAGATGAG", 2.569, 1084),
        ("ENSG00000196704", "GATGAAAGCTCTATATAGGAACACGATGTGAATGGAAGAAACCTGTCATT", 3.420, 1200),
        ("G_u3_high", "CAAATGGATGTGGACATGTGCGTTTAGTCACACCGCAAACACACACGGAA", 4.765, 1202),
    ]
    with gzip.open(csv_path, "wt") as fh:
        fh.write("utr,rl,total,info1,library\n")
        for gene, utr, rl, total in utrs:
            assert len(utr) == 50
            fh.write(f"{utr},{rl},{total},{gene},human_utrs\n")

    res = evaluate_sample_multi_uaug_flux(
        source_paths={"sample_gsm3130443": csv_path},
        split="all",
    )
    assert res["evaluated_utrs"] == len(utrs)
    assert "human_utrs_uaug_ge1" in res["slices"]
    assert "human_utrs_uaug_ge2" in res["slices"]
    assert "human_utrs_uaug_ge3" in res["slices"]
    ge1 = res["slices"]["human_utrs_uaug_ge1"]["methods"]
    assert ge1["exploratory_scanning_flux"]["spearman_rho"] >= 0.55
    assert ge1["exploratory_scanning_flux"]["spearman_rho"] > ge1["neg_uaug_count"]["spearman_rho"]
