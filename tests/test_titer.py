"""Offline unit tests and optional real-weight regression tests for TITER (#257)."""

from __future__ import annotations

import io
import json
import os
import subprocess
import sys
import zipfile
from pathlib import Path

import h5py
import numpy as np
import pytest

from orfdata.cli import initiation as cli_initiation
from orfdata.initiation_context import predict_initiation_efficiency
from orfdata.translation_initiation import (
    TITER_GAO_TEST_ASSET,
    TITER_MODEL_COUNT,
    TITER_PRIOR_ASSET,
    TITER_UPSTREAM_REVISION,
    TITER_WEIGHT_ASSETS,
    TITER_WEIGHTS_ENV_VAR,
    CoordinateMap,
    SiteScore,
    TiterEnsemble,
    TranscriptInput,
    clear_titer_cache,
    compare_allele_scores,
    compare_site_scores,
    compare_start_sites,
    compute_binary_roc_pr,
    encode_titer_windows,
    evaluate_titer_gao_validation,
    forward_titer_model,
    load_titer_ensemble,
    load_titer_model_weights,
    predict_start_sites,
    predict_titer_context,
    predict_titer_contexts,
    read_titer_prior_dict,
    resolve_titer_asset,
    resolve_titer_weight_paths,
    titer_site_scorer,
)
from orfdata.translation_initiation.benchmarks import (
    evaluate_curated_controls,
    run_initiation_benchmarks,
)

CONTROLS_PATH = Path(__file__).parent / "data" / "initiation" / "curated_controls.json"


def write_synthetic_titer_hdf5(path: Path, seed: int, layer_idx: int = 1, bias_shift: float = 0.0) -> Path:
    """Create a Keras 2.1.4-layout HDF5 weight file with small deterministic tensors."""
    rng = np.random.default_rng(seed)
    with h5py.File(path, "w") as f:
        mw = f.create_group("model_weights")
        conv = mw.create_group(f"conv1d_{layer_idx}").create_group(f"conv1d_{layer_idx}")
        conv.create_dataset("kernel:0", data=rng.normal(0.0, 0.05, size=(3, 8, 128)).astype(np.float32))
        conv.create_dataset("bias:0", data=rng.normal(0.0, 0.02, size=(128,)).astype(np.float32))

        lstm = mw.create_group(f"lstm_{layer_idx}").create_group(f"lstm_{layer_idx}")
        lstm.create_dataset("kernel:0", data=rng.normal(0.0, 0.03, size=(128, 1024)).astype(np.float32))
        lstm.create_dataset("recurrent_kernel:0", data=rng.normal(0.0, 0.03, size=(256, 1024)).astype(np.float32))
        lstm.create_dataset("bias:0", data=rng.normal(0.0, 0.02, size=(1024,)).astype(np.float32))

        dense = mw.create_group(f"dense_{layer_idx}").create_group(f"dense_{layer_idx}")
        dense.create_dataset("kernel:0", data=rng.normal(0.0, 0.01, size=(17152, 1)).astype(np.float32))
        dense.create_dataset("bias:0", data=np.array([bias_shift], dtype=np.float32))
    return path


def write_synthetic_prior_npy(path: Path, priors: dict[str, float | str]) -> Path:
    """Write a protocol-2 NumPy object-dict .npy file matching Gao's upstream format."""
    arr = np.array(priors, dtype=object)
    np.save(path, arr, allow_pickle=True)
    return path


def reference_forward_single(window: str, weights) -> float:
    """Independent step-by-step Keras 2.1.4 reference forward pass for one 203-nt window."""
    base_to_idx = {"A": 0, "T": 1, "C": 2, "G": 3}
    x = np.zeros((203, 8), dtype=np.float32)
    for j, ch in enumerate(window.upper().replace("U", "T")):
        if ch in base_to_idx:
            col = base_to_idx[ch] + (4 if 100 <= j <= 102 else 0)
            x[j, col] = 1.0
    # Conv1D valid, kernel_size=3, relu
    conv = np.zeros((201, 128), dtype=np.float32)
    for t in range(201):
        val = (
            x[t] @ weights.conv_kernel[0]
            + x[t + 1] @ weights.conv_kernel[1]
            + x[t + 2] @ weights.conv_kernel[2]
            + weights.conv_bias
        )
        conv[t] = np.maximum(val, 0.0)
    # MaxPool1D pool_size=3
    pooled = np.zeros((67, 128), dtype=np.float32)
    for t in range(67):
        pooled[t] = conv[3 * t : 3 * t + 3].max(axis=0)
    # LSTM with legacy Keras hard_sigmoid(x) = clip(0.2*x + 0.5, 0, 1)
    h = np.zeros(256, dtype=np.float32)
    c = np.zeros(256, dtype=np.float32)
    seq_out = np.zeros((67, 256), dtype=np.float32)
    for t in range(67):
        z = pooled[t] @ weights.lstm_kernel + h @ weights.lstm_recurrent_kernel + weights.lstm_bias
        i_g = np.clip(0.2 * z[:256] + 0.5, 0.0, 1.0)
        f_g = np.clip(0.2 * z[256:512] + 0.5, 0.0, 1.0)
        c_g = np.tanh(z[512:768])
        o_g = np.clip(0.2 * z[768:] + 0.5, 0.0, 1.0)
        c = f_g * c + i_g * c_g
        h = o_g * np.tanh(c)
        seq_out[t] = h
    logit = float(seq_out.reshape(-1) @ weights.dense_kernel[:, 0] + weights.dense_bias[0])
    return float(1.0 / (1.0 + np.exp(-logit)))


def test_encode_titer_windows_central_codon_and_rna_equivalence():
    flank_l = ("ACGT" * 25)[:100]
    flank_r = ("TGCA" * 25)[:100]
    win_dna = flank_l + "ATG" + flank_r
    win_rna = win_dna.replace("T", "U")

    enc_dna = encode_titer_windows([win_dna])
    enc_rna = encode_titer_windows([win_rna])
    assert enc_dna.shape == (1, 203, 8)
    assert np.array_equal(enc_dna, enc_rna)

    # Flanks occupy channels 0..3 (A=0, T=1, C=2, G=3); central triplet occupies 4..7.
    assert np.array_equal(enc_dna[0, 0], [1, 0, 0, 0, 0, 0, 0, 0])  # A at 0
    assert np.array_equal(enc_dna[0, 1], [0, 0, 1, 0, 0, 0, 0, 0])  # C at 1
    assert np.array_equal(enc_dna[0, 2], [0, 0, 0, 1, 0, 0, 0, 0])  # G at 2
    assert np.array_equal(enc_dna[0, 3], [0, 1, 0, 0, 0, 0, 0, 0])  # T at 3
    assert np.array_equal(enc_dna[0, 100], [0, 0, 0, 0, 1, 0, 0, 0])  # central A
    assert np.array_equal(enc_dna[0, 101], [0, 0, 0, 0, 0, 1, 0, 0])  # central T
    assert np.array_equal(enc_dna[0, 102], [0, 0, 0, 0, 0, 0, 0, 1])  # central G
    assert np.all(enc_dna[0, :100, 4:] == 0)
    assert np.all(enc_dna[0, 103:, 4:] == 0)
    assert np.all(enc_dna[0, 100:103, :4] == 0)

    # '$' padding is rejected by default and zero-encoded only when allow_pad_char=True.
    padded = "$" * 10 + win_dna[10:]
    with pytest.raises(ValueError, match="unsupported characters"):
        encode_titer_windows([padded], allow_pad_char=False)
    enc_pad = encode_titer_windows([padded], allow_pad_char=True)
    assert np.all(enc_pad[0, :10] == 0)
    assert np.array_equal(enc_pad[0, 10:], enc_dna[0, 10:])

    with pytest.raises(ValueError, match="expected 203"):
        encode_titer_windows(["ATG"])


def test_forward_titer_model_matches_scalar_hard_sigmoid_reference(tmp_path):
    h5_path = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=7, layer_idx=17, bias_shift=0.25)
    weights = load_titer_model_weights(h5_path)
    controls = json.loads(CONTROLS_PATH.read_text())["transcripts"]
    sv3 = controls["COLO829_SV3"]["sequence"]
    w1 = sv3[0:203]
    w2 = sv3[13:216]

    encoded = encode_titer_windows([w1, w2])
    batched = forward_titer_model(encoded, weights, batch_size=1)
    ref1 = reference_forward_single(w1, weights)
    ref2 = reference_forward_single(w2, weights)
    assert abs(float(batched[0]) - ref1) < 1e-6
    assert abs(float(batched[1]) - ref2) < 1e-6


def test_predict_titer_context_offsets_flanks_ambiguity_and_lost_start(tmp_path):
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=11, layer_idx=1, bias_shift=-0.2)
    w1 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_1.hdf5", seed=12, layer_idx=2, bias_shift=0.4)
    ensemble = TiterEnsemble.load(weight_paths=(w0, w1), verify_checksums=False)

    flank_l = ("ACGT" * 26)[:104]
    flank_r = ("CGTA" * 26)[:104]
    seq_dna = flank_l + "ATG" + flank_r
    seq_rna = seq_dna.replace("T", "U")

    pred_dna = predict_titer_context(seq_dna, 104, ensemble=ensemble)
    pred_rna = predict_titer_context(seq_rna, 104, ensemble=ensemble)
    assert pred_dna is not None and pred_rna is not None
    assert pred_dna.model == "titer_context"
    assert pred_dna.units == "titer_context_score"
    assert pred_dna.revision == TITER_UPSTREAM_REVISION
    assert pred_dna.model_count == 2
    assert pred_dna.window_start == 4 and pred_dna.window_end == 207
    assert pred_dna.codon == "ATG"
    assert pred_dna.codon_prior is None and pred_dna.combined_score is None
    assert abs(pred_dna.sequence_score - float(np.mean(pred_dna.model_scores))) < 1e-12
    assert abs(pred_dna.sequence_score - pred_rna.sequence_score) < 1e-12

    # Missing upstream (<100) or downstream (<100) flanks remain unscored (None), never zero.
    short_up = seq_dna[5:]  # ATG now at offset 99
    assert predict_titer_context(short_up, 99, ensemble=ensemble) is None
    sc_up = ensemble.score_site(short_up, 99)
    assert not sc_up.is_scored and sc_up.value is None and sc_up.unavailable_reason == "insufficient_upstream_flank"

    short_dn = seq_dna[:206]  # ATG at 104, only 99 bases downstream (206 - 107 = 99)
    assert predict_titer_context(short_dn, 104, ensemble=ensemble) is None
    sc_dn = ensemble.score_site(short_dn, 104)
    assert not sc_dn.is_scored and sc_dn.value is None and sc_dn.unavailable_reason == "insufficient_downstream_flank"

    # Ambiguous base inside 203-base window -> unscored; outside 203-base window -> still scored.
    ambig_inside = seq_dna[:50] + "N" + seq_dna[51:]
    assert predict_titer_context(ambig_inside, 104, ensemble=ensemble) is None
    assert ensemble.score_site(ambig_inside, 104).unavailable_reason == "ambiguous_base_in_window"

    ambig_outside = "N" + seq_dna[1:]  # offset 0 is outside [4, 207)
    pred_out = predict_titer_context(ambig_outside, 104, ensemble=ensemble)
    assert pred_out is not None and abs(pred_out.sequence_score - pred_dna.sequence_score) < 1e-12

    # Altered start codon (lost AUG) -> unscored, never efficiency 0.0.
    lost_aug = seq_dna[:104] + "GTG" + seq_dna[107:]
    assert predict_titer_context(lost_aug, 104, ensemble=ensemble) is None
    sc_lost = ensemble.score_site(lost_aug, 104)
    assert sc_lost.value is None and sc_lost.unavailable_reason == "non_aug_codon"

    # Nonstandard translation table -> unscored.
    assert predict_titer_context(seq_dna, 104, ensemble=ensemble, translation_table=2) is None
    assert ensemble.score_site(seq_dna, 104, translation_table=2).unavailable_reason == "nonstandard_translation_table"

    # Invalid start_offset raises ValueError (matching predict_initiation_efficiency).
    for bad in (-1, len(seq_dna) - 2, 104.0):
        with pytest.raises(ValueError, match="complete codon"):
            predict_titer_context(seq_dna, bad, ensemble=ensemble)  # type: ignore[arg-type]


def test_read_titer_prior_dict_without_unpickling_and_combined_score_separation(tmp_path):
    prior_path = write_synthetic_prior_npy(
        tmp_path / "dict_piror_front_Gaotrain.npy",
        {"ATG": 3.5287, "CTG": 1.7469, "GTG": 1.2186, "AAA": -2.3, "TGA": "never"},
    )
    parsed = read_titer_prior_dict(prior_path)
    assert parsed["ATG"] == pytest.approx(3.5287)
    assert parsed["CTG"] == pytest.approx(1.7469)
    assert "TGA" not in parsed

    # Malicious pickle payload inside dict must be rejected statically without execution.
    bad_npy = tmp_path / "malicious.npy"
    header = b"{'descr': '|O', 'fortran_order': False, 'shape': (), }          \n"
    # Construct valid .npy header + pickle with EMPTY_DICT followed by GLOBAL os system
    mal_pickle = b"\x80\x02}q\x00(cposix\nsystem\nq\x01u."
    bad_npy.write_bytes(b"\x93NUMPY\x01\x00" + len(header).to_bytes(2, "little") + header + mal_pickle)
    with pytest.raises(ValueError, match="Disallowed pickle opcode"):
        read_titer_prior_dict(bad_npy)

    # Combined score stays explicitly separated from sequence_score with distinct units.
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=21)
    ens = TiterEnsemble.load(weight_paths=(w0,), prior_path=prior_path, verify_checksums=False, load_priors=True)
    seq = ("ACGT" * 25) + "CTG" + ("TGCA" * 25)
    pred = ens.predict_context(seq, 100, allowed_codons=("ATG", "CTG"), include_prior=True)
    assert pred is not None
    assert pred.codon == "CTG"
    assert pred.codon_prior == pytest.approx(1.7469)
    assert pred.combined_score == pytest.approx(pred.sequence_score * 1.7469)
    site_seq = pred.to_site_score(use_combined=False)
    site_comb = pred.to_site_score(use_combined=True)
    assert site_seq.model == "titer_context" and site_seq.units == "titer_context_score"
    assert site_comb.model == "titer_combined" and site_comb.units == "titer_prior_weighted_score"
    assert site_comb.value == pytest.approx(pred.combined_score)


def test_titer_site_scorer_batch_integration_and_model_conflict(tmp_path):
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=31, layer_idx=1)
    w1 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_1.hdf5", seed=32, layer_idx=2)
    ensemble = TiterEnsemble.load(weight_paths=(w0, w1), verify_checksums=False)
    scorer = titer_site_scorer(ensemble)

    controls = json.loads(CONTROLS_PATH.read_text())["transcripts"]
    sv3 = controls["COLO829_SV3"]
    seq = sv3["sequence"]
    s1, s2 = sv3["start1_offset"], sv3["start2_offset"]

    # Batch scoring inside predict_start_sites matches single-site predictions exactly.
    ass = predict_start_sites(seq, five_prime_complete=False, extra_scorers=(scorer,))
    assert "titer_context" in ass.model_versions
    c1 = ass.candidate_at(s1)
    c2 = ass.candidate_at(s2)
    assert c1 is not None and c2 is not None
    t1 = c1.score_by_model("titer_context")
    t2 = c2.score_by_model("titer_context")
    p1, p2 = predict_titer_contexts(seq, (s1, s2), ensemble=ensemble)
    assert t1 is not None and t2 is not None and p1 is not None and p2 is not None
    # Float32 BLAS tiling can vary by ~1e-9 across different batch sizes.
    assert abs(float(t1.value) - p1.sequence_score) < 1e-6
    assert abs(float(t2.value) - p2.sequence_score) < 1e-6
    # Upstream start near 5' end (<100) keeps TITER explicitly unscored.
    early = next(c for c in ass.aug_candidates() if c.start_offset < 100)
    early_titer = early.score_by_model("titer_context")
    assert early_titer is not None and not early_titer.is_scored
    assert early_titer.unavailable_reason == "insufficient_upstream_flank"
    assert "TITER" in ass.format_table()

    # Paired compare_start_sites with TITER scorer preserves unscored lost AUG (never 0.0).
    mlh1 = controls["MLH1"]
    st, end, s_wt = mlh1["cds_start"], mlh1["cds_end"], mlh1["sequence"]
    s_mut = s_wt[:st] + "G" + s_wt[st + 1 :]
    ref_mlh1 = TranscriptInput(s_wt, transcript_id=mlh1["transcript_id"], cds_start=st, cds_end=end, five_prime_complete=True, three_prime_complete=True)
    alt_mlh1 = TranscriptInput(s_mut, transcript_id=mlh1["transcript_id"] + ":c.1A>G", five_prime_complete=True, three_prime_complete=True)
    cmp_mlh1 = compare_start_sites(ref_mlh1, alt_mlh1, CoordinateMap.identity(len(s_wt)), extra_scorers=(scorer,))
    assert cmp_mlh1.lost_annotated_start is not None
    titer_delta = next(d for d in cmp_mlh1.lost_annotated_start.score_deltas if d.model == "titer_context")
    assert titer_delta.ref_value is not None and titer_delta.alt_value is None
    assert titer_delta.delta is None and titer_delta.direction == "incomparable"


def test_identical_windows_across_paired_transcript_and_batch_shapes_never_flip_direction(tmp_path):
    """Regression test for #264: float32 batch roundoff must not turn identical windows into directional changes."""
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=51, layer_idx=1)
    w1 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_1.hdf5", seed=52, layer_idx=2)
    ens_cached = TiterEnsemble.load(weight_paths=(w0, w1), verify_checksums=False)
    ens_uncached = TiterEnsemble(ens_cached.models, weight_paths=ens_cached.weight_paths, max_window_cache=0)

    controls = json.loads(CONTROLS_PATH.read_text())["transcripts"]
    brca2 = controls["BRCA2"]
    e1, e2 = brca2["exon_lengths"][0], brca2["exon_lengths"][1]
    s_wt = brca2["sequence"]
    s_alt = s_wt[:e1] + s_wt[e1 + e2 :]
    c323_ref, c370_ref = brca2["cds_start"] + 322, brca2["cds_start"] + 369
    c323_alt, c370_alt = c323_ref - e2, c370_ref - e2
    assert s_wt[c323_ref - 100 : c323_ref + 103] == s_alt[c323_alt - 100 : c323_alt + 103]
    assert s_wt[c370_ref - 100 : c370_ref + 103] == s_alt[c370_alt - 100 : c370_alt + 103]

    ref_b2 = TranscriptInput(
        s_wt,
        transcript_id=brca2["transcript_id"],
        cds_start=brca2["cds_start"],
        cds_end=brca2["cds_end"],
        five_prime_complete=True,
        three_prime_complete=True,
    )
    alt_b2 = TranscriptInput(
        s_alt,
        transcript_id=brca2["transcript_id"] + ":skip_ex2",
        five_prime_complete=True,
        three_prime_complete=True,
    )
    cm_b2 = CoordinateMap.from_edits(len(s_wt), [(e1, e1 + e2, 0)])

    # Check both cached (exact bit-identical across ref/alt) and uncached (different batch shapes).
    for ensemble, expect_exact_values in ((ens_cached, True), (ens_uncached, False)):
        cmp_b2 = compare_start_sites(ref_b2, alt_b2, cm_b2, extra_scorers=(titer_site_scorer(ensemble),))
        for ref_off in (c323_ref, c370_ref):
            pair = cmp_b2.pair_for_ref(ref_off)
            assert pair is not None and pair.route_changed is True
            td = next(d for d in pair.score_deltas if d.model == "titer_context")
            assert td.delta == 0.0 and td.direction == "unchanged"
            if expect_exact_values:
                assert td.ref_value == td.alt_value
        ident_count = 0
        for pair in cmp_b2.paired_candidates:
            if (
                pair.status == "retained"
                and pair.ref_codon == "ATG"
                and pair.ref_offset is not None
                and pair.alt_offset is not None
                and pair.ref_offset >= 100
                and pair.alt_offset >= 100
                and pair.ref_offset + 103 <= len(s_wt)
                and pair.alt_offset + 103 <= len(s_alt)
                and s_wt[pair.ref_offset - 100 : pair.ref_offset + 103]
                == s_alt[pair.alt_offset - 100 : pair.alt_offset + 103]
            ):
                td = next(d for d in pair.score_deltas if d.model == "titer_context")
                assert td.delta == 0.0 and td.direction == "unchanged"
                if expect_exact_values:
                    assert td.ref_value == td.alt_value
                ident_count += 1
        assert ident_count >= 200

    # Direct float roundoff check in compare_allele_scores and compare_site_scores.
    s_ref = SiteScore("titer_context", 0.2229113131937906, "titer_context_score")
    s_alt_eps = SiteScore("titer_context", 0.22291131591826654, "titer_context_score")
    s_alt_real = SiteScore("titer_context", 0.2235, "titer_context_score")
    d_eps = compare_allele_scores(s_ref, s_alt_eps, ref_codon="ATG", alt_codon="ATG")
    assert d_eps.delta == 0.0 and d_eps.direction == "unchanged"
    c_eps = compare_site_scores(s_ref, s_alt_eps, codon_a="ATG", codon_b="ATG")
    assert c_eps.delta == 0.0 and c_eps.relation == "tie"
    d_real = compare_allele_scores(s_ref, s_alt_real, ref_codon="ATG", alt_codon="ATG")
    assert d_real.direction == "increased" and d_real.delta is not None and d_real.delta > 0
    # Integer Noderer scores still distinguish 1-unit differences exactly.
    n_ref = SiteScore("noderer2014", 100, "relative_reporter_units")
    n_alt = SiteScore("noderer2014", 101, "relative_reporter_units")
    d_nod = compare_allele_scores(n_ref, n_alt, ref_codon="ATG", alt_codon="ATG")
    assert d_nod.delta == 1 and d_nod.direction == "increased"


def test_offline_gao_validation_and_roc_pr_metrics(tmp_path):
    auroc, ap = compute_binary_roc_pr([1, 1, 0, 0], [0.9, 0.4, 0.6, 0.1])
    assert auroc == pytest.approx(0.75)
    # Ranks: 0.9(1) P=1 R=0.5, 0.6(0) P=0.5 R=0.5, 0.4(1) P=2/3 R=1.0 -> AP = 0.5*1 + 0.5*(2/3) = 5/6
    assert ap == pytest.approx(5.0 / 6.0)

    # Ties handled identically to sklearn.
    auroc_tie, ap_tie = compute_binary_roc_pr([1, 0, 1, 0], [0.5, 0.5, 0.5, 0.5])
    assert auroc_tie == pytest.approx(0.5)
    assert ap_tie == pytest.approx(0.5)

    # Synthetic Gao data.zip + prior + synthetic HDF5 weights (100% offline).
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=41)
    prior_path = write_synthetic_prior_npy(
        tmp_path / "dict_piror_front_Gaotrain.npy",
        {"ATG": 3.5, "CTG": 1.7, "AAA": -2.0},
    )
    base_l = ("ACGT" * 25)[:100]
    base_r = ("TGCA" * 25)[:100]
    pos_arr = np.array(
        [
            (base_l + "ATG" + base_r).encode("ascii"),
            ("$" * 5 + base_l[5:] + "CTG" + base_r).encode("ascii"),
            (base_l + "AAA" + base_r).encode("ascii"),  # filtered out (prior < 1)
        ],
        dtype="|S203",
    )
    neg_arr = np.array(
        [
            (base_l + "CTG" + base_r).encode("ascii"),
            (base_l + "ATG" + base_r).encode("ascii"),
        ],
        dtype="|S203",
    )
    zip_path = tmp_path / "data.zip"
    with zipfile.ZipFile(zip_path, "w") as zf:
        for name, arr in (("data/pos_seq_test.npy", pos_arr), ("data/neg_seq_test_all_upstream.npy", neg_arr)):
            buf = io.BytesIO()
            np.save(buf, arr, allow_pickle=False)
            zf.writestr(name, buf.getvalue())

    ens = TiterEnsemble.load(weight_paths=(w0,), prior_path=prior_path, verify_checksums=False, load_priors=True)
    res = evaluate_titer_gao_validation(
        ensemble=ens,
        data_zip_path=zip_path,
        prior_path=prior_path,
        verify_checksums=False,
    )
    assert res["positives"] == 2 and res["negatives"] == 2
    assert res["padded_positives"] == 1 and res["padded_negatives"] == 0
    assert 0.0 <= res["sequence_score_auroc"] <= 1.0
    assert 0.0 <= res["combined_score_auroc"] <= 1.0
    assert set(res["per_codon"]) == {"ATG", "CTG"}

    # Unified benchmark runner accepts optional titer_ensemble cleanly.
    controls = json.loads(CONTROLS_PATH.read_text())
    report = run_initiation_benchmarks(
        controls_payload=controls,
        include_screens=(),
        titer_ensemble=ens,
    )
    assert "titer_context" in report["model_versions"]


def test_titer_offline_safety_checksums_and_noderer_loads_no_titer_assets(tmp_path, monkeypatch):
    clear_titer_cache()
    monkeypatch.delenv(TITER_WEIGHTS_ENV_VAR, raising=False)
    assert len(TITER_WEIGHT_ASSETS) == TITER_MODEL_COUNT
    assert all(not a.redistributable for a in (*TITER_WEIGHT_ASSETS, TITER_PRIOR_ASSET, TITER_GAO_TEST_ASSET))

    with pytest.raises(FileNotFoundError, match="not available locally"):
        resolve_titer_weight_paths(cache_root=tmp_path, download=False)
    with pytest.raises(FileNotFoundError, match="not available locally"):
        resolve_titer_asset(TITER_PRIOR_ASSET, cache_root=tmp_path, download=False)

    # Checksum mismatch fails loudly when verify_checksums=True.
    bad_file = tmp_path / "bestmodel_0.hdf5"
    bad_file.write_bytes(b"corrupt")
    with pytest.raises(ValueError, match="size mismatch"):
        resolve_titer_asset(TITER_WEIGHT_ASSETS[0], local_path=bad_file, verify_checksum=True)

    # CLI fails cleanly (non-zero SystemExit) when TITER weights dir is missing on a scorable site.
    long_seq = ("ACGT" * 26)[:104] + "ATG" + ("CGTA" * 26)[:104]
    with pytest.raises(SystemExit) as exc_info:
        cli_initiation([long_seq, "104", "--titer-weights-dir", str(tmp_path / "missing")])
    assert exc_info.value.code != 0

    # Normal Noderer usage loads neither h5py nor orfdata.translation_initiation.titer.
    code_noderer = (
        "import sys; "
        "from orfdata.initiation_context import predict_initiation_efficiency; "
        "p = predict_initiation_efficiency('GCCACCATGGCG', 6); "
        "assert p is not None and p.efficiency > 0; "
        "assert 'h5py' not in sys.modules; "
        "assert 'orfdata.translation_initiation.titer' not in sys.modules"
    )
    proc_nod = subprocess.run([sys.executable, "-c", code_noderer], capture_output=True, text=True, check=False)
    assert proc_nod.returncode == 0, proc_nod.stderr

    code_models = (
        "import sys; "
        "from orfdata.translation_initiation import predict_start_sites; "
        "a = predict_start_sites('GCCACCATGGCGAAATAA'); "
        "assert a.leading_initiation.primary_offset == 6; "
        "assert 'pandas' not in sys.modules; "
        "assert 'h5py' not in sys.modules"
    )
    proc_mod = subprocess.run([sys.executable, "-c", code_models], capture_output=True, text=True, check=False)
    assert proc_mod.returncode == 0, proc_mod.stderr


def local_real_titer_dir() -> Path | None:
    env_dir = os.environ.get(TITER_WEIGHTS_ENV_VAR)
    if env_dir and Path(env_dir).is_dir():
        return Path(env_dir)
    return None


def has_real_titer_weights() -> bool:
    try:
        resolve_titer_weight_paths(download=False)
        return True
    except FileNotFoundError:
        return False


def test_titer_upstream_505e01a_regressions():
    """Verify exact #257 regression scores on COLO829 SV3, MLH1 c.1A>G, and BRCA2 exon 2 skip."""
    if not has_real_titer_weights():
        pytest.skip("Upstream TITER 505e01a weights not present in active test environment")
    weights_dir = local_real_titer_dir()
    ensemble = load_titer_ensemble(weights_dir=weights_dir, download=False, verify_checksums=True)
    assert ensemble.model_count == 32
    scorer = titer_site_scorer(ensemble)
    controls = json.loads(CONTROLS_PATH.read_text())
    tx = controls["transcripts"]

    # 1. COLO829 SV3 (two starts on the same shared RNA, all 32 models agree 1 > 2).
    sv3 = tx["COLO829_SV3"]
    s_sv3 = sv3["sequence"]
    s1, s2 = sv3["start1_offset"], sv3["start2_offset"]
    p1, p2 = predict_titer_contexts(s_sv3, (s1, s2), ensemble=ensemble)
    assert p1 is not None and p2 is not None
    assert abs(p1.sequence_score - 0.405070) < 1e-5
    assert abs(p2.sequence_score - 0.041677) < 1e-5
    assert all(a > b for a, b in zip(p1.model_scores, p2.model_scores, strict=True))
    n1 = predict_initiation_efficiency(s_sv3, s1)
    n2 = predict_initiation_efficiency(s_sv3, s2)
    assert n1 is not None and n2 is not None and n1.efficiency == 101 and n2.efficiency == 82

    # 2. MLH1 c.1A>G disagreement (TITER 0.595583 vs 0.271155; Noderer 51 vs 92).
    mlh1 = tx["MLH1"]
    st = mlh1["cds_start"]
    s_mlh1_wt = mlh1["sequence"]
    s_mlh1_mut = s_mlh1_wt[:st] + "G" + s_mlh1_wt[st + 1 :]
    m_p1, m_p2 = predict_titer_contexts(s_mlh1_mut, (st + 88, st + 102), ensemble=ensemble)
    assert m_p1 is not None and m_p2 is not None
    assert abs(m_p1.sequence_score - 0.595583) < 1e-5
    assert abs(m_p2.sequence_score - 0.271155) < 1e-5
    assert predict_titer_context(s_mlh1_mut, st, ensemble=ensemble) is None  # lost AUG unscored

    # 3. BRCA2 exon 2 skip disagreement (TITER 0.222911 vs 0.325485; Noderer 100 vs 78; identical before/after skip).
    brca2 = tx["BRCA2"]
    e1, e2 = brca2["exon_lengths"][0], brca2["exon_lengths"][1]
    s_b2_wt = brca2["sequence"]
    s_b2_alt = s_b2_wt[:e1] + s_b2_wt[e1 + e2 :]
    c323_wt, c370_wt = brca2["cds_start"] + 322, brca2["cds_start"] + 369
    c323_alt, c370_alt = c323_wt - e2, c370_wt - e2
    b_wt1, b_wt2 = predict_titer_contexts(s_b2_wt, (c323_wt, c370_wt), ensemble=ensemble)
    b_alt1, b_alt2 = predict_titer_contexts(s_b2_alt, (c323_alt, c370_alt), ensemble=ensemble)
    assert b_wt1 is not None and b_wt2 is not None and b_alt1 is not None and b_alt2 is not None
    assert abs(b_alt1.sequence_score - 0.222911) < 1e-5
    assert abs(b_alt2.sequence_score - 0.325485) < 1e-5
    assert abs(b_wt1.sequence_score - b_alt1.sequence_score) < 1e-12
    assert abs(b_wt2.sequence_score - b_alt2.sequence_score) < 1e-12

    # Full paired BRCA2 transcript comparison (#264): identical windows stay unchanged with 0.0 delta.
    cmp_b2 = compare_start_sites(
        TranscriptInput(
            s_b2_wt,
            transcript_id=brca2["transcript_id"],
            cds_start=brca2["cds_start"],
            cds_end=brca2["cds_end"],
            five_prime_complete=True,
            three_prime_complete=True,
        ),
        TranscriptInput(
            s_b2_alt,
            transcript_id=brca2["transcript_id"] + ":skip_ex2",
            five_prime_complete=True,
            three_prime_complete=True,
        ),
        CoordinateMap.from_edits(len(s_b2_wt), [(e1, e1 + e2, 0)]),
        extra_scorers=(scorer,),
    )
    for ref_off in (c323_wt, c370_wt):
        pair = cmp_b2.pair_for_ref(ref_off)
        assert pair is not None and pair.route_changed is True
        td = next(d for d in pair.score_deltas if d.model == "titer_context")
        assert td.delta == 0.0 and td.direction == "unchanged" and td.ref_value == td.alt_value

    # Live TITER scorer passes all 18 curated checks including model-conflict visibility on MLH1 and BRCA2.
    checks = evaluate_curated_controls(controls, titer_scorer=scorer)
    assert len(checks) == 18 and all(c.passed for c in checks)


def test_titer_reporting_only_preserves_baseline_and_opt_in_abstains(tmp_path):
    """Regression for #270: TITER defaults to experimental reporting-only evidence."""
    from orfdata.cli import run
    from orfdata.translation_initiation import SiteScore, experimental_model_conflicts

    controls = json.loads(CONTROLS_PATH.read_text())["transcripts"]

    # MLH1 c.1A>G: Noderer favors c.103 (92) over c.89 (51); TITER favors c.89 (0.596) over c.103 (0.271).
    # GFP reporter (Parsons et al. Fig. 3A) favored c.103.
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
    cm_mlh1 = CoordinateMap.identity(len(s_wt))
    baseline = compare_start_sites(ref_mlh1, alt_mlh1, cm_mlh1)
    assert baseline.leading_initiation.status == "provisional_sequence_lead"
    assert baseline.leading_initiation.primary_offset == st + 102

    def make_mlh1_titer_scorer(*, affects_selection: bool):
        def _scorer(_seq: str, off: int, codon: str, _table: int) -> SiteScore | None:
            if codon != "ATG":
                return None
            if off == st + 88:
                return SiteScore(
                    "titer_context",
                    0.595583,
                    "titer_context_score",
                    provenance="issue257",
                    affects_selection=affects_selection,
                )
            if off == st + 102:
                return SiteScore(
                    "titer_context",
                    0.271155,
                    "titer_context_score",
                    provenance="issue257",
                    affects_selection=affects_selection,
                )
            return None

        return _scorer

    # Reporting-only mode (affects_selection=False): preserves c.103 baseline while surfacing disagreement.
    cmp_report = compare_start_sites(
        ref_mlh1, alt_mlh1, cm_mlh1, extra_scorers=(make_mlh1_titer_scorer(affects_selection=False),)
    )
    assert cmp_report.leading_initiation.status == "provisional_sequence_lead"
    assert cmp_report.leading_initiation.primary_offset == st + 102
    assert cmp_report.frame_preserving.best_offset == st + 102
    assert any(
        c.startswith("experimental_model_conflict:")
        for c in cmp_report.leading_initiation.model_conflicts
    )
    assert "experimental_model_disagreement_recorded" in cmp_report.leading_initiation.reasons
    c89 = cmp_report.alternate.candidate_at(st + 88)
    c103 = cmp_report.alternate.candidate_at(st + 102)
    assert c89 is not None and c103 is not None
    assert experimental_model_conflicts(c89, c103)
    t89 = c89.score_by_model("titer_context")
    assert t89 is not None and t89.affects_selection is False
    assert t89.to_dict()["affects_selection"] is False

    # Opt-in selection mode (affects_selection=True): turns disagreement into unresolved_alternatives.
    cmp_select = compare_start_sites(
        ref_mlh1, alt_mlh1, cm_mlh1, extra_scorers=(make_mlh1_titer_scorer(affects_selection=True),)
    )
    assert cmp_select.leading_initiation.status == "unresolved_alternatives"
    assert cmp_select.leading_initiation.primary_offset is None
    assert any(c.startswith("model_conflict:") for c in cmp_select.leading_initiation.model_conflicts)
    assert "comparable_models_disagree_on_ordering" in cmp_select.leading_initiation.reasons

    # Real TiterSiteScorer defaults to affects_selection=False and supports opt-in affects_selection=True.
    w0 = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=71, layer_idx=1)
    ensemble = TiterEnsemble.load(weight_paths=(w0,), verify_checksums=False)
    default_scorer = titer_site_scorer(ensemble)
    strict_scorer = titer_site_scorer(ensemble, affects_selection=True)
    assert default_scorer.affects_selection is False
    assert strict_scorer.affects_selection is True
    sample_seq = controls["COLO829_SV3"]["sequence"]
    off = controls["COLO829_SV3"]["start1_offset"]
    assert default_scorer(sample_seq, off, "ATG", 1).affects_selection is False
    assert strict_scorer(sample_seq, off, "ATG", 1).affects_selection is True

    # CLI rejects --titer-affects-selection in single-site mode or without a TITER source.
    with pytest.raises(SystemExit) as exc:
        run(["initiation", "AACAUCAUGUG", "6", "--titer-affects-selection"])
    assert exc.value.code == 2
    with pytest.raises(SystemExit) as exc:
        run(["initiation", "AACAUCAUGUG", "--titer-affects-selection"])
    assert exc.value.code == 2


def test_titer_upstream_505e01a_gao_validation():
    """Optional replay of expanded Gao test set (767 pos, 9,914 neg -> AUROC 0.8918, AP 0.6186)."""
    if not has_real_titer_weights():
        pytest.skip("Upstream TITER 505e01a weights not present in active test environment")
    weights_dir = local_real_titer_dir()
    try:
        resolve_titer_asset(TITER_GAO_TEST_ASSET, weights_dir=weights_dir, download=False)
        resolve_titer_asset(TITER_PRIOR_ASSET, weights_dir=weights_dir, download=False)
    except FileNotFoundError:
        pytest.skip("Upstream Gao data.zip or prior file not present locally")
    res = evaluate_titer_gao_validation(weights_dir=weights_dir, download=False, verify_checksums=True)
    assert res["positives"] == 767
    assert res["negatives"] == 9914
    assert abs(res["combined_score_auroc"] - 0.8918) < 5e-4
    assert abs(res["combined_score_ap"] - 0.6186) < 5e-4
    assert abs(res["sequence_score_auroc"] - 0.8474) < 5e-4
    assert abs(res["sequence_score_ap"] - 0.5220) < 5e-4


@pytest.mark.parametrize("offset", [[], ["104"]])
def test_cli_local_titer_sources_and_download_permission(tmp_path, monkeypatch, capsys, offset):
    import hashlib
    from dataclasses import replace

    from orfdata.translation_initiation import titer

    path = write_synthetic_titer_hdf5(tmp_path / "bestmodel_0.hdf5", seed=11)
    asset = replace(TITER_WEIGHT_ASSETS[0], sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                    size=path.stat().st_size)
    monkeypatch.setattr(titer, "TITER_WEIGHT_ASSETS", (asset,))
    monkeypatch.setenv(TITER_WEIGHTS_ENV_VAR, str(tmp_path))
    downloads = []
    monkeypatch.setattr(titer.SourceStore, "lookup", lambda *a, **kw: None)

    def acquire(self, url, *args, **kwargs):
        downloads.append(url)
        return path

    monkeypatch.setattr(titer.SourceStore, "acquire", acquire)
    argv = ["ACGT" * 26 + "ATG" + "CGTA" * 26, *offset, "--json"]

    def result(*options):
        cli_initiation([*argv, *options])
        return json.loads(capsys.readouterr().out)

    baseline = result()
    local = result("--titer")
    assert local != baseline
    assert local == result("--titer-weights-dir", str(tmp_path))
    monkeypatch.delenv(TITER_WEIGHTS_ENV_VAR)
    with pytest.raises(SystemExit) as error:
        result("--titer")
    assert error.value.code != 0
    assert "--titer-download" in capsys.readouterr().err
    assert not downloads
    assert result("--titer-download") == local
    assert downloads == [asset.url]
    monkeypatch.setattr(titer.SourceStore, "lookup", lambda *a, **kw: path)
    assert result("--titer") == local
    assert downloads == [asset.url]
    clear_titer_cache()
