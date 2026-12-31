"""Independent checks against Noderer et al. (2014), Supplementary Table S2."""

import hashlib
from itertools import product

import pytest

from orfdata import (
    InitiationContext,
    InitiationEfficiency,
    annotate_initiation_context,
)
from orfdata.cli import run
from orfdata.initiation_context import predict_initiation_efficiency


def test_all_published_predictions_in_lexicographic_order():
    # Digest of the three integer columns in the original table sorted by sequence.
    digest = hashlib.sha256()
    for bases in product("ACGU", repeat=8):
        s = "".join(bases)
        score = predict_initiation_efficiency(s[:6] + "AUG" + s[6:], 6)
        assert score.lower_bound <= score.efficiency <= score.upper_bound
        digest.update(bytes((score.efficiency, score.lower_bound, score.upper_bound)))
    assert digest.hexdigest() == "416073668ea4af6b9c6ecc54aa9af8977581b3e6501897319c98bb8cafbfb194"


@pytest.mark.parametrize(("sequence", "expected"), [
    ("AACAUCAUGUG", (101, 93, 110)),  # COLO829 SV3, 37 aa
    ("UGCCUCAUGUC", (82, 76, 88)),   # same RNA, 162 aa
    ("UUCAUCAUGCA", (150, 139, 161)),
    ("GCCACCAUGGG", (83, 77, 90)),
])
def test_transcript_coordinates_and_published_units(sequence, expected):
    prediction = InitiationEfficiency(*expected, model="noderer2014")
    assert predict_initiation_efficiency(sequence, 6) == prediction
    dna = "NNN" + sequence.lower().replace("u", "t") + "NN"
    assert predict_initiation_efficiency(dna, 9) == prediction
    assert annotate_initiation_context(dna, 9).initiation_efficiency == prediction


def test_unscorable_is_distinct_from_invalid_offset():
    for sequence, start in [
        ("ACAUCAUGUG", 5), ("AACAUCAUGU", 6), ("AACAUCCUGUG", 6),
        ("NACAUCAUGUG", 6), ("AACAUCAUGUR", 6), ("AACAUCAUNUG", 6),
    ]:
        assert predict_initiation_efficiency(sequence, start) is None
        assert annotate_initiation_context(sequence, start).initiation_efficiency is None
    assert InitiationContext("", "", "", unavailable_reason="absent").initiation_efficiency is None
    for invalid in [True, -1, 1.2, 9]:
        with pytest.raises(ValueError, match="complete codon"):
            predict_initiation_efficiency("AACAUCAUGUG", invalid)


def test_initiation_command(capsys):
    run(["initiation", "AACAUCAUGUG", "6"])
    assert "101 relative reporter units (95% CI 93–110)" in capsys.readouterr().out
    run(["initiation", "ATG", "0"])
    assert "Unscored" in capsys.readouterr().out
    with pytest.raises(SystemExit) as exc:
        run(["initiation", "ATG", "1"])
    assert exc.value.code == 2
