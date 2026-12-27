"""The 332 fixed sequence covariates used for the simple TE regression."""

from collections import Counter
from itertools import product

import numpy as np
import pandas as pd

from ...sequence import genetic_code
from ..features import spliced_transcript, translation_features
from ..prediction import ribonn_exclusion

DNA = "ACGT"
WORDS = {k: ["".join(w) for w in product(DNA, repeat=k)] for k in (1, 2, 3)}
AMINO_ACIDS = "ACDEFGHIKLMNPQRSTVWY"
LENGTH_KNOTS = (
    (15, 30, 60, 120, 240, 500),
    (150, 300, 600, 1200, 2400, 4800),
    (30, 100, 250, 500, 1000, 2000, 4000),
)
N_FEATURES = 332


def frequencies(s, k, step=1):
    """Return k-mer frequencies in ACGT order, including zeros for absent words."""
    positions = range(0, len(s) - k + 1, step)
    counts = Counter(s[i : i + k] for i in positions)
    return [counts[word] / max(1, len(positions)) for word in WORDS[k]]


def gc_fraction(s):
    return (s.count("C") + s.count("G")) / max(1, len(s))


def protein_features(p):
    """Summarize hydrophobicity, its local peak and signed charge per residue."""
    hydrophobic = [int(c in "AILMFWVY") for c in p]
    return [
        sum(hydrophobic) / len(p),
        max(sum(hydrophobic[i : i + 14]) for i in range(max(1, len(p) - 13))),
        (p.count("R") + p.count("K") - p.count("E") - p.count("D")) / len(p),
    ]


def upstream_features(s, start):
    """Classify upstream AUGs by context, frame and first in-frame leader stop."""
    starts = []
    for i in range(start - 2):
        if not s.startswith("ATG", i):
            continue
        strong = i >= 3 and s[i - 3] in "AG" and s[i + 3] == "G"
        end = next(
            (j for j in range(i + 3, start - 2, 3) if s[j : j + 3] in ("TGA", "TAA", "TAG")), start
        )
        starts.append((i, strong, end))
    spans = [end - i for i, _, end in starts]
    return [
        np.log1p(len(starts)),
        int(bool(starts)),
        np.log1p(start - starts[-1][0]) if starts else 0,
        sum(strong for _, strong, _ in starts),
        sum(j == start and (start - i) % 3 != 0 for i, _, j in starts),
        sum(j == start and (start - i) % 3 == 0 for i, _, j in starts),
        sum(j == start and strong for _, strong, j in starts),
        sum(start > j >= start - 35 for _, _, j in starts),
        sum(j < start and j - i >= 90 for i, _, j in starts),
        np.log1p(max(spans, default=0)),
        np.log1p(sum(spans)),
        np.log1p(len(starts) * 100 / start),
    ]


def transcript_features(sequence: str, start: int, end: int, species: str) -> np.ndarray:
    """Encode a normalized spliced sequence with zero-based, half-open CDS bounds."""
    reason = ribonn_exclusion(sequence, start, end, species)
    if reason:
        raise ValueError(reason)
    s = sequence
    u, c, v = regions = (s[:start], s[start:end], s[end:])
    f = translation_features(spliced_transcript(u, c, v))
    assert f.n_uaug is not None and f.n_uorf is not None
    lengths = [np.log1p(len(q)) for q in regions]
    values = [
        *lengths,
        np.log1p(f.n_uaug),
        np.log1p(f.n_uorf),
        int(f.kozak_matches is None),
        f.kozak_matches or 0,
    ]
    for q in regions:
        values.extend(frequencies(q, 1))
    values.extend(frequencies(c, 3, step=3))

    values.extend([np.log1p(len(s)), *(len(q) / len(s) for q in regions), gc_fraction(s)])
    for q, knots in zip(regions, LENGTH_KNOTS, strict=True):
        values.extend(np.log1p(max(0, len(q) - k)) for k in knots)
    values.extend(x * x for x in lengths)
    values.extend(lengths[i] * lengths[j] for i, j in ((0, 1), (1, 2), (0, 2)))
    values.extend(gc_fraction(q) ** 2 for q in regions)
    values.extend(upstream_features(s, start))
    values.extend(
        int(0 <= start + i < len(s) and s[start + i] == base)
        for base in DNA
        for i in (-4, -3, -2, -1, 3, 4, 5)
    )
    values.extend(int(c[-3:] == stop) for stop in ("TAA", "TGA", "TAG"))
    for region in (u[:30], u[-30:], c[:60], c[-60:], v[:60], v[-60:], c[2::3], c[2:90:3]):
        values.extend(frequencies(region, 1))
    code = genetic_code(1).codons
    protein = "".join(code[c[i : i + 3]] for i in range(0, len(c) - 3, 3))
    for fragment in (protein, protein[:30], protein[-30:]):
        values.extend(protein_features(fragment))
    values.extend(protein[:30].count(k) / min(30, len(protein)) for k in AMINO_ACIDS)
    values.extend(frequencies(u, 3))
    for q in regions:
        values.extend(frequencies(q, 2))
    return np.asarray(values, dtype=float)


def feature_matrix(frame: pd.DataFrame, species: str) -> np.ndarray:
    """Encode a batch without dropping or reordering any transcript."""
    fields = ["transcript_id", "tx_sequence", "utr5_size", "cds_size"]
    if not frame.columns.is_unique or not set(fields).issubset(frame):
        raise ValueError(f"Expected unique columns including {fields}")
    rows = frame[fields]
    if (
        rows.empty
        or rows.isna().any().any()
        or not rows.transcript_id.is_unique
        or not rows.transcript_id.astype(str).str.fullmatch(r"[^\s()]+").all()
    ):
        raise ValueError(
            "Empty transcript table, missing values or invalid or duplicate transcript IDs"
        )
    if any(not pd.api.types.is_integer_dtype(rows[k]) for k in fields[2:]):
        raise ValueError("Region lengths must be integers")
    matrix = np.empty((len(rows), N_FEATURES))
    for i, (key, seq, leader, cds) in enumerate(rows.itertuples(index=False, name=None)):
        if not isinstance(seq, str):
            raise ValueError(f"{key} requires a spliced nucleotide sequence")
        try:
            matrix[i] = transcript_features(
                seq.upper().replace("U", "T"), int(leader), int(leader) + int(cds), species
            )
        except ValueError as exc:
            raise ValueError(f"{key}: {exc}") from exc
    return matrix
