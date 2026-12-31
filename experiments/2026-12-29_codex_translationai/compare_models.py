"""Rank identical candidate sets on a fixed subset of ORFdata's human benchmark."""

import csv
import json
from hashlib import sha256
from pathlib import Path
from time import perf_counter

from verify import verify

from orfdata.models import get_tis_scorer, score_kozak, score_noderer, simulate_scanning_flux


def measure(seq, offsets, titer, translationai, extra_offsets):
    start = perf_counter()
    positions = sorted(set(offsets) | set(extra_offsets))
    predictions = translationai.score_batch(seq, positions, 1)
    times = {"translationai": perf_counter() - start}
    scores = {"translationai": dict(zip(positions, (s.value for s in predictions), strict=True))}
    for name, model in [
        ("noderer", lambda: {i: score_noderer(seq, i).value for i in offsets}),
        ("kozak", lambda: {i: score_kozak(seq, i).key_positions_matching for i in offsets}),
        (
            "flux",
            lambda: {x.start_offset: x.initiation_flux for x in simulate_scanning_flux(seq).sites},
        ),
        (
            "titer",
            lambda: dict(
                zip(offsets, (s.value for s in titer.score_batch(seq, offsets, 1)), strict=True)
            ),
        ),
    ]:
        start = perf_counter()
        scores[name] = model()
        times[name] = perf_counter() - start
    return scores, times


def best(scores, candidates):
    available = [i for i in candidates if scores.get(i) is not None]
    return max(available, key=scores.get) if available else None


def compare():
    titer = get_tis_scorer("titer")
    translationai = get_tis_scorer("translationai", weights_dir=".")
    verify(translationai)
    for row in json.loads(Path("cases.json").read_text()):
        seq = row.pop("sequence")
        row["length"] = len(seq)
        row["sha256"] = sha256(seq.encode()).hexdigest()
        aug = [i for i in range(len(seq) - 2) if seq[i : i + 3] == "ATG"]
        start = row["cds"]
        offsets = [0, 88, 102] if row["gene"] == "MLH1" else [0, 9]
        extra = [start + i for i in offsets] if row["panel"] == "reporter" else []
        scores, times = measure(seq, aug, titer, translationai, extra)
        for name, scores_by_offset in scores.items():
            if row["panel"] == "reporter":
                print(
                    row["gene"],
                    name,
                    [
                        (i + 1, seq[start + i : start + i + 3], scores_by_offset.get(start + i))
                        for i in offsets
                    ],
                    flush=True,
                )
                continue
            lead = best(scores_by_offset, aug)
            leader = best(scores_by_offset, [i for i in aug if i < start])
            yield dict(
                row,
                model=name,
                aug_count=len(aug),
                top=lead,
                correct_cds=lead == start,
                top_leader=leader,
                known_upstream=leader in row["upstream"],
                elapsed_seconds=round(times[name], 5),
            )


if __name__ == "__main__":
    with open("results.csv", "w", newline="") as out:
        for i, row in enumerate(compare()):
            if not i:
                writer = csv.DictWriter(out, fieldnames=list(row), lineterminator="\n")
                writer.writeheader()
            writer.writerow(row)
            out.flush()
