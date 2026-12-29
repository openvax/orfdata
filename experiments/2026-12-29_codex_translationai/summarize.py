"""Summarize the two endpoints, separating the published chromosome split."""

import csv
from collections import Counter
from pathlib import Path

from orfdata import load_catalog

TEST_CHROMOSOMES = {"1", "3", "5", "7", "9"}


def summarize(path):
    contigs = {r.transcript_id: r.contig for r in load_catalog().records}
    with path.open() as stream:
        rows = list(csv.DictReader(stream))
    assert len({r["gene"] for r in rows}) == 48
    assert len({r["transcript"] for r in rows}) == 48
    assert set(Counter(r["model"] for r in rows).values()) == {48}
    assert len({(r["transcript"], r["model"]) for r in rows}) == len(rows) == 240
    test = [r for r in rows if contigs[r["transcript"]] in TEST_CHROMOSOMES]
    for label, data in (("All", rows), ("Test chromosomes", test)):
        for name in dict.fromkeys(r["model"] for r in rows):
            group = [r for r in data if r["model"] == name]
            leaders = [r for r in group if r["panel"] == "upstream_aug"]
            print(
                label,
                name,
                "CDS",
                sum(r["correct_cds"] == "True" for r in group),
                "/",
                len(group),
                "upstream",
                sum(r["known_upstream"] == "True" for r in leaders),
                "/",
                len(leaders),
                "leaders scored",
                sum(bool(r["top_leader"]) for r in leaders),
            )


if __name__ == "__main__":
    summarize(Path("results.csv"))
