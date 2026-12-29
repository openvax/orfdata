"""Validate the first five published examples against the installed scorer."""

from pathlib import Path

from orfdata.models import TranslationAISiteScorer


def verify(scorer):
    fasta = Path("query_seq.fa").read_text().splitlines()
    expected = Path("query_seq_predTIS_0.1.txt").read_text().splitlines()
    for i in range(5):
        header, seq = fasta[2 * i : 2 * i + 2]
        name, top, *_ = expected[i].split("\t")
        assert name == header
        offset, value = top.split(",")
        scores = scorer.score_batch(seq, range(len(seq) - 2), 1)
        best = max(range(len(scores)), key=lambda pos: scores[pos].value)
        assert best == int(offset)
        assert abs(scores[best].value - float(value)) < 1e-6
        print(name, best, scores[best].value, flush=True)


if __name__ == "__main__":
    verify(TranslationAISiteScorer("."))
