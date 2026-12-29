"""Select one Ensembl 115 transcript per held-out human gene, without using model scores."""

import json
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

from pyensembl import EnsemblRelease

from orfdata import load_catalog
from orfdata.models import assign_grouped_split, build_orfdata_cases_from_catalog


def sample():
    catalog = load_catalog()
    cases = build_orfdata_cases_from_catalog(EnsemblRelease(115), catalog)
    counts = Counter()
    genes = set()
    for case in sorted(cases, key=lambda c: sha256(c.transcript_id.encode()).digest()):
        if assign_grouped_split(case.gene_id) != "held_out" or case.gene_id in genes:
            continue
        if case.cds_start is None or case.sequence[case.cds_start : case.cds_start + 3] != "ATG":
            continue
        if set(case.sequence) - set("ACGT"):
            continue
        upstream = sorted(i for i in case.known_orf_starts if i < case.cds_start)
        aug = [i for i in upstream if case.sequence[i : i + 3] == "ATG"]
        group = "upstream_aug" if aug else "other"
        if counts[group] >= 24:
            continue
        genes.add(case.gene_id)
        counts[group] += 1
        yield dict(
            panel=group,
            gene=case.gene_id,
            transcript=case.transcript_id,
            sequence=case.sequence,
            cds=case.cds_start,
            upstream=upstream,
        )
    print(len(cases), "bound transcripts", counts, file=sys.stderr)


if __name__ == "__main__":
    records = list(sample())
    control_path = (
        Path(__file__).resolve().parents[2] / "tests/data/initiation/curated_controls.json"
    )

    for gene in ("MLH1", "IFNGR2"):
        control = json.loads(control_path.read_text())["transcripts"][gene]
        seq = control["sequence"]
        start = control["cds_start"]
        assert seq[start : start + 3] == "ATG"
        records.append(
            dict(
                panel="reporter",
                gene=gene,
                transcript=control["transcript_id"],
                sequence=seq[:start] + "G" + seq[start + 1 :],
                cds=start,
                upstream=[],
            )
        )
    print(json.dumps(records))
