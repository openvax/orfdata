"""OpenProt alternative ORFs as an ORF catalogue, from its pinned TSV, BED and FASTA downloads.

Each TSV row assigns one OpenProt protein to one transcript; the BED file has
one row per TSV row, in the same order. Coding blocks come from the BED row,
whose 0-based half-open blocks include the stop codon. The TSV's genomic
start and stop are one lower than the BED's 1-based ones at both ends,
although its README calls them 1-based (issue #55). Every row must agree
with that, with its transcript span and with its protein's length, or the
import fails rather than guessing.

Rows on transcripts of the pinned annotation (Ensembl) become records; the
rest, such as RefSeq assignments, are listed in ``metadata["unresolved"]``
with the reason, since no annotation is pinned for them. One protein at one
spliced coding path is one record, named by its OpenProt accession; when an
accession has several paths, such as copies on chrY, each record's ID adds
``@`` and its first transcript. The MS score and translation-event (TE) score
become aggregate :class:`EvidenceSummary` counts for the protein sequence:
they are not peptides or named studies, and their counting rules are
OpenProt's.
"""

import csv
import gzip
import hashlib
import io
import json
import zipfile
from collections import Counter, defaultdict

from ..catalog import ORFCatalog, ORFEvidence, ORFRecord
from ..evidence_summary import EvidenceSummary
from ..fasta import iter_fasta_records
from ..model import ORFModel
from ..reference import ScopedTarget
from ..sequence import genetic_code

MS_DEFINITION = "Sum of study-specific unique-peptide counts; not global peptide uniqueness."
TE_DEFINITION = "Count of studies reporting one or more significant translation detections."
STRANDS = {"1": "+", "-1": "-"}


def openprot_species_coverage():
    """Return the verified OpenProt 2.2 species, assembly, and catalogue coverage manifest.

    Returns
    -------
    dict
        Release provenance and per-species availability across the initial
        ORFdata target organisms, explicitly distinguishing build-only
        imported species from species absent from OpenProt 2.2 (such as dog
        and cat).
    """
    return {
        "source": "OpenProt",
        "release": "2.2",
        "api_version": "2.0",
        "redistributable": False,
        "access_terms": (
            "OpenProt states no licence for its downloads; orfdata never redistributes "
            "OpenProt files and builds catalogues locally from pinned OpenProt URLs."
        ),
        "citation": "Leblanc S, et al. Nucleic Acids Res. 2024;52(D1):D522-D528. doi:10.1093/nar/gkad1050",
        "species": {
            "homo_sapiens": {
                "taxon_id": 9606,
                "status": "available_build_only",
                "catalog_id": "openprot-human",
                "catalog_version": "2.2-1",
                "optional": True,
                "genome_build": "GRCh38",
                "annotation": "ensembl 106",
                "strain": None,
                "source_rows": 557913,
                "resolved_rows": 237670,
                "unresolved_rows": 320243,
                "records": 113055,
                "mitochondrial_translation_tables": {"ENST00000361381.2": 2},
                "notes": "AltProts and novel isoforms with >=2 unique MS peptides; RefSeq rows kept unresolved.",
            },
            "mus_musculus": {
                "taxon_id": 10090,
                "status": "available_build_only",
                "catalog_id": "openprot-mouse",
                "catalog_version": "2.2-1",
                "optional": False,
                "genome_build": "GRCm39",
                "annotation": "ensembl 106",
                "strain": None,
                "source_rows": 8645,
                "resolved_rows": 4074,
                "unresolved_rows": 4571,
                "records": 2976,
                "mitochondrial_translation_tables": {},
                "notes": "AltProts and novel isoforms with >=2 unique MS peptides; RefSeq rows kept unresolved.",
            },
            "saccharomyces_cerevisiae": {
                "taxon_id": 4932,
                "strain_taxon_id": 559292,
                "status": "available_build_only",
                "catalog_id": "openprot-yeast",
                "catalog_version": "2.2-1",
                "optional": False,
                "genome_build": "R64-1-1",
                "annotation": "ensembl 106",
                "strain": "S288c",
                "source_rows": 6,
                "resolved_rows": 3,
                "unresolved_rows": 3,
                "records": 3,
                "mitochondrial_translation_tables": {},
                "notes": "S288c AltProts and novel isoforms with >=2 unique MS peptides; RefSeq rows kept unresolved.",
            },
            "canis_lupus_familiaris": {
                "taxon_id": 9615,
                "status": "unavailable_in_source",
                "catalog_id": None,
                "notes": "Absent from OpenProt 2.2; never infer canine ncORFs from mammalian orthologs.",
            },
            "felis_catus": {
                "taxon_id": 9685,
                "status": "unavailable_in_source",
                "catalog_id": None,
                "notes": "Absent from OpenProt 2.2; never infer feline ncORFs from mammalian orthologs.",
            },
        },
    }


def _matches_annotation(transcript, processing):
    prefix = processing.get("transcript_prefix")
    suffix = processing.get("transcript_suffix")
    if not prefix and not suffix:
        raise ValueError("OpenProt manifest requires transcript_prefix and/or transcript_suffix")
    if prefix and not transcript.startswith(prefix):
        return False
    if suffix and not transcript.endswith(suffix):
        return False
    return True


def _member(path, name):
    with zipfile.ZipFile(path) as archive:
        if name not in archive.namelist():
            raise ValueError(f"{path} lacks {name}")
        return archive.read(name).decode("utf-8")


def _fasta(text):
    """Sequences by every accession a header names: its own and its PA= aliases."""
    proteins = {}
    for record in iter_fasta_records(io.StringIO(text)):
        fields = record.header.split()
        names = [fields[0].split("|")[0]] + [
            alias for field in fields if field.startswith("PA=") for alias in field[3:].split(",")
        ]
        for name in names:
            if proteins.setdefault(name, record.sequence) != record.sequence:
                raise ValueError(f"OpenProt FASTA gives {name} two sequences")
    return proteins


def _blocks(row):
    """1-based inclusive coding blocks from a BED12 row."""
    start = int(row[1])
    sizes = [int(x) for x in row[10].strip(",").split(",")]
    offsets = [int(x) for x in row[11].strip(",").split(",")]
    if len(sizes) != int(row[9]) or len(offsets) != len(sizes) or start + offsets[-1] + sizes[-1] != int(row[2]):
        raise ValueError(f"Malformed BED blocks for {row[3]}")
    return tuple((start + o + 1, start + o + s) for o, s in zip(offsets, sizes))


def _summary(reference, accession, protein, method, metric, value, definition, url, sha256):
    return EvidenceSummary("OpenProt", reference.annotation_version,
                           ScopedTarget(reference, "protein", accession, "openprot"),
                           hashlib.sha256(protein.encode("ascii")).hexdigest(), method, metric, int(value),
                           definition, "protein_sequence", url, sha256)


def import_orfs(inputs, output, manifest):
    """Write the catalogue ``manifest`` describes from its OpenProt TSV, BED and FASTA archives."""
    processing = manifest.processing
    translation_tables = processing.get("translation_tables", {})
    for code in translation_tables.values():
        genetic_code(code)  # Unsupported source declarations must never fall back.
    members = processing["members"]
    rows = list(csv.DictReader(io.StringIO(_member(inputs["tsv"], members["tsv"])), delimiter="\t"))
    bed = [line.split("\t") for line in _member(inputs["bed"], members["bed"]).splitlines() if line.strip()]
    proteins = _fasta(_member(inputs["fasta"], members["fasta"]))
    record_reference = next(r for r in manifest.references if r.annotation_name == processing["annotation_name"])
    summary_reference = next(r for r in manifest.references if r.annotation_name == "OpenProt")
    tsv = next(s for s in manifest.sources if s.asset_id == "tsv")
    if len(bed) != len(rows):
        raise ValueError("OpenProt TSV and BED row counts disagree")
    unknown = set(translation_tables) - {row["transcript accession"] for row in rows}
    if unknown:
        raise ValueError("OpenProt translation tables name absent source transcripts: %s" % sorted(unknown))

    bed_chr_prefix = processing.get("bed_chr_prefix", "chr")
    paths, unresolved, scores = defaultdict(dict), [], {}
    for line, (row, region) in enumerate(zip(rows, bed), start=2):
        accession, transcript = row["protein accession"], row["transcript accession"]
        in_annotation = _matches_annotation(transcript, processing)
        if in_annotation and row["chr"] in ("MT", "M") and transcript not in translation_tables:
            raise ValueError(f"OpenProt TSV line {line} ({accession}) is mitochondrial; the importer handles "
                             "it only with an explicit source-transcript translation table")
        length = int(row["protein length (a.a.)"])
        blocks = _blocks(region)
        protein = proteins.get(accession)
        if (region[3] != accession or region[0] != bed_chr_prefix + row["chr"] or region[5] != STRANDS.get(row["strand"])
                or (blocks[0][0], blocks[-1][1]) != (int(row["start genomic coordinates"]) + 1,
                                                     int(row["stop genomic coordinates"]) + 1)
                or sum(b - a + 1 for a, b in blocks) != 3 * (length + 1)
                or int(row["stop transcript coordinates"]) - int(row["start transcript coordinates"]) != 3 * (length + 1)
                or protein is None or len(protein) != length):
            raise ValueError(f"OpenProt TSV line {line} ({accession} on {transcript}) disagrees with its "
                             "BED row, protein or the verified coordinate convention")
        score = (row["MS score"], row["TE Translation Event score"])
        if scores.setdefault(accession, score) != score:
            raise ValueError(f"OpenProt reports two sets of scores for {accession}")
        if not in_annotation:
            unresolved.append(dict(protein=accession, transcript=transcript, reason=processing["unresolved_reason"]))
            continue
        key = (row["chr"], region[5], blocks, translation_tables.get(transcript, 1))
        found = paths[accession].setdefault(key, dict(protein=protein, genes={}, types=set()))
        found["genes"][transcript] = row["gene symbol"].split(".")[0]  # Overlapping genes can share a path.
        found["types"].add(row["protein type"])

    records = []
    for accession, found in sorted(paths.items()):
        ms, te = scores[accession]
        ordered = sorted(found.items(), key=lambda item: (min(item[1]["genes"]), item[0]))
        transcript_counts = Counter(min(path["genes"]) for _, path in ordered)
        span_counts = Counter(
            (min(path["genes"]), blocks[0][0], blocks[-1][1])
            for (_, _, blocks, _), path in ordered
        )
        for (contig, strand, blocks, table), path in ordered:
            transcript = min(path["genes"])
            if len(path["types"]) != 1:
                raise ValueError(f"OpenProt gives {accession} several protein types")
            protein = path["protein"]
            if len(found) == 1:
                orf_id = accession
            elif transcript_counts[transcript] == 1:
                orf_id = f"{accession}@{transcript}"
            elif span_counts[(transcript, blocks[0][0], blocks[-1][1])] == 1:
                orf_id = f"{accession}@{transcript}:{blocks[0][0]}-{blocks[-1][1]}"
            else:
                coords = ",".join(f"{a}-{b}" for a, b in blocks)
                orf_id = f"{accession}@{transcript}:{coords}"
            model = ORFModel(orf_id, transcript,
                             path["genes"][transcript], "", contig, strand, blocks, protein, path["types"].pop(),
                             record_reference.genome_build, record_reference.taxon_id, record_reference.species,
                             source="openprot", reference_context=record_reference, translation_table=table)
            summaries = tuple(_summary(summary_reference, accession, protein, *values, tsv.url, tsv.sha256) for values in (
                ("ms", "MS score", ms, MS_DEFINITION), ("ribosome", "TE Translation Event score", te, TE_DEFINITION)))
            records.append(ORFRecord.from_model(model, ORFEvidence(summaries=summaries)))

    expected = dict(source_rows=len(rows), resolved_rows=len(rows) - len(unresolved), unresolved_rows=len(unresolved),
                    accessions=len(scores), resolved_accessions=len(paths))
    for key, value in expected.items():
        if manifest.coverage.get(key) != value:
            raise ValueError(f"OpenProt {key} is {value}, but the manifest declares {manifest.coverage.get(key)}")
    metadata = dict(
        genome_build=record_reference.genome_build, taxon_id=record_reference.taxon_id,
        species=record_reference.species, coordinates="1-based-inclusive",
        dataset_version=f"openprot-{summary_reference.annotation_version}",
        sources=[dict(id="openprot", release=summary_reference.annotation_version, url=tsv.url,
                      scope=processing["scope"])],
        unresolved=unresolved, unresolved_reasons=dict(Counter(u["reason"] for u in unresolved)),
        catalog_manifest=manifest.to_dict())
    catalog = ORFCatalog(records, metadata)
    raw = json.dumps(catalog.to_dict(), sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    with open(output, "wb") as handle, gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as compressed:
        compressed.write(raw)
