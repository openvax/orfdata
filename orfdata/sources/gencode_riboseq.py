"""GENCODE Phase 2 Ribo-seq translated-ORF reference catalogue (GENCODE v45 / GRCh38).

Imports the authoritative EBI FTP Phase 2 Primary (10,127 ORFs) and
Comprehensive (28,359 ORFs) BED12, spliced nucleotide (``.fna``), and
computational amino-acid (``.faa``) files against pinned GENCODE v45
annotation (GTF) and transcript sequences (FASTA).

Design invariants:

- Primary is a strict subset of Comprehensive; they are source-defined sets
  with explicit membership/overlap and are never additive ORF counts.
- Phase 2 ``.faa`` sequences are computational translations of the spliced
  coding nucleotide sequences for mass-spectrometry database search; FASTA
  membership is not protein-detection evidence (mass-spectrometry peptide
  evidence belongs to TransCODE / issue #15).
- Every ORF's spliced coding blocks, nucleotide sequence, start/stop codon,
  and NCBI table 1 translation are checked against pinned GENCODE v45
  transcripts. Near-cognate and non-canonical starts outside table 1's
  ``(ATG, CTG, TTG)`` are declared explicitly on ``ORFModel.start_codon``
  without modifying source biology; models failing validation stay in
  ``metadata["unresolved"]`` with explicit reasons.
- Raw source labels (such as ``PT`` and ``CDS``) and GENCODE host transcript
  biotypes stay distinct from normalized Mudge et al. Table 2 ORF categories.
"""

import gzip
import hashlib
import json
from collections import Counter, defaultdict
from dataclasses import replace

from ..catalog import ORFCatalog, ORFEvidence, ORFRecord
from ..evidence_summary import EvidenceSummary
from ..fasta import iter_fasta, iter_fasta_records
from ..gtf import open_gtf, parse_attribute_pairs
from ..initiation_context import annotate_initiation_context
from ..model import ORFModel, layout_offset, normalize_contig
from ..reference import ScopedTarget, canonical_species
from ..sequence import genetic_code

PHASE2_CITATION = (
    "TransCODE consortium. Expanded GENCODE Phase 2 Ribo-seq translated-ORF "
    "reference catalogue. Nucleic Acids Res. 2026;54(6):gkag234. "
    "doi:10.1093/nar/gkag234"
)

# Normalize Phase 2's PT shorthand to Mudge et al. Table 2's processed_transcript;
# unknown or extra raw labels (such as CDS) are preserved verbatim.
PHASE2_BIOTYPE_MAP = {"PT": "processed_transcript"}

GENCODE_ORF_GLOSSARY = {
    "uORF": (
        "Upstream ORF located entirely within the 5' UTR of a protein-coding "
        "transcript (Mudge et al. 2022, Table 2)."
    ),
    "uoORF": (
        "Upstream overlapping ORF initiating in the 5' UTR and terminating "
        "within the annotated CDS in an alternative reading frame (Mudge et al. 2022, Table 2)."
    ),
    "intORF": (
        "Internal ORF located entirely within the annotated CDS in an "
        "alternative reading frame (Mudge et al. 2022, Table 2)."
    ),
    "dORF": (
        "Downstream ORF located entirely within the 3' UTR of a protein-coding "
        "transcript (Mudge et al. 2022, Table 2)."
    ),
    "doORF": (
        "Downstream overlapping ORF initiating within the annotated CDS in an "
        "alternative reading frame and terminating in the 3' UTR (Mudge et al. 2022, Table 2)."
    ),
    "lncRNA": (
        "ORF encoded on a transcript annotated as a long noncoding RNA "
        "(Mudge et al. 2022, Table 2)."
    ),
    "processed_transcript": (
        "ORF encoded on a processed transcript without an annotated canonical CDS "
        "(Mudge et al. 2022, Table 2; raw Phase 2 label 'PT')."
    ),
    "CDS": (
        "Raw GENCODE Phase 2 label preserved verbatim when a Phase 2 entry "
        "carries the source 'CDS' tag rather than an ncORF positional class."
    ),
}

PRIMARY_DEFINITION = (
    "Member of the GENCODE Phase 2 Primary Ribo-seq ORF set (n=10,127, GENCODE v45 / GRCh38; "
    "strict subset of Comprehensive, never additive). Phase 2 .faa sequences are computational "
    "translations for MS search; catalogue membership is ribosome-profiling catalog presence, "
    "not MS protein-detection evidence."
)

COMPREHENSIVE_DEFINITION = (
    "Member of the GENCODE Phase 2 Comprehensive Ribo-seq ORF set (n=28,359, GENCODE v45 / GRCh38; "
    "superset containing all 10,127 Primary ORFs, never additive). Phase 2 .faa sequences are "
    "computational translations for MS search; catalogue membership is ribosome-profiling "
    "catalog presence, not MS protein-detection evidence."
)

HOST_TAG_PRIORITY = (
    "MANE_Select",
    "Ensembl_canonical",
    "GENCODE_Primary",
    "basic",
)


def gencode_phase2_coverage():
    """Return verified GENCODE Ribo-seq Phase 1 vs Phase 2 release coverage and overlap.

    Returns
    -------
    dict
        Authoritative release counts, non-additive set hierarchy, Phase 1 to
        Phase 2 lineage summary, and evidence-scope boundaries offline.
    """
    return {
        "portal_url": "https://www.gencodegenes.org/pages/riboseq_orfs/",
        "ftp_url": "https://ftp.ebi.ac.uk/pub/databases/gencode/riboseq_orfs/phase2/",
        "citation": PHASE2_CITATION,
        "set_hierarchy": (
            "Phase 2 Primary (10,127) is a strict subset of Phase 2 Comprehensive (28,359). "
            "Never add Primary and Comprehensive counts together, and never add Phase 2 "
            "counts to Phase 1 (7,264) as if disjoint."
        ),
        "protein_evidence_boundary": (
            "Phase 2 .faa sequences are computational translations of spliced coding DNA "
            "with initiator methionine (M) for MS database search; FASTA membership is not "
            "protein-detection evidence. TransCODE MS peptide tiers and peptidein annotations "
            "are tracked separately from positional ORF categories."
        ),
        "releases": {
            "phase1_bundled": {
                "catalog_id": "bundled",
                "source": "gencode_phase1",
                "annotation": "GENCODE v35 / Ensembl 101",
                "genome_build": "GRCh38",
                "records": 7264,
                "portal_peptidein_subset": 121,
                "status": "bundled_default",
            },
            "phase2_primary": {
                "catalog_id": "gencode-riboseq-phase2-primary",
                "catalog_version": "45-1",
                "source": "gencode_phase2_primary",
                "annotation": "GENCODE v45",
                "genome_build": "GRCh38",
                "records": 10127,
                "distinct_protein_sequences": 9352,
                "optional": True,
                "status": "available_build_only",
                "phase1_exact_locus_overlap": 1999,
                "phase1_exact_same_id": 1267,
                "phase1_exact_renamed_id": 732,
                "phase1_reused_id_conflicts": 0,
            },
            "phase2_comprehensive": {
                "catalog_id": "gencode-riboseq-phase2-comprehensive",
                "catalog_version": "45-1",
                "source": "gencode_phase2_comprehensive",
                "annotation": "GENCODE v45",
                "genome_build": "GRCh38",
                "records": 28359,
                "distinct_protein_sequences": 26898,
                "optional": True,
                "status": "available_build_only",
                "phase1_exact_locus_overlap": 7092,
                "phase1_exact_same_id": 3020,
                "phase1_exact_renamed_id": 4072,
                "phase1_modified_same_stop": 14,
                "phase1_overlapping_different_stop": 39,
                "phase1_retired": 119,
                "phase1_reused_id_conflicts": 0,
            },
        },
        "glossary": dict(GENCODE_ORF_GLOSSARY),
    }


def normalize_phase2_biotype(raw_biotype, biotype_map=None):
    """Map a Phase 2 raw ORF label to its normalized Mudge/GENCODE category.

    Parameters
    ----------
    raw_biotype : str
        Raw label from column 4 of the Phase 2 BED12 or FASTA header
        (for example ``"uORF"``, ``"PT"``, or ``"CDS"``).
    biotype_map : mapping of str to str, optional
        Custom normalization map; defaults to :data:`PHASE2_BIOTYPE_MAP`.

    Returns
    -------
    str
        Normalized ORF category, keeping unmapped raw labels verbatim.
    """
    if not raw_biotype or not isinstance(raw_biotype, str):
        raise ValueError("Phase 2 ORF raw biotype must be a non-empty string")
    mapping = PHASE2_BIOTYPE_MAP if biotype_map is None else biotype_map
    return mapping.get(raw_biotype, raw_biotype)


def parse_phase2_name(name):
    """Split a Phase 2 identifier token ``<orf_id>:<gene_name>:<raw_biotype>``.

    Parameters
    ----------
    name : str
        BED12 name field or FASTA primary identifier token.

    Returns
    -------
    tuple of (str, str, str)
        ``(orf_id, source_gene_name, raw_biotype)``.

    Raises
    ------
    ValueError
        If ``name`` does not contain three non-empty colon-separated parts.
    """
    parts = str(name).split(":")
    if len(parts) != 3 or any(not part for part in parts):
        raise ValueError(f"Malformed GENCODE Phase 2 ORF name: {name!r}")
    return parts[0], parts[1], parts[2]


def parse_phase2_bed(path, *, genome_build="GRCh38"):
    """Parse and strictly validate a GENCODE Phase 2 BED12 file.

    Parameters
    ----------
    path : str or os.PathLike
        Path to a Phase 2 BED12 file (``Ribo-seq_ORFs.*.bed``).
    genome_build : str, optional
        Assembly name used to normalize contig spellings. Defaults to ``"GRCh38"``.

    Returns
    -------
    list of dict
        Validated BED entries with 1-based inclusive ascending ``coding_blocks``.

    Raises
    ------
    ValueError
        On malformed BED12 columns, block-count/size/offset mismatches,
        disagreeing thick spans, invalid strand, or duplicate ``orf_id``.
    """
    entries, seen = [], set()
    with open(path, encoding="utf-8") as handle:
        for line_number, raw_line in enumerate(handle, 1):
            line = raw_line.strip()
            if not line or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.split("\t")
            if len(fields) != 12:
                raise ValueError(f"Phase 2 BED line {line_number} must have 12 tab-separated fields")
            chrom, strand = fields[0], fields[5]
            if strand not in ("+", "-"):
                raise ValueError(f"Phase 2 BED line {line_number} has invalid strand {strand!r}")
            try:
                start, end = int(fields[1]), int(fields[2])
                thick_start, thick_end = int(fields[6]), int(fields[7])
                block_count = int(fields[9])
                sizes = [int(x) for x in fields[10].rstrip(",").split(",") if x != ""]
                starts = [int(x) for x in fields[11].rstrip(",").split(",") if x != ""]
            except ValueError as error:
                raise ValueError(f"Phase 2 BED line {line_number} has non-integer coordinates") from error
            if (
                start < 0
                or end <= start
                or (thick_start, thick_end) != (start, end)
                or block_count < 1
                or len(sizes) != block_count
                or len(starts) != block_count
                or any(size <= 0 for size in sizes)
                or any(offset < 0 for offset in starts)
            ):
                raise ValueError(f"Phase 2 BED line {line_number} has invalid span or block definition")
            blocks = tuple((start + offset + 1, start + offset + size) for offset, size in zip(starts, sizes))
            if (
                blocks[0][0] != start + 1
                or blocks[-1][1] != end
                or any(b >= c for (_, b), (c, _) in zip(blocks, blocks[1:]))
            ):
                raise ValueError(f"Phase 2 BED line {line_number} blocks disagree with span or order")
            orf_id, gene_name, raw_biotype = parse_phase2_name(fields[3])
            if orf_id in seen:
                raise ValueError(f"Duplicate Phase 2 ORF ID in BED: {orf_id}")
            seen.add(orf_id)
            entries.append(
                dict(
                    orf_id=orf_id,
                    source_gene_name=gene_name,
                    raw_biotype=raw_biotype,
                    contig=normalize_contig(chrom, genome_build),
                    raw_contig=chrom,
                    strand=strand,
                    coding_blocks=blocks,
                    line_number=line_number,
                )
            )
    return entries


def parse_phase2_fasta(path):
    """Parse a GENCODE Phase 2 ``.fna`` or ``.faa`` FASTA file keyed by ``orf_id``.

    Parameters
    ----------
    path : str or os.PathLike
        Path to a Phase 2 FASTA file.

    Returns
    -------
    dict of str to dict
        Mapping ``orf_id -> {"gene_name", "raw_biotype", "sequence", "header"}``.

    Raises
    ------
    ValueError
        On malformed FASTA header tokens or duplicate ``orf_id`` records.
    """
    records = {}
    with open(path, encoding="utf-8") as handle:
        for record in iter_fasta_records(handle, upper=True):
            token = record.header.split()[0]
            orf_id, gene_name, raw_biotype = parse_phase2_name(token)
            if orf_id in records:
                raise ValueError(f"Duplicate Phase 2 ORF ID in FASTA {path}: {orf_id}")
            records[orf_id] = dict(
                gene_name=gene_name,
                raw_biotype=raw_biotype,
                sequence=record.sequence,
                header=record.header,
            )
    return records


def read_gencode_transcript_metadata(gtf_path, *, genome_build="GRCh38"):
    """Read GENCODE transcript exons, host transcript biotypes, and selection tags in one pass.

    Parameters
    ----------
    gtf_path : str or os.PathLike
        Path to a plain or gzipped GENCODE GTF file.
    genome_build : str, optional
        Assembly name used to normalize contig spellings. Defaults to ``"GRCh38"``.

    Returns
    -------
    dict of str to list of dict
        Mapping ``versioned_transcript_id -> [locus, ...]`` where each locus has
        ``transcript``, ``contig``, ``strand``, ``gene_id``, ``gene_name``,
        ``transcript_biotype``, ``tags``, ``exons`` (5'-to-3' transcript order),
        and ``layout`` (``(exons, offsets, total_length)``).
    """
    groups = {}
    transcript_meta = {}
    with open_gtf(gtf_path) as stream:
        for line_number, raw_line in enumerate(stream, 1):
            if not raw_line.strip() or raw_line.startswith("#"):
                continue
            fields = raw_line.rstrip("\r\n").split("\t")
            if len(fields) != 9:
                raise ValueError(f"GTF row without nine tab-separated fields: {gtf_path}:{line_number}")
            feature = fields[2]
            if feature not in ("transcript", "exon"):
                continue
            seqname, strand = fields[0], fields[6]
            if not seqname:
                raise ValueError(f"GTF row without a sequence name: {gtf_path}:{line_number}")
            try:
                start, end = int(fields[3]), int(fields[4])
            except ValueError:
                raise ValueError(f"GTF row without integer coordinates: {gtf_path}:{line_number}") from None
            if start < 1 or end < start:
                raise ValueError(f"GTF row with invalid coordinates ({start}..{end}): {gtf_path}:{line_number}")
            pairs = parse_attribute_pairs(fields[8])
            attrs = {}
            tags = []
            for key, value in pairs:
                if key == "tag":
                    tags.append(value)
                else:
                    attrs[key] = value
            transcript_id = attrs.get("transcript_id")
            gene_id = attrs.get("gene_id")
            if not transcript_id or not gene_id:
                raise ValueError(f"GTF {feature} lacks transcript_id or gene_id: {gtf_path}:{line_number}")
            version = attrs.get("transcript_version")
            if version and "." not in transcript_id:
                transcript_id = f"{transcript_id}.{version}"
            contig = normalize_contig(seqname, genome_build) if genome_build is not None else seqname
            key = (transcript_id, contig, strand, gene_id)
            biotype = attrs.get("transcript_type") or attrs.get("transcript_biotype") or ""
            gene_name = attrs.get("gene_name", "")
            if feature == "transcript":
                transcript_meta[key] = (biotype, tuple(dict.fromkeys(tags)), gene_name)
                continue
            entry = groups.setdefault(
                key,
                dict(
                    transcript=transcript_id,
                    contig=contig,
                    strand=strand,
                    gene_id=gene_id,
                    gene_name=gene_name,
                    transcript_biotype=biotype,
                    tags=tuple(dict.fromkeys(tags)),
                    exons=set(),
                ),
            )
            entry["exons"].add((start, end))
            if not entry["transcript_biotype"] and biotype:
                entry["transcript_biotype"] = biotype
            if tags:
                entry["tags"] = tuple(dict.fromkeys((*entry["tags"], *tags)))

    loci = defaultdict(list)
    for key, entry in groups.items():
        if key in transcript_meta:
            t_biotype, t_tags, t_gene_name = transcript_meta[key]
            if t_biotype:
                entry["transcript_biotype"] = t_biotype
            if t_tags:
                entry["tags"] = tuple(dict.fromkeys((*t_tags, *entry["tags"])))
            if not entry["gene_name"] and t_gene_name:
                entry["gene_name"] = t_gene_name
        exons = tuple(sorted(entry["exons"], reverse=entry["strand"] == "-"))
        ascending = sorted(exons)
        if any(b >= c for (_, b), (c, _) in zip(ascending, ascending[1:])):
            raise ValueError(f"Overlapping/contradictory GTF exons: {entry['transcript']}")
        offsets, total = [], 0
        for a, b in exons:
            offsets.append(total)
            total += b - a + 1
        entry["exons"] = exons
        entry["layout"] = (exons, offsets, total)
        loci[entry["transcript"]].append(entry)
    return dict(loci)


def select_host_transcript(candidates, source_gene_name):
    """Choose one deterministic representative host transcript from exact carrying candidates.

    Preference order: exact gene-name match to ``source_gene_name``, GENCODE
    representative tag priority (``MANE_Select`` > ``Ensembl_canonical`` >
    ``GENCODE_Primary`` > ``basic``), then lexicographical ``(transcript, gene_id)``.

    Parameters
    ----------
    candidates : sequence of tuple of (dict, int)
        Matched ``(locus_entry, spliced_start_offset)`` pairs.
    source_gene_name : str
        Gene symbol declared by the Phase 2 ORF entry.

    Returns
    -------
    tuple of (dict, int)
        Selected representative ``(locus_entry, spliced_start_offset)``.
    """
    if not candidates:
        raise ValueError("Cannot select a host transcript from an empty candidate list")

    def sort_key(item):
        entry, _ = item
        tags = set(entry.get("tags", ()))
        rank = next((i for i, tag in enumerate(HOST_TAG_PRIORITY) if tag in tags), len(HOST_TAG_PRIORITY))
        return (entry.get("gene_name") != source_gene_name, rank, entry["transcript"], entry["gene_id"])

    return min(candidates, key=sort_key)


def build_initiation_context(transcript_sequence, layout, strand, start_offset, *, source, source_transcript_id):
    """Build a genomic-position-pinned :class:`~orfdata.InitiationContext` on a host transcript.

    Parameters
    ----------
    transcript_sequence : str
        Full uppercase spliced transcript nucleotide sequence.
    layout : tuple of (tuple of (int, int), list of int, int)
        Transcript exon layout ``(exons, offsets, total_length)``.
    strand : str
        Transcript strand (``"+"`` or ``"-"``).
    start_offset : int
        0-based spliced offset of the ORF's first coding base.
    source : str
        Catalogue source identifier.
    source_transcript_id : str
        Versioned host transcript identifier.

    Returns
    -------
    orfdata.InitiationContext
        Initiation context with 1-based genomic coordinates of retained flanks.
    """
    low = max(0, start_offset - 9)
    window = transcript_sequence[low : start_offset + 9]
    context = annotate_initiation_context(window, start_offset - low)
    exons, offsets, _ = layout
    span_len = len(context.upstream) + len(context.start_codon) + len(context.downstream)
    positions = []
    for offset in range(low, low + span_len):
        for (a, b), first in zip(exons, offsets):
            if first <= offset <= first + b - a:
                positions.append(a + offset - first if strand == "+" else b - (offset - first))
                break
    return replace(
        context,
        genomic_positions=tuple(positions),
        source=source,
        source_transcript_id=source_transcript_id,
        start_offset=start_offset,
    )


def orf_identity_key(record):
    """Exact genomic and sequence identity key for cross-release ORF reconciliation."""
    return (
        normalize_contig(record.contig, record.genome_build),
        record.strand,
        record.coding_blocks,
        record.protein_sequence,
        record.translation_table,
    )


def orf_stop_key(record):
    """Genomic stop-codon position key ``(contig, strand, stop_base)``."""
    stop_base = record.coding_blocks[-1][1] if record.strand == "+" else record.coding_blocks[0][0]
    return (normalize_contig(record.contig, record.genome_build), record.strand, stop_base)


def reconcile_phase1_phase2(phase1_catalog, phase2_catalog):
    """Build a versioned lineage mapping from a Phase 1 catalogue to a Phase 2 catalogue.

    Identifies exact matches (same ID and renamed aliases), reused-ID conflicts
    (where a source ID maps to a different coordinate or protein and must never
    inherit legacy evidence), same-stop modified models (including 1-to-many
    splits and many-to-1 merges), overlapping different-stop loci, retired
    records, new Phase 2 records, and cross-release biotype reclassifications.

    Parameters
    ----------
    phase1_catalog : orfdata.ORFCatalog
        Earlier reference catalogue (for example bundled Phase 1 / GENCODE v35).
    phase2_catalog : orfdata.ORFCatalog
        Newer reference catalogue (for example Phase 2 Primary or Comprehensive / GENCODE v45).

    Returns
    -------
    dict
        JSON-serializable lineage report with ``summary``, ``entries``,
        ``conflicts``, ``splits``, ``merges``, ``biotype_reclassifications``,
        and ``new_orf_ids``.

    Raises
    ------
    ValueError
        If the two catalogues do not share species and genome build.
    """
    if (
        canonical_species(phase1_catalog.species) != canonical_species(phase2_catalog.species)
        or phase1_catalog.genome_build != phase2_catalog.genome_build
    ):
        raise ValueError(
            "Phase 1 and Phase 2 reconciliation requires the same species and genome_build"
        )

    p2_by_id = {r.orf_id: r for r in phase2_catalog.records}
    p2_by_identity = defaultdict(list)
    p2_by_stop = defaultdict(list)
    p2_by_contig_strand = defaultdict(list)
    for r2 in phase2_catalog.records:
        p2_by_identity[orf_identity_key(r2)].append(r2)
        p2_by_stop[orf_stop_key(r2)].append(r2)
        p2_by_contig_strand[(normalize_contig(r2.contig, r2.genome_build), r2.strand)].append(
            (r2.coding_blocks[0][0], r2.coding_blocks[-1][1], r2)
        )

    p1_by_stop = defaultdict(list)
    for r1 in phase1_catalog.records:
        p1_by_stop[orf_stop_key(r1)].append(r1)

    entries = []
    conflicts = []
    biotype_reclassifications = []
    counts = Counter()
    matched_p2_ids = set()

    for r1 in sorted(phase1_catalog.records, key=lambda r: r.orf_id):
        id_key = orf_identity_key(r1)
        p1_qualified = f"{r1.source}:{r1.orf_id}" if r1.source else r1.orf_id
        same_id_p2 = p2_by_id.get(r1.orf_id)
        if same_id_p2 is not None and orf_identity_key(same_id_p2) != id_key:
            conflicts.append(
                dict(
                    orf_id=r1.orf_id,
                    phase1_id=p1_qualified,
                    phase2_id=f"{same_id_p2.source}:{same_id_p2.orf_id}" if same_id_p2.source else same_id_p2.orf_id,
                    reason="Reused source ID points to different coordinates or protein sequence",
                    phase1_protein_sha256=_sha(r1.protein_sequence),
                    phase2_protein_sha256=_sha(same_id_p2.protein_sequence),
                    phase1_blocks=list(list(b) for b in r1.coding_blocks),
                    phase2_blocks=list(list(b) for b in same_id_p2.coding_blocks),
                )
            )
            counts["reused_id_conflict"] += 1
            entries.append(
                dict(
                    phase1_orf_id=r1.orf_id,
                    phase1_qualified_id=p1_qualified,
                    status="reused_id_conflict",
                    phase2_orf_ids=[same_id_p2.orf_id],
                    phase2_qualified_ids=[
                        f"{same_id_p2.source}:{same_id_p2.orf_id}" if same_id_p2.source else same_id_p2.orf_id
                    ],
                )
            )
            continue

        exact_matches = sorted(p2_by_identity.get(id_key, ()), key=lambda r: r.orf_id)
        if exact_matches:
            primary_p2 = next((r for r in exact_matches if r.orf_id == r1.orf_id), exact_matches[0])
            status = "exact_same_id" if primary_p2.orf_id == r1.orf_id else "exact_renamed_id"
            counts[status] += 1
            for r2 in exact_matches:
                matched_p2_ids.add(r2.orf_id)
            if primary_p2.biotype != r1.biotype:
                biotype_reclassifications.append(
                    dict(
                        phase1_orf_id=r1.orf_id,
                        phase2_orf_id=primary_p2.orf_id,
                        phase1_biotype=r1.biotype,
                        phase2_biotype=primary_p2.biotype,
                    )
                )
            entries.append(
                dict(
                    phase1_orf_id=r1.orf_id,
                    phase1_qualified_id=p1_qualified,
                    status=status,
                    phase2_orf_ids=[r.orf_id for r in exact_matches],
                    phase2_qualified_ids=[
                        f"{r.source}:{r.orf_id}" if r.source else r.orf_id for r in exact_matches
                    ],
                )
            )
            continue

        same_stop = sorted(p2_by_stop.get(orf_stop_key(r1), ()), key=lambda r: r.orf_id)
        if same_stop:
            counts["modified_same_stop"] += 1
            for r2 in same_stop:
                matched_p2_ids.add(r2.orf_id)
            entries.append(
                dict(
                    phase1_orf_id=r1.orf_id,
                    phase1_qualified_id=p1_qualified,
                    status="modified_same_stop",
                    phase2_orf_ids=[r.orf_id for r in same_stop],
                    phase2_qualified_ids=[
                        f"{r.source}:{r.orf_id}" if r.source else r.orf_id for r in same_stop
                    ],
                )
            )
            continue

        lo, hi = r1.coding_blocks[0][0], r1.coding_blocks[-1][1]
        overlapping = sorted(
            {
                r2.orf_id: r2
                for a, b, r2 in p2_by_contig_strand[(normalize_contig(r1.contig, r1.genome_build), r1.strand)]
                if a <= hi and b >= lo
            }.values(),
            key=lambda r: r.orf_id,
        )
        if overlapping:
            counts["overlapping_different_stop"] += 1
            entries.append(
                dict(
                    phase1_orf_id=r1.orf_id,
                    phase1_qualified_id=p1_qualified,
                    status="overlapping_different_stop",
                    phase2_orf_ids=[r.orf_id for r in overlapping],
                    phase2_qualified_ids=[
                        f"{r.source}:{r.orf_id}" if r.source else r.orf_id for r in overlapping
                    ],
                )
            )
        else:
            counts["retired"] += 1
            entries.append(
                dict(
                    phase1_orf_id=r1.orf_id,
                    phase1_qualified_id=p1_qualified,
                    status="retired",
                    phase2_orf_ids=[],
                    phase2_qualified_ids=[],
                )
            )

    splits, merges = [], []
    for stop_key in sorted(set(p1_by_stop) & set(p2_by_stop)):
        p1_group = sorted(p1_by_stop[stop_key], key=lambda r: r.orf_id)
        p2_group = sorted(p2_by_stop[stop_key], key=lambda r: r.orf_id)
        if len(p1_group) == 1 and len(p2_group) > 1:
            splits.append(
                dict(
                    stop_locus=list(stop_key),
                    phase1_orf_ids=[r.orf_id for r in p1_group],
                    phase2_orf_ids=[r.orf_id for r in p2_group],
                )
            )
        elif len(p1_group) > 1 and len(p2_group) == 1:
            merges.append(
                dict(
                    stop_locus=list(stop_key),
                    phase1_orf_ids=[r.orf_id for r in p1_group],
                    phase2_orf_ids=[r.orf_id for r in p2_group],
                )
            )

    new_orf_ids = sorted(r.orf_id for r in phase2_catalog.records if r.orf_id not in matched_p2_ids)
    summary = dict(
        phase1_records=len(phase1_catalog.records),
        phase2_records=len(phase2_catalog.records),
        exact_same_id=counts["exact_same_id"],
        exact_renamed_id=counts["exact_renamed_id"],
        reused_id_conflict=counts["reused_id_conflict"],
        modified_same_stop=counts["modified_same_stop"],
        overlapping_different_stop=counts["overlapping_different_stop"],
        retired=counts["retired"],
        new_in_phase2=len(new_orf_ids),
        splits=len(splits),
        merges=len(merges),
        biotype_reclassifications=len(biotype_reclassifications),
    )
    return dict(
        phase1_source=phase1_catalog.source,
        phase2_source=phase2_catalog.source,
        genome_build=phase1_catalog.genome_build,
        summary=summary,
        entries=entries,
        conflicts=conflicts,
        splits=splits,
        merges=merges,
        biotype_reclassifications=biotype_reclassifications,
        new_orf_ids=new_orf_ids,
    )


def import_orfs(inputs, output, manifest):
    """Build a GENCODE Phase 2 ORF catalogue from pinned BED12, FNA, FAA, GTF, and transcript FASTA.

    Parameters
    ----------
    inputs : mapping of str to str or os.PathLike
        Verified local file paths for ``bed``, ``fna``, ``faa``, ``gtf``, and ``transcripts``.
    output : str or os.PathLike
        Destination path for the gzipped ``orfdata.catalog.v1`` JSON output.
    manifest : orfdata.CatalogManifest
        Registered catalogue manifest declaring source pins, reference context,
        processing options, and expected coverage counts.

    Raises
    ------
    ValueError
        On source checksum mismatch, incompatible reference identity, malformed
        BED/FASTA files, or coverage disagreement with ``manifest.coverage``.
    """
    processing = manifest.processing
    if processing.get("importer") != "gencode-riboseq-v2":
        raise ValueError("GENCODE Phase 2 importer requires importer='gencode-riboseq-v2'")
    if len(manifest.references) != 1:
        raise ValueError("GENCODE Phase 2 importer requires exactly one target ReferenceContext")
    reference = manifest.references[0]
    if (
        reference.taxon_id != 9606
        or reference.genome_build != "GRCh38"
        or reference.annotation_name != "gencode"
    ):
        raise ValueError("GENCODE Phase 2 importer requires a human GRCh38 GENCODE reference context")

    assets = {asset.asset_id: asset for asset in manifest.sources}
    required_assets = {"bed", "fna", "faa", "gtf", "transcripts"}
    if set(assets) != required_assets or set(inputs) != required_assets:
        raise ValueError("GENCODE Phase 2 importer requires bed, fna, faa, gtf, and transcripts assets")
    for asset_id, path in inputs.items():
        with open(path, "rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != assets[asset_id].sha256:
                raise ValueError(f"GENCODE Phase 2 source checksum mismatch: {asset_id}")
    if reference.source_sha256 is not None and reference.source_sha256 != assets["gtf"].sha256:
        raise ValueError("Reference source_sha256 disagrees with pinned GTF asset")
    if reference.sequence_sha256 is not None and reference.sequence_sha256 != assets["transcripts"].sha256:
        raise ValueError("Reference sequence_sha256 disagrees with pinned transcripts FASTA asset")

    bed_entries = parse_phase2_bed(inputs["bed"], genome_build=reference.genome_build)
    fna_records = parse_phase2_fasta(inputs["fna"])
    faa_records = parse_phase2_fasta(inputs["faa"])
    bed_ids = {entry["orf_id"] for entry in bed_entries}
    if set(fna_records) != bed_ids or set(faa_records) != bed_ids:
        raise ValueError("GENCODE Phase 2 BED, FNA, and FAA files disagree on ORF ID inventory")

    loci = read_gencode_transcript_metadata(inputs["gtf"], genome_build=reference.genome_build)
    with open(inputs["transcripts"], "rb") as probe:
        transcripts_gzipped = probe.read(2) == b"\x1f\x8b"
    transcript_sequences = {}
    for header, sequence in iter_fasta(inputs["transcripts"], upper=True, gzipped=transcripts_gzipped):
        tid = header.split("|")[0].split()[0]
        if tid in transcript_sequences and transcript_sequences[tid] != sequence:
            raise ValueError(f"Conflicting transcript FASTA sequences for {tid}")
        transcript_sequences[tid] = sequence

    bin_size = 100_000
    locus_bins = defaultdict(list)
    for entries_for_tid in loci.values():
        for entry in entries_for_tid:
            exons = entry["exons"]
            lo = min(a for a, _ in exons)
            hi = max(b for _, b in exons)
            cs = (entry["contig"], entry["strand"])
            for bucket in range(lo // bin_size, hi // bin_size + 1):
                locus_bins[(cs[0], cs[1], bucket)].append((lo, hi, entry))

    code = genetic_code(1)
    biotype_map = processing.get("biotypes", PHASE2_BIOTYPE_MAP)
    source_name = processing["source"]
    release_label = processing["release"]
    set_tier = processing["tier"]
    definition = processing.get(
        "evidence_definition",
        PRIMARY_DEFINITION if set_tier == "primary" else COMPREHENSIVE_DEFINITION,
    )
    metric_name = processing.get(
        "evidence_metric",
        f"GENCODE Phase 2 {set_tier.capitalize()} Ribo-seq ORF",
    )
    bed_asset = assets["bed"]

    records = []
    unresolved = []
    raw_source_labels = {}
    raw_biotype_counts = Counter()
    normalized_biotype_counts = Counter()
    host_transcript_biotype_counts = Counter()
    start_codon_counts = Counter()
    non_standard_start_rows = 0
    multi_transcript_orfs = 0
    gene_name_discrepancies = []
    carrying_transcript_counts = Counter()
    transcript_orf_counts = Counter()

    for entry in bed_entries:
        orf_id = entry["orf_id"]
        source_gene = entry["source_gene_name"]
        raw_biotype = entry["raw_biotype"]
        contig = entry["contig"]
        strand = entry["strand"]
        blocks = entry["coding_blocks"]
        fna_item = fna_records[orf_id]
        faa_item = faa_records[orf_id]

        def fail(reason):
            unresolved.append(
                dict(
                    orf_id=orf_id,
                    source_gene_name=source_gene,
                    raw_biotype=raw_biotype,
                    contig=contig,
                    strand=strand,
                    coding_blocks=[list(b) for b in blocks],
                    reason=reason,
                )
            )

        if (fna_item["gene_name"], fna_item["raw_biotype"]) != (source_gene, raw_biotype) or (
            faa_item["gene_name"],
            faa_item["raw_biotype"],
        ) != (source_gene, raw_biotype):
            fail("BED, FNA, and FAA header gene/biotype metadata disagree")
            continue

        coding_dna = fna_item["sequence"]
        protein = faa_item["sequence"]
        bed_len = sum(b - a + 1 for a, b in blocks)
        if bed_len != len(coding_dna):
            fail("BED coding block length disagrees with spliced nucleotide sequence length")
            continue
        if len(coding_dna) < 6 or len(coding_dna) % 3 != 0 or set(coding_dna) - set("ACGT"):
            fail("Spliced nucleotide sequence is not valid complete coding DNA")
            continue
        if len(coding_dna) != 3 * (len(protein) + 1):
            fail("Coding nucleotide length is not three times protein length plus stop codon")
            continue
        if code.codons.get(coding_dna[-3:]) != "*":
            fail(f"Spliced nucleotide sequence lacks a table-1 stop codon ({coding_dna[-3:]})")
            continue
        start_codon = coding_dna[:3]
        declared_start = None if start_codon in code.start_codons else start_codon
        try:
            translated = code.translate(coding_dna, start_codon=declared_start)
        except ValueError as error:
            fail(f"Translation failed under NCBI table 1: {error}")
            continue
        if translated != protein + "*":
            fail("Computational FAA protein disagrees with NCBI table 1 translation of FNA")
            continue

        orf_lo, orf_hi = blocks[0][0], blocks[-1][1]
        cds_len = len(coding_dna)
        matched = []
        seen_loci = set()
        for lo, hi, locus in locus_bins.get((contig, strand, orf_lo // bin_size), ()):
            if lo > orf_lo or hi < orf_hi:
                continue
            locus_key = (locus["transcript"], locus["gene_id"])
            if locus_key in seen_loci:
                continue
            offset = layout_offset(locus["layout"], strand, blocks)
            if offset is None:
                continue
            seq = transcript_sequences.get(locus["transcript"])
            if seq is None or len(seq) != locus["layout"][2]:
                continue
            if seq[offset : offset + cds_len] != coding_dna:
                continue
            seen_loci.add(locus_key)
            matched.append((locus, offset))

        if not matched:
            fail("No pinned GENCODE transcript carries the exact spliced coding path and nucleotide sequence")
            continue

        chosen_locus, chosen_offset = select_host_transcript(matched, source_gene)
        normalized_biotype = normalize_phase2_biotype(raw_biotype, biotype_map)
        if raw_biotype != normalized_biotype:
            raw_source_labels[orf_id] = raw_biotype
        if chosen_locus["gene_name"] != source_gene:
            gene_name_discrepancies.append(
                dict(
                    orf_id=orf_id,
                    source_gene_name=source_gene,
                    resolved_gene_id=chosen_locus["gene_id"],
                    resolved_gene_name=chosen_locus["gene_name"],
                    transcript_id=chosen_locus["transcript"],
                )
            )

        initiation = build_initiation_context(
            transcript_sequences[chosen_locus["transcript"]],
            chosen_locus["layout"],
            strand,
            chosen_offset,
            source=source_name,
            source_transcript_id=chosen_locus["transcript"],
        )
        model = ORFModel(
            orf_id=orf_id,
            transcript_id=chosen_locus["transcript"],
            gene_id=chosen_locus["gene_id"],
            gene_name=chosen_locus["gene_name"] or source_gene,
            contig=contig,
            strand=strand,
            coding_blocks=blocks,
            protein_sequence=protein,
            orf_type=normalized_biotype,
            genome_build=reference.genome_build,
            taxon_id=reference.taxon_id,
            species=reference.species,
            translation_table=1,
            source=source_name,
            reference_context=reference,
            start_codon=declared_start,
        )
        target = ScopedTarget(reference, "orf", orf_id, source_name)
        summary = EvidenceSummary(
            source_name,
            release_label,
            target,
            _sha(protein),
            "ribosome",
            metric_name,
            1,
            definition,
            "orf",
            bed_asset.url,
            bed_asset.sha256,
        )
        records.append(ORFRecord.from_model(model, ORFEvidence(summaries=(summary,)), initiation_context=initiation))

        raw_biotype_counts[raw_biotype] += 1
        normalized_biotype_counts[normalized_biotype] += 1
        host_transcript_biotype_counts[chosen_locus["transcript_biotype"] or "unknown"] += 1
        start_codon_counts[start_codon] += 1
        if declared_start is not None:
            non_standard_start_rows += 1
        if len(matched) > 1:
            multi_transcript_orfs += 1
        carrying_transcript_counts[len(matched)] += 1
        transcript_orf_counts[chosen_locus["transcript"]] += 1

    actual_coverage = dict(
        records=len(records),
        distinct_protein_sequences=len({r.protein_sequence for r in records}),
        evidence_summaries=len(records),
        source_rows=len(bed_entries),
        resolved_rows=len(records),
        unresolved_rows=len(unresolved),
        non_standard_start_rows=non_standard_start_rows,
    )
    for key, value in actual_coverage.items():
        if key in manifest.coverage and manifest.coverage[key] != value:
            raise ValueError(
                f"GENCODE Phase 2 {key} is {value}, but manifest declares {manifest.coverage[key]}"
            )
    if manifest.coverage.get("records") != len(records):
        raise ValueError(
            f"GENCODE Phase 2 records is {len(records)}, but manifest declares {manifest.coverage.get('records')}"
        )

    metadata = dict(
        genome_build=reference.genome_build,
        taxon_id=reference.taxon_id,
        species=reference.species,
        coordinates="1-based-inclusive",
        dataset_version=release_label,
        sources=[
            dict(
                id=source_name,
                release=release_label,
                url=bed_asset.url,
                scope=processing["scope"],
            )
        ],
        tier=set_tier,
        set_membership_note=(
            "Phase 2 Primary (10,127) is a strict subset of Phase 2 Comprehensive (28,359). "
            "Treat sets as explicit membership tiers, never additive counts; .faa translations "
            "are computational MS-search sequences, not MS protein-detection evidence."
        ),
        biotype_normalization=dict(biotype_map),
        raw_source_labels=raw_source_labels,
        raw_biotype_counts=dict(sorted(raw_biotype_counts.items())),
        normalized_biotype_counts=dict(sorted(normalized_biotype_counts.items())),
        host_transcript_biotype_counts=dict(sorted(host_transcript_biotype_counts.items())),
        start_codon_counts=dict(sorted(start_codon_counts.items())),
        multi_transcript_orfs=multi_transcript_orfs,
        multi_orf_host_transcripts=sum(1 for count in transcript_orf_counts.values() if count > 1),
        gene_name_discrepancies=gene_name_discrepancies,
        glossary=dict(GENCODE_ORF_GLOSSARY),
        unresolved=unresolved,
        unresolved_reasons=dict(Counter(item["reason"] for item in unresolved)),
        catalog_manifest=manifest.to_dict(),
    )
    catalog = ORFCatalog(records, metadata)
    manifest.validate_catalog(catalog)
    raw = json.dumps(catalog.to_dict(), sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    with open(output, "wb") as handle, gzip.GzipFile(filename="", mode="wb", fileobj=handle, mtime=0) as compressed:
        compressed.write(raw)


def _sha(value):
    return hashlib.sha256(value.encode("ascii")).hexdigest()
