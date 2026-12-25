"""Reference ORF identity and its binding to an annotated transcript."""

import hashlib
import json
from dataclasses import asdict, dataclass, replace
from typing import Any, Optional

from .initiation_context import (
    annotate_initiation_context,
    annotate_initiation_snv,
    map_initiation_position,
)
from .reference import ReferenceContext, canonical_species, species_taxon
from .rna import ProteinProduct, RecodingEvent, RNAFeature
from .sequence import genetic_code, normalize_frameshifts, read_orf_path

_INFER_BOUNDARY = object()


@dataclass(frozen=True)
class ORFModel:
    """A source-defined ORF; genomic blocks include its terminal stop codon.

    Coordinates are 1-based inclusive; blocks are in ascending genomic order.
    ``orf_type`` describes this reading frame, never the parent RNA's biotype.
    ``translation_table`` is an NCBI genetic-code ID, not inferred from species
    or a contig name. Binding supports tables 1, 2 and 3 (standard, vertebrate
    and yeast mitochondrial); other declared codes fail when bound.
    ``start_codon`` declares a source-supported start outside the code's
    initiation codons, such as GTG or ACG; it reads as methionine.
    """

    orf_id: str
    transcript_id: str
    gene_id: str
    gene_name: str
    contig: str
    strand: str
    coding_blocks: tuple
    protein_sequence: str
    orf_type: str
    genome_build: str
    taxon_id: int
    species: str
    translation_table: int = 1
    source: str = ""
    reference_context: Optional[ReferenceContext] = None
    start_codon: Optional[str] = None

    def __post_init__(self):
        if self.start_codon is not None and (len(self.start_codon) != 3 or set(self.start_codon) - set("ACGT")):
            raise ValueError("A declared start codon is three A/C/G/T bases")
        if type(self.taxon_id) is not int or self.taxon_id < 1 or not self.species:
            raise ValueError("An explicit species and positive NCBI taxon_id are required")
        known = species_taxon(self.species)
        if known is not None and known != self.taxon_id:
            raise ValueError("ORF species name and taxon_id disagree")
        if self.reference_context is not None:
            if not isinstance(self.reference_context, ReferenceContext):
                raise TypeError("reference_context must be a ReferenceContext")
            if (self.reference_context.taxon_id != self.taxon_id
                    or self.reference_context.genome_build != self.genome_build
                    or canonical_species(self.reference_context.species) != canonical_species(self.species)):
                raise ValueError("ORF and reference context disagree")
        if type(self.translation_table) is not int or self.translation_table < 1:
            raise ValueError("An explicit NCBI translation_table is required")
        if not all((self.orf_id, self.transcript_id, self.genome_build, self.orf_type)):
            raise ValueError("ORF, transcript, assembly and ORF type are required")
        if self.strand not in ("+", "-"):
            raise ValueError("Invalid ORF strand")
        blocks = tuple(tuple(b) for b in self.coding_blocks)
        object.__setattr__(self, "coding_blocks", blocks)
        if (
            not blocks
            or not self.protein_sequence
            or "*" in self.protein_sequence
            or any(type(x) is not int for b in blocks for x in b)
            or any(a < 1 or b < a for a, b in blocks)
            or any(b >= c for (_, b), (c, _) in zip(blocks, blocks[1:]))
            or sum(b - a + 1 for a, b in blocks) != 3 * (len(self.protein_sequence) + 1)
        ):
            raise ValueError("A complete, stopped ORF with valid spliced coding blocks is required")

    @property
    def genomic_positions(self):
        positions = tuple(p for a, b in self.coding_blocks for p in range(a, b + 1))
        return positions[::-1] if self.strand == "-" else positions

    def to_dict(self):
        result = asdict(self)
        if self.reference_context is None:
            result.pop("reference_context")
        if self.start_codon is None:
            result.pop("start_codon")
        return result


def transcript_positions(transcript):
    """Map spliced cDNA offsets to forward-genomic positions on either strand."""
    reverse = transcript.strand == "-"
    exons = sorted(transcript.exons, key=lambda e: e.start, reverse=reverse)
    return tuple(
        p
        for e in exons
        for p in (range(e.end, e.start - 1, -1) if reverse else range(e.start, e.end + 1))
    )


def exon_layout(transcript):
    """Return exon intervals in transcript order, their spliced offsets, and total RNA length.

    Parameters
    ----------
    transcript : object
        Transcript providing ``exons`` (each with 1-based inclusive ``start``
        and ``end``) and ``strand`` (``"+"`` or ``"-"``).

    Returns
    -------
    tuple of (list of tuple, list of int, int)
        ``(exons, offsets, total_length)`` where ``exons`` are ``(start, end)``
        pairs in 5'-to-3' transcript order, ``offsets`` are the 0-based spliced
        start offset of each exon, and ``total_length`` is the spliced RNA
        length in bases.
    """
    exons = sorted(((e.start, e.end) for e in transcript.exons), reverse=transcript.strand == "-")
    offsets, total = [], 0
    for start, end in exons:
        offsets.append(total)
        total += end - start + 1
    return exons, offsets, total


def same_assembly(a, b):
    """Return whether two reference contexts share species, strain, and assembly.

    Annotation release and name may differ; when both contexts provide an
    ``assembly_accession`` they must match.

    Parameters
    ----------
    a : ReferenceContext
        First reference context.
    b : ReferenceContext
        Second reference context.

    Returns
    -------
    bool
        ``True`` if both contexts refer to the same genome assembly.
    """
    fields = ("taxon_id", "genome_build", "strain", "strain_taxon_id")
    if any(getattr(a, f) != getattr(b, f) for f in fields):
        return False
    return None in (a.assembly_accession, b.assembly_accession) or a.assembly_accession == b.assembly_accession


def same_annotation(a, b):
    """Return whether two reference contexts share assembly and annotation release.

    Checks :func:`same_assembly` plus ``annotation_name`` and
    ``annotation_version``.  Optional pins (``assembly_accession``,
    ``sequence_sha256``, ``source_sha256``) must match whenever both contexts
    supply them, while an omitted ``assembly_accession`` on one side does not
    conflict with an explicit accession on the same ``genome_build``.

    Parameters
    ----------
    a : ReferenceContext
        First reference context.
    b : ReferenceContext
        Second reference context.

    Returns
    -------
    bool
        ``True`` if both contexts refer to the same genome assembly and
        annotation release.
    """
    if not same_assembly(a, b):
        return False
    if a.annotation_name != b.annotation_name or a.annotation_version != b.annotation_version:
        return False
    for field in ("sequence_sha256", "source_sha256"):
        first, second = getattr(a, field), getattr(b, field)
        if first is not None and second is not None and first != second:
            return False
    return True


def match_transcript_id(identifier, transcript):
    """Classify how a source transcript identifier matches ``transcript``.

    Identifiers that contain non-version dots (such as *C. elegans*
    ``Y74C9A.3.1``) are compared whole first.

    Parameters
    ----------
    identifier : str
        Source transcript identifier, with or without a numeric version suffix.
    transcript : object
        Transcript object with ``id`` and optional ``versioned_id``.

    Returns
    -------
    str or None
        ``"id"`` for an exact match to ``transcript.id``, ``"versioned"`` for
        a match to :func:`versioned_id`, ``"other_version"`` when the base ID
        matches with a different numeric version, or ``None`` otherwise.
    """
    identifier, own = str(identifier), str(transcript.id)
    if identifier == own:
        return "id"
    base, _, version = identifier.rpartition(".")
    if base == own and version.isdigit():
        return "versioned" if identifier == versioned_id(transcript) else "other_version"
    return None


def transcript_id_forms(identifier):
    """Return candidate lookup forms for a transcript identifier.

    Parameters
    ----------
    identifier : str
        Transcript identifier, with or without a numeric ``.version`` suffix.

    Returns
    -------
    tuple of str
        ``(identifier, base)`` when ``identifier`` ends with a numeric version
        suffix, otherwise ``(identifier,)``.
    """
    base, _, version = str(identifier).rpartition(".")
    return (str(identifier), base) if base and version.isdigit() else (str(identifier),)


def _layout_position(layout, strand, offset):
    """The forward-genomic position of one spliced offset."""
    exons, offsets, _ = layout
    for (a, b), first in zip(exons, offsets):
        if first <= offset <= first + b - a:
            return a + offset - first if strand == "+" else b - (offset - first)
    raise ValueError(f"Offset {offset} is outside the transcript")


def rna_layout(rna):
    """Return the exon layout for a PyEnsembl transcript or :class:`~orfdata.SourceRNA`.

    Parameters
    ----------
    rna : object
        Transcript or :class:`~orfdata.SourceRNA`. Uses ``rna.layout`` when
        present, otherwise computes :func:`exon_layout`.

    Returns
    -------
    tuple of (list of tuple, list of int, int)
        ``(exons, offsets, total_length)`` in RNA order.
    """
    layout = getattr(rna, "layout", None)
    return layout if layout is not None else exon_layout(rna)


def layout_blocks(layout, strand, offsets, *, ordered=False):
    """Convert 0-based spliced RNA offsets into 1-based inclusive genomic blocks.

    Parameters
    ----------
    layout : tuple of (list of tuple, list of int, int)
        Exon layout ``(exons, starts, total_length)`` as returned by
        :func:`exon_layout` or :func:`rna_layout`.
    strand : str
        Transcript strand (``"+"`` or ``"-"``).
    offsets : iterable of int
        0-based spliced RNA offsets to map onto genomic coordinates.
    ordered : bool, optional
        If ``True``, keep blocks in the order induced by ``offsets`` without
        merging; otherwise return sorted, merged ascending blocks. Defaults to
        ``False``.

    Returns
    -------
    tuple of (int, int)
        1-based inclusive genomic intervals.
    """
    exons, starts, total_length = layout
    runs = []
    for offset in offsets:
        if (
            isinstance(offset, bool)
            or not isinstance(offset, int)
            or offset < 0
            or offset >= total_length
        ):
            raise ValueError(
                f"Transcript offset {offset!r} is out of bounds for transcript length {total_length}"
            )
        index = next(i for i in range(len(exons) - 1, -1, -1) if starts[i] <= offset)
        a, b = exons[index]
        position = a + (offset - starts[index]) if strand == "+" else b - (offset - starts[index])
        step = 1 if strand == "+" else -1
        if runs and position == runs[-1][1] + step:
            runs[-1][1] = position
        else:
            runs.append([position, position])
    blocks = tuple((min(a, b), max(a, b)) for a, b in runs)
    return blocks if ordered else merge_genomic_ranges(blocks)


def path_offset(transcript, blocks, *, layout=None):
    """Where a genomic coding path starts in a transcript's spliced sequence.

    ``blocks`` are 1-based inclusive genomic blocks in ascending order. Return
    the 0-based offset into ``transcript.sequence`` at which the path's first
    base lies, or None unless the path occupies consecutive spliced positions:
    each internal junction of the path must be an exon junction of the
    transcript. The coding sequence is then ``sequence[offset:offset + length]``.
    """
    return layout_offset(layout or exon_layout(transcript), transcript.strand, blocks)


def layout_offset(layout, strand, blocks):
    """Locate a spliced genomic block path inside an exon layout.

    Parameters
    ----------
    layout : tuple of (list of tuple, list of int, int)
        Exon layout ``(exons, offsets, total_length)`` in transcript order.
    strand : str
        Transcript strand (``"+"`` or ``"-"``).
    blocks : sequence of (int, int)
        1-based inclusive genomic intervals in ascending coordinate order.

    Returns
    -------
    int or None
        0-based spliced start offset of ``blocks`` in the transcript, or
        ``None`` if ``blocks`` does not follow consecutive spliced positions
        through the exon junctions in ``layout``.
    """
    exons, offsets, _ = layout
    forward = strand == "+"
    path = tuple(blocks) if forward else tuple(reversed(blocks))
    if not path:
        return None
    first = path[0][0] if forward else path[0][1]
    index = next((i for i, (a, b) in enumerate(exons) if a <= first <= b), None)
    if index is None:
        return None
    a, b = exons[index]
    offset = offsets[index] + (first - a if forward else b - first)
    for k, (low, high) in enumerate(path):
        a, b = exons[index]
        if not a <= low <= high <= b:
            return None
        if k + 1 == len(path):
            break
        if index + 1 == len(exons):
            return None
        next_low, next_high = path[k + 1]
        following = exons[index + 1]
        # The path may leave an exon only at its splice site, entering the next exon at its start.
        if forward and (high != b or next_low != following[0]):
            return None
        if not forward and (low != a or next_high != following[1]):
            return None
        index += 1
    return offset


# hg19's chrM is NC_001807 (16,571 bp). The rCRS (NC_012920), which Ensembl
# names MT and GENCODE's GRCh37 and hg38 name chrM, is 16,569 bp.
_RCRS_LENGTH = 16569


def _is_grch37(build):
    return build is not None and str(build).lower().split(".p")[0] in ("grch37", "hg19", "b37", "ncbi37")


def normalize_contig(value, build, length=None):
    """Normalize a contig name for comparison, matching PyEnsembl conventions.

    Strips a leading ``chr`` prefix and upper-cases alphabetic names (for
    example ``Mito`` to ``MITO``). ``M`` and ``chrM`` normalize to ``MT``,
    except in GRCh37/hg19 where UCSC ``chrM`` (NC_001807, 16,571 bp) differs
    from Ensembl's rCRS ``MT`` (16,569 bp) and stays ``chrM`` unless ``length``
    matches the rCRS.

    Parameters
    ----------
    value : str
        Contig or chromosome name.
    build : str or None
        Genome assembly name (for example ``"GRCh38"`` or ``"GRCh37"``).
    length : int, optional
        Contig length in base pairs when known, used to distinguish GRCh37
        rCRS mitochondria (16,569 bp) from hg19 ``chrM``.

    Returns
    -------
    str
        Normalized contig comparison key.
    """
    value = str(value).removeprefix("chr")
    if value.isalpha():
        value = value.upper()
    if value != "M":
        return value
    return "chrM" if _is_grch37(build) and length != _RCRS_LENGTH else "MT"


@dataclass(frozen=True, init=False)
class TranscriptORF:
    """One ORF on one RNA, including its ordinary annotated CDS.

    ``kind`` is ``"annotated"`` for an annotated CDS, or ``"extra_orf"`` for a
    catalogue or source-defined ORF. ``record`` is optional catalogue provenance:
    annotated CDSs and ORFs constructed with ``at`` do not need one. The RNA
    can be a PyEnsembl transcript or a SourceRNA; one RNA can carry several ORFs.
    Canonical transcript selection is independent of this coding placement.
    ``start`` and ``end`` are Python slice coordinates into the
    transcript's spliced sequence: ``transcript.sequence[start:end]`` is the
    coding sequence, including the stop codon when one is present.

    An ORF can lie on several transcripts with the identical spliced coding
    path. ``source_transcript_id`` names the transcript its source defines it
    on, and ``on_source_transcript`` says whether this is that transcript.
    Another carrying transcript is not evidence that the ORF is translated from
    it. ``gene_id`` and ``gene_name`` describe this transcript's gene in the
    loaded annotation; ``source_gene_id`` and ``source_gene_name`` are the
    source's. ``equivalent_ids`` lists other IDs for the identical coding
    placement and sequence: other annotated proteins, or for a catalogue ORF
    the other sources' ``source:id`` in a merged catalogue. The transcript, including its
    biotype and annotated protein, is unchanged, and one transcript can carry
    several ORFs. No downloads occur.
    """

    record: Any
    transcript: Any
    start: int
    end: int
    coding_sequence: str
    context: ReferenceContext
    kind: str = "extra_orf"
    start_complete: Optional[bool] = True
    stop_complete: Optional[bool] = True
    annotation_id: Optional[str] = None
    source_transcript_id: Optional[str] = None
    equivalent_ids: tuple = ()

    def __init__(self, record, transcript, *, context=None, any_transcript=False, _layout=None):
        model = record.model
        genome = transcript.genome
        if genome.reference_name != model.genome_build:
            raise ValueError("ORF transcript assembly mismatch")
        species = getattr(genome, "species", None)
        if species is not None and canonical_species(species) != canonical_species(model.species):
            raise ValueError("ORF transcript species mismatch")
        resolved_context = ReferenceContext.from_genome(genome, context=context)
        if resolved_context.taxon_id != model.taxon_id:
            raise ValueError("ORF transcript taxon mismatch")
        pinned = model.reference_context
        if pinned is not None and not same_annotation(pinned, resolved_context) and not (
                any_transcript and same_assembly(pinned, resolved_context)):
            # Placement by exact coding path and protein may cross annotation releases; binding may not.
            raise ValueError("ORF transcript reference context mismatch (annotation, strain or assembly)")
        if not any_transcript:
            match = match_transcript_id(model.transcript_id, transcript)
            if match is None:
                raise ValueError("ORF transcript identity mismatch")
            if match == "other_version":  # The source pins another version of this transcript.
                raise ValueError("ORF transcript version mismatch")
        if (normalize_contig(transcript.contig, model.genome_build) != normalize_contig(model.contig, model.genome_build)
                or transcript.strand != model.strand):
            raise ValueError("ORF transcript locus mismatch")
        code = genetic_code(model.translation_table)
        layout = _layout or exon_layout(transcript)
        if transcript.sequence is None:
            raise ValueError("ORF transcript sequence unavailable")
        if len(transcript.sequence) != layout[2]:
            raise ValueError("Transcript sequence length mismatch")
        start = path_offset(transcript, model.coding_blocks, layout=layout)
        if start is None:
            raise ValueError("ORF splice path mismatch")
        length = sum(b - a + 1 for a, b in model.coding_blocks)
        coding = str(transcript.sequence[start : start + length]).upper()
        if any(b not in "ACGT" for b in coding):
            raise ValueError("ORF reference sequence is ambiguous")
        if code.translate(coding, start_codon=model.start_codon) != model.protein_sequence + "*":
            raise ValueError("ORF reference protein/stop mismatch")
        self._set(record=record, transcript=transcript, start=start, end=start + length,
                  coding_sequence=coding, context=resolved_context, kind="extra_orf",
                  start_complete=True, stop_complete=True, annotation_id=None,
                  source_transcript_id=model.transcript_id,
                  equivalent_ids=tuple(f"{m.source}:{m.orf_id}" for m in getattr(record, "members", ())[1:]),
                  _blocks=model.coding_blocks, _layout=layout)

    @classmethod
    def from_annotation(cls, transcript, *, on=None, context=None):
        """An annotated CDS, on its own transcript or on another one carrying it.

        ``transcript`` is the transcript whose annotated CDS this is. ``on`` is
        a different transcript that contains the identical spliced coding path,
        such as a bicistronic RNA whose "5' UTR" is another gene's CDS; by
        default the CDS is placed on its own transcript. The protein is the
        annotation's, from its protein FASTA. Translation is not re-checked,
        because annotations include selenoproteins and CDSs without start or
        stop codons. ``start_complete`` and ``stop_complete`` report whether
        the annotation marks those codons; the coding sequence includes the
        stop codon when one is marked.
        """
        if not transcript.protein_id:
            raise ValueError(f"Transcript {transcript.id} has no annotated CDS")
        host = transcript if on is None else on
        resolved_context = ReferenceContext.from_genome(host.genome, context=context)
        if on is not None:
            ReferenceContext.from_genome(transcript.genome, context=resolved_context)
        blocks = merge_genomic_ranges(transcript.coding_sequence_position_ranges)
        if not blocks:
            raise ValueError(f"Transcript {transcript.id} has no annotated CDS")
        if host.sequence is None:
            raise ValueError("Transcript sequence unavailable")
        layout = exon_layout(host)
        if len(host.sequence) != layout[2]:
            raise ValueError("Transcript sequence length mismatch")
        start = path_offset(host, blocks, layout=layout) if host.strand == transcript.strand and \
            normalize_contig(host.contig, resolved_context.genome_build) == normalize_contig(
                transcript.contig, resolved_context.genome_build) else None
        if start is None:
            raise ValueError(f"Annotated CDS of {transcript.id} is not one contiguous part of {host.id}")
        length = sum(b - a + 1 for a, b in blocks)
        coding = str(host.sequence[start : start + length]).upper()
        if on is not None:
            own = path_offset(transcript, blocks)
            if own is None or str(transcript.sequence[own : own + length]).upper() != coding:
                raise ValueError(f"Annotated CDS of {transcript.id} differs in sequence on {host.id}")
        else:
            own = start
        # Resolve any explicit source transl_table declaration separately from
        # the reference/compartment effective code so undeclared annotations do
        # not silently fall back to nuclear table 1 on mitochondrial contigs.
        source_table = getattr(transcript, "source_translation_table", None)
        if source_table is not None:
            genetic_code(source_table)
        effective_table = (
            source_table
            if source_table is not None
            else getattr(transcript, "translation_table", None)
        )
        effective_code = None if effective_table is None else genetic_code(effective_table)
        # Ensembl marks only ATG/CTG/TTG starts with start_codon rows; a CDS beginning
        # after its RNA's first base has an annotated start whatever the codon.
        start_complete = bool(transcript.contains_start_codon or own > 0)
        stop_complete = bool(transcript.contains_stop_codon or (
            start_complete and length % 3 == 0 and effective_code is not None
            and effective_code.codons.get(coding[-3:]) == "*"))
        # Without a marked start or stop, the CDS is the same ORF on another RNA only if
        # that RNA continues the same way beyond it; otherwise translation reads on.
        if on is not None and versioned_id(on) != versioned_id(transcript) and (
                (not start_complete and str(host.sequence[:start]) != str(transcript.sequence[:own]))
                or (not stop_complete and str(host.sequence[start + length :])
                    != str(transcript.sequence[own + length :]))):
            raise ValueError(f"Annotated CDS of {transcript.id} lacks a marked start or stop codon "
                             f"and {host.id} continues differently beyond it")
        source = f"{resolved_context.annotation_name}:{resolved_context.annotation_version}"
        version = transcript.protein.protein_version
        orf = object.__new__(cls)
        orf._set(record=None, transcript=host, start=start, end=start + length, coding_sequence=coding,
                 context=resolved_context, kind="annotated", start_complete=start_complete,
                 stop_complete=stop_complete, _layout=layout,
                 annotation_id=transcript.protein_id + ("" if version is None else f".{version}"),
                 source_transcript_id=versioned_id(transcript), equivalent_ids=(), _blocks=blocks,
                 _source_gene=(transcript.gene_id, transcript.gene_name),
                 _protein=transcript.protein_sequence, _source=source,
                 _table=source_table, _effective_table=effective_table)
        return orf

    @classmethod
    def at(cls, rna, start, *, orf_id, source, protein=None, start_codon=None, recoded=None,
           translation_table=1, orf_type=None, evidence=None, context=None, start_complete=True,
           end=None, phase=0, stop_complete=_INFER_BOUNDARY, frameshifts=None,
           recoding_events=(), products=(), initiation_features=()):
        """A source-defined ORF read from ``start`` in an RNA's spliced sequence.

        ``rna`` is a PyEnsembl transcript or a :class:`SourceRNA`. Codons are read
        from the slice offset ``start`` to the first stop codon, across the
        junction of a circular RNA. ``start_codon`` declares a source-supported
        start outside the genetic code's initiation codons, such as GTG; it reads
        as methionine. ``recoded`` maps codon indexes to the residue of each stop
        codon the source says is read through, for example ``{48: "U"}`` for a
        selenocysteine. ``frameshifts`` declares programmed ribosomal frameshifts
        as ``(coding_offset, shift)`` pairs (``-2``, ``-1``, ``+1``, ``+2``).
        When ``protein`` is given, the translation must equal it. A linear RNA
        ending before a stop gives ``stop_complete=False``; on a circular RNA
        with no stop within one traversal, pass ``stop_complete=False`` explicitly
        to record one bounded traversal with ``unbounded_circular=True``. For a
        fragment whose start the source does not establish, pass
        ``start_complete=False``: the first codon is read as an ordinary codon.
        ``None`` keeps a source's unknown boundary distinct from a known partial
        boundary. ``end`` bounds a source coding fragment on this same RNA;
        ``phase`` is the number (0, 1 or 2) of leading bases before its first
        complete codon, equivalent to INSDC ``codon_start - 1``. Leading and
        trailing partial codons stay in ``coding_sequence`` and its coordinates.
        An explicit ``stop_complete`` is checked against the supplied interval;
        ``None`` preserves an unknown source boundary.
        """
        from .catalog import ORFEvidence

        for name, boundary in (("start_complete", start_complete), ("stop_complete", stop_complete)):
            if boundary is not _INFER_BOUNDARY and boundary is not None and type(boundary) is not bool:
                raise ValueError(f"{name} must be True, False or None")
        if type(phase) is not int or phase not in (0, 1, 2):
            raise ValueError("Coding phase must be 0, 1 or 2")
        if phase and start_complete:
            raise ValueError("A complete start cannot have a partial leading codon")
        normalized_shifts = normalize_frameshifts(frameshifts)
        if phase and any(offset <= phase for offset in normalized_shifts):
            raise ValueError("Frameshift coding_offset must occur after any leading partial codon")
        code = genetic_code(translation_table)
        reference = getattr(rna, "reference", None)
        if not isinstance(reference, ReferenceContext):
            reference = ReferenceContext.from_genome(rna.genome, context=context)
        elif context is not None and reference.key != context.key:
            raise ValueError("Source RNA and explicit reference context disagree")
        circular = getattr(rna, "topology", "linear") == "circular"
        size = len(rna.sequence)
        if type(start) is not int or not 0 <= start < size:
            raise ValueError("Coding start must be an RNA offset")
        if end is not None and (type(end) is not int or not start < end <= size):
            raise ValueError("Coding end must bound a nonempty interval on the RNA")
        if circular and (end is not None or phase):
            raise ValueError("Bounded or phased circular coding intervals are not supported")
        sequence = rna.sequence if end is None else rna.sequence[:end]
        if not circular and start + phase + 3 > len(sequence):
            raise ValueError(f"No complete codon follows offset {start}")
        allow_stopless = bool(circular and stop_complete is False)
        read_shifts = {offset - phase: shift for offset, shift in normalized_shifts.items()}
        coding, translated, stopped, path_offsets = read_orf_path(
            sequence, start + phase, code=code, start_codon=start_codon,
            recoded=recoded, circular=circular, initiation=start_complete,
            frameshifts=read_shifts or None, allow_stopless_circular=allow_stopless,
        )
        if not coding:
            raise ValueError(f"No complete codon follows offset {start}")
        leading_offsets = tuple(range(start, start + phase))
        full_offsets = leading_offsets + path_offsets
        full_coding = (str(rna.sequence[start : start + phase]).upper() if phase else "") + coding
        if end is not None:
            if stopped and path_offsets[-1] + 1 != end:
                raise ValueError("The coding interval extends beyond its translated stop")
            if not stopped and path_offsets[-1] + 1 < end:
                tail_start = path_offsets[-1] + 1
                full_offsets = full_offsets + tuple(range(tail_start, end))
                full_coding = full_coding + str(rna.sequence[tail_start:end]).upper()
        elif not circular and not stopped and path_offsets[-1] + 1 < size:
            tail_start = path_offsets[-1] + 1
            full_offsets = full_offsets + tuple(range(tail_start, size))
            full_coding = full_coding + str(rna.sequence[tail_start:size]).upper()
        unbounded_circular = bool(circular and not stopped)
        if stop_complete is not _INFER_BOUNDARY:
            if stop_complete is not None and stop_complete != stopped:
                raise ValueError("Declared stop completeness disagrees with the coding sequence")
            stopped = stop_complete
        if protein is not None and translated != protein:
            raise ValueError(f"{orf_id} does not translate to the source protein from offset {start}")
        explicit_events = tuple(recoding_events)
        for event in explicit_events:
            if not isinstance(event, RecodingEvent):
                raise TypeError("recoding_events must contain RecodingEvent instances")
            if event.coding_offset > len(full_coding):
                raise ValueError(f"RecodingEvent coding_offset {event.coding_offset} lies outside {orf_id}")
        layout = rna_layout(rna)
        ordered_blocks = layout_blocks(layout, rna.strand, full_offsets, ordered=True) if layout[0] else ()
        merged_blocks = merge_genomic_ranges(ordered_blocks) if ordered_blocks else ()
        orf = object.__new__(cls)
        orf._set(record=None, transcript=rna, start=start, end=full_offsets[-1] + 1, coding_sequence=full_coding,
                 context=reference, kind="extra_orf", start_complete=start_complete, stop_complete=stopped,
                 annotation_id=orf_id, source_transcript_id=versioned_id(rna), equivalent_ids=(),
                 _blocks=merged_blocks, _ordered_blocks=ordered_blocks, _rna_offsets=full_offsets,
                 _frameshifts=tuple(sorted(normalized_shifts.items())),
                 _recoding_events=explicit_events, _unbounded_circular=unbounded_circular,
                 _source_gene=(rna.gene_id, rna.gene_name), _protein=translated, _orf_type=orf_type,
                 _evidence=evidence if evidence is not None else ORFEvidence(), _source=source,
                 _table=translation_table, _phase=phase)
        if products:
            orf = orf.with_products(products)
        if initiation_features:
            orf = orf.with_initiation_features(initiation_features)
        return orf

    def _set(self, **values):
        for name, value in values.items():
            object.__setattr__(self, name, value)

    @property
    def cdna_interval(self):
        """``(start, end)``, the slice of the transcript sequence this ORF reads."""
        return self.start, self.end

    @property
    def transcript_sequence(self):
        return str(self.transcript.sequence).upper()

    @property
    def genomic_positions(self):
        """Forward-genomic position of every base of the transcript, in RNA order."""
        positions = self.__dict__.get("_positions")
        if positions is None:
            layout = rna_layout(self.transcript)
            positions = tuple(
                p for (a, b) in layout[0]
                for p in (range(a, b + 1) if self.transcript.strand == "+" else range(b, a - 1, -1)))
            object.__setattr__(self, "_positions", positions)
        return positions

    @property
    def initiation_context(self):
        """Up to 9 bases before the start codon and 6 after it, on this transcript.

        An extra ORF on its source's own transcript keeps the source's context.
        Elsewhere, and for an annotated CDS, the flanks are read from this
        transcript, whose 5' sequence can differ from the source's. None when
        the start codon is not complete.
        """
        if "_initiation" not in self.__dict__:
            context = None
            if self.record is not None and self.record.initiation_context is not None and self.on_source_transcript:
                context = self.record.initiation_context
            elif self.start_complete:
                low = max(0, self.start - 9)
                window = str(self.transcript.sequence[low : self.start + 9])
                context = annotate_initiation_context(window, self.start - low)
                layout = self.__dict__.get("_layout") or rna_layout(self.transcript)
                positions = tuple(_layout_position(layout, self.transcript.strand, offset)
                                  for offset in range(low, low + len(context.upstream + context.start_codon
                                                                     + context.downstream))) if layout[0] else ()
                context = replace(context, genomic_positions=positions, start_offset=self.start,
                                  source_transcript_id=versioned_id(self.transcript))
            object.__setattr__(self, "_initiation", context)
        return self.__dict__["_initiation"]

    @property
    def segments(self):
        """Slices of the RNA sequence read in order: two when crossing a circular junction."""
        if self.wraps_junction:
            return (self.start, len(self.transcript.sequence)), (0, self.end)
        return ((self.start, self.end),)

    @property
    def wraps_junction(self):
        """Whether the ORF continues across a circular RNA's junction."""
        return self.end <= self.start

    @property
    def source(self):
        """The ORF's source: catalogue, annotation release or the declared source."""
        return self.model.source if self.record is not None else self.__dict__["_source"]

    @property
    def start_codon(self):
        return self.coding_sequence[:3] if self.start_complete else None

    @property
    def stop_codon(self):
        return self.coding_sequence[-3:] if self.stop_complete else None

    @property
    def decoded_stop_codons(self):
        """``(codon_index, codon, residue)`` for internal stop codons the protein reads through.

        Stops are judged by :attr:`effective_genetic_code` (the ORF's declared
        code when present, otherwise the annotated transcript's resolved
        reference/compartment code). Selenocysteine ``U`` and readthrough
        residues appear here; mitochondrial ``TGA`` tryptophan does not when the
        mitochondrial genetic code is resolved. A fragment read with
        ``at(..., start_complete=False)`` is checked from its first codon. Empty
        when the reading frame or effective genetic code is unknown.
        """
        origin = self._origin
        if origin is None:
            return ()
        code = self.effective_genetic_code
        if code is None:
            return ()
        codons = code.codons
        protein, coding = self.protein_sequence, self.coding_sequence
        first = 1 if self.start_complete else 0  # A complete start codon reads as methionine.
        return tuple((i, coding[origin + 3 * i : origin + 3 * i + 3], protein[i])
                     for i in range(first, len(protein))
                     if origin + 3 * i >= 0 and codons.get(coding[origin + 3 * i : origin + 3 * i + 3]) == "*")

    @property
    def _origin(self):
        """Offset in ``coding_sequence`` of the codon for protein residue 0.

        Negative when an annotated CDS begins with a partial codon, which
        Ensembl translates as ``X``; None when the frame is unknown.
        """
        if "_coding_origin" in self.__dict__:
            return self.__dict__["_coding_origin"]
        if self.start_complete or self.kind != "annotated":
            return self.__dict__.get("_phase", 0)
        if not self.stop_complete:
            return None
        phase = len(self.coding_sequence) % 3
        leading = len(self.protein_sequence) - (len(self.coding_sequence) - phase) // 3 + 1
        return phase - 3 * leading if leading in (0, 1) else None

    @property
    def coding_phase(self):
        """Leading bases before the first complete codon; None if the frame is unknown."""
        origin = self._origin
        return None if origin is None else origin % 3

    @property
    def coding_origin(self):
        """Codon offset for protein residue zero; negative for an annotated leading partial residue."""
        return self._origin

    @property
    def coding_offsets(self):
        """0-based RNA offsets of each base in ``coding_sequence`` in translation order."""
        offsets = self.__dict__.get("_rna_offsets")
        if offsets is not None:
            return offsets
        return tuple(i for a, b in self.segments for i in range(a, b))

    @property
    def coding_positions(self):
        """Genomic positions of the coding interval in translation order, including partial codons."""
        positions = self.genomic_positions
        if not positions:
            return ()
        return tuple(positions[i] for i in self.coding_offsets)

    @property
    def coding_loci(self):
        """``(contig, strand, position)`` tuples for each coding base in translation order.

        Preserves per-segment contig and strand for multi-contig or cross-strand
        fusion :class:`~orfdata.SourceRNA` carriers; empty for unmapped RNAs.
        """
        segments = getattr(self.transcript, "segments", None)
        if segments:
            loci = tuple(
                (seg.contig, seg.strand, pos)
                for seg in segments
                for pos in seg.genomic_positions
            )
            return tuple(loci[i] for i in self.coding_offsets)
        positions = self.coding_positions
        if not positions:
            return ()
        return tuple((self.contig, self.strand, pos) for pos in positions)

    @property
    def frameshifts(self):
        """Declared programmed frameshifts as ``(coding_offset, shift)`` pairs."""
        return self.__dict__.get("_frameshifts", ())

    @property
    def unbounded_circular(self):
        """Whether this ORF traversed a circular RNA once without reaching a stop codon."""
        return bool(self.__dict__.get("_unbounded_circular", False))

    @property
    def products(self):
        """Processed :class:`~orfdata.ProteinProduct` slices attached to this precursor ORF."""
        return self.__dict__.get("_products", ())

    def with_products(self, products):
        """Return a copy of this placement with validated precursor :class:`~orfdata.ProteinProduct` slices."""
        validated = tuple(products)
        for product in validated:
            if not isinstance(product, ProteinProduct):
                raise TypeError("products must contain ProteinProduct instances")
            product.sequence(self)
        cloned = object.__new__(type(self))
        cloned._set(**{**self.__dict__, "_products": validated})
        return cloned

    @property
    def initiation_features(self):
        """Linked :class:`~orfdata.RNAFeature` initiation elements (such as IRESs) on this RNA."""
        return self.__dict__.get("_initiation_features", ())

    def with_initiation_features(self, features):
        """Return a copy of this placement linked to validated :class:`~orfdata.RNAFeature` elements."""
        validated = tuple(features)
        own_id = versioned_id(self.transcript)
        for feature in validated:
            if not isinstance(feature, RNAFeature):
                raise TypeError("initiation_features must contain RNAFeature instances")
            if feature.rna is not self.transcript and versioned_id(feature.rna) != own_id:
                raise ValueError(f"RNAFeature {feature.feature_id} belongs to a different RNA")
        cloned = object.__new__(type(self))
        cloned._set(**{**self.__dict__, "_initiation_features": validated})
        return cloned

    @property
    def translation_table(self):
        """Declared NCBI table ID, or None when the source did not declare one."""
        return self.__dict__.get("_table") if self.model is None else self.model.translation_table

    @property
    def effective_translation_table(self):
        """Effective NCBI table ID for decoding this ORF, or None when unresolved.

        Returns :attr:`translation_table` when declared by the source model or
        annotation. For an annotated CDS without a source declaration, falls
        back to the transcript's resolved reference/compartment table (for
        example NCBI table 2 on vertebrate mitochondria) without silently
        substituting nuclear table 1 when unresolved.
        """
        declared = self.translation_table
        if declared is not None:
            return declared
        if "_effective_table" in self.__dict__:
            return self.__dict__["_effective_table"]
        return getattr(self.transcript, "translation_table", None)

    @property
    def contig(self):
        return self.transcript.contig

    @property
    def strand(self):
        return self.transcript.strand

    @property
    def genome_build(self):
        return self.context.genome_build

    @property
    def taxon_id(self):
        return self.context.taxon_id

    @property
    def reference_context(self):
        return self.context

    @property
    def recoding_events(self):
        """Structured :class:`~orfdata.RecodingEvent` records along this coding path.

        Unifies explicit recoding events (such as ribosome skipping or annotated
        cis-elements), decoded internal stop codons (selenocysteine and
        readthrough), declared programmed frameshifts, Ensembl subcodon introns,
        -1 reread exon junctions, and :class:`~orfdata.RNAEdit` sites inside the
        coding path.
        """
        events = []
        seen = set()
        for event in self.__dict__.get("_recoding_events", ()):
            events.append(event)
            seen.add((event.kind, event.coding_offset))

        origin = self._origin
        positions = self.coding_positions
        offsets = self.coding_offsets
        rna_positions = self.genomic_positions

        if origin is not None:
            for codon_index, codon, residue in self.decoded_stop_codons:
                c_off = origin + 3 * codon_index
                kind = "selenocysteine" if residue == "U" else "stop_readthrough"
                if (kind, c_off) in seen:
                    continue
                g_pos = positions[c_off : c_off + 3] if positions else ()
                events.append(RecodingEvent(
                    kind=kind,
                    coding_offset=c_off,
                    codon_index=codon_index,
                    codon=codon,
                    residue=residue,
                    genomic_positions=g_pos,
                    source=self.source,
                ))
                seen.add((kind, c_off))

        for c_off, shift in self.frameshifts:
            if ("programmed_frameshift", c_off) in seen:
                continue
            g_pos = ()
            if shift < 0 and positions:
                g_pos = positions[c_off : c_off - shift]
            elif shift > 0 and rna_positions and 0 < c_off < len(offsets):
                prev_off = offsets[c_off - 1]
                g_pos = tuple(rna_positions[(prev_off + 1 + k) % len(rna_positions)] for k in range(shift))
            events.append(RecodingEvent(
                kind="programmed_frameshift",
                coding_offset=c_off,
                shift=shift,
                genomic_positions=g_pos,
                source=self.source,
            ))
            seen.add(("programmed_frameshift", c_off))

        for c_off, g_start, g_end, shift in self.subcodon_introns:
            if ("programmed_frameshift", c_off) in seen:
                continue
            events.append(RecodingEvent(
                kind="programmed_frameshift",
                coding_offset=c_off,
                shift=shift,
                genomic_positions=tuple(range(g_start, g_end + 1)),
                source=self.source,
            ))
            seen.add(("programmed_frameshift", c_off))

        for rna_offset, g_pos in getattr(self.transcript, "reread_junctions", ()):
            for c_off, mapped_off in enumerate(offsets):
                if c_off > 0 and mapped_off == rna_offset and ("programmed_frameshift", c_off) not in seen:
                    events.append(RecodingEvent(
                        kind="programmed_frameshift",
                        coding_offset=c_off,
                        shift=-1,
                        genomic_positions=(g_pos,),
                        source=self.source,
                    ))
                    seen.add(("programmed_frameshift", c_off))

        for edit in getattr(self.transcript, "edits", ()):
            for c_off, mapped_off in enumerate(offsets):
                if mapped_off != edit.position or ("rna_editing", c_off) in seen:
                    continue
                codon_index = None if origin is None or c_off < origin else (c_off - origin) // 3
                codon_str, residue = None, None
                if codon_index is not None:
                    codon_start = origin + 3 * codon_index
                    if codon_start + 3 <= len(self.coding_sequence):
                        codon_str = self.coding_sequence[codon_start : codon_start + 3]
                        if codon_index < len(self.protein_sequence):
                            residue = self.protein_sequence[codon_index]
                        elif self.stop_complete and codon_index == len(self.protein_sequence):
                            residue = "*"
                events.append(RecodingEvent(
                    kind="rna_editing",
                    coding_offset=c_off,
                    codon_index=codon_index,
                    codon=codon_str,
                    residue=residue,
                    genomic_positions=(positions[c_off],) if positions else (),
                    source=edit.source,
                    evidence=edit.evidence,
                ))
                seen.add(("rna_editing", c_off))

        return tuple(sorted(events, key=lambda e: (e.coding_offset, e.kind)))

    def recoding_events_at(self, position, *, genome_build, contig=None):
        """Return all :class:`~orfdata.RecodingEvent` records overlapping ``position``."""
        if type(position) is not int or position < 1:
            raise ValueError("position must be a positive integer")
        if genome_build != self.genome_build:
            raise ValueError(f"Expected genome build {self.genome_build}, got {genome_build}")
        status = getattr(self.transcript, "mapping_status", None)
        if status in ("unmapped", "ambiguous"):
            raise ValueError(
                f"Carrier RNA {self.transcript.id!r} has mapping_status={status!r} and no validated unique genomic mapping"
            )
        if contig is not None and self.contig is not None:
            if normalize_contig(contig, self.genome_build) != normalize_contig(self.contig, self.genome_build):
                return ()
        return tuple(e for e in self.recoding_events if position in e.genomic_positions)

    def map_genomic_positions(self, position, *, genome_build, contig=None):
        """Map a 1-based genomic base to every coding offset hitting ``position``.

        Returns one mapping dictionary per occurrence in translation order
        (including both frames for a base reread by a -1 ribosomal frameshift),
        with any overlapping ``recoding_events`` attached. Raises ``ValueError``
        when the carrier RNA has an ``unmapped`` or ``ambiguous`` genomic status,
        or when a multi-contig fusion RNA is queried without ``contig``.
        """
        from dataclasses import asdict

        if type(position) is not int or position < 1:
            raise ValueError("position must be a positive integer")
        if genome_build != self.genome_build:
            raise ValueError(f"Expected genome build {self.genome_build}, got {genome_build}")
        status = getattr(self.transcript, "mapping_status", None)
        if status in ("unmapped", "ambiguous"):
            raise ValueError(
                f"Carrier RNA {self.transcript.id!r} has mapping_status={status!r} and no validated unique genomic mapping"
            )
        if status == "fusion" and self.contig is None:
            if contig is None:
                raise ValueError("Multi-contig fusion RNA requires an explicit contig for genomic position mapping")
            target_contig = normalize_contig(contig, self.genome_build)
            matching_offsets = [
                i for i, (c, _, p) in enumerate(self.coding_loci)
                if p == position and normalize_contig(c, self.genome_build) == target_contig
            ]
        else:
            if contig is not None and self.contig is not None:
                if normalize_contig(contig, self.genome_build) != normalize_contig(self.contig, self.genome_build):
                    return ()
            positions = self.coding_positions
            matching_offsets = [i for i, p in enumerate(positions) if p == position]
        if not matching_offsets:
            return ()
        origin = self.coding_origin
        all_events = self.recoding_events
        coding_len = len(self.coding_sequence)
        results = []
        for offset in matching_offsets:
            index = None if origin is None else (offset - origin) // 3
            codon = None if index is None else origin + 3 * index
            complete = codon is not None and 0 <= codon and codon + 3 <= coding_len
            stop = bool(complete and self.stop_complete and index == len(self.protein_sequence))
            amino = "*" if stop else (self.protein_sequence[index] if complete and index is not None and
                                      0 <= index < len(self.protein_sequence) else None)
            covered = [p for p in self.evidence.peptides if amino is not None and index is not None and any(
                a <= index + 1 <= b for a, b in p.protein_intervals)]
            overlapping = [
                e.to_dict() for e in all_events
                if position in e.genomic_positions
                or e.coding_offset == offset
                or (index is not None and e.codon_index == index)
            ]
            results.append(dict(
                orf_id=self.orf_id,
                genome_build=self.genome_build,
                coding_nucleotide_offset=offset,
                amino_acid_position=None if amino is None or index is None else index + 1,
                reference_amino_acid=amino,
                role=("frame_unknown" if origin is None else "partial_codon" if not complete
                      else "stop_codon" if stop else "start_codon" if index == 0 and self.start_complete
                      else "body"),
                reference_peptides=[asdict(p) for p in covered],
                reference_ms_support=any(p.is_supporting for p in covered),
                recoding_events=overlapping,
                mutant_translation_evidence="not_assessed",
            ))
        return tuple(results)

    def map_genomic_position(self, position, *, genome_build, contig=None):
        """Map a base in this placement; incomplete codons keep explicit unavailable residues."""
        hits = self.map_genomic_positions(position, genome_build=genome_build, contig=contig)
        return hits[0] if hits else None

    def map_products(self, position, *, genome_build, contig=None, cleavage_flank=1):
        """Map a 1-based genomic position onto attached processed :attr:`products`.

        Parameters
        ----------
        position : int
            1-based genomic coordinate.
        genome_build : str
            Expected genome assembly name.
        contig : str, optional
            Contig name (required for multi-contig fusion carriers).
        cleavage_flank : int, default 1
            Number of residues on each side of a cleavage site flagged as
            overlapping a cleavage boundary.

        Returns
        -------
        tuple of dict
            One entry per ``(coding_hit, product)`` overlapping ``position`` or
            within ``cleavage_flank`` residues of a product cleavage site.
        """
        hits = self.map_genomic_positions(position, genome_build=genome_build, contig=contig)
        mapped = []
        for hit in hits:
            aa_pos = hit["amino_acid_position"]
            if aa_pos is None or hit["role"] == "stop_codon":
                continue
            residue_index = aa_pos - 1
            for product in self.products:
                item = product.map_precursor_residue(residue_index, cleavage_flank=cleavage_flank)
                if item is not None:
                    mapped.append(dict(
                        item,
                        precursor_amino_acid_position=aa_pos,
                        reference_amino_acid=hit["reference_amino_acid"],
                        coding_nucleotide_offset=hit["coding_nucleotide_offset"],
                    ))
        return tuple(mapped)

    def map_initiation_position(self, position, *, genome_build):
        """Map this placement's initiation context, when its start is known."""
        return map_initiation_position(self, position, genome_build=genome_build)

    def annotate_initiation_snv(self, position, ref, alt, *, genome_build):
        """Compare this placement's context without inferring a missing genetic code."""
        return annotate_initiation_snv(self, position, ref, alt, genome_build=genome_build)

    @property
    def subcodon_introns(self):
        """``(coding_offset, genomic_start, genomic_end, frame_shift)`` for 1-2 nt gaps in the coding path.

        Ensembl models programmed ribosomal frameshifts, such as OAZ1's, as such
        gaps; they also mark some reference-sequence corrections. ``coding_offset``
        is where the skip falls in the coding sequence.
        """
        forward, found, before = self.transcript.strand == "+", [], 0
        if self.wraps_junction:  # Each side of a circular junction is read separately.
            layout = rna_layout(self.transcript)
            segments = [layout_blocks(layout, self.transcript.strand, range(a, b), ordered=True)
                        for a, b in self.segments]
        else:
            segments = [self.coding_blocks if forward else self.coding_blocks[::-1]]
        for blocks in segments:
            for (a, b), (c, d) in zip(blocks, blocks[1:]):
                before += b - a + 1
                gap = c - b - 1 if forward else a - d - 1
                if gap in (1, 2):
                    found.append((before, b + 1 if forward else d + 1, c - 1 if forward else a - 1,
                                  1 if gap == 1 else -1))
            before += blocks[-1][1] - blocks[-1][0] + 1 if blocks else 0
        return tuple(sorted(found, key=lambda x: x[1]))

    @property
    def cds_relation(self):
        """Where this ORF lies relative to its transcript's own annotated CDS.

        One of ``"annotated_cds"``, ``"upstream"``, ``"upstream_overlapping"``,
        ``"internal"`` (another frame inside the CDS), ``"downstream_overlapping"``,
        ``"downstream"``, ``"N_terminal_extension"``, ``"N_terminal_truncation"``,
        ``"C_terminal_extension"``, ``"C_terminal_truncation"``,
        ``"in_frame_overlapping"``, or ``"no_cds"`` when the transcript has no
        annotated CDS. Computed for the loaded annotation; ``orf_type`` keeps the
        source's own category.
        """
        if "_relation" in self.__dict__:
            return self.__dict__["_relation"]
        relation = None
        if not self.transcript.protein_id:
            relation = "no_cds"
        elif not self.wraps_junction:
            try:
                cds = TranscriptORF.from_annotation(self.transcript, context=self.context)
            except ValueError:
                cds = None
            if cds is not None:
                origin = cds._origin
                relation = _relation(self.start, self.end, cds.start, cds.end,
                                     None if origin is None else cds.start + origin)
        object.__setattr__(self, "_relation", relation)
        return relation

    @property
    def model(self):
        """The source ORF model; None for an annotated CDS."""
        return None if self.record is None else self.record.model

    @property
    def evidence(self):
        """Source evidence; an annotated CDS carries none from orfdata."""
        if self.record is None:
            evidence = self.__dict__.get("_evidence")
            if evidence is None:
                from .catalog import ORFEvidence

                evidence = ORFEvidence()
            return evidence
        return self.record.evidence

    @property
    def protein_sequence(self):
        return self.__dict__["_protein"] if self.record is None else self.model.protein_sequence

    @property
    def genetic_code(self):
        """The ORF's declared NCBI code; modified products must keep using it.

        None for an annotated CDS when the annotation did not declare a
        ``transl_table``; see :attr:`effective_genetic_code` for the resolved
        decoding table.
        """
        if self.record is None:
            table = self.__dict__.get("_table")
            return None if table is None else genetic_code(table)
        return genetic_code(self.model.translation_table)

    @property
    def effective_genetic_code(self):
        """Effective :class:`GeneticCode` for decoding this ORF, or None if unresolved.

        Uses :attr:`effective_translation_table` and fails closed on unsupported
        NCBI table IDs rather than falling back to nuclear table 1.
        """
        table = self.effective_translation_table
        return None if table is None else genetic_code(table)

    @property
    def orf_id(self):
        """The source ORF ID, or the versioned protein ID of an annotated CDS."""
        return self.annotation_id if self.record is None else self.model.orf_id

    id = orf_id

    @property
    def orf_type(self):
        """Source ORF category, kept verbatim; None for an annotated CDS."""
        return self.__dict__.get("_orf_type") if self.record is None else self.model.orf_type

    @property
    def coding_blocks(self):
        """1-based inclusive genomic blocks of the coding path, in ascending order."""
        return self.__dict__["_blocks"]

    @property
    def ordered_coding_blocks(self):
        """1-based inclusive genomic blocks in translation order, without merging reread bases."""
        ordered = self.__dict__.get("_ordered_blocks")
        if ordered is not None:
            return ordered
        blocks = self.coding_blocks
        if not blocks:
            return ()
        if self.wraps_junction:
            layout = self.__dict__.get("_layout") or rna_layout(self.transcript)
            return layout_blocks(layout, self.transcript.strand, self.coding_offsets, ordered=True) if layout[0] else ()
        return blocks if self.strand == "+" else blocks[::-1]

    @property
    def on_source_transcript(self):
        """Whether this is the transcript the ORF's source, or any merged source, defines it on.

        For an ORF lifted from another assembly, the same transcript under the
        version that assembly's annotation gives it counts.
        """
        records = (self.record.members or (self.record,)) if self.record is not None else ()
        if not records:
            return match_transcript_id(self.source_transcript_id, self.transcript) in ("id", "versioned")
        return any(match_transcript_id(r.transcript_id, self.transcript) in (
            ("id", "versioned", "other_version") if getattr(r, "liftover", None) is not None else ("id", "versioned"))
            for r in records)

    @property
    def transcript_id(self):
        return self.transcript.id

    @property
    def gene(self):
        return self.transcript.gene

    @property
    def gene_id(self):
        return self.transcript.gene_id

    @property
    def gene_name(self):
        return self.transcript.gene_name

    @property
    def source_gene_id(self):
        return self.__dict__["_source_gene"][0] if self.record is None else self.model.gene_id

    @property
    def source_gene_name(self):
        return self.__dict__["_source_gene"][1] if self.record is None else self.model.gene_name

    def to_dict(self):
        """Export this placement, including the carrier RNA's contig and strand.

        ``resolved_transcript`` always contains both locus fields; an unmapped
        source RNA keeps its unknown values as ``None``.
        """
        transcript = self.transcript
        genome = transcript.genome
        species = getattr(genome, "species", None)
        result = dict(
            schema="orfdata.transcript_orf.v1",
            kind=self.kind,
            orf_id=self.orf_id,
            equivalent_ids=self.equivalent_ids,
            source_transcript_id=self.source_transcript_id,
            on_source_transcript=self.on_source_transcript,
            model=None if self.model is None else self.model.to_dict(),
            record=None if self.record is None else self.record.to_dict(),
            evidence=self.evidence.to_dict(),
            reference_context=self.context.to_dict(),
            reference_key=self.context.key,
            sequence_fingerprints={
                name: hashlib.sha256(sequence.encode("ascii")).hexdigest()
                for name, sequence in (
                    ("transcript_sha256", self.transcript_sequence),
                    ("coding_sha256", self.coding_sequence),
                    ("protein_sha256", self.protein_sequence),
                )
            },
            resolved_transcript=dict(
                id=transcript.id,
                contig=transcript.contig,
                strand=transcript.strand,
                version=getattr(transcript, "version", None),
                release=getattr(genome, "release", None),
                genome_build=self.context.genome_build,
                species=canonical_species(species) if species else None,
                biotype=getattr(transcript, "biotype", None),
                topology=getattr(transcript, "topology", "linear"),
            ),
            source=self.source,
            source_gene_id=self.source_gene_id,
            source_gene_name=self.source_gene_name,
            orf_type=self.orf_type,
            coding_sequence=self.coding_sequence,
            protein_sequence=self.protein_sequence,
            translation_table=self.translation_table,
            coding_phase=self.coding_phase,
            coding_origin=self._origin,
            start=self.start,
            end=self.end,
            segments=self.segments,
            cdna_interval=self.cdna_interval,
            coding_blocks=self.coding_blocks,
            start_complete=self.start_complete,
            stop_complete=self.stop_complete,
            start_codon=self.start_codon,
            stop_codon=self.stop_codon,
            decoded_stop_codons=self.decoded_stop_codons,
            subcodon_introns=self.subcodon_introns,
            coordinates="0-based-half-open-cdna;1-based-inclusive-genome",
        )
        default_ordered = self.coding_blocks if self.strand == "+" else self.coding_blocks[::-1]
        if self.ordered_coding_blocks and self.ordered_coding_blocks != default_ordered:
            result["ordered_coding_blocks"] = self.ordered_coding_blocks
        if self.frameshifts:
            result["frameshifts"] = self.frameshifts
        explicit_events = self.__dict__.get("_recoding_events", ())
        if explicit_events:
            result["recoding_events"] = [e.to_dict() for e in explicit_events]
        if self.products:
            result["products"] = [p.to_dict() for p in self.products]
        if self.initiation_features:
            result["initiation_features"] = [f.to_dict() for f in self.initiation_features]
        if self.unbounded_circular:
            result["unbounded_circular"] = True
        return result

    @classmethod
    def from_dict(cls, value, transcript):
        """Restore a checked coding placement on an explicitly supplied, possibly archived RNA.

        The complete RNA sequence, reference context, coordinates and protein
        fingerprints must agree. Annotation and source-defined placements keep
        ``record=None``; no catalogue observation is fabricated during replay.
        Legacy v1 exports without carrier locus fields remain readable; when
        present, those fields must match the explicitly supplied RNA.
        """
        from .catalog import ORFEvidence, _record

        if value.get("schema") != "orfdata.transcript_orf.v1":
            raise ValueError("Unsupported transcript ORF snapshot schema")
        context = ReferenceContext(**value["reference_context"])
        if value["reference_key"] != context.key:
            raise ValueError("Transcript ORF snapshot reference key disagrees")
        source_context = getattr(transcript, "reference", None)
        if isinstance(source_context, ReferenceContext):
            if source_context.key != context.key:
                raise ValueError("Transcript ORF snapshot reference mismatch")
        else:
            ReferenceContext.from_genome(transcript.genome, context=context)
        resolved = value["resolved_transcript"]
        if (transcript.id != resolved["id"]
                or getattr(transcript, "version", None) != resolved["version"]):
            raise ValueError("Transcript ORF snapshot transcript identity mismatch")
        for field in ("contig", "strand"):
            if field in resolved and resolved[field] != getattr(transcript, field):
                raise ValueError(f"Transcript ORF snapshot carrier {field} mismatch")
        products = tuple(ProteinProduct.from_dict(p) for p in value.get("products", ()))
        initiation_features = tuple(RNAFeature.from_dict(f, transcript) for f in value.get("initiation_features", ()))
        if value.get("record") is not None:
            restored = cls(_record(value["record"]), transcript, context=context, any_transcript=True)
            if products:
                restored = restored.with_products(products)
            if initiation_features:
                restored = restored.with_initiation_features(initiation_features)
        else:
            if value.get("model") is not None:
                raise ValueError("Transcript ORF snapshot lacks its catalogue record")
            if value["kind"] not in ("annotated", "extra_orf"):
                raise ValueError("Unknown transcript ORF kind")
            for name in ("start_complete", "stop_complete"):
                boundary = value[name]
                if boundary is not None and type(boundary) is not bool:
                    raise ValueError(f"{name} must be True, False or None")
            start, end = value["start"], value["end"]
            size = len(transcript.sequence)
            if (type(start) is not int or type(end) is not int
                    or not 0 <= start < size or not 0 < end <= size):
                raise ValueError("Transcript ORF snapshot coding interval is outside its RNA")
            if end <= start and getattr(transcript, "topology", "linear") != "circular":
                raise ValueError("Only a circular RNA can have a wrapped coding interval")
            origin = value["coding_origin"]
            if origin is not None and (type(origin) is not int or not -2 <= origin <= 2):
                raise ValueError("Transcript ORF snapshot has an invalid coding origin")
            frameshifts = tuple((int(o), int(s)) for o, s in value.get("frameshifts", ()))
            explicit_recoding = tuple(RecodingEvent.from_dict(e) for e in value.get("recoding_events", ()))
            restored = object.__new__(cls)
            restored._set(record=None, transcript=transcript, context=context,
                          kind=value["kind"], start=start, end=end,
                          coding_sequence=value["coding_sequence"], _protein=value["protein_sequence"],
                          start_complete=value["start_complete"], stop_complete=value["stop_complete"],
                          annotation_id=value["orf_id"], source_transcript_id=value["source_transcript_id"],
                          equivalent_ids=tuple(value["equivalent_ids"]),
                          _source=value["source"], _source_gene=(value["source_gene_id"], value["source_gene_name"]),
                          _orf_type=value["orf_type"], _table=value["translation_table"],
                          _coding_origin=origin, _evidence=ORFEvidence.from_dict(value["evidence"]),
                          _blocks=tuple(tuple(b) for b in value["coding_blocks"]), _layout=rna_layout(transcript))
            if not frameshifts:
                coding = "".join(restored.transcript_sequence[a:b] for a, b in restored.segments)
                if coding != restored.coding_sequence:
                    raise ValueError("Transcript ORF snapshot coding sequence differs from its RNA")
                offsets = [i for a, b in restored.segments for i in range(a, b)]
                restored_layout = restored.__dict__["_layout"]
                blocks = (layout_blocks(restored_layout, transcript.strand, offsets)
                          if restored_layout[0] else ())
                if blocks != restored.coding_blocks:
                    raise ValueError("Transcript ORF snapshot coding path differs from its RNA")
            else:
                coding = restored.coding_sequence
            if restored.kind == "extra_orf":
                # Replay the source-defined translation rather than trusting a
                # mutually consistent set of exported phase/protein fields.
                restored = cls.at(
                    transcript, start, end=None if getattr(transcript, "topology", "linear") == "circular" else end,
                    phase=value["coding_phase"], orf_id=value["orf_id"], source=value["source"],
                    protein=value["protein_sequence"], start_codon=value["start_codon"],
                    recoded={index: residue for index, _, residue in value["decoded_stop_codons"]},
                    translation_table=value["translation_table"], orf_type=value["orf_type"],
                    evidence=ORFEvidence.from_dict(value["evidence"]), context=context,
                    start_complete=value["start_complete"], stop_complete=value["stop_complete"],
                    frameshifts=frameshifts or None, recoding_events=explicit_recoding,
                    products=products, initiation_features=initiation_features)
            else:
                if ((restored.start_complete and origin != 0)
                        or (restored.stop_complete and origin != len(coding) - 3 * (len(restored.protein_sequence) + 1))):
                    raise ValueError("Transcript ORF snapshot coding phase contradicts its annotated boundaries")
                if products:
                    restored = restored.with_products(products)
                if initiation_features:
                    restored = restored.with_initiation_features(initiation_features)
        exported = restored.to_dict()
        # Before 0.42.1, v1 snapshots did not include the carrier's locus.
        # Only absent fields are optional: an explicit null still must agree.
        for field in ("contig", "strand"):
            if field not in resolved:
                exported["resolved_transcript"].pop(field)
        if json.dumps(exported, sort_keys=True) != json.dumps(value, sort_keys=True):
            raise ValueError("Transcript ORF snapshot does not round-trip to its source definition")
        return restored


def _relation(start, end, cds_start, cds_end, frame):
    """``frame`` is any slice offset in the CDS's reading frame, or None if unknown."""
    if (start, end) == (cds_start, cds_end):
        return "annotated_cds"
    if end <= cds_start:
        return "upstream"
    if start >= cds_end:
        return "downstream"
    if frame is None:
        return None
    if (start - frame) % 3 == 0:
        if end == cds_end:
            return "N_terminal_extension" if start < cds_start else "N_terminal_truncation"
        if start == cds_start:
            return "C_terminal_extension" if end > cds_end else "C_terminal_truncation"
        return "in_frame_overlapping"
    if start < cds_start:
        return "upstream_overlapping"
    return "internal" if end <= cds_end else "downstream_overlapping"


def merge_genomic_ranges(ranges):
    """Sort and merge adjacent or overlapping 1-based inclusive genomic ranges.

    Parameters
    ----------
    ranges : iterable of (int, int)
        1-based inclusive ``(start, end)`` genomic intervals.

    Returns
    -------
    tuple of (int, int)
        Sorted, non-overlapping, non-adjacent merged intervals.
    """
    merged = []
    for a, b in sorted(ranges):
        if merged and a <= merged[-1][1] + 1:
            merged[-1][1] = max(merged[-1][1], b)
        else:
            merged.append([a, b])
    return tuple(tuple(x) for x in merged)


def versioned_id(feature):
    """Return ``feature.versioned_id`` when present, otherwise ``feature.id``.

    Parameters
    ----------
    feature : object
        Transcript or annotation feature exposing ``id`` and optionally
        ``versioned_id``.

    Returns
    -------
    str
        Versioned identifier string when available, else the base identifier.
    """
    return str(getattr(feature, "versioned_id", None) or feature.id)


# The original name; Varcode and Isovar import it.
ReferenceORF = TranscriptORF
