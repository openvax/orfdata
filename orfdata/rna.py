"""Source-defined RNAs, RNA features such as IRESs, recoding events, and processed protein products.

All RNA coordinates are Python slices into the RNA's spliced sequence, and all
protein coordinates are Python slices into the protein sequence. Genomic blocks
are 1-based and inclusive.
"""

import json
from dataclasses import dataclass
from functools import lru_cache
from importlib.resources import files
from typing import Any, Optional

from .reference import ReferenceContext

IRES = ("internal_ribosome_entry_site", "SO:0000243")
_TOPOLOGIES = ("linear", "circular")
_MAPPING_STATUSES = ("mapped", "ambiguous", "unmapped", "fusion")
_RECODING_KINDS = (
    "stop_readthrough",
    "selenocysteine",
    "programmed_frameshift",
    "ribosome_skipping",
    "rna_editing",
)
_FEATURE_EVIDENCE_KINDS = (
    "endogenous_translation",
    "annotated_cds_support",
    "reporter_only",
    "sequence_family_match",
)
_BASES = frozenset("ACGT")


@dataclass(frozen=True)
class GenomicSegment:
    """One 1-based inclusive genomic block contributing sequence to a :class:`SourceRNA`.

    Segments preserve per-block contig, strand, and contributing gene/transcript
    provenance so multi-gene, readthrough, retained-intron, and chimeric fusion
    RNAs can be represented without fabricating an Ensembl transcript identity.
    """

    contig: str
    strand: str
    start: int
    end: int
    gene_id: Optional[str] = None
    gene_name: Optional[str] = None
    transcript_id: Optional[str] = None

    def __post_init__(self):
        if not isinstance(self.contig, str) or not self.contig.strip():
            raise ValueError("A GenomicSegment requires a nonempty contig name")
        if self.strand not in ("+", "-"):
            raise ValueError("A GenomicSegment strand must be '+' or '-'")
        if type(self.start) is not int or type(self.end) is not int or self.start < 1 or self.end < self.start:
            raise ValueError("GenomicSegment coordinates must be 1-based inclusive integers")

    @property
    def length(self) -> int:
        """Number of bases spanned by this segment."""
        return self.end - self.start + 1

    @property
    def genomic_positions(self) -> tuple[int, ...]:
        """1-based genomic coordinates in 5'-to-3' RNA order."""
        if self.strand == "+":
            return tuple(range(self.start, self.end + 1))
        return tuple(range(self.end, self.start - 1, -1))

    def to_dict(self) -> dict[str, Any]:
        """Serialize this genomic segment to a JSON-compatible dictionary."""
        return {
            "contig": self.contig,
            "strand": self.strand,
            "start": self.start,
            "end": self.end,
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "transcript_id": self.transcript_id,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "GenomicSegment":
        """Restore a :class:`GenomicSegment` from :meth:`to_dict` output."""
        return cls(
            contig=data["contig"],
            strand=data["strand"],
            start=data["start"],
            end=data["end"],
            gene_id=data.get("gene_id"),
            gene_name=data.get("gene_name"),
            transcript_id=data.get("transcript_id"),
        )


@dataclass(frozen=True)
class RNAEdit:
    """One post-transcriptional base edit on a :class:`SourceRNA`.

    Keeps genomic reference bases and edited RNA bases distinct with explicit
    provenance rather than overriding an organism's genetic code table.
    """

    position: int
    reference_base: str
    edited_base: str
    source: str
    evidence: str = ""
    kind: str = "substitution"

    def __post_init__(self):
        ref = str(self.reference_base).upper().replace("U", "T")
        edited = str(self.edited_base).upper().replace("U", "T")
        object.__setattr__(self, "reference_base", ref)
        object.__setattr__(self, "edited_base", edited)
        if type(self.position) is not int or self.position < 0:
            raise ValueError("RNAEdit position must be a nonnegative integer RNA offset")
        if len(ref) != 1 or ref not in _BASES or len(edited) != 1 or edited not in _BASES:
            raise ValueError("RNAEdit reference_base and edited_base must be single A/C/G/T bases")
        if ref == edited:
            raise ValueError("RNAEdit reference_base and edited_base must differ")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("RNAEdit requires a nonempty source")

    def to_dict(self) -> dict[str, Any]:
        """Serialize this RNA edit to a JSON-compatible dictionary."""
        return {
            "position": self.position,
            "reference_base": self.reference_base,
            "edited_base": self.edited_base,
            "source": self.source,
            "evidence": self.evidence,
            "kind": self.kind,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "RNAEdit":
        """Restore an :class:`RNAEdit` from :meth:`to_dict` output."""
        return cls(
            position=data["position"],
            reference_base=data["reference_base"],
            edited_base=data["edited_base"],
            source=data["source"],
            evidence=data.get("evidence", ""),
            kind=data.get("kind", "substitution"),
        )


@dataclass(frozen=True)
class RecodingEvent:
    """A source-defined translational recoding, frameshift, editing, or skipping event.

    Preserves reference recoding parameters separately from patient variants so
    downstream variant-effect predictors can distinguish ordinary coding changes
    from overlap with a recoding or ribosome-skipping site.
    """

    kind: str
    coding_offset: int
    shift: int = 0
    codon_index: Optional[int] = None
    codon: Optional[str] = None
    residue: Optional[str] = None
    genomic_positions: tuple[int, ...] = ()
    cis_element: Optional[str] = None
    source: str = ""
    evidence: str = ""

    def __post_init__(self):
        if self.kind not in _RECODING_KINDS:
            raise ValueError(f"RecodingEvent kind must be one of {_RECODING_KINDS}")
        if type(self.coding_offset) is not int or self.coding_offset < 0:
            raise ValueError("RecodingEvent coding_offset must be a nonnegative integer")
        if type(self.shift) is not int or self.shift not in (-2, -1, 0, 1, 2):
            raise ValueError("RecodingEvent shift must be -2, -1, 0, +1, or +2")
        if self.codon_index is not None and (type(self.codon_index) is not int or self.codon_index < 0):
            raise ValueError("RecodingEvent codon_index must be a nonnegative integer or None")
        positions = tuple(int(p) for p in self.genomic_positions)
        if any(p < 1 for p in positions):
            raise ValueError("RecodingEvent genomic_positions must be 1-based positive integers")
        object.__setattr__(self, "genomic_positions", positions)

    def to_dict(self) -> dict[str, Any]:
        """Serialize this recoding event to a JSON-compatible dictionary."""
        return {
            "kind": self.kind,
            "coding_offset": self.coding_offset,
            "shift": self.shift,
            "codon_index": self.codon_index,
            "codon": self.codon,
            "residue": self.residue,
            "genomic_positions": list(self.genomic_positions),
            "cis_element": self.cis_element,
            "source": self.source,
            "evidence": self.evidence,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "RecodingEvent":
        """Restore a :class:`RecodingEvent` from :meth:`to_dict` output."""
        return cls(
            kind=data["kind"],
            coding_offset=data["coding_offset"],
            shift=data.get("shift", 0),
            codon_index=data.get("codon_index"),
            codon=data.get("codon"),
            residue=data.get("residue"),
            genomic_positions=tuple(data.get("genomic_positions", ())),
            cis_element=data.get("cis_element"),
            source=data.get("source", ""),
            evidence=data.get("evidence", ""),
        )


@dataclass(frozen=True)
class SourceRNA:
    """An RNA defined by a source rather than by the loaded annotation.

    Use it for a circular RNA, a novel or retired transcript, a retained-intron
    or fusion transcript, an edited RNA, or a sequence-only reference. ``exons``
    are 1-based inclusive genomic blocks in RNA order on one contig/strand that
    cover the sequence exactly once; ``genomic_segments`` generalizes this to
    multi-gene, cross-strand, or multi-contig RNAs. A circular RNA's junction
    joins its last base to its first. ``related_transcript_ids`` and
    ``related_gene_ids`` name compatible annotated features without inventing
    an Ensembl transcript identity.

    A block follows the previous one in the strand's direction and may share its
    boundary base, as a -1 ribosomal frameshift rereads one. On a circular
    contig (``contig_length`` is its size) a block may also continue across the
    origin, from the contig's last base to its first on the plus strand, or from
    its first to its last on the minus strand.
    """

    id: str
    sequence: str
    reference: ReferenceContext
    source: str
    topology: str = "linear"
    contig: Optional[str] = None
    strand: Optional[str] = None
    exons: tuple = ()
    gene_id: Optional[str] = None
    gene_name: Optional[str] = None
    biotype: Optional[str] = None
    related_transcript_ids: tuple = ()
    contig_length: Optional[int] = None
    host_gene_id: Optional[str] = None
    related_gene_ids: tuple = ()
    genomic_segments: tuple = ()
    edits: tuple = ()
    mapping_status: Optional[str] = None
    origin_label: Optional[str] = None

    def __post_init__(self):
        object.__setattr__(self, "sequence", str(self.sequence).upper())
        object.__setattr__(self, "exons", tuple(tuple(e) for e in self.exons))
        object.__setattr__(self, "related_transcript_ids", tuple(self.related_transcript_ids))
        object.__setattr__(self, "related_gene_ids", tuple(self.related_gene_ids))
        object.__setattr__(self, "genomic_segments", tuple(self.genomic_segments))
        object.__setattr__(self, "edits", tuple(self.edits))
        if not self.id or not self.source or not self.sequence or set(self.sequence) - set("ACGTN"):
            raise ValueError("A source RNA needs an ID, a source and an A/C/G/T/N sequence")
        if not isinstance(self.reference, ReferenceContext):
            raise TypeError("A source RNA needs a ReferenceContext")
        if self.topology not in _TOPOLOGIES:
            raise ValueError(f"topology must be one of {_TOPOLOGIES}")
        if self.exons and self.genomic_segments:
            raise ValueError("Supply either exons or genomic_segments, not both")
        if self.exons:
            if self.strand not in ("+", "-") or not self.contig:
                raise ValueError("Genomic exons need a contig and strand")
            if any(a < 1 or b < a for a, b in self.exons):
                raise ValueError("Exons are 1-based inclusive blocks")
            if self.contig_length is not None and max(b for _, b in self.exons) > self.contig_length:
                raise ValueError("Exons lie beyond the end of the contig")
            if not all(self._follows(*before, *after) for before, after in zip(self.exons, self.exons[1:])):
                raise ValueError("Exons must be in RNA order along the strand, sharing at most one base")
            if sum(b - a + 1 for a, b in self.exons) != len(self.sequence):
                raise ValueError("Exons must cover the RNA sequence exactly once")
        if self.genomic_segments:
            if not all(isinstance(seg, GenomicSegment) for seg in self.genomic_segments):
                raise TypeError("genomic_segments must contain GenomicSegment instances")
            if sum(seg.length for seg in self.genomic_segments) != len(self.sequence):
                raise ValueError("genomic_segments must cover the RNA sequence exactly once")
        seen_edits = set()
        for edit in self.edits:
            if not isinstance(edit, RNAEdit):
                raise TypeError("edits must contain RNAEdit instances")
            if edit.position >= len(self.sequence):
                raise ValueError(f"RNAEdit position {edit.position} lies outside {self.id}")
            if edit.position in seen_edits:
                raise ValueError(f"Duplicate RNAEdit at position {edit.position}")
            if self.sequence[edit.position] != edit.edited_base:
                raise ValueError(
                    f"RNAEdit at {edit.position} declares edited base {edit.edited_base}, "
                    f"but sequence has {self.sequence[edit.position]}"
                )
            seen_edits.add(edit.position)
        status = self.mapping_status
        if status is None:
            if not self.exons and not self.genomic_segments:
                status = "unmapped"
            elif self.genomic_segments and len({(s.contig, s.strand) for s in self.genomic_segments}) > 1:
                status = "fusion"
            else:
                status = "mapped"
        if status not in _MAPPING_STATUSES:
            raise ValueError(f"mapping_status must be one of {_MAPPING_STATUSES}")
        if status == "unmapped" and (self.exons or self.genomic_segments):
            raise ValueError("An unmapped SourceRNA cannot carry genomic exons or segments")
        object.__setattr__(self, "mapping_status", status)

    def _follows(self, start, end, next_start, next_end):
        """Whether a block can come right after another in RNA order."""
        last = self.contig_length
        if self.strand == "+":
            return next_start >= end or (end == last and next_start == 1)
        return next_end <= start or (start == 1 and next_end == last)

    @property
    def versioned_id(self):
        return self.id

    @property
    def name(self):
        return self.id

    @property
    def transcript_id(self):
        return self.id

    @property
    def genome(self):
        return None

    @property
    def gene(self):
        return None

    @property
    def protein_id(self):
        return None

    @property
    def segments(self) -> tuple[GenomicSegment, ...]:
        """Ordered :class:`GenomicSegment` blocks covering this RNA, or empty when unmapped."""
        if self.genomic_segments:
            return self.genomic_segments
        if self.exons and self.contig is not None and self.strand is not None:
            return tuple(
                GenomicSegment(
                    self.contig,
                    self.strand,
                    a,
                    b,
                    gene_id=self.gene_id,
                    gene_name=self.gene_name,
                    transcript_id=self.related_transcript_ids[0] if len(self.related_transcript_ids) == 1 else None,
                )
                for a, b in self.exons
            )
        return ()

    @property
    def reference_sequence(self) -> str:
        """Unedited reference RNA sequence with any :attr:`edits` reverted to genomic bases."""
        if not self.edits:
            return self.sequence
        chars = list(self.sequence)
        for edit in self.edits:
            chars[edit.position] = edit.reference_base
        return "".join(chars)

    @property
    def reread_junctions(self) -> tuple[tuple[int, int], ...]:
        """``(rna_offset, genomic_position)`` pairs where consecutive exons reread one boundary base."""
        if not self.exons or self.strand not in ("+", "-"):
            return ()
        found = []
        offset = 0
        for (a, b), (c, d) in zip(self.exons, self.exons[1:]):
            offset += b - a + 1
            if self.strand == "+" and b == c:
                found.append((offset, b))
            elif self.strand == "-" and a == d:
                found.append((offset, a))
        return tuple(found)

    @property
    def layout(self):
        """Exons in RNA order, their offsets in the sequence, and its length.

        Multi-contig or cross-strand fusions return empty exons here; inspect
        :attr:`segments` and :meth:`map_genomic_position` for per-segment
        coordinates.
        """
        if self.exons:
            offsets, total = [], 0
            for a, b in self.exons:
                offsets.append(total)
                total += b - a + 1
            return self.exons, tuple(offsets), len(self.sequence)
        if self.genomic_segments and len({(s.contig, s.strand) for s in self.genomic_segments}) == 1:
            exons = tuple((s.start, s.end) for s in self.genomic_segments)
            offsets, total = [], 0
            for a, b in exons:
                offsets.append(total)
                total += b - a + 1
            return exons, tuple(offsets), len(self.sequence)
        return (), (), len(self.sequence)

    def map_genomic_position(self, contig: str, position: int) -> tuple[int, ...]:
        """Return all 0-based RNA offsets corresponding to ``(contig, position)``.

        Parameters
        ----------
        contig : str
            Chromosome or contig name (normalized against ``reference.genome_build``).
        position : int
            1-based genomic coordinate.

        Returns
        -------
        tuple of int
            All 0-based offsets in :attr:`sequence` mapped to ``(contig, position)``.
            A base reread by a -1 ribosomal frameshift or duplicated across fusion
            segments returns every affected offset in RNA order.

        Raises
        ------
        ValueError
            If this RNA has no validated genomic mapping or ``position < 1``.
        """
        from .model import normalize_contig

        if type(position) is not int or position < 1:
            raise ValueError("position must be a positive integer")
        if self.mapping_status in ("unmapped", "ambiguous") or not self.segments:
            raise ValueError(
                f"SourceRNA {self.id!r} has mapping_status={self.mapping_status!r} and no validated unique genomic mapping"
            )
        target_contig = normalize_contig(contig, self.reference.genome_build)
        hits = []
        offset = 0
        for seg in self.segments:
            if normalize_contig(seg.contig, self.reference.genome_build) == target_contig and seg.start <= position <= seg.end:
                local = position - seg.start if seg.strand == "+" else seg.end - position
                hits.append(offset + local)
            offset += seg.length
        return tuple(hits)

    def linearize(self, origin: int = 0) -> tuple[str, tuple[int, ...]]:
        """Return a linearized sequence from ``origin`` paired with reversible RNA offsets.

        Parameters
        ----------
        origin : int, default 0
            0-based offset on this RNA where the linearized representation begins.
            Must be ``0`` for a linear RNA; any valid RNA offset for a circular RNA.

        Returns
        -------
        tuple of (str, tuple of int)
            ``(sequence, original_offsets)`` such that
            ``sequence[i] == self.sequence[original_offsets[i]]`` for every index ``i``.
        """
        size = len(self.sequence)
        if type(origin) is not int or not 0 <= origin < size:
            raise ValueError(f"origin must be a 0-based offset within {self.id}")
        if self.topology != "circular":
            if origin != 0:
                raise ValueError("A linear SourceRNA can only be linearized at origin=0")
            return self.sequence, tuple(range(size))
        offsets = tuple((origin + i) % size for i in range(size))
        rotated = self.sequence[origin:] + self.sequence[:origin]
        return rotated, offsets

    @classmethod
    def from_transcript(cls, transcript, start, end, *, id, source, topology="linear", context=None,
                        biotype=None, origin_label=None):
        """The slice ``transcript.sequence[start:end]`` as a source RNA.

        For example a circular RNA formed by back-splicing exons that are
        consecutive in an annotated transcript. Its genomic exons follow from
        the transcript's, and the transcript is recorded as related.
        """
        from .model import exon_layout, layout_blocks, versioned_id

        if not 0 <= start < end <= len(transcript.sequence):
            raise ValueError("The slice must lie within the transcript sequence")
        reference = ReferenceContext.from_genome(transcript.genome, context=context)
        blocks = layout_blocks(exon_layout(transcript), transcript.strand, range(start, end), ordered=True)
        gene_id = getattr(transcript, "gene_id", None)
        related_genes = (gene_id,) if gene_id else ()
        return cls(
            id, str(transcript.sequence)[start:end], reference, source, topology, transcript.contig,
            transcript.strand, blocks, gene_id, transcript.gene_name or None, biotype,
            (versioned_id(transcript),), host_gene_id=gene_id, related_gene_ids=related_genes,
            origin_label=origin_label,
        )

    @classmethod
    def from_retained_intron(cls, transcript, intron_index, intron_sequence, *, id, source,
                             context=None, biotype="retained_intron"):
        """Construct a retained-intron :class:`SourceRNA` from a transcript and intron bases.

        Parameters
        ----------
        transcript : object
            Annotated PyEnsembl transcript with exons and sequence.
        intron_index : int
            0-based index of the retained intron in transcript order (between
            exon ``intron_index`` and exon ``intron_index + 1``).
        intron_sequence : str
            Spliced-orientation (5'-to-3' RNA sense) nucleotide sequence of the
            retained intron; length must match the exact genomic intron span.
        id : str
            Source identifier for the retained-intron RNA.
        source : str
            Source provenance string.
        context : ReferenceContext, optional
            Explicit reference context checked against ``transcript.genome``.
        biotype : str, default ``"retained_intron"``
            Biotype label for the resulting :class:`SourceRNA`.

        Returns
        -------
        SourceRNA
            Linear source RNA with the flanking exons merged across the retained
            intron and the parent transcript recorded in ``related_transcript_ids``.
        """
        from .model import exon_layout, versioned_id

        exons, offsets, _ = exon_layout(transcript)
        if type(intron_index) is not int or not 0 <= intron_index < len(exons) - 1:
            raise ValueError(f"intron_index must be between 0 and {len(exons) - 2}")
        first_exon, second_exon = exons[intron_index], exons[intron_index + 1]
        if transcript.strand == "+":
            intron_len = second_exon[0] - first_exon[1] - 1
            merged = (first_exon[0], second_exon[1])
        else:
            intron_len = first_exon[0] - second_exon[1] - 1
            merged = (second_exon[0], first_exon[1])
        intron_bases = str(intron_sequence).upper().replace("U", "T")
        if len(intron_bases) != intron_len:
            raise ValueError(
                f"Retained intron sequence length {len(intron_bases)} disagrees with genomic intron length {intron_len}"
            )
        insert_at = offsets[intron_index + 1]
        seq = str(transcript.sequence).upper()
        full_seq = seq[:insert_at] + intron_bases + seq[insert_at:]
        new_exons = tuple(exons[:intron_index]) + (merged,) + tuple(exons[intron_index + 2 :])
        reference = ReferenceContext.from_genome(transcript.genome, context=context)
        gene_id = getattr(transcript, "gene_id", None)
        return cls(
            id, full_seq, reference, source, "linear", transcript.contig, transcript.strand,
            new_exons, gene_id, transcript.gene_name or None, biotype, (versioned_id(transcript),),
            host_gene_id=gene_id, related_gene_ids=(gene_id,) if gene_id else (),
        )

    @classmethod
    def from_segments(cls, segments, sequence, reference, *, id, source, topology="linear",
                      biotype=None, host_gene_id=None, related_gene_ids=None,
                      related_transcript_ids=None, edits=(), mapping_status=None, origin_label=None):
        """Construct a :class:`SourceRNA` from explicit ordered :class:`GenomicSegment` blocks."""
        segs = tuple(segments)
        if not segs:
            raise ValueError("from_segments requires at least one GenomicSegment")
        genes = tuple(dict.fromkeys(s.gene_id for s in segs if s.gene_id))
        transcripts = tuple(dict.fromkeys(s.transcript_id for s in segs if s.transcript_id))
        contigs = {s.contig for s in segs}
        strands = {s.strand for s in segs}
        single_contig = next(iter(contigs)) if len(contigs) == 1 else None
        single_strand = next(iter(strands)) if len(strands) == 1 else None
        return cls(
            id=id,
            sequence=sequence,
            reference=reference,
            source=source,
            topology=topology,
            contig=single_contig,
            strand=single_strand,
            gene_id=host_gene_id if host_gene_id is not None else (genes[0] if len(genes) == 1 else None),
            gene_name=segs[0].gene_name if len(genes) == 1 else None,
            biotype=biotype,
            related_transcript_ids=transcripts if related_transcript_ids is None else tuple(related_transcript_ids),
            host_gene_id=host_gene_id,
            related_gene_ids=genes if related_gene_ids is None else tuple(related_gene_ids),
            genomic_segments=segs,
            edits=tuple(edits),
            mapping_status=mapping_status,
            origin_label=origin_label,
        )

    def to_dict(self) -> dict[str, Any]:
        """Serialize this :class:`SourceRNA` losslessly to a JSON-compatible dictionary."""
        return {
            "schema": "orfdata.source_rna.v1",
            "id": self.id,
            "sequence": self.sequence,
            "reference": self.reference.to_dict(),
            "source": self.source,
            "topology": self.topology,
            "contig": self.contig,
            "strand": self.strand,
            "exons": [list(e) for e in self.exons],
            "gene_id": self.gene_id,
            "gene_name": self.gene_name,
            "biotype": self.biotype,
            "related_transcript_ids": list(self.related_transcript_ids),
            "contig_length": self.contig_length,
            "host_gene_id": self.host_gene_id,
            "related_gene_ids": list(self.related_gene_ids),
            "genomic_segments": [s.to_dict() for s in self.genomic_segments],
            "edits": [e.to_dict() for e in self.edits],
            "mapping_status": self.mapping_status,
            "origin_label": self.origin_label,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "SourceRNA":
        """Restore a :class:`SourceRNA` from :meth:`to_dict` output."""
        if data.get("schema") != "orfdata.source_rna.v1":
            raise ValueError("Unsupported SourceRNA schema")
        return cls(
            id=data["id"],
            sequence=data["sequence"],
            reference=ReferenceContext(**data["reference"]),
            source=data["source"],
            topology=data.get("topology", "linear"),
            contig=data.get("contig"),
            strand=data.get("strand"),
            exons=tuple(tuple(e) for e in data.get("exons", ())),
            gene_id=data.get("gene_id"),
            gene_name=data.get("gene_name"),
            biotype=data.get("biotype"),
            related_transcript_ids=tuple(data.get("related_transcript_ids", ())),
            contig_length=data.get("contig_length"),
            host_gene_id=data.get("host_gene_id"),
            related_gene_ids=tuple(data.get("related_gene_ids", ())),
            genomic_segments=tuple(GenomicSegment.from_dict(s) for s in data.get("genomic_segments", ())),
            edits=tuple(RNAEdit.from_dict(e) for e in data.get("edits", ())),
            mapping_status=data.get("mapping_status"),
            origin_label=data.get("origin_label"),
        )


@dataclass(frozen=True)
class RNAFeature:
    """A source-defined element of an RNA, such as an IRES.

    ``start`` and ``end`` slice the RNA's sequence. ``kind`` and ``so_term``
    name the Sequence Ontology type, for example ``IRES``. ``evidence`` says
    what the source establishes; ``evidence_kind`` distinguishes endogenous
    translation support, annotated CDS support, reporter-only assays, and
    sequence-family matches. ``linked_orf_ids`` lists ORFs the source reports
    this element initiating; none is inferred.
    """

    feature_id: str
    kind: str
    so_term: Optional[str]
    rna: Any
    start: int
    end: int
    source: str
    evidence: str = ""
    linked_orf_ids: tuple = ()
    evidence_kind: str = "sequence_family_match"
    assay_type: Optional[str] = None
    condition: Optional[str] = None
    publication: Optional[str] = None
    minimal_span: Optional[tuple[int, int]] = None

    def __post_init__(self):
        if not 0 <= self.start < self.end <= len(self.rna.sequence):
            raise ValueError("A feature must be a non-empty slice of its RNA's sequence")
        if self.evidence_kind not in _FEATURE_EVIDENCE_KINDS:
            raise ValueError(f"evidence_kind must be one of {_FEATURE_EVIDENCE_KINDS}")
        object.__setattr__(self, "linked_orf_ids", tuple(self.linked_orf_ids))
        if self.evidence_kind == "reporter_only" and self.linked_orf_ids:
            raise ValueError("A reporter_only RNAFeature must not link to endogenous ORF IDs")
        if self.minimal_span is not None:
            m_start, m_end = self.minimal_span
            if (type(m_start) is not int or type(m_end) is not int
                    or not self.start <= m_start < m_end <= self.end):
                raise ValueError("minimal_span must be a non-empty slice inside (start, end)")
            object.__setattr__(self, "minimal_span", (m_start, m_end))

    @classmethod
    def find(cls, rna, element_sequence, *, feature_id, kind, so_term, source, evidence="",
             linked_orf_ids=(), evidence_kind="sequence_family_match",
             assay_type=None, condition=None, publication=None, minimal_span=None):
        """Place an element at its one exact occurrence in the RNA's sequence.

        Raises when the sequence occurs nowhere or more than once, rather than
        guessing a location.
        """
        target = str(element_sequence).upper().replace("U", "T")
        sequence = str(rna.sequence).upper()
        start = sequence.find(target)
        if start < 0:
            raise ValueError(f"{feature_id} does not occur in {rna.id}")
        if sequence.find(target, start + 1) >= 0:
            raise ValueError(f"{feature_id} occurs more than once in {rna.id}")
        return cls(
            feature_id, kind, so_term, rna, start, start + len(target), source, evidence,
            linked_orf_ids, evidence_kind=evidence_kind, assay_type=assay_type,
            condition=condition, publication=publication, minimal_span=minimal_span,
        )

    @property
    def sequence(self):
        return str(self.rna.sequence)[self.start : self.end].upper()

    @property
    def genomic_blocks(self):
        """1-based inclusive genomic blocks of the element, ascending; empty if unmapped."""
        from .model import layout_blocks, rna_layout

        layout = rna_layout(self.rna)
        return layout_blocks(layout, self.rna.strand, range(self.start, self.end)) if layout[0] else ()

    def overlaps(self, contig, start, end, *, genome_build=None):
        """Whether the element overlaps a 1-based inclusive genomic interval on this contig."""
        from .model import normalize_contig

        status = getattr(self.rna, "mapping_status", None)
        if status in ("unmapped", "ambiguous"):
            raise ValueError(
                f"RNA {self.rna.id!r} has mapping_status={status!r} and no validated unique genomic mapping"
            )
        reference = getattr(self.rna, "reference", None)  # a SourceRNA's; else a transcript's genome
        build = reference.genome_build if reference is not None else self.rna.genome.reference_name
        if genome_build is not None and genome_build != build:
            raise ValueError(f"Expected genome build {build}, got {genome_build}")
        if not self.genomic_blocks:
            return False
        return normalize_contig(contig, build) == normalize_contig(self.rna.contig, build) and any(
            a <= end and b >= start for a, b in self.genomic_blocks)

    def to_dict(self):
        result = dict(
            feature_id=self.feature_id,
            kind=self.kind,
            so_term=self.so_term,
            rna_id=self.rna.versioned_id if hasattr(self.rna, "versioned_id") else self.rna.id,
            start=self.start,
            end=self.end,
            sequence=self.sequence,
            genomic_blocks=[list(b) for b in self.genomic_blocks],
            source=self.source,
            evidence=self.evidence,
            evidence_kind=self.evidence_kind,
            linked_orf_ids=list(self.linked_orf_ids),
        )
        if self.assay_type is not None:
            result["assay_type"] = self.assay_type
        if self.condition is not None:
            result["condition"] = self.condition
        if self.publication is not None:
            result["publication"] = self.publication
        if self.minimal_span is not None:
            result["minimal_span"] = list(self.minimal_span)
        return result

    @classmethod
    def from_dict(cls, data: dict[str, Any], rna: Any) -> "RNAFeature":
        """Restore an :class:`RNAFeature` on an explicitly supplied ``rna``."""
        minimal = data.get("minimal_span")
        feature = cls(
            feature_id=data["feature_id"],
            kind=data["kind"],
            so_term=data.get("so_term"),
            rna=rna,
            start=data["start"],
            end=data["end"],
            source=data["source"],
            evidence=data.get("evidence", ""),
            linked_orf_ids=tuple(data.get("linked_orf_ids", ())),
            evidence_kind=data.get("evidence_kind", "sequence_family_match"),
            assay_type=data.get("assay_type"),
            condition=data.get("condition"),
            publication=data.get("publication"),
            minimal_span=None if minimal is None else (minimal[0], minimal[1]),
        )
        if "sequence" in data and feature.sequence != data["sequence"]:
            raise ValueError(f"RNAFeature {feature.feature_id} sequence disagrees with supplied RNA")
        return feature


@dataclass(frozen=True)
class ProteinProduct:
    """A processed product of a precursor protein, as a slice of its sequence.

    ``kind`` is the source's feature type, such as a signal peptide, propeptide,
    chain or peptide. Products can nest or overlap. A product is part of its
    precursor's translation, not a separately initiated ORF.
    """

    product_id: str
    name: str
    kind: str
    start: int
    end: int
    source: str
    evidence: tuple = ()
    precursor_id: Optional[str] = None
    start_certain: bool = True
    end_certain: bool = True
    condition: Optional[str] = None

    def __post_init__(self):
        if type(self.start) is not int or type(self.end) is not int or not 0 <= self.start < self.end:
            raise ValueError("A product is a non-empty slice of its precursor protein")
        if type(self.start_certain) is not bool or type(self.end_certain) is not bool:
            raise ValueError("start_certain and end_certain must be booleans")
        object.__setattr__(self, "evidence", tuple(self.evidence))

    def sequence(self, orf):
        """The product's residues in a precursor ``TranscriptORF``."""
        protein = orf.protein_sequence
        if self.end > len(protein):
            raise ValueError(f"{self.product_id} extends beyond the precursor protein")
        return protein[self.start : self.end]

    def coding_slice(self, orf):
        """``(start, end)`` slicing the RNA sequence to this product's codons.

        For an annotated CDS that begins with a partial codon, residues are
        counted from Ensembl's leading ``X``, which has no complete codon.
        """
        self.sequence(orf)
        if getattr(orf, "wraps_junction", False):
            raise ValueError("Products of an ORF crossing a circular junction have no single slice")
        if getattr(orf, "_frameshifts", ()):
            raise ValueError("Products of a frameshifted ORF have no single linear slice; use coding_positions()")
        origin = orf._origin
        if origin is None:
            raise ValueError(f"The reading frame of {orf.orf_id} is unknown")
        if origin + 3 * self.start < 0:
            raise ValueError(f"{self.product_id} starts at a partial codon")
        return orf.start + origin + 3 * self.start, orf.start + origin + 3 * self.end

    def coding_positions(self, orf) -> tuple[int, ...]:
        """1-based genomic coordinates of this product's codons in translation order.

        Works for linear, circular junction-wrapping, and frameshifted precursor
        ORFs; returns empty when the parent RNA has no genomic mapping.
        """
        self.sequence(orf)
        origin = orf._origin
        if origin is None:
            raise ValueError(f"The reading frame of {orf.orf_id} is unknown")
        nt_start = origin + 3 * self.start
        nt_end = origin + 3 * self.end
        if nt_start < 0:
            raise ValueError(f"{self.product_id} starts at a partial codon")
        positions = orf.coding_positions
        if not positions:
            return ()
        return positions[nt_start:nt_end]

    def genomic_blocks(self, orf):
        """1-based inclusive genomic blocks of this product's codons, ascending."""
        from .model import merge_genomic_ranges

        positions = self.coding_positions(orf)
        if not positions:
            return ()
        runs = []
        for pos in positions:
            if runs and abs(pos - runs[-1][1]) == 1 and (
                len(runs[-1]) == 2 or (pos - runs[-1][1]) == runs[-1][2]
            ):
                step = pos - runs[-1][1]
                runs[-1] = [runs[-1][0], pos, step]
            else:
                runs.append([pos, pos])
        return merge_genomic_ranges((min(r[0], r[1]), max(r[0], r[1])) for r in runs)

    def map_precursor_residue(self, residue_index: int, *, cleavage_flank: int = 1) -> Optional[dict[str, Any]]:
        """Map a 0-based precursor amino-acid index into this mature product.

        Parameters
        ----------
        residue_index : int
            0-based amino-acid index in the precursor protein.
        cleavage_flank : int, default 1
            Number of residues on each side of a cleavage site flagged as
            overlapping a cleavage boundary.

        Returns
        -------
        dict or None
            Product-local coordinates and cleavage-boundary overlap metadata, or
            ``None`` when ``residue_index`` neither falls inside this product
            nor within ``cleavage_flank`` residues of its boundaries.
        """
        if type(residue_index) is not int or residue_index < 0:
            raise ValueError("residue_index must be a nonnegative integer")
        if type(cleavage_flank) is not int or cleavage_flank < 0:
            raise ValueError("cleavage_flank must be a nonnegative integer")
        inside = self.start <= residue_index < self.end
        near_n = self.start > 0 and (self.start - cleavage_flank) <= residue_index < (self.start + cleavage_flank)
        near_c = (self.end - cleavage_flank) <= residue_index < (self.end + cleavage_flank)
        if not inside and not near_n and not near_c:
            return None
        if inside:
            if near_n and residue_index < self.start + cleavage_flank:
                region = "N_terminal_cleavage"
            elif near_c and residue_index >= self.end - cleavage_flank:
                region = "C_terminal_cleavage"
            else:
                region = "interior"
            local = residue_index - self.start
        elif residue_index < self.start:
            region = "cleavage_flank_upstream"
            local = None
        else:
            region = "cleavage_flank_downstream"
            local = None
        return {
            "product_id": self.product_id,
            "product_name": self.name,
            "kind": self.kind,
            "precursor_id": self.precursor_id,
            "product_residue_index": local,
            "product_amino_acid_position": None if local is None else local + 1,
            "region": region,
            "cleavage_overlap": bool(near_n or near_c),
            "start_certain": self.start_certain,
            "end_certain": self.end_certain,
            "condition": self.condition,
        }

    def to_dict(self) -> dict[str, Any]:
        """Serialize this :class:`ProteinProduct` to a JSON-compatible dictionary."""
        return {
            "product_id": self.product_id,
            "name": self.name,
            "kind": self.kind,
            "start": self.start,
            "end": self.end,
            "source": self.source,
            "evidence": list(self.evidence),
            "precursor_id": self.precursor_id,
            "start_certain": self.start_certain,
            "end_certain": self.end_certain,
            "condition": self.condition,
        }

    @classmethod
    def from_dict(cls, data: dict[str, Any]) -> "ProteinProduct":
        """Restore a :class:`ProteinProduct` from :meth:`to_dict` output."""
        return cls(
            product_id=data["product_id"],
            name=data["name"],
            kind=data["kind"],
            start=data["start"],
            end=data["end"],
            source=data["source"],
            evidence=tuple(data.get("evidence", ())),
            precursor_id=data.get("precursor_id"),
            start_certain=data.get("start_certain", True),
            end_certain=data.get("end_certain", True),
            condition=data.get("condition"),
        )


@lru_cache(maxsize=1)
def _rfam_ires_data():
    return json.loads(files("orfdata").joinpath("data/ires/rfam-15.1-human-ires.json").read_text())


def rfam_ires(rna):
    """Human cellular IRES sequences from Rfam 15.1 that occur exactly in an RNA.

    Each match is an :class:`RNAFeature` of kind ``internal_ribosome_entry_site``
    (SO:0000243). The bundled seeds come from the 16 Rfam IRES families with a
    human seed found exactly in Ensembl 115 cDNA. Rfam curates these families
    from published reports, several of them disputed; a match locates a
    reported IRES sequence and does not establish activity in this transcript,
    cell type or condition.
    """
    data = _rfam_ires_data()
    release = data["source"]["release"]
    sequence = str(rna.sequence).upper()
    found = []
    for family in data["families"]:
        pmids = ", ".join(r["pmid"] for r in family["references"])
        matches = {}
        for seed in family["seeds"]:
            start = sequence.find(seed["sequence"])
            while start >= 0:
                matches.setdefault((start, start + len(seed["sequence"])), []).extend(seed["seed_names"])
                start = sequence.find(seed["sequence"], start + 1)
        # Seeds of one family can lie inside each other: report each element once, at its widest.
        spans = sorted(matches, key=lambda span: (span[0], -span[1]))
        for start, end in spans:
            if any(s <= start and end <= e and (s, e) != (start, end) for s, e in spans):
                continue
            names = list(dict.fromkeys(n for s, e in spans if start <= s and e <= end for n in matches[s, e]))
            found.append(RNAFeature(
                f"{family['accession']}:{names[0]}", *IRES, rna, start, end,
                f"Rfam {release} {family['accession']} {family['id']}",
                f"Reported IRES: Rfam seed {', '.join(names)}; PMID {pmids}. "
                "Activity in this transcript or condition is not established."))
    return tuple(sorted(found, key=lambda f: (f.start, f.end, f.feature_id)))


_UNIPROT_PRODUCTS = {"Signal": "signal_peptide", "Propeptide": "propeptide", "Chain": "chain",
                     "Peptide": "peptide", "Transit peptide": "transit_peptide"}

_INSDC_PRODUCTS = {
    "mat_peptide": "mature_peptide",
    "propeptide": "propeptide",
    "sig_peptide": "signal_peptide",
    "transit_peptide": "transit_peptide",
}


def products_from_uniprot(entry, *, source=None, include_uncertain=False):
    """Processed products from a UniProt JSON entry's features.

    Signal, transit and propeptide, chain and peptide features become
    ``ProteinProduct`` slices of the canonical sequence; UniProt's 1-based
    inclusive positions are converted. By default features with uncertain
    boundaries are skipped; pass ``include_uncertain=True`` to retain them with
    ``start_certain`` / ``end_certain`` flags. Evidence codes are kept.
    """
    accession = entry["primaryAccession"]
    source = source or f"UniProt {accession} entry version {entry['entryAudit']['entryVersion']}"
    products = []
    for number, feature in enumerate(entry.get("features", ()), 1):
        kind = _UNIPROT_PRODUCTS.get(feature.get("type"))
        location = feature.get("location", {})
        begin, end = location.get("start", {}), location.get("end", {})
        start_val, end_val = begin.get("value"), end.get("value")
        start_exact = begin.get("modifier") == "EXACT"
        end_exact = end.get("modifier") == "EXACT"
        if kind is None or type(start_val) is not int or type(end_val) is not int:
            continue
        if not include_uncertain and not (start_exact and end_exact):
            continue
        products.append(ProteinProduct(
            feature.get("featureId") or f"{accession}:{kind}:{number}",
            feature.get("description") or kind,
            kind,
            start_val - 1,
            end_val,
            source,
            tuple(e.get("evidenceCode") for e in feature.get("evidences", ())),
            precursor_id=accession,
            start_certain=start_exact,
            end_certain=end_exact,
        ))
    return tuple(products)


def products_from_genbank(record, cds_feature, *, source=None, precursor_id=None):
    """Extract INSDC mature/signal/propeptide products belonging to one precursor CDS.

    Matches ``mat_peptide``, ``propeptide``, ``sig_peptide``, and
    ``transit_peptide`` features from a parsed :class:`orfdata.genbank.Record`
    against the ordered nucleotide path of ``cds_feature`` (including spliced
    and -1 ribosomal-slippage paths) and converts them into precursor-relative
    :class:`ProteinProduct` amino-acid slices.

    Parameters
    ----------
    record : orfdata.genbank.Record
        Parsed GenBank record.
    cds_feature : orfdata.genbank.Feature
        The precursor ``CDS`` feature from ``record.features``.
    source : str, optional
        Source attribution string; defaults to ``f"INSDC {record.accession_version}"``.
    precursor_id : str, optional
        Precursor protein accession; defaults to the CDS's ``/protein_id`` qualifier.

    Returns
    -------
    tuple of ProteinProduct
        Processed protein products mapped onto the precursor's amino-acid
        coordinates, preserving uncertain partial ends and product accessions.
    """
    from .viral_annotation import exon_blocks, partial_ends

    if cds_feature.kind != "CDS":
        raise ValueError("cds_feature must be a GenBank CDS feature")
    cds_quals = dict(cds_feature.qualifiers)
    codon_start = int(cds_quals.get("codon_start") or 1)
    cds_pos = tuple(
        (pos, strand)
        for start, end, strand in exon_blocks(cds_feature.location)
        for pos in (range(start, end + 1) if strand == "+" else range(end, start - 1, -1))
    )[codon_start - 1 :]
    precursor = precursor_id or cds_quals.get("protein_id") or record.accession_version
    source_label = source or f"INSDC {record.accession_version}"
    cds_gene = cds_quals.get("gene")
    products = []
    for ordinal, feature in enumerate(record.features, 1):
        kind = _INSDC_PRODUCTS.get(feature.kind)
        if kind is None:
            continue
        quals = dict(feature.qualifiers)
        # When both carry a gene qualifier and they differ, skip unrelated overlapping genes.
        if cds_gene and quals.get("gene") and quals.get("gene") != cds_gene:
            continue
        feat_pos = tuple(
            (pos, strand)
            for start, end, strand in exon_blocks(feature.location)
            for pos in (range(start, end + 1) if strand == "+" else range(end, start - 1, -1))
        )
        if not feat_pos or len(feat_pos) > len(cds_pos):
            continue
        first = feat_pos[0]
        nt_start = next(
            (idx for idx in range(len(cds_pos) - len(feat_pos) + 1)
             if cds_pos[idx] == first and cds_pos[idx : idx + len(feat_pos)] == feat_pos),
            None,
        )
        if nt_start is None or nt_start % 3 != 0 or len(feat_pos) % 3 != 0:
            continue
        start_partial, end_partial = partial_ends(feature.location)
        name = " ".join(str(quals.get("product") or quals.get("note") or kind).split())
        pid = quals.get("protein_id") or f"{precursor}:{kind}:{ordinal}"
        evidences = tuple(
            f"{k}:{v}" for k, v in feature.qualifiers if k in ("experiment", "inference", "db_xref") and v
        )
        products.append(ProteinProduct(
            product_id=pid,
            name=name,
            kind=kind,
            start=nt_start // 3,
            end=(nt_start + len(feat_pos)) // 3,
            source=source_label,
            evidence=evidences,
            precursor_id=precursor,
            start_certain=not start_partial,
            end_certain=not end_partial,
        ))
    return tuple(sorted(products, key=lambda p: (p.start, p.end, p.product_id)))


@dataclass(frozen=True)
class IRESRecord:
    """One source-supplied IRES annotation entry for catalogue reconciliation."""

    entry_id: str
    source: str
    transcript_id: str
    evidence_kind: str
    element_sequence: Optional[str] = None
    element_start: Optional[int] = None
    element_end: Optional[int] = None
    evidence: str = ""
    orf_id: Optional[str] = None
    orf_start: Optional[int] = None
    orf_end: Optional[int] = None
    start_codon: Optional[str] = None
    protein_sequence: Optional[str] = None
    orf_type: str = "ires_orf"
    ribosome_studies: tuple[str, ...] = ()
    assay_type: Optional[str] = None
    condition: Optional[str] = None
    publication: Optional[str] = None
    minimal_span: Optional[tuple[int, int]] = None

    def __post_init__(self):
        if self.evidence_kind not in _FEATURE_EVIDENCE_KINDS:
            raise ValueError(f"evidence_kind must be one of {_FEATURE_EVIDENCE_KINDS}")
        object.__setattr__(self, "ribosome_studies", tuple(self.ribosome_studies))


@dataclass(frozen=True)
class IRESImportReport:
    """Reconciliation result of importing IRES-supported ORFs and RNA elements."""

    orfs: tuple
    catalog: Any
    features: tuple[RNAFeature, ...]
    new_orfs: tuple[dict[str, Any], ...]
    existing_cds_evidence: tuple[dict[str, Any], ...]
    element_only: tuple[dict[str, Any], ...]
    unresolved: tuple[dict[str, Any], ...]

    @property
    def counts(self) -> dict[str, int]:
        """Row counts per reconciliation outcome."""
        return {
            "total": len(self.new_orfs) + len(self.existing_cds_evidence) + len(self.element_only) + len(self.unresolved),
            "new_orfs": len(self.new_orfs),
            "existing_cds_evidence": len(self.existing_cds_evidence),
            "element_only": len(self.element_only),
            "unresolved": len(self.unresolved),
        }


def import_ires_entries(entries, genome, *, context=None) -> IRESImportReport:
    """Reconcile IRES source records into extra ORFs, CDS evidence, element-only features, or unresolved rows.

    Endogenous extra ORFs become ordinary :class:`~orfdata.TranscriptORF` and
    :class:`~orfdata.ORFRecord` entries linked to their :class:`RNAFeature`
    element, so they flow through :func:`~orfdata.extra_orfs` without a separate
    consumer path. Elements supporting an existing annotated CDS attach evidence
    without duplicating that CDS. Reporter-only or element-only records never
    fabricate a downstream endogenous ORF.

    Parameters
    ----------
    entries : iterable of IRESRecord
        Source IRES records to qualify against ``genome``.
    genome : pyensembl.Genome
        Loaded target annotation genome.
    context : ReferenceContext, optional
        Explicit reference context checked against ``genome``.

    Returns
    -------
    IRESImportReport
        Imported extra ORFs, their :class:`~orfdata.ORFCatalog`, placed
        :class:`RNAFeature` elements, and full row-by-row accounting.
    """
    from .catalog import ORFCatalog, ORFEvidence, ORFRecord
    from .model import ORFModel, TranscriptORF, versioned_id

    resolved_context = ReferenceContext.from_genome(genome, context=context)
    orfs, catalog_records, features = [], [], []
    new_orfs, existing_cds, element_only, unresolved = [], [], [], []
    for entry in entries:
        base_tx = entry.transcript_id.split(".")[0]
        try:
            transcript = genome.transcript_by_id(base_tx)
        except ValueError:
            unresolved.append({"entry_id": entry.entry_id, "reason": f"Transcript {entry.transcript_id} absent from annotation"})
            continue
        if transcript.sequence is None:
            unresolved.append({"entry_id": entry.entry_id, "reason": f"Transcript {entry.transcript_id} sequence unavailable"})
            continue
        try:
            if entry.element_sequence is not None:
                feature = RNAFeature.find(
                    transcript,
                    entry.element_sequence,
                    feature_id=entry.entry_id,
                    kind=IRES[0],
                    so_term=IRES[1],
                    source=entry.source,
                    evidence=entry.evidence,
                    evidence_kind=entry.evidence_kind,
                    assay_type=entry.assay_type,
                    condition=entry.condition,
                    publication=entry.publication,
                    minimal_span=entry.minimal_span,
                )
            elif entry.element_start is not None and entry.element_end is not None:
                feature = RNAFeature(
                    entry.entry_id,
                    IRES[0],
                    IRES[1],
                    transcript,
                    entry.element_start,
                    entry.element_end,
                    entry.source,
                    entry.evidence,
                    evidence_kind=entry.evidence_kind,
                    assay_type=entry.assay_type,
                    condition=entry.condition,
                    publication=entry.publication,
                    minimal_span=entry.minimal_span,
                )
            else:
                feature = None
        except ValueError as error:
            unresolved.append({"entry_id": entry.entry_id, "reason": str(error)})
            continue

        if entry.evidence_kind == "reporter_only" or entry.orf_start is None:
            if feature is None:
                unresolved.append({"entry_id": entry.entry_id, "reason": "Neither element location nor endogenous ORF specified"})
                continue
            features.append(feature)
            element_only.append({
                "entry_id": entry.entry_id,
                "feature_id": feature.feature_id,
                "transcript_id": versioned_id(transcript),
                "evidence_kind": entry.evidence_kind,
                "reason": "Reporter-only assay; no endogenous ORF inferred"
                if entry.evidence_kind == "reporter_only"
                else "Element coordinates only; ORF link unresolved",
            })
            continue

        orf_id = entry.orf_id or f"{entry.entry_id}:orf"
        try:
            orf = TranscriptORF.at(
                transcript,
                entry.orf_start,
                end=entry.orf_end,
                orf_id=orf_id,
                source=entry.source,
                protein=entry.protein_sequence,
                start_codon=entry.start_codon,
                orf_type=entry.orf_type,
                evidence=ORFEvidence(ribosome_studies=entry.ribosome_studies),
                context=resolved_context,
            )
        except ValueError as error:
            unresolved.append({"entry_id": entry.entry_id, "reason": str(error)})
            continue

        if orf.cds_relation == "annotated_cds":
            annotated = TranscriptORF.from_annotation(transcript, context=resolved_context)
            linked_feature = None
            if feature is not None:
                linked_feature = RNAFeature(
                    feature.feature_id, feature.kind, feature.so_term, transcript,
                    feature.start, feature.end, feature.source, feature.evidence,
                    linked_orf_ids=(annotated.orf_id,), evidence_kind="annotated_cds_support",
                    assay_type=feature.assay_type, condition=feature.condition,
                    publication=feature.publication, minimal_span=feature.minimal_span,
                )
                features.append(linked_feature)
            existing_cds.append({
                "entry_id": entry.entry_id,
                "annotated_orf_id": annotated.orf_id,
                "transcript_id": versioned_id(transcript),
                "feature_id": None if linked_feature is None else linked_feature.feature_id,
            })
            continue

        linked_feature = None
        if feature is not None:
            linked_feature = RNAFeature(
                feature.feature_id, feature.kind, feature.so_term, transcript,
                feature.start, feature.end, feature.source, feature.evidence,
                linked_orf_ids=(orf.orf_id,), evidence_kind=entry.evidence_kind,
                assay_type=feature.assay_type, condition=feature.condition,
                publication=feature.publication, minimal_span=feature.minimal_span,
            )
            features.append(linked_feature)
            orf = orf.with_initiation_features((linked_feature,))
        orfs.append(orf)
        model = ORFModel(
            orf_id=orf.orf_id,
            transcript_id=versioned_id(transcript),
            gene_id=transcript.gene_id,
            gene_name=transcript.gene_name or "",
            contig=transcript.contig,
            strand=transcript.strand,
            coding_blocks=orf.coding_blocks,
            protein_sequence=orf.protein_sequence,
            orf_type=entry.orf_type,
            genome_build=resolved_context.genome_build,
            taxon_id=resolved_context.taxon_id,
            species=resolved_context.species,
            translation_table=orf.translation_table or 1,
            source=entry.source,
            reference_context=resolved_context,
            start_codon=entry.start_codon,
        )
        catalog_records.append(ORFRecord.from_model(model, orf.evidence))
        new_orfs.append({
            "entry_id": entry.entry_id,
            "orf_id": orf.orf_id,
            "transcript_id": versioned_id(transcript),
            "feature_id": None if linked_feature is None else linked_feature.feature_id,
        })

    catalog = ORFCatalog(
        catalog_records,
        metadata={
            "genome_build": resolved_context.genome_build,
            "taxon_id": resolved_context.taxon_id,
            "species": resolved_context.species,
            "coordinates": "1-based-inclusive",
            "dataset_version": "ires-import",
            "unresolved": unresolved,
        },
    )
    return IRESImportReport(
        orfs=tuple(orfs),
        catalog=catalog,
        features=tuple(features),
        new_orfs=tuple(new_orfs),
        existing_cds_evidence=tuple(existing_cds),
        element_only=tuple(element_only),
        unresolved=tuple(unresolved),
    )
