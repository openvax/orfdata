"""Transcript inputs, start-site evidence, and base-origin coordinate maps."""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Any, Iterable, Sequence

from ..sequence import genetic_code

IUPAC_DNA_BASES = frozenset("ACGTRYSWKMBDHVN")

START_SPECIFIC_EVIDENCE_TYPES = frozenset(
    {
        "initiation_footprint",
        "n_terminal_peptide",
        "riboseq_orf",
        "reporter_preferred",
        "internal_initiation_element",
    }
)

SUPPORTING_EVIDENCE_TYPES = frozenset(
    {
        "ribosome_occupancy",
        "shared_peptide",
        "rna_junction_support",
        "annotation",
        "negative_experiment",
    }
)

ALL_EVIDENCE_TYPES = START_SPECIFIC_EVIDENCE_TYPES | SUPPORTING_EVIDENCE_TYPES


def normalize_transcript_sequence(sequence: str) -> str:
    """Normalize transcript-oriented DNA or RNA sequence to uppercase DNA alphabet.

    Parameters
    ----------
    sequence : str
        Transcript-oriented nucleotide sequence in DNA (``T``) or RNA (``U``)
        alphabet, optionally containing IUPAC ambiguity symbols.

    Returns
    -------
    str
        Uppercase DNA-alphabet sequence (``U`` converted to ``T``).

    Raises
    ------
    ValueError
        If ``sequence`` is empty or contains characters outside IUPAC DNA/RNA.
    """
    if not isinstance(sequence, str):
        raise ValueError("Transcript sequence must be a string")
    normalized = sequence.strip().upper().replace("U", "T")
    if not normalized:
        raise ValueError("Transcript sequence must be non-empty")
    invalid = sorted({base for base in normalized if base not in IUPAC_DNA_BASES})
    if invalid:
        raise ValueError(f"Invalid nucleotide base(s) in transcript sequence: {''.join(invalid)}")
    return normalized


@dataclass(frozen=True, slots=True)
class StartEvidence:
    """Evidence associated with one candidate start offset on a transcript.

    Start-specific experimental evidence (initiation footprints such as GTI-seq
    or QTI-seq, N-terminal peptides, reading-frame-resolved Ribo-seq ORFs,
    paired start-site reporter assays, and linked internal initiation elements)
    is tracked separately from non-start-specific occupancy, shared internal
    peptides, RNA junction reads, reference annotations, and explicit negative
    experiments.

    Parameters
    ----------
    start_offset : int
        Zero-based offset of the first base of the start codon on the supplied
        transcript sequence.
    evidence_type : str
        One of :data:`START_SPECIFIC_EVIDENCE_TYPES` or
        :data:`SUPPORTING_EVIDENCE_TYPES`.
    source : str, optional
        Dataset, catalogue, study, or assay provenance label.
    codon : str or None, optional
        Expected start codon (DNA or RNA alphabet) when verified against the
        transcript sequence.
    stop_offset : int or None, optional
        Expected zero-based offset of the first base of the in-frame stop codon.
    assay : str or None, optional
        Specific assay name (for example ``"QTI-seq"``, ``"GFP_reporter"``,
        ``"cell_free_translation"``).
    condition : str or None, optional
        Cell line, tissue, or experimental condition label.
    study_count : int or None, optional
        Number of independent supporting studies when reported.
    is_supporting : bool, optional
        ``True`` for supporting evidence, ``False`` for explicit negative or
        non-supporting experimental findings. Defaults to ``False`` when
        ``evidence_type == "negative_experiment"``.
    record_id : str or None, optional
        Optional ORF, peptide, or feature identifier in the source dataset.
    details : str, optional
        Short human-readable provenance or interpretation note.
    """

    start_offset: int
    evidence_type: str
    source: str = ""
    codon: str | None = None
    stop_offset: int | None = None
    assay: str | None = None
    condition: str | None = None
    study_count: int | None = None
    is_supporting: bool = True
    record_id: str | None = None
    details: str = ""

    def __post_init__(self) -> None:
        if type(self.start_offset) is not int or self.start_offset < 0:
            raise ValueError("StartEvidence.start_offset must be a nonnegative integer")
        if self.evidence_type not in ALL_EVIDENCE_TYPES:
            raise ValueError(
                f"Unknown evidence_type {self.evidence_type!r}; expected one of "
                f"{sorted(ALL_EVIDENCE_TYPES)}"
            )
        if self.codon is not None:
            norm_codon = normalize_transcript_sequence(self.codon)
            if len(norm_codon) != 3:
                raise ValueError("StartEvidence.codon must be a 3-base codon")
            object.__setattr__(self, "codon", norm_codon)
        if self.stop_offset is not None and (
            type(self.stop_offset) is not int or self.stop_offset < self.start_offset + 3
        ):
            raise ValueError("StartEvidence.stop_offset must lie at least one codon after start_offset")
        if self.study_count is not None and (
            type(self.study_count) is not int or self.study_count < 0
        ):
            raise ValueError("StartEvidence.study_count must be a nonnegative integer or None")
        if type(self.is_supporting) is not bool:
            raise ValueError("StartEvidence.is_supporting must be a bool")
        if self.evidence_type == "negative_experiment" and self.is_supporting:
            object.__setattr__(self, "is_supporting", False)

    @property
    def is_start_specific(self) -> bool:
        """Whether this observation directly supports initiation at this start."""
        return self.is_supporting and self.evidence_type in START_SPECIFIC_EVIDENCE_TYPES

    @property
    def is_internal_initiation(self) -> bool:
        """Whether this observation supports independent internal initiation (e.g. IRES)."""
        return self.is_supporting and self.evidence_type == "internal_initiation_element"

    def to_dict(self) -> dict[str, Any]:
        """Serialize this evidence record to a JSON-compatible dictionary."""
        return {
            "start_offset": self.start_offset,
            "evidence_type": self.evidence_type,
            "source": self.source,
            "codon": self.codon,
            "stop_offset": self.stop_offset,
            "assay": self.assay,
            "condition": self.condition,
            "study_count": self.study_count,
            "is_supporting": self.is_supporting,
            "record_id": self.record_id,
            "details": self.details,
        }


@dataclass(frozen=True, slots=True)
class TranscriptInput:
    """Mature transcript or assembled RNA fragment for initiation assessment.

    All offsets are zero-based in 5'-to-3' transcript orientation. DNA ``T``
    and RNA ``U`` sequences are normalized identically so DNA-predicted
    transcripts (Varcode) and RNA assemblies (Isovar) with identical mature
    sequences produce identical candidate sets and rankings.

    Parameters
    ----------
    sequence : str
        Transcript-oriented DNA or RNA sequence.
    transcript_id : str or None, optional
        Optional transcript or assembly identifier.
    gene_name : str or None, optional
        Optional gene symbol or locus label.
    cds_start : int or None, optional
        Zero-based offset of the annotated CDS start codon, if known.
    cds_end : int or None, optional
        Zero-based exclusive end offset of the annotated CDS (including stop
        codon when stopped), if known.
    reference_frame_offset : int or None, optional
        Optional zero-based offset whose ``offset % 3`` establishes the
        reference downstream reading frame even when ``cds_start`` was lost or
        clipped. Defaults to ``cds_start`` when set, else ``cds_end``.
    five_prime_complete : bool or None, optional
        ``True`` if the 5' end is a verified biological cap / complete leader,
        ``False`` if clipped/truncated, or ``None`` if unverified.
    three_prime_complete : bool or None, optional
        ``True`` if the 3' end is complete, ``False`` if clipped, or ``None``
        if unverified.
    translation_table : int, optional
        NCBI genetic code table ID (default ``1``). Validated strictly via
        :func:`orfdata.sequence.genetic_code`.
    evidence : tuple of StartEvidence, optional
        Optional start-associated experimental, annotation, or negative
        observations mapped to zero-based transcript offsets.
    supported_non_aug_offsets : tuple of int, optional
        Optional extra offsets whose codons (such as ``ACG`` or ``ATT``) should
        be enumerated even if outside ``ATG/CTG/GTG/TTG`` and the code's
        standard start codons.
    junction_offsets : tuple of int, optional
        Optional zero-based transcript offsets marking splice or fusion joins
        (base ``j`` begins the downstream exon/segment).
    provenance : str or None, optional
        Optional provenance string naming the annotation release, haplotype
        reconstruction, or RNA assembly source.
    """

    sequence: str
    transcript_id: str | None = None
    gene_name: str | None = None
    cds_start: int | None = None
    cds_end: int | None = None
    reference_frame_offset: int | None = None
    five_prime_complete: bool | None = None
    three_prime_complete: bool | None = None
    translation_table: int = 1
    evidence: tuple[StartEvidence, ...] = ()
    supported_non_aug_offsets: tuple[int, ...] = ()
    junction_offsets: tuple[int, ...] = ()
    provenance: str | None = None

    def __post_init__(self) -> None:
        normalized = normalize_transcript_sequence(self.sequence)
        object.__setattr__(self, "sequence", normalized)
        length = len(normalized)

        # Validate genetic code strictly (fail early and loudly on unsupported IDs).
        genetic_code(self.translation_table)

        for flag_name in ("five_prime_complete", "three_prime_complete"):
            flag = getattr(self, flag_name)
            if flag is not None and type(flag) is not bool:
                raise ValueError(f"{flag_name} must be True, False, or None")

        if self.cds_start is not None:
            if type(self.cds_start) is not int or not 0 <= self.cds_start <= length - 3:
                raise ValueError(
                    f"cds_start {self.cds_start!r} must identify a complete codon within "
                    f"sequence length {length}"
                )
        if self.cds_end is not None:
            if type(self.cds_end) is not int or not 3 <= self.cds_end <= length:
                raise ValueError(
                    f"cds_end {self.cds_end!r} must lie within [3, {length}]"
                )
            if self.cds_start is not None and self.cds_end < self.cds_start + 3:
                raise ValueError("cds_end must include the complete start codon")

        frame_anchor = self.reference_frame_offset
        if frame_anchor is not None:
            if type(frame_anchor) is not int or not 0 <= frame_anchor <= length:
                raise ValueError(f"reference_frame_offset {frame_anchor!r} is out of range")
        elif self.cds_start is not None:
            object.__setattr__(self, "reference_frame_offset", self.cds_start)
        elif self.cds_end is not None:
            object.__setattr__(self, "reference_frame_offset", self.cds_end)

        ev_tuple = tuple(self.evidence)
        for item in ev_tuple:
            if not isinstance(item, StartEvidence):
                raise TypeError("TranscriptInput.evidence entries must be StartEvidence instances")
            if item.start_offset > length - 3:
                raise ValueError(
                    f"StartEvidence at offset {item.start_offset} does not identify a complete "
                    f"codon in sequence of length {length}"
                )
            if item.codon is not None and normalized[item.start_offset : item.start_offset + 3] != item.codon:
                raise ValueError(
                    f"StartEvidence codon {item.codon} disagrees with transcript codon "
                    f"{normalized[item.start_offset : item.start_offset + 3]} at offset {item.start_offset}"
                )
        object.__setattr__(self, "evidence", ev_tuple)

        extra_offsets = tuple(sorted(set(self.supported_non_aug_offsets)))
        for off in extra_offsets:
            if type(off) is not int or not 0 <= off <= length - 3:
                raise ValueError(
                    f"supported_non_aug_offsets entry {off!r} must identify a complete codon"
                )
        object.__setattr__(self, "supported_non_aug_offsets", extra_offsets)

        junctions = tuple(sorted(set(self.junction_offsets)))
        for off in junctions:
            if type(off) is not int or not 1 <= off < length:
                raise ValueError(
                    f"junction_offsets entry {off!r} must lie strictly inside the sequence (1..{length - 1})"
                )
        object.__setattr__(self, "junction_offsets", junctions)

    @property
    def length(self) -> int:
        """Length of the transcript sequence in nucleotides."""
        return len(self.sequence)

    def to_dict(self) -> dict[str, Any]:
        """Serialize metadata and completeness flags (without duplicating full sequence)."""
        return {
            "transcript_id": self.transcript_id,
            "gene_name": self.gene_name,
            "length": len(self.sequence),
            "cds_start": self.cds_start,
            "cds_end": self.cds_end,
            "reference_frame_offset": self.reference_frame_offset,
            "five_prime_complete": self.five_prime_complete,
            "three_prime_complete": self.three_prime_complete,
            "translation_table": self.translation_table,
            "junction_offsets": list(self.junction_offsets),
            "provenance": self.provenance,
            "evidence_count": len(self.evidence),
        }


def evidence_from_transcript_orfs(
    orfs: Iterable[Any],
    *,
    include_annotated: bool = False,
) -> tuple[StartEvidence, ...]:
    """Convert bound :class:`~orfdata.TranscriptORF` objects to :class:`StartEvidence`.

    Preserves start-specific evidence provenance: catalogue Ribo-seq ORFs yield
    ``"riboseq_orf"`` observations, linked :class:`~orfdata.RNAFeature`
    initiation elements yield ``"internal_initiation_element"`` observations,
    and peptide observations matching residue 1 (N-terminal) are distinguished
    from shared internal peptides.

    Parameters
    ----------
    orfs : iterable of TranscriptORF
        Bound ORF placements on the target transcript.
    include_annotated : bool, optional
        If ``True``, also emit ``"annotation"`` entries for annotated CDSs.

    Returns
    -------
    tuple of StartEvidence
        Extracted start-associated observations in input order.
    """
    out: list[StartEvidence] = []
    for orf in orfs:
        if getattr(orf, "start_complete", None) is False:
            continue
        start = getattr(orf, "start", None)
        if type(start) is not int:
            continue
        stop_offset = (
            orf.end - 3
            if getattr(orf, "stop_complete", False) and type(getattr(orf, "end", None)) is int
            else None
        )
        codon = getattr(orf, "start_codon", None)
        orf_id = getattr(orf, "orf_id", None)
        source = getattr(orf, "source", "") or ""
        kind = getattr(orf, "kind", None)

        if kind == "annotated":
            if include_annotated:
                out.append(
                    StartEvidence(
                        start_offset=start,
                        evidence_type="annotation",
                        source=source,
                        codon=codon,
                        stop_offset=stop_offset,
                        record_id=orf_id,
                    )
                )
        else:
            ev = getattr(orf, "evidence", None)
            if ev is not None:
                if ev.has_evidence("ribosome"):
                    studies = tuple(getattr(ev, "ribosome_studies", ()))
                    out.append(
                        StartEvidence(
                            start_offset=start,
                            evidence_type="riboseq_orf",
                            source=source,
                            codon=codon,
                            stop_offset=stop_offset,
                            assay="riboseq",
                            study_count=len(set(studies)) if studies else None,
                            record_id=orf_id,
                            details=getattr(orf, "orf_type", "") or "",
                        )
                    )
                for pep in getattr(ev, "peptides", ()):
                    if not getattr(pep, "is_supporting", False):
                        continue
                    intervals = getattr(pep, "protein_intervals", ())
                    starts_at_nterm = any(iv[0] == 1 for iv in intervals if iv)
                    ev_type = (
                        "n_terminal_peptide"
                        if starts_at_nterm and getattr(pep, "unique_in_source", False)
                        else "shared_peptide"
                    )
                    out.append(
                        StartEvidence(
                            start_offset=start,
                            evidence_type=ev_type,
                            source=getattr(pep, "source", source) or source,
                            codon=codon,
                            stop_offset=stop_offset,
                            assay=getattr(pep, "method", None),
                            record_id=orf_id,
                            details=getattr(pep, "sequence", ""),
                        )
                    )
            for feat in getattr(orf, "initiation_features", ()):
                out.append(
                    StartEvidence(
                        start_offset=start,
                        evidence_type="internal_initiation_element",
                        source=getattr(feat, "source", source) or source,
                        codon=codon,
                        stop_offset=stop_offset,
                        assay=getattr(feat, "evidence_kind", None),
                        record_id=getattr(feat, "feature_id", None),
                        details=getattr(feat, "kind", "IRES"),
                    )
                )
    return tuple(out)


def normalize_transcript_input(
    transcript: TranscriptInput | str | Any,
    *,
    transcript_id: str | None = None,
    gene_name: str | None = None,
    cds_start: int | None = None,
    cds_end: int | None = None,
    reference_frame_offset: int | None = None,
    five_prime_complete: bool | None = None,
    three_prime_complete: bool | None = None,
    translation_table: int | None = None,
    evidence: Sequence[StartEvidence] | None = None,
    supported_non_aug_offsets: Sequence[int] | None = None,
    junction_offsets: Sequence[int] | None = None,
    provenance: str | None = None,
) -> TranscriptInput:
    """Coerce a string, :class:`TranscriptInput`, :class:`~orfdata.SourceRNA`, or PyEnsembl transcript.

    Explicit keyword overrides take precedence over attributes read from
    ``transcript``.

    Parameters
    ----------
    transcript : TranscriptInput, str, SourceRNA, or PyEnsembl Transcript
        Input transcript object or raw DNA/RNA sequence string.
    transcript_id, gene_name, cds_start, cds_end, reference_frame_offset : optional
        Optional metadata and CDS boundary overrides.
    five_prime_complete, three_prime_complete : bool or None, optional
        Optional transcript end-completeness overrides.
    translation_table : int or None, optional
        Optional NCBI genetic code ID override (defaults to transcript's
        declared table or ``1``).
    evidence : sequence of StartEvidence or None, optional
        Optional start-associated evidence override.
    supported_non_aug_offsets : sequence of int or None, optional
        Optional extra non-AUG offsets to include during enumeration.
    junction_offsets : sequence of int or None, optional
        Optional splice or fusion junction offsets.
    provenance : str or None, optional
        Optional provenance label.

    Returns
    -------
    TranscriptInput
        Validated, normalized transcript input.
    """
    if isinstance(transcript, TranscriptInput):
        updates: dict[str, Any] = {}
        if transcript_id is not None:
            updates["transcript_id"] = transcript_id
        if gene_name is not None:
            updates["gene_name"] = gene_name
        if cds_start is not None:
            updates["cds_start"] = cds_start
        if cds_end is not None:
            updates["cds_end"] = cds_end
        if reference_frame_offset is not None:
            updates["reference_frame_offset"] = reference_frame_offset
        if five_prime_complete is not None:
            updates["five_prime_complete"] = five_prime_complete
        if three_prime_complete is not None:
            updates["three_prime_complete"] = three_prime_complete
        if translation_table is not None:
            updates["translation_table"] = translation_table
        if evidence is not None:
            updates["evidence"] = tuple(evidence)
        if supported_non_aug_offsets is not None:
            updates["supported_non_aug_offsets"] = tuple(supported_non_aug_offsets)
        if junction_offsets is not None:
            updates["junction_offsets"] = tuple(junction_offsets)
        if provenance is not None:
            updates["provenance"] = provenance
        return replace(transcript, **updates) if updates else transcript

    if isinstance(transcript, str):
        return TranscriptInput(
            sequence=transcript,
            transcript_id=transcript_id,
            gene_name=gene_name,
            cds_start=cds_start,
            cds_end=cds_end,
            reference_frame_offset=reference_frame_offset,
            five_prime_complete=five_prime_complete,
            three_prime_complete=three_prime_complete,
            translation_table=1 if translation_table is None else translation_table,
            evidence=() if evidence is None else tuple(evidence),
            supported_non_aug_offsets=(
                () if supported_non_aug_offsets is None else tuple(supported_non_aug_offsets)
            ),
            junction_offsets=() if junction_offsets is None else tuple(junction_offsets),
            provenance=provenance,
        )

    # Support orfdata.SourceRNA and PyEnsembl Transcript duck-typed objects.
    seq = getattr(transcript, "sequence", None)
    if not isinstance(seq, str) or not seq:
        raise ValueError("Transcript object does not provide a non-empty .sequence string")

    resolved_id = transcript_id
    if resolved_id is None:
        resolved_id = getattr(transcript, "versioned_id", None) or getattr(transcript, "id", None)
    resolved_gene = gene_name if gene_name is not None else getattr(transcript, "gene_name", None)

    resolved_cds_start = cds_start
    resolved_cds_end = cds_end
    if resolved_cds_start is None and getattr(transcript, "is_protein_coding", False):
        if getattr(transcript, "contains_start_codon", False):
            resolved_cds_start = getattr(transcript, "first_start_codon_spliced_offset", None)
    if resolved_cds_end is None and getattr(transcript, "is_protein_coding", False):
        if getattr(transcript, "contains_stop_codon", False):
            last_stop = getattr(transcript, "last_stop_codon_spliced_offset", None)
            if type(last_stop) is int:
                resolved_cds_end = last_stop + 1

    resolved_table = translation_table
    if resolved_table is None:
        resolved_table = (
            getattr(transcript, "source_translation_table", None)
            or getattr(transcript, "translation_table", None)
            or 1
        )

    resolved_provenance = provenance
    if resolved_provenance is None:
        src = getattr(transcript, "source", None)
        genome = getattr(transcript, "genome", None)
        if src:
            resolved_provenance = str(src)
        elif genome is not None:
            ann = getattr(genome, "annotation_name", None)
            ver = getattr(genome, "annotation_version", None)
            if ann and ver is not None:
                resolved_provenance = f"{ann}:{ver}"

    resolved_junctions = junction_offsets
    if resolved_junctions is None:
        exons = getattr(transcript, "exons", None)
        if exons and len(exons) > 1:
            # PyEnsembl Transcript.exons are in 5'-to-3' transcript order;
            # SourceRNA.exons are (start, end) 1-based inclusive tuples.
            offsets: list[int] = []
            running = 0
            for exon in exons[:-1]:
                if isinstance(exon, tuple) and len(exon) == 2:
                    running += exon[1] - exon[0] + 1
                else:
                    running += len(exon)
                if 0 < running < len(seq):
                    offsets.append(running)
            resolved_junctions = tuple(offsets)

    return TranscriptInput(
        sequence=seq,
        transcript_id=None if resolved_id is None else str(resolved_id),
        gene_name=None if resolved_gene is None else str(resolved_gene),
        cds_start=resolved_cds_start,
        cds_end=resolved_cds_end,
        reference_frame_offset=reference_frame_offset,
        five_prime_complete=five_prime_complete,
        three_prime_complete=three_prime_complete,
        translation_table=resolved_table,
        evidence=() if evidence is None else tuple(evidence),
        supported_non_aug_offsets=(
            () if supported_non_aug_offsets is None else tuple(supported_non_aug_offsets)
        ),
        junction_offsets=() if resolved_junctions is None else tuple(resolved_junctions),
        provenance=resolved_provenance,
    )


@dataclass(frozen=True)
class CoordinateMap:
    """Base-origin map connecting a reference transcript to an alternate transcript.

    For each zero-based nucleotide offset ``i`` in the alternate transcript,
    ``alt_to_ref[i]`` gives the zero-based reference transcript offset from
    which that base originates, or ``None`` if the base is inserted, comes from
    an alternative exon or fusion partner absent from the reference, or has no
    reference origin.

    Parameters
    ----------
    ref_length : int
        Length of the reference transcript in nucleotides.
    alt_to_ref : tuple of (int or None)
        Per-base reference origin for every nucleotide in the alternate
        transcript. Length equals the alternate transcript length.
    """

    ref_length: int
    alt_to_ref: tuple[int | None, ...]

    def __post_init__(self) -> None:
        if type(self.ref_length) is not int or self.ref_length < 1:
            raise ValueError("CoordinateMap.ref_length must be a positive integer")
        origins = tuple(self.alt_to_ref)
        if not origins:
            raise ValueError("CoordinateMap.alt_to_ref must be non-empty")
        for idx, origin in enumerate(origins):
            if origin is not None and (type(origin) is not int or not 0 <= origin < self.ref_length):
                raise ValueError(
                    f"CoordinateMap.alt_to_ref[{idx}] = {origin!r} is outside [0, {self.ref_length})"
                )
        object.__setattr__(self, "alt_to_ref", origins)
        ref_to_alts: dict[int, list[int]] = {}
        for alt_i, ref_i in enumerate(origins):
            if ref_i is not None:
                ref_to_alts.setdefault(ref_i, []).append(alt_i)
        object.__setattr__(
            self,
            "_ref_to_alts",
            {k: tuple(v) for k, v in ref_to_alts.items()},
        )

    @property
    def alt_length(self) -> int:
        """Length of the alternate transcript in nucleotides."""
        return len(self.alt_to_ref)

    @classmethod
    def identity(cls, length: int) -> "CoordinateMap":
        """Build a 1-to-1 coordinate map for same-length substitutions (SNVs/MNVs)."""
        return cls(ref_length=length, alt_to_ref=tuple(range(length)))

    @classmethod
    def from_alt_to_ref(
        cls,
        ref_length: int,
        alt_to_ref: Sequence[int | None],
    ) -> "CoordinateMap":
        """Build a coordinate map directly from an ``alt_to_ref`` base-origin sequence."""
        return cls(ref_length=ref_length, alt_to_ref=tuple(alt_to_ref))

    @classmethod
    def from_edits(
        cls,
        ref_length: int,
        edits: Sequence[tuple[int, int, int]],
    ) -> "CoordinateMap":
        """Build a coordinate map from sorted non-overlapping edits on the reference.

        Each edit is ``(ref_start, ref_end, alt_len)`` representing replacement
        of ``reference[ref_start:ref_end]`` with ``alt_len`` alternate bases.
        Equal-length replacements (such as SNVs ``(i, i + 1, 1)``) preserve
        1-to-1 base origin; insertions/deletions/indels of unequal length map
        inserted alternate bases to ``None`` while preserving exact origins on
        both flanks.

        Parameters
        ----------
        ref_length : int
            Length of the reference transcript.
        edits : sequence of (int, int, int)
            Non-overlapping ``(ref_start, ref_end, alt_len)`` intervals in
            ascending reference order.

        Returns
        -------
        CoordinateMap
            Base-origin coordinate map for the edited transcript.
        """
        if type(ref_length) is not int or ref_length < 1:
            raise ValueError("ref_length must be a positive integer")
        sorted_edits = sorted(edits, key=lambda item: (item[0], item[1]))
        origins: list[int | None] = []
        cursor = 0
        for ref_start, ref_end, alt_len in sorted_edits:
            if (
                type(ref_start) is not int
                or type(ref_end) is not int
                or type(alt_len) is not int
                or not 0 <= ref_start <= ref_end <= ref_length
                or alt_len < 0
            ):
                raise ValueError(f"Invalid edit interval {(ref_start, ref_end, alt_len)!r}")
            if ref_start < cursor:
                raise ValueError("Edits must be non-overlapping")
            origins.extend(range(cursor, ref_start))
            ref_span = ref_end - ref_start
            if ref_span == alt_len:
                origins.extend(range(ref_start, ref_end))
            else:
                origins.extend([None] * alt_len)
            cursor = ref_end
        origins.extend(range(cursor, ref_length))
        return cls(ref_length=ref_length, alt_to_ref=tuple(origins))

    @classmethod
    def from_aligned_blocks(
        cls,
        ref_length: int,
        alt_length: int,
        blocks: Sequence[tuple[int, int, int]],
    ) -> "CoordinateMap":
        """Build a coordinate map from ungapped aligned segments.

        Parameters
        ----------
        ref_length : int
            Length of the reference transcript.
        alt_length : int
            Length of the alternate transcript.
        blocks : sequence of (int, int, int)
            ``(ref_start, alt_start, block_length)`` ungapped matching blocks.
            Bases in ``alternate`` outside all blocks receive origin ``None``.

        Returns
        -------
        CoordinateMap
            Base-origin coordinate map covering ``alt_length`` bases.
        """
        if type(alt_length) is not int or alt_length < 1:
            raise ValueError("alt_length must be a positive integer")
        origins: list[int | None] = [None] * alt_length
        for ref_start, alt_start, block_len in blocks:
            if (
                type(ref_start) is not int
                or type(alt_start) is not int
                or type(block_len) is not int
                or block_len < 0
                or ref_start < 0
                or alt_start < 0
                or ref_start + block_len > ref_length
                or alt_start + block_len > alt_length
            ):
                raise ValueError(
                    f"Aligned block {(ref_start, alt_start, block_len)!r} is out of bounds"
                )
            for k in range(block_len):
                if origins[alt_start + k] is not None:
                    raise ValueError(f"Overlapping aligned blocks at alt offset {alt_start + k}")
                origins[alt_start + k] = ref_start + k
        return cls(ref_length=ref_length, alt_to_ref=tuple(origins))

    def map_alt_to_ref(self, alt_offset: int) -> int | None:
        """Return the reference base origin for ``alt_offset``, or ``None``."""
        if not 0 <= alt_offset < len(self.alt_to_ref):
            raise ValueError(f"alt_offset {alt_offset} out of range")
        return self.alt_to_ref[alt_offset]

    def map_ref_to_alt(self, ref_offset: int) -> int | None:
        """Return the first alternate offset originating from ``ref_offset``, or ``None``."""
        if not 0 <= ref_offset < self.ref_length:
            raise ValueError(f"ref_offset {ref_offset} out of range")
        mapped = self.__dict__["_ref_to_alts"].get(ref_offset)
        return None if not mapped else mapped[0]

    def map_ref_to_all_alts(self, ref_offset: int) -> tuple[int, ...]:
        """Return all alternate offsets originating from ``ref_offset``."""
        if not 0 <= ref_offset < self.ref_length:
            raise ValueError(f"ref_offset {ref_offset} out of range")
        return self.__dict__["_ref_to_alts"].get(ref_offset, ())

    def codon_origin(self, alt_start: int) -> tuple[int | None, str]:
        """Classify the reference base origin of a 3-base codon at ``alt_start``.

        Returns
        -------
        tuple of (int or None, str)
            ``(ref_start, origin_kind)`` where ``origin_kind`` is one of:
            ``"mapped_contiguous"`` (all 3 bases originate from consecutive
            reference bases ``[r, r+1, r+2]``), ``"crosses_join"`` (bases map
            to non-consecutive reference positions or mix reference and novel
            bases), or ``"novel_insertion"`` (no base maps to the reference).
        """
        if not 0 <= alt_start <= len(self.alt_to_ref) - 3:
            raise ValueError(f"alt_start {alt_start} does not identify a complete codon")
        b0, b1, b2 = self.alt_to_ref[alt_start : alt_start + 3]
        if b0 is None and b1 is None and b2 is None:
            return None, "novel_insertion"
        if b0 is not None and b1 == b0 + 1 and b2 == b0 + 2:
            return b0, "mapped_contiguous"
        return None, "crosses_join"

    def map_ref_codon_to_alt(self, ref_start: int) -> int | None:
        """Return the alternate offset if all 3 bases of ``ref_start`` map contiguously."""
        if not 0 <= ref_start <= self.ref_length - 3:
            raise ValueError(f"ref_start {ref_start} does not identify a complete codon")
        for alt_i in self.map_ref_to_all_alts(ref_start):
            if alt_i + 2 < len(self.alt_to_ref):
                b0, b1, b2 = self.alt_to_ref[alt_i : alt_i + 3]
                if b0 == ref_start and b1 == ref_start + 1 and b2 == ref_start + 2:
                    return alt_i
        return None
