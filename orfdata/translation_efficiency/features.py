"""Descriptive sequence features of a spliced mRNA in transcript coordinates."""

from dataclasses import dataclass
from importlib import import_module

from ..sequence import genetic_code
from ..translation_initiation import (
    TranscriptInput,
    find_stop_offsets_by_frame,
    normalize_transcript_sequence,
    score_kozak,
)


def spliced_transcript(utr5: str, cds: str, utr3: str, *, junction_offsets=()) -> TranscriptInput:
    """Join three transcript-oriented regions, retaining their exact boundaries.

    Parameters
    ----------
    utr5, cds, utr3 : str
        Spliced DNA or RNA in 5′ to 3′ order. Use an empty string for an
        absent UTR. Include the terminal stop in a complete CDS.
    junction_offsets : iterable of int
        Zero-based starts of downstream exons in the joined transcript.

    Returns
    -------
    TranscriptInput
        Normalized sequence and half-open CDS interval.
    """
    leader = "" if utr5 == "" else normalize_transcript_sequence(utr5)
    coding = normalize_transcript_sequence(cds)
    trailer = "" if utr3 == "" else normalize_transcript_sequence(utr3)
    return TranscriptInput(
        leader + coding + trailer,
        cds_start=len(leader),
        cds_end=len(leader) + len(coding),
        junction_offsets=tuple(junction_offsets),
    )


@dataclass(frozen=True, slots=True)
class TranslationFeatures:
    """Lengths in nt, sequence counts and optional folding energies in kcal/mol."""

    utr5_len: int
    cds_len: int
    utr3_len: int
    n_uaug: int | None
    n_uorf: int | None
    kozak_matches: int | None
    cap60_mfe: float | None
    aug_mfe: float | None


def translation_features(transcript: TranscriptInput, *, fold: bool = False) -> TranslationFeatures:
    """Describe the supplied spliced RNA independently of predicted translation efficiency.

    Parameters
    ----------
    transcript : TranscriptInput
        A transcript with both CDS boundaries. A uORF here is an AUG and
        its first in-frame stop wholly within the annotated 5′ UTR.
    fold : bool
        Use optional ViennaRNA on the first 60 leader bases and positions
        −30 through +30 (A of AUG is +1). Incomplete windows stay missing.

    Returns
    -------
    TranslationFeatures
        Unknown or absent sequence gives null counts. A Kozak count requires
        an AUG and both key bases. No prediction is inferred from these values.
    """
    seq, start, end = transcript.sequence, transcript.cds_start, transcript.cds_end
    if start is None or end is None:
        raise ValueError("Both CDS boundaries are required for translation features")
    leader = seq[:start]
    n_uaug = n_uorf = kozak = cap_mfe = aug_mfe = None
    if leader and not set(leader) - set("ACGT"):
        n_uaug = leader.count("ATG")
        n_uorf = 0
        if n_uaug:
            stops, _, _ = find_stop_offsets_by_frame(leader, genetic_code(transcript.translation_table))
            n_uorf = sum(stop is not None and leader.startswith("ATG", i)
                         for i, stop in enumerate(stops))
    if seq[start:start + 3] == "ATG":
        context = score_kozak(seq, start)
        if context.key_positions_observed == 2:
            kozak = context.key_positions_matching
    if fold:
        try:
            rna = import_module("RNA")
        except ImportError as exc:
            raise ImportError("Folding requires pip install 'orfdata[viennarna]'") from exc
        if len(leader) >= 60 and not set(leader[:60]) - set("ACGT"):
            cap_mfe = float(rna.fold(leader[:60].replace("T", "U"))[1])
        if start >= 30 and start + 30 <= len(seq) and seq[start:start + 3] == "ATG":
            window = seq[start - 30:start + 30]
            if not set(window) - set("ACGT"):
                aug_mfe = float(rna.fold(window.replace("T", "U"))[1])
    return TranslationFeatures(start, end - start, len(seq) - end, n_uaug, n_uorf, kozak,
                               cap_mfe, aug_mfe)
