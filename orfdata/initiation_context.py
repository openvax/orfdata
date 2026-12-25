"""Loose, positional initiation priors, separate from translation observations."""

from dataclasses import asdict, dataclass, replace
from functools import cache
from importlib.resources import files
from typing import Optional

from .sequence import genetic_code, reverse_complement_dna


@dataclass(frozen=True, slots=True)
class InitiationEfficiency:
    """Model-predicted translation initiation site (TIS) relative reporter efficiency and 95% bounds.

    All three values are in the Noderer et al. (2014) FACS-seq relative
    reporter scale, which can exceed 100. They are a sequence-context model
    prediction and carry no experimental evidence that a cell uses this start.
    """

    efficiency: int
    lower_bound: int
    upper_bound: int
    model: str = "noderer2014"


@cache
def noderer_table() -> bytes:
    """Read Table S2 once on first use. Each context occupies three bytes."""
    return files("orfdata").joinpath("data", "initiation", "noderer2014.bin").read_bytes()


_BASE4 = str.maketrans("ACGT", "0123")


def predict_initiation_efficiency(sequence: str, start_offset: int) -> InitiationEfficiency | None:
    """Predict mammalian AUG translation initiation site (TIS) reporter efficiency from Noderer et al. (2014) Table S2.

    Scores one proposed AUG start codon using its 11-base local transcript
    context (-6 through +5, with the A of AUG at +1). Returns a sequence-model
    prediction in relative reporter units, not evidence of in vivo translation.

    Parameters
    ----------
    sequence : str
        Transcript-oriented DNA or RNA (5'-to-3'). Only the 11 bases at −6
        through +5 around ``start_offset`` are used.
    start_offset : int
        Zero-based index of the first nucleotide of the proposed start codon in
        ``sequence``.

    Returns
    -------
    InitiationEfficiency or None
        Model-predicted relative reporter units and 95% bounds. A non-AUG,
        missing flanks, or ambiguous bases in the window return ``None``.

    Raises
    ------
    ValueError
        If ``start_offset`` does not identify a complete codon in ``sequence``.
    """
    if type(start_offset) is not int or not 0 <= start_offset <= len(sequence) - 3:
        raise ValueError("start_offset must identify a complete codon in the sequence")
    if start_offset < 6 or start_offset + 5 > len(sequence):
        return None
    window = sequence[start_offset - 6 : start_offset + 5].upper().replace("U", "T")
    if window[6:9] != "ATG" or any(base not in "ACGT" for base in window):
        return None
    # Table S2 is packed in lexicographic order of the eight flanking bases.
    index = 3 * int((window[:6] + window[9:]).translate(_BASE4), 4)
    estimate, low, high = noderer_table()[index : index + 3]
    return InitiationEfficiency(estimate, low, high)


# A of ATG is +1; there is no position zero. The outer GCC is optional.
KOZAK_PREFERENCES = {
    -9: "G",
    -8: "C",
    -7: "C",
    -6: "G",
    -5: "C",
    -4: "C",
    -3: "AG",
    -2: "C",
    -1: "C",
    4: "G",
}


@dataclass(frozen=True)
class InitiationContext:
    """Transcript-oriented sequence context around a proposed translation initiation site (TIS).

    Stores the observed bases flanking a proposed start codon in 5'-to-3'
    transcript order. Missing flanks are empty or short strings, never inferred
    from protein sequence or intronic genomic adjacency. Ambiguous bases remain
    unknown. ``genomic_positions`` are optional 1-based placements in sequence
    order. ``start_offset`` is a zero-based offset in the supplied transcript
    sequence; it is not measured from a verified transcription start site
    (TSS / 5' cap) unless ``five_prime_complete`` is ``True``.
    """

    upstream: str
    start_codon: str
    downstream: str
    genomic_positions: tuple = ()
    source: Optional[str] = None
    source_transcript_id: Optional[str] = None
    start_offset: Optional[int] = None
    five_prime_complete: Optional[bool] = None
    unavailable_reason: Optional[str] = None

    def __post_init__(self):
        sequence = self.upstream + self.start_codon + self.downstream
        if (
            len(self.upstream) > 9
            or len(self.downstream) > 6
            or any(b not in "ACGTRYSWKMBDHVN" for b in sequence)
            or (len(self.start_codon) != 3 and not self.unavailable_reason)
        ):
            raise ValueError("Invalid initiation-context sequence")
        if self.unavailable_reason and sequence:
            raise ValueError("Unavailable context must not carry unvalidated sequence")
        if self.genomic_positions and (
            len(self.genomic_positions) != len(sequence)
            or any(type(p) is not int or p < 1 for p in self.genomic_positions)
            or len(set(self.genomic_positions)) != len(self.genomic_positions)
        ):
            raise ValueError("Invalid initiation-context genomic placements")
        if self.start_offset is not None and (
            type(self.start_offset) is not int or self.start_offset < len(self.upstream)
        ):
            raise ValueError("Invalid initiation-context start offset")
        if self.five_prime_complete is not None and type(self.five_prime_complete) is not bool:
            raise ValueError("five_prime_complete must be True, False or None")

    @property
    def relative_positions(self):
        """Kozak numbering for every retained base, without a position zero."""
        return tuple(range(-len(self.upstream), 0)) + tuple(
            range(1, len(self.start_codon) + len(self.downstream) + 1)
        )

    @property
    def initiation_efficiency(self) -> InitiationEfficiency | None:
        """Return the mammalian sequence prediction if this context supports it."""
        if self.unavailable_reason:
            return None
        return predict_initiation_efficiency(
            self.upstream + self.start_codon + self.downstream, len(self.upstream)
        )

    @property
    def assessment(self):
        """Return observed preferences, missingness and a qualitative prior.

        Match counts are descriptive, not calibrated probabilities or a
        translation threshold. A mismatch never establishes no initiation.
        Non-ATG starts are retained without predicting their efficiency.
        """
        sequence = self.upstream + self.start_codon + self.downstream
        bases = dict(zip(self.relative_positions, sequence))
        positions = []
        for position, preferred in KOZAK_PREFERENCES.items():
            base = bases.get(position)
            positions.append(
                {
                    "position": position,
                    "base": base,
                    "preferred": preferred,
                    "matches": base in preferred if base is not None and base in "ACGT" else None,
                }
            )
        key = [p for p in positions if p["position"] in (-3, 4)]
        observed = sum(p["matches"] is not None for p in key)
        matches = sum(p["matches"] is True for p in key)
        if self.unavailable_reason:
            status, interpretation = "unavailable", "sequence_context_unavailable"
        else:
            status = (
                "complete"
                if len(self.upstream) == 9
                and len(self.downstream) == 6
                and all(b in "ACGT" for b in sequence)
                else "partial"
            )
            interpretation = (
                "both_key_preferences_present"
                if matches == 2
                else "one_key_preference_present"
                if matches == 1
                else "no_observed_key_preference; initiation_still_possible"
                if observed
                else "key_positions_unknown; initiation_unresolved"
            )
        codon = self.start_codon
        atg = None if len(codon) != 3 or any(b not in "ACGT" for b in codon) else codon == "ATG"
        boundary = (
            (
                "at_verified_5prime_end; conventional_scanning_uncertain"
                if self.five_prime_complete
                else "at_supplied_sequence_start; true_5prime_end_unverified"
            )
            if self.start_offset == 0
            else None
        )
        return {
            "policy": "isovar.initiation_context.v1",
            "status": status,
            "display": self.upstream + "[" + codon + "]" + self.downstream if sequence else None,
            "is_atg": atg,
            "kozak_positions": positions,
            "key_positions_observed": observed,
            "key_positions_matching": matches,
            "interpretation": interpretation,
            "sequence_boundary_note": boundary,
            "cap_distance_nt": self.start_offset if self.five_prime_complete is True else None,
            "translation_evidence": "sequence_prior_only; not_observed",
        }

    def to_dict(self):
        """Serialize raw sequence/provenance and the reproducible assessment."""
        result = asdict(self)
        result["assessment"] = self.assessment
        return result


def annotate_initiation_context(sequence, start, *, five_prime_complete=None):
    """Extract up to 9 upstream and 6 downstream bases from a supplied RNA.

    Parameters
    ----------
    sequence : str
        Transcript-oriented sequence, accepting RNA U or DNA T and IUPAC
        ambiguity. It need not be a complete mature mRNA.
    start : int
        Zero-based offset of a complete proposed initiation codon. ATG is
        not required; retained non-ATG codons receive no efficiency claim.
    five_prime_complete : bool or None
        Caller evidence that the sequence begins at the biological 5-prime
        end. The default leaves the cap distance unknown.

    Returns
    -------
    InitiationContext
        Observed flanks and a loose positional assessment. Partial contexts
        and ATG at the first three bases are retained, never filtered out.
    """
    sequence = sequence.upper().replace("U", "T")
    if type(start) is not int or not 0 <= start <= len(sequence) - 3:
        raise ValueError("start must identify a complete codon in the sequence")
    return InitiationContext(
        sequence[max(0, start - 9) : start],
        sequence[start : start + 3],
        sequence[start + 3 : start + 9],
        start_offset=start,
        five_prime_complete=five_prime_complete,
    )


def map_initiation_position(orf, position, *, genome_build):
    """Map a 1-based genomic base into ``orf``'s spliced initiation context."""
    if type(position) is not int or position < 1:
        raise ValueError("position must be a positive integer")
    if genome_build != orf.genome_build:
        raise ValueError(f"Expected genome build {orf.genome_build}, got {genome_build}")
    context = orf.initiation_context
    if context is None or position not in context.genomic_positions:
        return None
    index = context.genomic_positions.index(position)
    relative = context.relative_positions[index]
    sequence = context.upstream + context.start_codon + context.downstream
    coding = orf.map_genomic_position(position, genome_build=genome_build)
    roles = ["initiation_context"]
    if relative in KOZAK_PREFERENCES:
        roles.append("kozak_preference_position")
    if coding is not None:
        roles.append(coding["role"])
    return {
        "orf_id": orf.orf_id,
        "genome_build": orf.genome_build,
        "contig": orf.contig,
        "position": position,
        "context_position": relative,
        "roles": roles,
        "transcript_base": sequence[index],
        "genomic_ref": sequence[index]
        if orf.strand == "+"
        else reverse_complement_dna(sequence[index]),
        "coding_annotation": coding,
        "initiation_assessment": context.assessment,
        "mutant_translation_evidence": "not_assessed",
    }


def annotate_initiation_snv(orf, position, ref, alt, *, genome_build):
    """Compare REF-validated reference and alternate initiation contexts on ``orf``."""
    if ref not in ("A", "C", "G", "T") or alt not in ("A", "C", "G", "T") or ref == alt:
        raise ValueError("Provide distinct single-base forward-genomic REF and ALT")
    annotation = map_initiation_position(orf, position, genome_build=genome_build)
    if annotation is None:
        raise ValueError("Initiation context is unavailable or does not cover position")
    if ref != annotation["genomic_ref"]:
        raise ValueError(
            "REF mismatch: expected {}, got {}".format(annotation["genomic_ref"], ref)
        )
    context = orf.initiation_context
    index = context.genomic_positions.index(position)
    transcript_alt = alt if orf.strand == "+" else reverse_complement_dna(alt)
    sequence = context.upstream + context.start_codon + context.downstream
    altered = sequence[:index] + transcript_alt + sequence[index + 1 :]
    start = len(context.upstream)
    mutant = replace(
        context,
        upstream=altered[:start],
        start_codon=altered[start : start + 3],
        downstream=altered[start + 3 :],
    )
    changes = []
    relative = annotation["context_position"]
    if 1 <= relative <= 3:
        changes.append(
            "ATG_lost"
            if context.start_codon == "ATG"
            else "ATG_gained"
            if mutant.start_codon == "ATG"
            else "start_codon_changed"
        )
    if relative in KOZAK_PREFERENCES:
        preferred = KOZAK_PREFERENCES[relative]
        before, after = sequence[index] in preferred, transcript_alt in preferred
        changes.append(
            "kozak_preference_gained"
            if not before and after
            else "kozak_preference_lost"
            if before and not after
            else "kozak_preference_unchanged"
        )
    codons = None
    effective_table = getattr(orf, "effective_translation_table", orf.translation_table)
    if relative > 0 and annotation["coding_annotation"] is not None and effective_table is not None:
        offset = start + (relative - 1) // 3 * 3
        before, after = sequence[offset : offset + 3], altered[offset : offset + 3]
        if len(before) == 3 and all(b in "ACGT" for b in before + after):
            table = genetic_code(effective_table).codons
            codons = {
                "reference_codon": before,
                "alternate_codon": after,
                "reference_codon_translation": table[before],
                "alternate_codon_translation": table[after],
                "interpretation": "codon_translation_if_frame_retained; initiation_not_demonstrated",
            }
    return dict(
        **annotation,
        variant={"ref": ref, "alt": alt, "transcript_alt": transcript_alt},
        sequence_changes=changes,
        reference_context=context.to_dict(),
        alternate_context=mutant.to_dict(),
        codon_consequence=codons,
        translation_change="not_measured",
    )
