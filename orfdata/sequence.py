"""Explicit NCBI genetic codes for validating source ORFs against references.

Tables follow NCBI gc.prt version 4.6:
https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi
Only codes with native binding fixtures are supported; other IDs fail closed.
A code is never inferred from species or a contig name.
Not a patient variant annotation engine.
"""

from dataclasses import dataclass, field
from itertools import product
from types import MappingProxyType
from typing import Mapping

_TRIPLETS = tuple("".join(c) for c in product("TCAG", repeat=3))


@dataclass(frozen=True)
class GeneticCode:
    """An NCBI translation table and its alternative initiation codons.

    An initiation codon reads as methionine only in the first position;
    elsewhere it keeps its elongation meaning (CTG is leucine in table 1).
    """

    table_id: int
    name: str
    start_codons: frozenset
    codons: Mapping = field(compare=False, repr=False)

    def translate(self, coding, *, start_codon=None):
        """Translate complete codons, including any stop, from a supported start.

        ``start_codon`` declares a source-supported start outside this code's
        initiation codons; like them, it reads as methionine.
        """
        if start_codon is not None:
            if coding[:3] != start_codon:
                raise ValueError(f"ORF declared start codon {start_codon} does not match {coding[:3]}")
        elif coding[:3] not in self.start_codons:
            raise ValueError(
                "Unsupported ORF initiation codon %s for NCBI table %d; "
                "an explicit initiation model is required" % (coding[:3], self.table_id)
            )
        residues = "".join(self.codons[coding[i : i + 3]] for i in range(0, len(coding) - 2, 3))
        return "M" + residues[1:]


def _code(table_id, name, amino_acids, starts):
    return GeneticCode(
        table_id, name,
        frozenset(c for c, s in zip(_TRIPLETS, starts) if s == "M"),
        MappingProxyType(dict(zip(_TRIPLETS, amino_acids))),
    )


GENETIC_CODES = MappingProxyType({code.table_id: code for code in (
    _code(1, "Standard",
          "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
          "---M------**--*----M---------------M----------------------------"),
    _code(2, "Vertebrate Mitochondrial",
          "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
          "----------**--------------------MMMM----------**---M------------"),
    _code(3, "Yeast Mitochondrial",
          "FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
          "----------**----------------------MM---------------M------------"),
)})

# Standard-code codon mapping retained for existing callers.
CODONS = dict(GENETIC_CODES[1].codons)


def genetic_code(table_id):
    """Return a supported NCBI table; unsupported IDs never fall back to table 1."""
    try:
        return GENETIC_CODES[table_id]
    except (KeyError, TypeError):
        raise ValueError(
            "Unsupported ORF translation table %s; no implicit standard-code fallback" % (table_id,)
        ) from None


def normalize_frameshifts(frameshifts):
    """Validate and normalize ``(coding_offset, shift)`` pairs into a dict."""
    if not frameshifts:
        return {}
    items = frameshifts.items() if isinstance(frameshifts, Mapping) else frameshifts
    normalized = {}
    for offset, shift in items:
        if type(offset) is not int or offset < 1:
            raise ValueError("Frameshift coding_offset must be a positive integer")
        if type(shift) is not int or shift not in (-2, -1, 1, 2):
            raise ValueError("Frameshift shift must be -2, -1, +1, or +2")
        if offset in normalized:
            raise ValueError(f"Duplicate frameshift at coding offset {offset}")
        normalized[offset] = shift
    return normalized


def read_orf_path(
    sequence,
    start,
    *,
    code,
    start_codon=None,
    recoded=None,
    circular=False,
    initiation=True,
    frameshifts=None,
    allow_stopless_circular=False,
):
    """Read codons from ``start`` to the first stop, returning exact RNA offsets.

    Parameters
    ----------
    sequence : str
        Spliced RNA sequence (T-alphabet).
    start : int
        0-based RNA offset of the first coding base.
    code : GeneticCode
        NCBI genetic code for decoding codons.
    start_codon : str, optional
        Source-declared non-standard initiation codon; reads as methionine.
    recoded : mapping of int to str, optional
        Map of 0-based codon index to residue for stop codons read through
        (for example ``{48: "U"}`` for selenocysteine).
    circular : bool, default False
        Whether the RNA is circular (last base joined to first).
    initiation : bool or None, default True
        Whether the first codon is a complete initiation codon (reads as ``M``).
    frameshifts : mapping or iterable of (int, int), optional
        Programmed ribosomal frameshifts as ``(coding_offset, shift)`` where
        ``coding_offset`` is the 0-based nucleotide count read before the shift
        and ``shift`` is ``-2``, ``-1`` (reread bases), ``+1``, or ``+2`` (skip
        bases).
    allow_stopless_circular : bool, default False
        If ``True`` and ``circular`` is ``True``, return one full traversal with
        ``stopped=False`` when no stop codon is reached instead of raising.

    Returns
    -------
    tuple of (str, str, bool, tuple of int)
        ``(coding, protein, stopped, rna_offsets)`` where ``rna_offsets`` gives
        the 0-based RNA offset of each base in ``coding``.
    """
    sequence = str(sequence).upper()
    length = len(sequence)
    if not 0 <= start < length:
        raise ValueError(f"Start {start} is outside the RNA sequence")
    recoded = dict(recoded or {})
    shifts = normalize_frameshifts(frameshifts)
    first = (sequence[start:] + sequence[:start])[:3] if circular else sequence[start : start + 3]
    if not initiation:
        if start_codon is not None:
            raise ValueError("A fragment without a known start cannot declare a start codon")
    elif start_codon is not None:
        if first != start_codon:
            raise ValueError(f"Expected start codon {start_codon} at {start}, found {first}")
    elif first not in code.start_codons:
        raise ValueError(
            "Unsupported ORF initiation codon %s for NCBI table %d; declare start_codon "
            "for a source-supported non-standard start" % (first, code.table_id))
    residues, coding, rna_offsets = [], [], []
    offset, coding_len = start, 0
    while True:
        codon_bases, codon_positions = [], []
        hit_end = False
        for _ in range(3):
            if coding_len in shifts:
                delta = shifts.pop(coding_len)
                offset += delta
                if not circular and not 0 <= offset < length:
                    raise ValueError(f"Frameshift at coding offset {coding_len} moves outside the RNA")
            if circular:
                if offset - start >= length:
                    hit_end = True
                    break
                pos = offset % length
            else:
                if offset >= length:
                    hit_end = True
                    break
                pos = offset
            codon_bases.append(sequence[pos])
            codon_positions.append(pos)
            offset += 1
            coding_len += 1
        if hit_end:
            if circular and not allow_stopless_circular:
                raise ValueError("No stop codon within one traversal of the circular RNA")
            break
        codon = "".join(codon_bases)
        if any(b not in "ACGT" for b in codon):
            raise ValueError(f"Ambiguous base in codon at {codon_positions[0]}")
        index = len(residues)
        residue = "M" if index == 0 and initiation else code.codons[codon]
        coding.append(codon)
        rna_offsets.extend(codon_positions)
        if residue == "*":
            if index in recoded:
                residues.append(recoded.pop(index))
                continue
            break
        if index in recoded:
            raise ValueError(f"Codon {index} ({codon}) is not a stop codon; it cannot be recoded")
        residues.append(residue)
    if recoded:
        raise ValueError(f"Recoded codons {sorted(recoded)} lie beyond the ORF's stop")
    if shifts:
        raise ValueError(f"Frameshifts at coding offsets {sorted(shifts)} lie beyond the ORF's stop")
    stopped = bool(coding) and code.codons[coding[-1]] == "*" and len(coding) - 1 == len(residues)
    return "".join(coding), "".join(residues), stopped, tuple(rna_offsets)


def read_orf(sequence, start, *, code, start_codon=None, recoded=None, circular=False, initiation=True,
             frameshifts=None, allow_stopless_circular=False):
    """Read codons from ``start`` to the first stop; return ``(coding, protein, stopped)``.

    The first codon must be one of the code's initiation codons, or exactly
    ``start_codon`` when the source declares another one; either way it reads
    as methionine. ``recoded`` maps 0-based codon indexes to residues for stop
    codons the source says are read through, such as selenocysteine ``U``.
    A circular sequence is read across its junction at most once around unless
    ``allow_stopless_circular=True``; a linear one that ends before a stop
    gives ``stopped=False``.
    """
    coding, protein, stopped, _ = read_orf_path(
        sequence, start, code=code, start_codon=start_codon, recoded=recoded,
        circular=circular, initiation=initiation, frameshifts=frameshifts,
        allow_stopless_circular=allow_stopless_circular,
    )
    return coding, protein, stopped


_DNA_COMPLEMENT = str.maketrans("ACGTRYKMBVDHNacgtrykmbvdhn", "TGCAYRMKVBHDNtgcayrmkvbhdn")


def reverse_complement_dna(sequence):
    """Return the reverse complement of a DNA string, IUPAC ambiguity codes included."""
    return sequence.translate(_DNA_COMPLEMENT)[::-1]


def translate_reference(sequence):
    """Match the original catalogue builder's standard-code initiation rules."""
    residues = []
    for offset in range(0, len(sequence) - 2, 3):
        codon = sequence[offset : offset + 3]
        aa = "M" if offset == 0 and codon in ("ATG", "CTG", "TTG") else CODONS[codon]
        if aa == "*":
            return "".join(residues), True
        residues.append(aa)
    return "".join(residues), False
