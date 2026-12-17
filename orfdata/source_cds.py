"""A CDS a source annotates on a viral genome, placed as a SourceRNA and read as an ORF."""

from .model import TranscriptORF
from .rna import RNAEdit, SourceRNA

_COMPLEMENT = str.maketrans("ACGT", "TGCA")


def source_cds_orf(genome, blocks, strand, *, context, label, accession, protein_id, gene, source,
                   protein, translation_table, start_complete, start_codon=None, phase=0,
                   edits=(), recoded=None, products=()):
    """The ORF of one source CDS on ``genome`` (named ``label``), exactly as the source gives it.

    ``blocks`` are the CDS's 1-based inclusive genomic blocks in reading order,
    which wrap the origin of a circular genome, reread a base at a -1 frameshift,
    or skip bases at a +1 frameshift where the source says so. ``edits`` applies
    source-documented post-transcriptional :class:`~orfdata.RNAEdit` substitutions
    (such as HDV ADAR1 editing) to the RNA without mutating ``genome``. The ORF is
    read from the first base to the first stop, and must translate to the source
    ``protein`` with its ordered genomic blocks accounting for every coding base;
    otherwise this raises ``ValueError`` and the caller keeps the CDS out, with
    the reason.
    """
    reference_coding = "".join(
        genome[a - 1:b] if strand == "+" else genome[a - 1:b].translate(_COMPLEMENT)[::-1]
        for a, b in blocks
    )
    edit_tuple = tuple(edits)
    if edit_tuple:
        chars = list(reference_coding)
        for edit in edit_tuple:
            if not isinstance(edit, RNAEdit):
                raise TypeError("edits must contain RNAEdit instances")
            if edit.position >= len(chars):
                raise ValueError(f"RNAEdit position {edit.position} lies outside {protein_id}")
            if chars[edit.position] != edit.reference_base:
                raise ValueError(
                    f"RNAEdit reference base {edit.reference_base} at {edit.position} "
                    f"disagrees with genomic base {chars[edit.position]}"
                )
            chars[edit.position] = edit.edited_base
        coding = "".join(chars)
    else:
        coding = reference_coding
    rna = SourceRNA(
        id=f"{accession}:CDS:{protein_id}", sequence=coding, reference=context, source=source,
        contig=label, strand=strand, exons=blocks, gene_name=gene, biotype="source_CDS_fragment",
        contig_length=len(genome), edits=edit_tuple)
    orf = TranscriptORF.at(
        rna, 0, orf_id=protein_id, source=source, protein=protein, translation_table=translation_table,
        orf_type="reference_CDS", start_codon=start_codon, start_complete=start_complete, phase=phase,
        recoded=recoded, products=products)
    if orf.coding_sequence != coding:
        raise ValueError("coding boundaries do not translate exactly")
    # Every coding base must be accounted for in translation order, including
    # -1 ribosomal-slippage CDSs that reread a genomic base across adjacent blocks.
    if sum(b - a + 1 for a, b in orf.ordered_coding_blocks) != len(orf.coding_sequence):
        raise ValueError("ordered genomic blocks do not account for every coding base")
    return orf
