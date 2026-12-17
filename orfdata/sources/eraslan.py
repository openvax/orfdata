"""Eraslan et al. 2019 companion human tissue major-isoform, exon/intron, and PTR views.

Imports the companion reprocessing of the Wang et al. 2019 29-tissue healthy
human atlas (Eraslan et al. 2019, *Molecular Systems Biology*, ``PMC6379048``,
``doi:10.15252/msb.20188513``, CC-BY-4.0) as a separate dataset release
(``eraslan-human-tissue-companion``) rather than silently mixing it into
``wang-human-tissue-abundance`` or counting it as independent biological
replicates.

Included CC-BY-4.0 source tables:

- **Table EV1** (``MSB-15-e8513-s003.zip``): Natural-scale protein iBAQ for
  15,210 protein-group/transcript rows across 13,664 genes and 29 tissues
  (441,090 cells; 321,062 positive measurements and 120,028 unquantified zeros).
- **Table EV2** (``MSB-15-e8513-s004.zip``): Replicate-level exonic and intronic
  RNA-seq read counts for 13,044 protein-level major isoforms across 54
  replicates spanning 29 tissues (704,376 exonic + 704,376 intronic integer
  read counts; zeros are genuine measured zero read counts).
- **Table EV3** (``MSB-15-e8513-s005.zip``): Matched log10 mRNA (median across
  replicates, FPKM), median-centered log10 protein (iBAQ), and derived log10
  protein-to-mRNA ratio (PTR) for 11,575 genes across 29 tissues (335,675 cells
  per view; 232,919 measured and 102,756 explicitly ``NA`` on an identical joint
  missingness mask).
- **Wang Table EV1 sample sheet** (``MSB-15-e8503-s003.zip``, shared by SHA-256
  with ``wang-human-tissue-abundance``): Original specimen identifiers
  (``V122``..``V176``), RNA/MS run IDs, and donor sex/age metadata for the same
  29 adjacent cryosection tissue specimens (Bone marrow ``V364`` excluded for
  lack of RNA).

Design invariants:

- **No double counting**: Every ``Sample`` reuses Wang's exact specimen ID and
  marks ``reanalysis_of="wang-human-tissue-abundance"``,
  ``independent_study=False``, and ``additional_biological_replicate=False``.
- **Major-isoform rule stays analysis metadata**: Eraslan selects one
  protein-level major isoform per gene based on protein abundance. EV1 remains
  scoped as ``protein_group`` with ``ReferenceMapping(status="unresolved")`` so
  isoform-unique peptide attribution is never overclaimed.
- **Native missingness and scale semantics**: EV1 zeros are unquantified
  (``not_measured``, ``value=None``), EV2 zeros are measured integer read counts
  (``measured``, ``value=0.0``), and EV3 ``NA`` entries remain explicit
  ``missing`` observations on ``scale="log"``, ``log_base=10.0``.
"""

import csv
import io
import math
import re
import zipfile
from typing import Any

from ..dataset import QuantitativeDataset
from ..measurements import Assay, Measurement, Sample
from ..pairing import AssayPair, TargetRelation
from ..reference import ScopedTarget
from ..reference_mapping import ReferenceMapping

ERASLAN_CITATION = (
    "Eraslan B, Wang D, Gusic M, Prokisch H, Hallstrom BM, Uhlen M, "
    "Asplund A, Ponten F, Wieland T, Hopf T, Hahne H, Kuster B, Gagneur J. "
    "Quantification and discovery of sequence determinants of protein-per-mRNA "
    "amount in 29 human tissues. Molecular Systems Biology. 2019;15(2):e8513. "
    "doi:10.15252/msb.20188513"
)

WANG_CITATION = (
    "Wang D, Eraslan B, Wieland T, Hallstrom B, Hopf T, Zolg DP, Zecha J, "
    "Asplund A, Li LH, Meng C, Frejno M, Schmidt T, Schnatbaum K, Wilhelm M, "
    "Ponten F, Uhlen M, Gagneur J, Hahne H, Kuster B. A deep proteome and "
    "transcriptome abundance atlas of 29 healthy human tissues. "
    "Molecular Systems Biology. 2019;15(2):e8503. doi:10.15252/msb.20188503"
)

ERASLAN_CODE_REPOSITORY = (
    "https://github.com/EraslanBas/HumanTransProt/tree/"
    "b4d923622e13b25fe99cb7efcbd55af29ac11c04"
)

MAJOR_ISOFORM_RULE = (
    "Protein-level major isoform selected by Eraslan et al. (2019) from "
    "Wang et al. (2019) protein-group iBAQ across 29 tissues; analysis "
    "selection metadata only, not proof that every peptide uniquely "
    "identifies that isoform."
)

ERASLAN_TISSUE_ALIASES = {
    "Adrenal": "Adrenal gland",
    "Appendices": "Appendix",
    "Fallopiantube": "Fallopian tube",
    "Lymphnode": "Lymph node",
    "Salivarygland": "Salivary gland",
    "Smallintestine": "Small intestine",
    "Smoothmuscle": "Smooth muscle",
    "Urinarybladder": "Urinary bladder",
}

WANG_SAMPLE_HEADERS = (
    "Tissue name",
    "Synonyms",
    "Tissue ID",
    "Tissue status",
    "RNA-Seq Data ID",
    "Gender of donor",
    "Age of donor",
    "MS Experiment ID",
    "Proteases",
    "Fragmentation techniques",
    "Mass spectrometer",
    "Search engine",
    "Used for…",
)

EV1_ID_HEADERS = ("EnsemblGeneID", "EnsemblTranscriptID", "EnsemblProteinID")
EV2_ID_HEADERS = ("GeneName", "EnsemblGeneID", "EnsemblTranscriptID")
EV3_ID_HEADERS = ("GeneName", "EnsemblGeneID", "EnsemblTranscriptID", "EnsemblProteinID")

PTR_TOLERANCE = 0.002


def eraslan_manifest():
    """Return the pinned ``eraslan-human-tissue-companion`` manifest offline.

    Returns
    -------
    DatasetManifest
        Manifest for the companion Eraslan et al. 2019 human tissue view.
    """
    from ..datasets import DatasetRegistry

    return DatasetRegistry().info("eraslan-human-tissue-companion")


def build_eraslan(*, cache_root=None, source_paths=None, force=False, download_options=None):
    """Explicitly build ``eraslan-human-tissue-companion`` locally from pinned sources.

    Parameters
    ----------
    cache_root : str or pathlib.Path, optional
        Cache directory for downloaded sources and the materialized SQLite file.
    source_paths : dict, optional
        Optional mapping of ``asset_id`` to local file paths for offline builds.
    force : bool, default False
        Rebuild even when a matching materialized dataset already exists.
    download_options : dict, optional
        Additional keyword arguments forwarded to DataCache downloads.

    Returns
    -------
    QuantitativeDataset
        Opened read-only dataset backed by the newly built SQLite release.
    """
    from ..datasets import build_dataset

    manifest = eraslan_manifest()
    return build_dataset(
        manifest,
        lambda inputs, output: import_eraslan(inputs, output, manifest),
        cache_root=cache_root,
        source_paths=source_paths,
        force=force,
        download_options=download_options,
    )


def eraslan_companion_coverage():
    """Return the audited Eraslan et al. 2019 companion coverage summary offline.

    Returns
    -------
    dict
        Reconciled EV1/EV2/EV3 table counts, zero/NA conventions, major-isoform
        attribution boundaries, and non-duplication relationship to
        ``wang-human-tissue-abundance``.
    """
    return {
        "dataset_id": "eraslan-human-tissue-companion",
        "dataset_version": "2026-12-17.1",
        "reanalysis_of": "wang-human-tissue-abundance",
        "reanalysis_version": "2026-10-12.1",
        "independent_study": False,
        "additional_biological_replicate": False,
        "citation": ERASLAN_CITATION,
        "source_atlas_citation": WANG_CITATION,
        "author_code_repository": ERASLAN_CODE_REPOSITORY,
        "license": "CC-BY-4.0",
        "license_url": "https://creativecommons.org/licenses/by/4.0/",
        "redistributable": True,
        "samples": 29,
        "ev1_natural_ibaq": {
            "rows": 15210,
            "unique_genes": 13664,
            "unique_transcripts": 15210,
            "unique_proteins": 15210,
            "multi_isoform_genes": 1196,
            "cells": 441090,
            "measured_positive_cells": 321062,
            "unquantified_zero_cells": 120028,
            "zero_semantics": "not_measured",
        },
        "ev2_major_isoform_read_counts": {
            "rows": 13044,
            "unique_genes": 13044,
            "unique_transcripts": 13044,
            "replicate_runs": 54,
            "exonic_cells": 704376,
            "exonic_zero_cells": 44338,
            "intronic_cells": 704376,
            "intronic_zero_cells": 116320,
            "zero_semantics": "measured_zero_read_count",
        },
        "ev3_matched_log10_matrix": {
            "rows": 11575,
            "unique_genes": 11575,
            "unique_transcripts": 11575,
            "unique_proteins": 11575,
            "cells_per_view": 335675,
            "measured_cells_per_view": 232919,
            "na_cells_per_view": 102756,
            "joint_missingness_mask": True,
            "ptr_max_rounding_difference": 0.001,
            "scale": "log10",
            "mrna_cutoff_note": (
                "Source README states values that are 0 in natural scale and "
                "FPKM values smaller than 1 in log10 scale are encoded as NA "
                "(minimum measured log10 mRNA value in EV3 is 1.0)."
            ),
        },
        "total_measurements": 2856867,
        "major_isoform_rule": MAJOR_ISOFORM_RULE,
        "ncorf_wide_atlas": False,
    }


def parse_natural_ibaq(value):
    """Parse a nonnegative finite natural-scale iBAQ text cell from Table EV1.

    Parameters
    ----------
    value : str or int or float
        Raw table cell text or numeric scalar.

    Returns
    -------
    float
        Nonnegative finite numeric value.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise ValueError("EV1 iBAQ cell must be an explicit number")
    text = value.strip() if isinstance(value, str) else None
    if text is not None and not re.fullmatch(
        r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text
    ):
        raise ValueError(f"Unknown EV1 natural-scale iBAQ sentinel: {value!r}")
    number = float(text if text is not None else value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"EV1 iBAQ must be finite and nonnegative, got {value!r}")
    if (
        number == 0
        and text is not None
        and any(c in "123456789" for c in text.split("e")[0].split("E")[0])
    ):
        raise ValueError(f"EV1 numeric text underflows to zero: {value!r}")
    return number


def parse_read_count(value):
    """Parse a nonnegative integer aligned read count from Table EV2.

    Parameters
    ----------
    value : str or int
        Raw table cell text or integer.

    Returns
    -------
    int
        Nonnegative integer read count.
    """
    if isinstance(value, bool):
        raise ValueError("EV2 read count cannot be boolean")
    if isinstance(value, int):
        if value < 0:
            raise ValueError(f"EV2 read count must be nonnegative, got {value!r}")
        return value
    if not isinstance(value, str) or not re.fullmatch(r"\d+", value.strip()):
        raise ValueError(f"EV2 read count must be a nonnegative integer, got {value!r}")
    return int(value.strip())


def parse_log10_value(value):
    """Parse an explicit ``NA`` or finite log10 number from Table EV3.

    Parameters
    ----------
    value : str or int or float
        Raw table cell text (often left-padded with spaces in R exports).

    Returns
    -------
    float or None
        Finite float on the log10 scale, or ``None`` when the cell is ``NA``.
    """
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise ValueError(f"EV3 log10 cell must be a number or NA, got {value!r}")
    if isinstance(value, str):
        text = value.strip()
        if text == "NA":
            return None
        if not re.fullmatch(r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text):
            raise ValueError(f"Unknown EV3 log10 sentinel: {value!r}")
        number = float(text)
    else:
        number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"EV3 log10 value must be finite, got {value!r}")
    return number


def read_wang_specimen_metadata(path, expected_tissues, *, expected_quantitative_rows=None):
    """Read Wang et al. 2019 specimen metadata from ``Table_EV1.xlsx``.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``MSB-15-e8503-s003.zip`` containing ``Table_EV1.xlsx``.
    expected_tissues : sequence of str
        Canonical tissue names expected for the matched RNA/protein panel.
    expected_quantitative_rows : int, optional
        Expected number of ``Quantitative proteome`` rows in the metadata sheet
        (30 in the full Wang release, including Bone marrow without RNA).

    Returns
    -------
    dict
        Mapping from canonical tissue name to specimen metadata dictionary
        including ``Tissue ID``, ``RNA-Seq Data ID``, ``MS Experiment ID``, and
        ``source_line``.
    """
    from openpyxl import load_workbook

    expected_set = set(expected_tissues)
    with zipfile.ZipFile(path) as archive, archive.open("Table_EV1.xlsx") as stream:
        workbook = load_workbook(stream, read_only=True, data_only=True)
        try:
            rows = workbook["A. Sample information"].values
            header = next(rows)
            if header != WANG_SAMPLE_HEADERS:
                raise ValueError("Unexpected Wang healthy-tissue sample headers")
            found = {}
            matched = {}
            for line, row in enumerate(rows, 2):
                if "Quantitative proteome" not in str(row[-1]):
                    continue
                tissue = row[0]
                if tissue in found:
                    raise ValueError(f"Duplicate Wang quantitative tissue specimen: {tissue!r}")
                found[tissue] = row
                if tissue in expected_set:
                    if row[4] in (None, "-"):
                        raise ValueError(
                            f"Matched Wang tissue {tissue!r} lacks an RNA sample identifier"
                        )
                    matched[tissue] = dict(zip(WANG_SAMPLE_HEADERS, row), source_line=line)
        finally:
            workbook.close()
    if expected_quantitative_rows is not None and len(found) != expected_quantitative_rows:
        raise ValueError(
            f"Wang quantitative specimen count changed: expected {expected_quantitative_rows}, "
            f"found {len(found)}"
        )
    if set(matched) != expected_set:
        raise ValueError("Wang specimen metadata does not match the declared tissue set")
    return matched


def read_zip_tsv(path, member):
    """Read a UTF-8 tab-separated table member from a zip archive.

    Parameters
    ----------
    path : str or pathlib.Path
        Zip archive path.
    member : str
        Archive member path inside the zip file.

    Returns
    -------
    tuple[tuple[str, ...], list[tuple[int, list[str]]]]
        ``(header, rows)`` where each entry in ``rows`` is ``(line_number, cells)``
        starting at line 2 for the first data row.
    """
    with zipfile.ZipFile(path) as archive, archive.open(member) as raw:
        reader = csv.reader(io.TextIOWrapper(raw, encoding="utf-8"), delimiter="\t")
        header = tuple(next(reader))
        rows = [(line, row) for line, row in enumerate(reader, 2)]
    return header, rows


def resolve_tissue_name(prefix, tissue_aliases):
    """Map an Eraslan column prefix to Wang's canonical tissue name.

    Parameters
    ----------
    prefix : str
        Tissue prefix from an Eraslan EV1/EV2/EV3 column header.
    tissue_aliases : mapping
        Mapping of Eraslan prefixes to Wang canonical tissue names.

    Returns
    -------
    str
        Canonical tissue name matching ``A. Sample information``.
    """
    return tissue_aliases.get(prefix, prefix)


def parse_eraslan_ev1(path, expected_tissues, tissue_aliases=ERASLAN_TISSUE_ALIASES):
    """Parse Eraslan Table EV1 natural-scale protein iBAQ values.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``MSB-15-e8513-s003.zip`` containing ``Table_EV1/Table_EV1.tsv``.
    expected_tissues : sequence of str
        Canonical tissue names expected across the iBAQ columns.
    tissue_aliases : mapping, optional
        Mapping from Eraslan prefixes to canonical Wang tissue names.

    Returns
    -------
    tuple[tuple[tuple[str, str], ...], list[dict[str, Any]]]
        ``(tissue_columns, records)`` where ``tissue_columns`` contains
        ``(canonical_tissue, raw_column_name)`` pairs and each record stores
        line number, Ensembl IDs, and raw/parsed cell tuples.
    """
    header, raw_rows = read_zip_tsv(path, "Table_EV1/Table_EV1.tsv")
    if header[:3] != EV1_ID_HEADERS:
        raise ValueError(f"Unexpected Eraslan EV1 identifier columns: {header[:3]!r}")
    data_cols = header[3:]
    if len(data_cols) != len(expected_tissues):
        raise ValueError("Eraslan EV1 tissue column count disagrees with manifest")
    tissue_columns = []
    for col in data_cols:
        if not col.endswith("_iBAQ"):
            raise ValueError(f"Unexpected Eraslan EV1 column suffix: {col!r}")
        tissue = resolve_tissue_name(col[: -len("_iBAQ")], tissue_aliases)
        tissue_columns.append((tissue, col))
    tissues = [tissue for tissue, _ in tissue_columns]
    if len(set(tissues)) != len(expected_tissues) or set(tissues) != set(expected_tissues):
        raise ValueError("Eraslan EV1 tissue columns do not reconcile with expected tissues")

    seen_transcripts = set()
    seen_proteins = set()
    records = []
    expected_width = len(header)
    for line, row in raw_rows:
        if len(row) != expected_width:
            raise ValueError(f"Eraslan EV1 line {line} has {len(row)} columns, expected {expected_width}")
        gene_id, transcript_id, protein_id = (cell.strip() for cell in row[:3])
        if not (gene_id and transcript_id and protein_id):
            raise ValueError(f"Eraslan EV1 line {line} has an empty Ensembl identifier")
        if transcript_id in seen_transcripts or protein_id in seen_proteins:
            raise ValueError(f"Duplicate Eraslan EV1 transcript/protein row at line {line}")
        seen_transcripts.add(transcript_id)
        seen_proteins.add(protein_id)
        values = tuple((raw_val, parse_natural_ibaq(raw_val)) for raw_val in row[3:])
        records.append(
            {
                "line": line,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "protein_id": protein_id,
                "values": values,
            }
        )
    return tuple(tissue_columns), records


def parse_eraslan_ev2(path, expected_tissues, tissue_aliases=ERASLAN_TISSUE_ALIASES):
    """Parse Eraslan Table EV2 major-isoform exonic and intronic read counts.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``MSB-15-e8513-s004.zip`` containing ``Table_EV2/Table_EV2.tsv``.
    expected_tissues : sequence of str
        Canonical tissue names expected across the replicate columns.
    tissue_aliases : mapping, optional
        Mapping from Eraslan prefixes to canonical Wang tissue names.

    Returns
    -------
    tuple[tuple[tuple[str, str, str], ...], tuple[tuple[str, str, str], ...], list[dict[str, Any]]]
        ``(exonic_columns, intronic_columns, records)`` where each column entry
        is ``(canonical_tissue, replicate_label, raw_column_name)``.
    """
    header, raw_rows = read_zip_tsv(path, "Table_EV2/Table_EV2.tsv")
    if header[:3] != EV2_ID_HEADERS:
        raise ValueError(f"Unexpected Eraslan EV2 identifier columns: {header[:3]!r}")
    data_cols = header[3:]
    if len(data_cols) == 0 or len(data_cols) % 2 != 0:
        raise ValueError("Eraslan EV2 must contain paired exonic and intronic columns")
    half = len(data_cols) // 2
    exonic_raw = data_cols[:half]
    intronic_raw = data_cols[half:]

    exonic_columns = []
    intronic_columns = []
    for ex_col, in_col in zip(exonic_raw, intronic_raw):
        if not ex_col.endswith("_exonicMRNA") or not in_col.endswith("_intronicMRNA"):
            raise ValueError(f"Unexpected Eraslan EV2 column pair: {ex_col!r}, {in_col!r}")
        ex_stem = ex_col[: -len("_exonicMRNA")]
        in_stem = in_col[: -len("_intronicMRNA")]
        if ex_stem != in_stem or "_" not in ex_stem:
            raise ValueError(f"Mismatched Eraslan EV2 exonic/intronic pair: {ex_col!r}, {in_col!r}")
        prefix, replicate = ex_stem.rsplit("_", 1)
        if not replicate:
            raise ValueError(f"Missing replicate label in EV2 column: {ex_col!r}")
        tissue = resolve_tissue_name(prefix, tissue_aliases)
        exonic_columns.append((tissue, replicate, ex_col))
        intronic_columns.append((tissue, replicate, in_col))

    if len({(t, r) for t, r, _ in exonic_columns}) != half:
        raise ValueError("Duplicate tissue/replicate column in Eraslan EV2")
    if {t for t, _, _ in exonic_columns} != set(expected_tissues):
        raise ValueError("Eraslan EV2 tissues do not reconcile with expected tissues")

    seen_genes = set()
    seen_transcripts = set()
    records = []
    expected_width = len(header)
    for line, row in raw_rows:
        if len(row) != expected_width:
            raise ValueError(f"Eraslan EV2 line {line} has {len(row)} columns, expected {expected_width}")
        gene_name, gene_id, transcript_id = (cell.strip() for cell in row[:3])
        if not (gene_id and transcript_id):
            raise ValueError(f"Eraslan EV2 line {line} has an empty Ensembl identifier")
        if gene_id in seen_genes or transcript_id in seen_transcripts:
            raise ValueError(f"Duplicate Eraslan EV2 major-isoform row at line {line}")
        seen_genes.add(gene_id)
        seen_transcripts.add(transcript_id)
        exonic = tuple((raw_val, parse_read_count(raw_val)) for raw_val in row[3 : 3 + half])
        intronic = tuple((raw_val, parse_read_count(raw_val)) for raw_val in row[3 + half :])
        records.append(
            {
                "line": line,
                "gene_name": gene_name,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "exonic": exonic,
                "intronic": intronic,
            }
        )
    return tuple(exonic_columns), tuple(intronic_columns), records


def parse_eraslan_ev3(path, expected_tissues, tissue_aliases=ERASLAN_TISSUE_ALIASES):
    """Parse Eraslan Table EV3 matched log10 mRNA, protein, and PTR matrix.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``MSB-15-e8513-s005.zip`` containing ``Table_EV3/Table_EV3.tsv``.
    expected_tissues : sequence of str
        Canonical tissue names expected across each of the three column blocks.
    tissue_aliases : mapping, optional
        Mapping from Eraslan prefixes to canonical Wang tissue names.

    Returns
    -------
    tuple[tuple[tuple[str, str, str, str], ...], list[dict[str, Any]]]
        ``(tissue_columns, records)`` where each entry in ``tissue_columns`` is
        ``(canonical_tissue, mrna_col, protein_col, ptr_col)``.
    """
    header, raw_rows = read_zip_tsv(path, "Table_EV3/Table_EV3.tsv")
    if header[:4] != EV3_ID_HEADERS:
        raise ValueError(f"Unexpected Eraslan EV3 identifier columns: {header[:4]!r}")
    n = len(expected_tissues)
    data_cols = header[4:]
    if len(data_cols) != 3 * n:
        raise ValueError(
            f"Eraslan EV3 expected {3 * n} quantitative columns, found {len(data_cols)}"
        )
    mrna_cols = data_cols[:n]
    protein_cols = data_cols[n : 2 * n]
    ptr_cols = data_cols[2 * n :]

    tissue_columns = []
    for m_col, p_col, r_col in zip(mrna_cols, protein_cols, ptr_cols):
        if (
            not m_col.endswith("_mRNA")
            or not p_col.endswith("_protein")
            or not r_col.endswith("_PTR")
        ):
            raise ValueError(f"Unexpected Eraslan EV3 column triple: {m_col!r}, {p_col!r}, {r_col!r}")
        m_prefix = m_col[: -len("_mRNA")]
        p_prefix = p_col[: -len("_protein")]
        r_prefix = r_col[: -len("_PTR")]
        if not (m_prefix == p_prefix == r_prefix):
            raise ValueError(f"Misaligned Eraslan EV3 tissue prefixes: {m_col!r}, {p_col!r}, {r_col!r}")
        tissue = resolve_tissue_name(m_prefix, tissue_aliases)
        tissue_columns.append((tissue, m_col, p_col, r_col))

    tissues = [tissue for tissue, _, _, _ in tissue_columns]
    if len(set(tissues)) != n or set(tissues) != set(expected_tissues):
        raise ValueError("Eraslan EV3 tissue columns do not reconcile with expected tissues")

    seen_genes = set()
    seen_transcripts = set()
    seen_proteins = set()
    records = []
    expected_width = len(header)
    for line, row in raw_rows:
        if len(row) != expected_width:
            raise ValueError(f"Eraslan EV3 line {line} has {len(row)} columns, expected {expected_width}")
        gene_name, gene_id, transcript_id, protein_id = (cell.strip() for cell in row[:4])
        if not (gene_id and transcript_id and protein_id):
            raise ValueError(f"Eraslan EV3 line {line} has an empty Ensembl identifier")
        if (
            gene_id in seen_genes
            or transcript_id in seen_transcripts
            or protein_id in seen_proteins
        ):
            raise ValueError(f"Duplicate Eraslan EV3 matched gene/isoform row at line {line}")
        seen_genes.add(gene_id)
        seen_transcripts.add(transcript_id)
        seen_proteins.add(protein_id)
        mrna = tuple((raw_val, parse_log10_value(raw_val)) for raw_val in row[4 : 4 + n])
        protein = tuple((raw_val, parse_log10_value(raw_val)) for raw_val in row[4 + n : 4 + 2 * n])
        ptr = tuple((raw_val, parse_log10_value(raw_val)) for raw_val in row[4 + 2 * n :])
        records.append(
            {
                "line": line,
                "gene_name": gene_name,
                "gene_id": gene_id,
                "transcript_id": transcript_id,
                "protein_id": protein_id,
                "mrna": mrna,
                "protein": protein,
                "ptr": ptr,
            }
        )
    return tuple(tissue_columns), records


def import_eraslan(inputs, output, manifest):
    """Import Eraslan et al. 2019 EV1, EV2, and EV3 into a companion ``QuantitativeDataset``.

    Parameters
    ----------
    inputs : mapping
        Mapping of pinned ``asset_id`` keys (``ev1.zip``, ``ev2.zip``,
        ``ev3.zip``, ``wang_samples.zip``) to local archive paths.
    output : str or pathlib.Path
        Destination SQLite path (must not already exist).
    manifest : DatasetManifest
        Pinned manifest declaring coverage counts, tissue list, and reference.

    Returns
    -------
    QuantitativeDataset
        Newly materialized companion dataset.
    """
    if manifest.processing.get("importer") != "eraslan-human-tissue-v1" or len(manifest.references) != 1:
        raise ValueError("Not a single-reference Eraslan human tissue companion manifest")
    reference, = manifest.references
    if (
        reference.taxon_id != 9606
        or reference.genome_build != "GRCh38"
        or reference.annotation_name != "ensembl"
        or reference.annotation_version != "83"
        or reference.assembly_accession != "GCA_000001405.20"
    ):
        raise ValueError("Eraslan companion dataset requires the GRCh38 / Ensembl 83 reference")

    expected_tissues = tuple(manifest.processing["tissues"])
    tissue_aliases = dict(manifest.processing.get("tissue_aliases", ERASLAN_TISSUE_ALIASES))
    reanalysis_of = manifest.processing["reanalysis_of"]
    reanalysis_version = manifest.processing["reanalysis_version"]

    specimen_meta = read_wang_specimen_metadata(
        inputs["wang_samples.zip"],
        expected_tissues,
        expected_quantitative_rows=manifest.coverage["quantitative_metadata_rows"],
    )
    ev1_cols, ev1_rows = parse_eraslan_ev1(inputs["ev1.zip"], expected_tissues, tissue_aliases)
    ev2_exonic_cols, ev2_intronic_cols, ev2_rows = parse_eraslan_ev2(
        inputs["ev2.zip"], expected_tissues, tissue_aliases
    )
    ev3_cols, ev3_rows = parse_eraslan_ev3(inputs["ev3.zip"], expected_tissues, tissue_aliases)

    # Cross-table transcript/gene/protein reconciliation
    ev1_by_transcript: dict[str, dict[str, Any]] = {}
    ev1_tissues = [tissue for tissue, _ in ev1_cols]
    for record in ev1_rows:
        ev1_by_transcript[record["transcript_id"]] = {
            "line": record["line"],
            "gene_id": record["gene_id"],
            "protein_id": record["protein_id"],
            "ibaq_by_tissue": {
                tissue: parsed for tissue, (_, parsed) in zip(ev1_tissues, record["values"])
            },
        }

    ev2_by_transcript = {}
    for record in ev2_rows:
        ev1_match = ev1_by_transcript.get(record["transcript_id"])
        if ev1_match is None or ev1_match["gene_id"] != record["gene_id"]:
            raise ValueError(
                f"Eraslan EV2 major isoform {record['transcript_id']} / {record['gene_id']} "
                "does not reconcile with EV1"
            )
        ev2_by_transcript[record["transcript_id"]] = record

    for record in ev3_rows:
        ev1_match = ev1_by_transcript.get(record["transcript_id"])
        ev2_match = ev2_by_transcript.get(record["transcript_id"])
        if (
            ev1_match is None
            or ev2_match is None
            or ev1_match["gene_id"] != record["gene_id"]
            or ev1_match["protein_id"] != record["protein_id"]
        ):
            raise ValueError(
                f"Eraslan EV3 row {record['gene_id']} / {record['transcript_id']} / "
                f"{record['protein_id']} does not reconcile with EV1 and EV2"
            )

    # Check declared row and replicate coverage before writing
    cov = manifest.coverage
    if (
        len(specimen_meta) != cov["samples"]
        or len(ev1_rows) != cov["series"]["ev1_protein_ibaq"]["rows"]
        or len({r["gene_id"] for r in ev1_rows}) != cov["series"]["ev1_protein_ibaq"]["unique_genes"]
        or len(ev2_rows) != cov["series"]["ev2_exonic_reads"]["rows"]
        or len(ev2_exonic_cols) != cov["series"]["ev2_exonic_reads"]["replicate_runs"]
        or len(ev2_rows) != cov["series"]["ev2_intronic_reads"]["rows"]
        or len(ev3_rows) != cov["series"]["ev3_mrna_log10"]["rows"]
    ):
        raise ValueError("Eraslan table dimensions disagree with manifest coverage")

    sample_ids = {tissue: record["Tissue ID"] for tissue, record in specimen_meta.items()}
    replicates_by_tissue: dict[str, list[str]] = {tissue: [] for tissue in expected_tissues}
    for tissue, replicate, _ in ev2_exonic_cols:
        replicates_by_tissue[tissue].append(replicate)

    samples = []
    assays = []
    pairings = []
    for tissue in expected_tissues:
        record = specimen_meta[tissue]
        sid = sample_ids[tissue]
        sample_prov = {
            "source_asset": "wang_samples.zip",
            "member": "Table_EV1.xlsx",
            "sheet": "A. Sample information",
            "row": record["source_line"],
        }
        samples.append(
            Sample(
                sid,
                reference,
                biological_unit_id=sid,
                tissue=tissue,
                condition=record["Tissue status"],
                attributes={
                    "source_sample": record,
                    "donor_id": None,
                    "reanalysis_of": reanalysis_of,
                    "reanalysis_version": reanalysis_version,
                    "independent_study": False,
                    "additional_biological_replicate": False,
                    "specimen_level": (
                        "adjacent cryosections of one source tissue specimen "
                        "(Wang et al. 2019 reprocessed by Eraslan et al. 2019)"
                    ),
                    "sex": None if record["Gender of donor"] == "-" else record["Gender of donor"],
                    "age_years": (
                        None if record["Age of donor"] == "-" else record["Age of donor"]
                    ),
                },
                provenance=sample_prov,
            )
        )
        assays.append(
            Assay(
                f"ev1_protein_ibaq:{sid}",
                sid,
                "digest_ms",
                reference,
                run_id=record["MS Experiment ID"],
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Eraslan et al. 2019 Table EV1 natural-scale iBAQ from "
                        "Wang et al. 2019 MaxQuant protein groups; zeros are "
                        "unquantified and converted to missing before EV3 normalization"
                    )
                },
                calibration={"absolute_standard_measurement": False},
                attributes={
                    "source_view": "ev1_protein_ibaq",
                    "reanalysis_of": reanalysis_of,
                    "independent_study": False,
                    "additional_biological_replicate": False,
                },
                provenance=sample_prov,
            )
        )
        for rep in replicates_by_tissue[tissue]:
            for region, view_name in (
                ("exonic", "ev2_exonic_reads"),
                ("intronic", "ev2_intronic_reads"),
            ):
                assays.append(
                    Assay(
                        f"ev2_{region}:{sid}:{rep}",
                        sid,
                        "rna_seq",
                        reference,
                        run_id=record["RNA-Seq Data ID"],
                        technical_replicate=rep,
                        search_reference=reference.key,
                        normalization={
                            "method": (
                                f"Eraslan et al. 2019 Table EV2 unnormalized {region} "
                                "RNA-seq read counts mapped to the protein-level major isoform"
                            ),
                            "major_isoform_rule": MAJOR_ISOFORM_RULE,
                        },
                        calibration={"absolute_standard_measurement": False},
                        attributes={
                            "source_view": view_name,
                            "region": region,
                            "reanalysis_of": reanalysis_of,
                            "independent_study": False,
                            "additional_biological_replicate": False,
                        },
                        provenance=sample_prov,
                    )
                )
        assays.append(
            Assay(
                f"ev3_mrna:{sid}",
                sid,
                "rna_seq",
                reference,
                run_id=record["RNA-Seq Data ID"],
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Eraslan et al. 2019 Table EV3 tissue-specific mRNA "
                        "(median across replicates, FPKM-log10) on the protein-level "
                        "major isoform; natural zeros and values < 1 in log10 scale "
                        "encoded as NA under a joint mRNA/protein mask"
                    ),
                    "major_isoform_rule": MAJOR_ISOFORM_RULE,
                },
                calibration={"absolute_standard_measurement": False},
                attributes={
                    "source_view": "ev3_mrna_log10",
                    "reanalysis_of": reanalysis_of,
                    "independent_study": False,
                    "additional_biological_replicate": False,
                },
                provenance=sample_prov,
            )
        )
        assays.append(
            Assay(
                f"ev3_protein:{sid}",
                sid,
                "digest_ms",
                reference,
                run_id=record["MS Experiment ID"],
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Eraslan et al. 2019 Table EV3 tissue-specific protein "
                        "(median-centered iBAQ-log10) and derived log10 PTR on the "
                        "protein-level major isoform; natural zeros and mRNA-masked "
                        "cells encoded as NA under a joint mRNA/protein mask"
                    ),
                    "major_isoform_rule": MAJOR_ISOFORM_RULE,
                },
                calibration={"absolute_standard_measurement": False},
                attributes={
                    "source_view": "ev3_protein_log10",
                    "reanalysis_of": reanalysis_of,
                    "independent_study": False,
                    "additional_biological_replicate": False,
                },
                provenance=sample_prov,
            )
        )
        pairings.append(
            AssayPair(
                f"ev3_mrna:ev3_protein:{sid}",
                reference,
                manifest.dataset_id,
                manifest.version,
                f"ev3_mrna:{sid}",
                f"ev3_protein:{sid}",
                "adjacent_donor_tissue",
                {
                    **sample_prov,
                    "methods": (
                        "adjacent cryosections of the same histologically healthy "
                        "Wang et al. 2019 specimen, reprocessed by Eraslan et al. 2019"
                    ),
                    "reanalysis_of": reanalysis_of,
                    "independent_study": False,
                    "additional_biological_replicate": False,
                },
                "concurrent",
            )
        )

    def target(kind, identifier):
        namespace = (
            "Eraslan2019:EV1-protein-group" if kind == "protein_group" else "ensembl"
        )
        return ScopedTarget(reference, kind, identifier, namespace)

    def relations():
        for record in ev1_rows:
            group_target = target("protein_group", f"row:{record['line']}")
            evidence = {
                "source_asset": "ev1.zip",
                "member": "Table_EV1/Table_EV1.tsv",
                "row": record["line"],
                "method": "Eraslan EV1 representative transcript/gene mapping from Wang MaxQuant protein groups",
                "scope": "candidate protein-group attribution; not isoform-unique peptide proof",
            }
            yield TargetRelation(
                f"ev1_group:{record['line']}:gene:{record['gene_id']}",
                manifest.dataset_id,
                manifest.version,
                target("gene", record["gene_id"]),
                group_target,
                "gene_protein_group_context",
                "many_to_many",
                evidence,
            )
            yield TargetRelation(
                f"ev1_group:{record['line']}:transcript:{record['transcript_id']}",
                manifest.dataset_id,
                manifest.version,
                target("transcript", record["transcript_id"]),
                group_target,
                "gene_protein_group_context",
                "many_to_many",
                evidence,
            )

        for record in ev2_rows:
            gene_target = target("gene", record["gene_id"])
            tx_target = target("transcript", record["transcript_id"])
            protein_id = ev1_by_transcript[record["transcript_id"]]["protein_id"]
            prot_target = target("protein", protein_id)
            ev1_line = ev1_by_transcript[record["transcript_id"]]["line"]
            yield TargetRelation(
                f"major_gene_protein:{record['line']}",
                manifest.dataset_id,
                manifest.version,
                gene_target,
                prot_target,
                "canonical_translation",
                "one_to_one",
                {
                    "source_asset": "ev2.zip",
                    "member": "Table_EV2/Table_EV2.tsv",
                    "row": record["line"],
                    "major_isoform_transcript_id": record["transcript_id"],
                    "major_isoform_rule": MAJOR_ISOFORM_RULE,
                    "not_proof_of_isoform_unique_peptides": True,
                },
            )
            yield TargetRelation(
                f"major_transcript_protein:{record['line']}",
                manifest.dataset_id,
                manifest.version,
                tx_target,
                prot_target,
                "canonical_translation",
                "one_to_one",
                {
                    "source_asset": "ev1.zip",
                    "member": "Table_EV1/Table_EV1.tsv",
                    "row": ev1_line,
                    "major_isoform_gene_id": record["gene_id"],
                    "major_isoform_rule": MAJOR_ISOFORM_RULE,
                    "not_proof_of_isoform_unique_peptides": True,
                },
            )

        for record in ev3_rows:
            gene_target = target("gene", record["gene_id"])
            yield TargetRelation(
                f"ev3_gene:{record['line']}",
                manifest.dataset_id,
                manifest.version,
                gene_target,
                gene_target,
                "same_target",
                "one_to_one",
                {
                    "source_asset": "ev3.zip",
                    "member": "Table_EV3/Table_EV3.tsv",
                    "row": record["line"],
                    "major_isoform_transcript_id": record["transcript_id"],
                    "major_isoform_protein_id": record["protein_id"],
                    "major_isoform_rule": MAJOR_ISOFORM_RULE,
                    "scope": (
                        "Eraslan matched gene/major-isoform summary; not an "
                        "individual ncORF or proof of isoform-unique peptides"
                    ),
                },
            )

    def reference_mappings():
        for record in ev1_rows:
            yield ReferenceMapping(
                f"ev1_group:{record['line']}",
                manifest.dataset_id,
                manifest.version,
                target("protein_group", f"row:{record['line']}"),
                reference,
                (target("protein", record["protein_id"]),),
                "unresolved",
                "Eraslan EV1 representative Ensembl protein/transcript ID from Wang protein groups",
                {
                    "native_gene_id": record["gene_id"],
                    "native_transcript_id": record["transcript_id"],
                    "native_protein_id": record["protein_id"],
                    "unique_peptide_attribution": "not supplied in Eraslan Table EV1",
                },
                reason=(
                    "Eraslan Table EV1 reports representative Ensembl IDs for Wang "
                    "MaxQuant protein groups without isoform-unique peptide proof"
                ),
                provenance={
                    "source_asset": "ev1.zip",
                    "member": "Table_EV1/Table_EV1.tsv",
                    "row": record["line"],
                },
            )

    def measurements():
        # 1. EV1 natural-scale iBAQ (0 = unquantified not_measured)
        ev1_cells = 0
        ev1_zeros = 0
        for record in ev1_rows:
            line = record["line"]
            group_target = target("protein_group", f"row:{line}")
            for (tissue, col_name), (raw_val, parsed) in zip(ev1_cols, record["values"]):
                sid = sample_ids[tissue]
                ev1_cells += 1
                is_zero = parsed == 0.0
                if is_zero:
                    ev1_zeros += 1
                yield Measurement(
                    f"ev1_protein_ibaq:{line}:{sid}",
                    group_target,
                    sid,
                    f"ev1_protein_ibaq:{sid}",
                    "protein_abundance",
                    None if is_zero else parsed,
                    "iBAQ",
                    manifest.dataset_id,
                    manifest.version,
                    status="not_measured" if is_zero else "measured",
                    origin="observed",
                    scale="linear",
                    provenance={
                        "source_asset": "ev1.zip",
                        "row": line,
                        "column": col_name,
                        "native_value": raw_val,
                        "gene_id": record["gene_id"],
                        "representative_transcript_id": record["transcript_id"],
                        "representative_protein_id": record["protein_id"],
                    },
                )
        expected_ev1 = cov["series"]["ev1_protein_ibaq"]
        if (
            ev1_cells != expected_ev1["rows"] * len(expected_tissues)
            or ev1_zeros != expected_ev1["zero_cells"]
        ):
            raise ValueError("Eraslan EV1 cell or zero coverage changed")

        # 2. EV2 exonic and intronic replicate read counts (0 = measured zero)
        ev2_exonic_cells = 0
        ev2_exonic_zeros = 0
        ev2_intronic_cells = 0
        ev2_intronic_zeros = 0
        for record in ev2_rows:
            line = record["line"]
            tx_target = target("transcript", record["transcript_id"])
            for (tissue, rep, col_name), (raw_val, parsed) in zip(
                ev2_exonic_cols, record["exonic"]
            ):
                sid = sample_ids[tissue]
                ev2_exonic_cells += 1
                if parsed == 0:
                    ev2_exonic_zeros += 1
                yield Measurement(
                    f"ev2_exonic:{line}:{sid}:{rep}",
                    tx_target,
                    sid,
                    f"ev2_exonic:{sid}:{rep}",
                    "rna_abundance",
                    float(parsed),
                    "read_count",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={
                        "source_asset": "ev2.zip",
                        "row": line,
                        "column": col_name,
                        "region": "exonic",
                        "replicate": rep,
                        "native_value": raw_val,
                        "gene_id": record["gene_id"],
                        "gene_name": record["gene_name"],
                    },
                )
            for (tissue, rep, col_name), (raw_val, parsed) in zip(
                ev2_intronic_cols, record["intronic"]
            ):
                sid = sample_ids[tissue]
                ev2_intronic_cells += 1
                if parsed == 0:
                    ev2_intronic_zeros += 1
                yield Measurement(
                    f"ev2_intronic:{line}:{sid}:{rep}",
                    tx_target,
                    sid,
                    f"ev2_intronic:{sid}:{rep}",
                    "rna_abundance",
                    float(parsed),
                    "read_count",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={
                        "source_asset": "ev2.zip",
                        "row": line,
                        "column": col_name,
                        "region": "intronic",
                        "replicate": rep,
                        "native_value": raw_val,
                        "gene_id": record["gene_id"],
                        "gene_name": record["gene_name"],
                    },
                )
        expected_ex = cov["series"]["ev2_exonic_reads"]
        expected_in = cov["series"]["ev2_intronic_reads"]
        if (
            ev2_exonic_cells != expected_ex["rows"] * expected_ex["replicate_runs"]
            or ev2_exonic_zeros != expected_ex["zero_cells"]
            or ev2_intronic_cells != expected_in["rows"] * expected_in["replicate_runs"]
            or ev2_intronic_zeros != expected_in["zero_cells"]
        ):
            raise ValueError("Eraslan EV2 exonic/intronic read count coverage changed")

        # 3. EV3 log10 mRNA, log10 protein, and derived log10 PTR (inputs precede PTR)
        ev3_mrna_na = 0
        ev3_protein_na = 0
        ev3_ptr_na = 0
        ev3_cells = 0
        ptr_derivation = {
            "method": "Eraslan et al. 2019 log10 protein-to-mRNA ratio (PTR)",
            "formula": "log10_protein_iBAQ - log10_mRNA_FPKM",
        }
        for record in ev3_rows:
            line = record["line"]
            gene_target = target("gene", record["gene_id"])
            ev1_info = ev1_by_transcript[record["transcript_id"]]
            ev1_line = ev1_info["line"]
            ev1_ibaq_by_tissue = ev1_info["ibaq_by_tissue"]
            for (
                (tissue, m_col, p_col, r_col),
                (m_raw, m_val),
                (p_raw, p_val),
                (r_raw, r_val),
            ) in zip(ev3_cols, record["mrna"], record["protein"], record["ptr"]):
                sid = sample_ids[tissue]
                ev3_cells += 1
                m_missing = m_val is None
                p_missing = p_val is None
                r_missing = r_val is None
                if not (m_missing == p_missing == r_missing):
                    raise ValueError(
                        f"Eraslan EV3 joint missingness mask violated at line {line} ({tissue})"
                    )
                if ev1_ibaq_by_tissue[tissue] == 0.0 and not p_missing:
                    raise ValueError(
                        f"Eraslan EV3 protein measured where EV1 iBAQ is zero at line {line} ({tissue})"
                    )
                if not m_missing:
                    assert p_val is not None and m_val is not None and r_val is not None
                    if abs((p_val - m_val) - r_val) > PTR_TOLERANCE:
                        raise ValueError(
                            f"Eraslan EV3 PTR arithmetic disagrees at line {line} ({tissue}): "
                            f"{p_val} - {m_val} != {r_val}"
                        )
                else:
                    ev3_mrna_na += 1
                    ev3_protein_na += 1
                    ev3_ptr_na += 1

                mrna_id = f"ev3_mrna:{line}:{sid}"
                protein_id = f"ev3_protein:{line}:{sid}"
                ptr_id = f"ev3_ptr:{line}:{sid}"
                shared_prov = {
                    "source_asset": "ev3.zip",
                    "row": line,
                    "gene_name": record["gene_name"],
                    "major_isoform_transcript_id": record["transcript_id"],
                    "major_isoform_protein_id": record["protein_id"],
                }
                yield Measurement(
                    mrna_id,
                    gene_target,
                    sid,
                    f"ev3_mrna:{sid}",
                    "rna_abundance",
                    m_val,
                    "FPKM",
                    manifest.dataset_id,
                    manifest.version,
                    status="missing" if m_missing else "measured",
                    origin="observed",
                    scale="log",
                    log_base=10.0,
                    provenance={
                        **shared_prov,
                        "column": m_col,
                        "native_value": m_raw,
                    },
                )
                yield Measurement(
                    protein_id,
                    gene_target,
                    sid,
                    f"ev3_protein:{sid}",
                    "protein_abundance",
                    p_val,
                    "iBAQ",
                    manifest.dataset_id,
                    manifest.version,
                    status="missing" if p_missing else "measured",
                    origin="observed",
                    scale="log",
                    log_base=10.0,
                    provenance={
                        **shared_prov,
                        "column": p_col,
                        "native_value": p_raw,
                        "associated_ev1_measurement": f"ev1_protein_ibaq:{ev1_line}:{sid}",
                    },
                )
                yield Measurement(
                    ptr_id,
                    gene_target,
                    sid,
                    f"ev3_protein:{sid}",
                    "protein_rna_ratio",
                    r_val,
                    "iBAQ/FPKM",
                    manifest.dataset_id,
                    manifest.version,
                    status="missing" if r_missing else "measured",
                    origin="derived",
                    scale="log",
                    log_base=10.0,
                    input_measurements=(protein_id, mrna_id),
                    derivation=ptr_derivation,
                    provenance={
                        **shared_prov,
                        "column": r_col,
                        "native_value": r_raw,
                        "associated_ev1_measurement": f"ev1_protein_ibaq:{ev1_line}:{sid}",
                    },
                )

        expected_ev3_m = cov["series"]["ev3_mrna_log10"]
        expected_ev3_p = cov["series"]["ev3_protein_log10"]
        expected_ev3_r = cov["series"]["ev3_ptr_log10"]
        if (
            ev3_cells != expected_ev3_m["rows"] * len(expected_tissues)
            or ev3_mrna_na != expected_ev3_m["na_cells"]
            or ev3_protein_na != expected_ev3_p["na_cells"]
            or ev3_ptr_na != expected_ev3_r["na_cells"]
        ):
            raise ValueError("Eraslan EV3 cell or NA coverage changed")

    return QuantitativeDataset.create(
        output,
        manifest,
        samples=samples,
        assays=assays,
        pairings=pairings,
        relations=relations(),
        reference_mappings=reference_mappings(),
        measurements=measurements(),
    )
