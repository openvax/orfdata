"""Chothani et al. 2022 human smORF translation, RNA/Ribo-seq, and MS evidence importer.

Integrates the Chothani et al. 2022 *Molecular Cell* human translation atlas
(``doi:10.1016/j.molcel.2022.06.023``) across primary human cell types and
tissues:

- **GEO replicate counts & series matrices** (public-domain NCBI GEO,
  ``GSE182377`` superseries: ``GSE182371`` Ribo-seq 79 libraries and
  ``GSE182372`` 29-bp length-matched RNA-seq 57 libraries): raw integer
  ``featureCounts`` CDS counts across 20,423 canonical Ensembl release 92
  genes, with 57 exact 1-to-1 same-specimen RNA/Ribo pairs and 22 Ribo-only
  (including technical re-sequencing) libraries.
- **Table S1** (``mmc2.xls``): sample metadata, technical re-sequencing flags
  (20 runs), adaptor trimming, alignment statistics, 28/29/30-bp triplet
  periodicity (``F1``/``F2``/``F3``), and P-site counts reconciled 79/79 to
  GEO Ribo-seq samples.
- **Table S2** (``mmc3.xls``): 7,767 translated smORFs (5,052 ``uORF``, 1,652
  ``ncORF``, 773 ``dORF``, 256 ``overlap_uORF``, 34 ``overlap_dORF``) across
  Ensembl 92 (3,388 ``ENST``) and FANTOM-CAT (4,379 ``ENCT``/``FTMT``/``HBMT``/
  ``MICT``) transcripts, preserving all 3,889 non-AUG near-cognate starts
  verbatim without silently converting them to ``ATG``.
- **Table S3** (``mmc4.xlsx``): tissue/cell-type aggregate ``RNAseqL29_TPM``
  and ``Riboseq_TPM`` across 11 human tissues/cell types (``Brain``, ``ES``,
  ``Fat``, ``Fibroblasts``, ``HCAEC``, ``Heart``, ``Hepatocytes``, ``HUVEC``,
  ``Kidney``, ``SM``, ``VSMC``) for all 20,423 canonical genes and all 7,767
  smORFs (28,190 rows × 11 = 310,090 cells per modality).
- **Table S8** (``mmc9.xlsx``, sheet ``MS_HITS``): externally integrated MS
  support (5,763 PSMs across 614 unique smORFs in ``Heart``, ``HUVEC``,
  ``Fib``, and ``ESC``), kept strictly separate from RNA/Ribo-seq assays as
  ``spectrum_count`` (``PSM``) with zero sample pairing and never relabelled
  as whole-cell protein abundance.

Design invariants:

- **License separation**: Elsevier supplementary files (``mmc2.xls``,
  ``mmc3.xls``, ``mmc4.xlsx``, ``mmc9.xlsx``) are under the Elsevier User
  License (``redistributable: false``) and are never redistributed by
  ``orfdata``; GEO count matrices and series matrices are public domain.
- **Replicates vs tissue aggregates**: The 79/57 GEO replicate assays remain
  strictly separate from the 11 tissue/cell-type TPM aggregates (paired via
  ``tissue_aggregate`` rather than ``same_specimen``).
- **Parent RNA is never copied onto smORFs**: Parent host genes link to smORFs
  via ``parent_rna_context``, while ORF-level translation efficiency derives
  only from ORF-scoped ``same_target`` ``RNAseqL29_TPM`` and ``Riboseq_TPM``.
- **No silent dropping or coercion of non-AUG / FANTOM-CAT smORFs**: Every
  smORF receives an explicit ``TargetMapping`` classifying its transcript
  reference source (``ensembl`` vs ``fantom_cat``) and start codon (``aug`` vs
  ``non_aug``).
"""

import gzip
import math
import re
from collections import defaultdict
from typing import Any

from ..dataset import QuantitativeDataset
from ..measurements import Assay, Measurement, Sample, TargetMapping
from ..pairing import AssayPair, TargetRelation
from ..reference import ScopedTarget
from ..xls import read_xls_sheets

CHOTHANI_CITATION = (
    "Chothani SP, Adami E, Widjaja AA, Langley SR, Viswanathan S, Pua CJ, "
    "Zhihao NT, Harmston N, D'Agostino G, Whiffin N, Mazzola M, et al. "
    "A high-resolution map of human RNA translation. Molecular Cell. "
    "2022;82(15):2885-2899.e8. doi:10.1016/j.molcel.2022.06.023"
)

CHOTHANI_BROWSER_URL = "https://smorfs.ddnetbio.com"

CHOTHANI_AGGREGATE_TISSUES = (
    "Brain",
    "ES",
    "Fat",
    "Fibroblasts",
    "HCAEC",
    "Heart",
    "Hepatocytes",
    "HUVEC",
    "Kidney",
    "SM",
    "VSMC",
)

SMORF_LIST_HEADERS = (
    "ORF_id",
    "iORF_id",
    "ORF type",
    "Gene ID",
    "Gene name",
    "Gene type",
    "PIF",
    "Uniformity",
    "Dropoff",
    "Length_NT",
    "Start codon",
    "AA_sequence",
    "All gene IDs",
    "All gene types",
)

GEO_COUNT_ID_HEADERS = ("Geneid", "Chr", "Start", "End", "Strand", "Length")


def chothani_manifest():
    """Return the pinned ``chothani-human-smorf-translation`` manifest offline.

    Returns
    -------
    DatasetManifest
        Manifest for the Chothani et al. 2022 human smORF translation dataset.
    """
    from ..datasets import DatasetRegistry

    return DatasetRegistry().info("chothani-human-smorf-translation")


def build_chothani(*, cache_root=None, source_paths=None, force=False, download_options=None):
    """Explicitly build ``chothani-human-smorf-translation`` locally from pinned sources.

    Parameters
    ----------
    cache_root : str or pathlib.Path, optional
        Cache directory for downloaded sources and materialized SQLite file.
    source_paths : dict, optional
        Optional mapping of ``asset_id`` to local paths for offline builds.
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

    manifest = chothani_manifest()
    return build_dataset(
        manifest,
        lambda inputs, output: import_chothani(inputs, output, manifest),
        cache_root=cache_root,
        source_paths=source_paths,
        force=force,
        download_options=download_options,
    )


def chothani_source_coverage():
    """Return the audited Chothani et al. 2022 human smORF atlas coverage offline.

    Returns
    -------
    dict
        Reconciled GEO replicate counts, 7,767 smORF categories/start codons/
        reference-source accounting, 11-tissue aggregate TPM dimensions,
        separate MS PSM coverage, and license/redistribution boundaries.
    """
    return {
        "dataset_id": "chothani-human-smorf-translation",
        "dataset_version": "2026-12-17.1",
        "build_only": True,
        "citation": CHOTHANI_CITATION,
        "browser_url": CHOTHANI_BROWSER_URL,
        "geo_superseries": "GSE182377",
        "geo_riboseq_series": "GSE182371",
        "geo_rnaseq_series": "GSE182372",
        "reference_annotation": "GRCh38 / Ensembl 92 + FANTOM-CAT",
        "licenses": {
            "ncbi_geo_tables": {
                "license": "NCBI GEO public domain / unrestricted reuse",
                "redistributable": True,
                "assets": [
                    "ribo_counts.txt.gz",
                    "rna_counts.txt.gz",
                    "ribo_matrix.txt.gz",
                    "rna_matrix_gpl11154.txt.gz",
                    "rna_matrix_gpl18573.txt.gz",
                ],
            },
            "elsevier_supplementary_tables": {
                "license": "Elsevier User License (non-commercial, no redistribution)",
                "license_url": "http://www.elsevier.com/open-access/userlicense/1.0/",
                "redistributable": False,
                "assets": ["table_s1.xls", "table_s2.xls", "table_s3.xlsx", "table_s8.xlsx"],
            },
        },
        "geo_replicates": {
            "canonical_genes": 20423,
            "ribo_samples": 79,
            "rna_samples": 57,
            "paired_same_specimen": 57,
            "unmatched_ribo_only": 22,
            "ribo_count_cells": 1613417,
            "ribo_zero_cells": 521810,
            "rna_count_cells": 1164111,
            "rna_zero_cells": 316841,
            "table_s1_qc_reconciled": 79,
        },
        "smorf_catalog": {
            "total_smorfs": 7767,
            "by_orf_type": {
                "uORF": 5052,
                "ncORF": 1652,
                "dORF": 773,
                "overlap_uORF": 256,
                "overlap_dORF": 34,
            },
            "by_start_codon": {
                "ATG": 3878,
                "CTG": 1160,
                "GTG": 692,
                "AGG": 412,
                "TTG": 404,
                "AAG": 378,
                "ACG": 240,
                "ATC": 226,
                "ATT": 211,
                "ATA": 166,
            },
            "by_reference_and_start": {
                "ensembl_aug": 1682,
                "ensembl_non_aug": 1706,
                "fantom_cat_aug": 2196,
                "fantom_cat_non_aug": 2183,
            },
            "host_genes_ensembl": 7508,
            "host_genes_fantom_cat": 259,
        },
        "tissue_aggregates": {
            "tissues_and_cell_types": list(CHOTHANI_AGGREGATE_TISSUES),
            "targets_per_modality": 28190,
            "canonical_genes": 20423,
            "smorfs": 7767,
            "rna_l29_tpm_cells": 310090,
            "rna_l29_tpm_zeros": 83819,
            "ribo_tpm_cells": 310090,
            "ribo_tpm_zeros": 83413,
        },
        "external_ms_support": {
            "total_psms": 5763,
            "unique_smorfs_in_ms_hits": 614,
            "aggregated_orf_tissue_observations": 777,
            "tissues": {"Heart": 454, "HUVEC": 173, "Fib": 113, "ESC": 37},
            "paired_with_riboseq": False,
            "whole_cell_protein_abundance": False,
        },
        "total_measurements": 3398485,
    }


def classify_smorf_transcript_source(iorf_id):
    """Classify a Chothani ``iORF_id`` transcript prefix as ``ensembl`` or ``fantom_cat``.

    Parameters
    ----------
    iorf_id : str
        Chothani isoform-scoped ORF identifier (e.g. ``ENST00000310473_uORF_2``
        or ``FTMT24100042345_1253_1382``).

    Returns
    -------
    tuple[str, str]
        ``(transcript_id, source_kind)`` where ``source_kind`` is ``"ensembl"``
        or ``"fantom_cat"``.
    """
    tx = str(iorf_id).split("_", 1)[0].split(".", 1)[0]
    if not tx:
        raise ValueError(f"Empty transcript prefix in Chothani iORF_id: {iorf_id!r}")
    return tx, "ensembl" if tx.startswith("ENST") else "fantom_cat"


def parse_nonnegative_int(value):
    """Parse a nonnegative integer read count strictly."""
    if isinstance(value, bool):
        raise ValueError("Read count cannot be boolean")
    if isinstance(value, int):
        if value < 0:
            raise ValueError(f"Negative read count: {value!r}")
        return value
    if not isinstance(value, str) or not re.fullmatch(r"\d+", value.strip()):
        raise ValueError(f"Invalid integer read count: {value!r}")
    return int(value.strip())


def parse_nonnegative_float(value):
    """Parse a nonnegative finite TPM float strictly."""
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise ValueError(f"TPM cell must be numeric, got {value!r}")
    if isinstance(value, str):
        text = value.strip()
        if not re.fullmatch(r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text):
            raise ValueError(f"Invalid TPM numeric text: {value!r}")
        number = float(text)
    else:
        number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"TPM must be finite and nonnegative, got {value!r}")
    return number


def parse_geo_series_matrix(path):
    """Parse sample metadata from a gzipped NCBI GEO series matrix file.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to a ``*_series_matrix.txt.gz`` file.

    Returns
    -------
    list[dict[str, Any]]
        Sample dictionaries with ``gsm``, ``title``, ``stem``, ``description``,
        ``characteristics``, and ``data_processing``.
    """
    fields: dict[str, list[list[str]]] = defaultdict(list)
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!Sample_"):
                key, *values = line.rstrip("\r\n").split("\t")
                fields[key].append([v.strip('"') for v in values])
    if "!Sample_geo_accession" not in fields:
        raise ValueError(f"GEO series matrix {path} lacks !Sample_geo_accession")
    gsms = fields["!Sample_geo_accession"][0]
    titles = fields["!Sample_title"][0]
    descriptions = fields["!Sample_description"][0]
    char_rows = fields.get("!Sample_characteristics_ch1", [])
    proc_rows = fields.get("!Sample_data_processing", [])
    if not (len(gsms) == len(titles) == len(descriptions)):
        raise ValueError(f"GEO series matrix {path} has misaligned sample metadata rows")

    records = []
    for idx, (gsm, title, desc) in enumerate(zip(gsms, titles, descriptions)):
        stem = re.sub(r"\s*\((?:RiboSeq|RNASeq)\)\s*$", "", title).strip()
        chars = {}
        for row in char_rows:
            if idx < len(row) and ": " in row[idx]:
                k, v = row[idx].split(": ", 1)
                chars[k.strip()] = v.strip()
        processing = [row[idx] for row in proc_rows if idx < len(row) and row[idx]]
        records.append(
            {
                "gsm": gsm,
                "title": title,
                "stem": stem,
                "description": desc,
                "characteristics": chars,
                "data_processing": processing,
            }
        )
    return records


def parse_geo_count_matrix(path):
    """Parse a gzipped Chothani GEO ``featureCounts`` matrix (handling R's row-index column).

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``GSE182371_counts_ribo_final.txt.gz`` or
        ``GSE182372_counts_rna_I29_final.txt.gz``.

    Returns
    -------
    tuple[tuple[str, ...], list[dict[str, Any]]]
        ``(sample_columns, rows)`` where each row stores ``line``, ``gene_id``,
        ``length``, and ``counts`` (tuple of ints aligned to ``sample_columns``).
    """
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if tuple(header[:6]) != GEO_COUNT_ID_HEADERS:
            raise ValueError(f"Unexpected GEO featureCounts header in {path}: {header[:6]!r}")
        sample_columns = tuple(header[6:])
        if not sample_columns or len(set(sample_columns)) != len(sample_columns):
            raise ValueError(f"Missing or duplicate sample columns in {path}")
        ncols = len(sample_columns)
        expected_no_index = len(header)
        expected_r_index = len(header) + 1

        seen_genes = set()
        rows = []
        for line_num, raw in enumerate(handle, 2):
            parts = raw.rstrip("\r\n").split("\t")
            if len(parts) == expected_r_index:
                offset = 1
            elif len(parts) == expected_no_index:
                offset = 0
            else:
                raise ValueError(
                    f"Unexpected column count at line {line_num} of {path}: {len(parts)}"
                )
            gene_id = parts[offset].strip()
            if not gene_id or gene_id in seen_genes:
                raise ValueError(f"Missing or duplicate gene_id at line {line_num} of {path}")
            seen_genes.add(gene_id)
            length = parse_nonnegative_int(parts[offset + 5])
            counts = tuple(parse_nonnegative_int(v) for v in parts[offset + 6 : offset + 6 + ncols])
            rows.append(
                {
                    "line": line_num,
                    "gene_id": gene_id,
                    "length": length,
                    "counts": counts,
                }
            )
    return sample_columns, rows


def parse_table_s1_qc(path):
    """Parse Table S1 (``mmc2.xls``) sample QC, periodicity, P-sites, and re-sequencing metadata.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``1-s2.0-S1097276522006062-mmc2.xls`` (BIFF8 ``.xls``).

    Returns
    -------
    dict[str, dict[str, Any]]
        Mapping from sample stem (e.g. ``Brain_1``) to QC dictionary.
    """
    sheets = read_xls_sheets(path)
    required = ("Sample Info", "Periodicity", "P-sites", "Read Alignment")
    for name in required:
        if name not in sheets:
            raise ValueError(f"Chothani Table S1 missing expected sheet {name!r}")

    qc_by_stem: dict[str, dict[str, Any]] = {}
    info_rows = sheets["Sample Info"]
    for row in info_rows[1:]:
        stem = str(row[0]).strip()
        if not stem:
            continue
        reseq = str(row[5]).strip()
        qc_by_stem[stem] = {
            "sample_id": str(row[1]).strip(),
            "cell_type_or_tissue": str(row[2]).strip(),
            "replicate_id": int(round(float(row[3]))) if row[3] != "" else None,
            "source": str(row[4]).strip(),
            "resequencing_of": None if reseq in ("", "-") else reseq,
        }

    for row in sheets["Periodicity"][1:]:
        stem = str(row[0]).strip()
        if stem in qc_by_stem:
            qc_by_stem[stem]["pct_periodicity_28bp"] = float(row[11]) if row[11] != "" else None
            qc_by_stem[stem]["pct_periodicity_29bp"] = float(row[12]) if row[12] != "" else None
            qc_by_stem[stem]["pct_periodicity_30bp"] = float(row[13]) if row[13] != "" else None

    for row in sheets["P-sites"][1:]:
        stem = str(row[0]).strip()
        if stem in qc_by_stem and row[2] != "":
            qc_by_stem[stem]["high_quality_psite_reads"] = int(round(float(row[2])))

    for row in sheets["Read Alignment"][1:]:
        stem = str(row[0]).strip()
        if stem in qc_by_stem and row[2] != "":
            qc_by_stem[stem]["uniquely_mapped_percent"] = float(row[2])

    return qc_by_stem


def parse_table_s2_smorfs(path):
    """Parse Table S2 (``mmc3.xls``) 7,767 smORF annotations without altering non-AUG starts.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``1-s2.0-S1097276522006062-mmc3.xls`` (BIFF8 ``.xls``).

    Returns
    -------
    list[dict[str, Any]]
        Ordered list of parsed smORF records.
    """
    sheets = read_xls_sheets(path)
    if "smORF list" not in sheets:
        raise ValueError("Chothani Table S2 missing 'smORF list' sheet")
    rows = sheets["smORF list"]
    if not rows or tuple(str(c).strip() for c in rows[0][:14]) != SMORF_LIST_HEADERS:
        raise ValueError(f"Unexpected Chothani Table S2 headers: {rows[0][:14] if rows else ()!r}")

    seen_iorfs = set()
    records = []
    for line_num, row in enumerate(rows[1:], 2):
        orf_id = str(row[0]).strip()
        iorf_id = str(row[1]).strip()
        orf_type = str(row[2]).strip()
        gene_id = str(row[3]).strip()
        gene_name = str(row[4]).strip()
        gene_type = str(row[5]).strip()
        start_codon = str(row[10]).strip().upper()
        aa_sequence = str(row[11]).strip()
        if not (orf_id and iorf_id and gene_id and start_codon):
            raise ValueError(f"Missing required smORF fields at Table S2 row {line_num}")
        if iorf_id in seen_iorfs:
            raise ValueError(f"Duplicate iORF_id {iorf_id!r} in Table S2 row {line_num}")
        seen_iorfs.add(iorf_id)
        tx_id, tx_source = classify_smorf_transcript_source(iorf_id)
        records.append(
            {
                "line": line_num,
                "orf_id": orf_id,
                "iorf_id": iorf_id,
                "orf_type": orf_type,
                "gene_id": gene_id,
                "gene_name": None if gene_name in ("", "NA") else gene_name,
                "gene_type": gene_type,
                "transcript_id": tx_id,
                "transcript_source": tx_source,
                "pif": float(row[6]),
                "uniformity": float(row[7]),
                "dropoff": float(row[8]),
                "length_nt": int(round(float(row[9]))),
                "start_codon": start_codon,
                "non_aug_start": start_codon != "ATG",
                "aa_sequence": aa_sequence,
                "all_gene_ids": str(row[12]).strip(),
                "all_gene_types": str(row[13]).strip(),
            }
        )
    return records


def parse_table_s3_tpm_sheet(path, sheet_name, expected_tissues):
    """Parse ``RNAseqL29_TPM`` or ``Riboseq_TPM`` from Table S3 (``mmc4.xlsx``).

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``1-s2.0-S1097276522006062-mmc4.xlsx``.
    sheet_name : str
        Worksheet name (``"RNAseqL29_TPM"`` or ``"Riboseq_TPM"``).
    expected_tissues : sequence of str
        Ordered tissue/cell-type columns expected in row 1.

    Returns
    -------
    tuple[tuple[str, ...], list[tuple[int, str, tuple[float, ...]]]]
        ``(tissues, rows)`` where each entry is ``(row_number, target_id, values)``.
    """
    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        if sheet_name not in workbook.sheetnames:
            raise ValueError(f"Chothani Table S3 missing sheet {sheet_name!r}")
        iterator = workbook[sheet_name].values
        header = next(iterator)
        tissues = tuple(str(c).strip() for c in header[1:])
        if tissues != tuple(expected_tissues):
            raise ValueError(
                f"Chothani Table S3[{sheet_name}] tissue columns {tissues!r} "
                f"disagree with expected {tuple(expected_tissues)!r}"
            )
        ncols = len(tissues)
        seen = set()
        rows = []
        for line_num, row in enumerate(iterator, 2):
            if row is None or all(v is None for v in row):
                continue
            target_id = str(row[0]).strip() if row[0] is not None else ""
            if not target_id or target_id in seen:
                raise ValueError(
                    f"Missing or duplicate target ID at Table S3[{sheet_name}] row {line_num}"
                )
            seen.add(target_id)
            values = tuple(parse_nonnegative_float(v) for v in row[1 : 1 + ncols])
            rows.append((line_num, target_id, values))
    finally:
        workbook.close()
    return tissues, rows


def parse_table_s8_ms_hits(path):
    """Parse externally integrated MS PSM hits from Table S8 (``mmc9.xlsx``, ``MS_HITS``).

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``1-s2.0-S1097276522006062-mmc9.xlsx``.

    Returns
    -------
    list[dict[str, Any]]
        Aggregated ``(iorf_id, cell_or_tissue)`` PSM summaries keeping distinct
        peptide count, minimum E-value, and source row count.
    """
    from openpyxl import load_workbook

    workbook = load_workbook(path, read_only=True, data_only=True)
    try:
        if "MS_HITS" not in workbook.sheetnames:
            raise ValueError("Chothani Table S8 missing 'MS_HITS' sheet")
        grouped: dict[tuple[str, str], dict[str, Any]] = {}
        for line_num, row in enumerate(workbook["MS_HITS"].values, 1):
            if row is None or len(row) < 18 or not row[10] or not row[17]:
                continue
            iorf_id = str(row[10]).strip()
            tissue = str(row[17]).strip()
            peptide = str(row[9]).strip() if row[9] is not None else ""
            evalue = float(row[13]) if row[13] is not None else None
            key = (iorf_id, tissue)
            entry: dict[str, Any] | None = grouped.get(key)
            if entry is None:
                entry = {
                    "iorf_id": iorf_id,
                    "tissue": tissue,
                    "psm_count": 0,
                    "peptides": set(),
                    "min_evalue": evalue,
                    "first_row": line_num,
                }
                grouped[key] = entry
            entry["psm_count"] = int(entry["psm_count"]) + 1
            if peptide:
                peptides_set: set[str] = entry["peptides"]
                peptides_set.add(peptide)
            cur_min: float | None = entry["min_evalue"]
            if evalue is not None and (cur_min is None or evalue < cur_min):
                entry["min_evalue"] = evalue
    finally:
        workbook.close()

    summaries = []
    for (_, _), entry in sorted(grouped.items()):
        summaries.append(
            {
                "iorf_id": entry["iorf_id"],
                "tissue": entry["tissue"],
                "psm_count": entry["psm_count"],
                "distinct_peptides": len(entry["peptides"]),
                "min_evalue": entry["min_evalue"],
                "first_row": entry["first_row"],
            }
        )
    return summaries


def import_chothani(inputs, output, manifest):
    """Import Chothani et al. 2022 GEO counts, 7,767 smORFs, TPMs, and separate MS PSMs.

    Parameters
    ----------
    inputs : mapping
        Mapping of pinned ``asset_id`` keys to local paths.
    output : str or pathlib.Path
        Destination SQLite path (must not already exist).
    manifest : DatasetManifest
        Pinned manifest declaring coverage counts, tissues, and GRCh38/Ensembl 92 context.

    Returns
    -------
    QuantitativeDataset
        Newly materialized dataset.
    """
    if manifest.processing.get("importer") != "chothani-human-smorf-v1" or len(manifest.references) != 1:
        raise ValueError("Not a single-reference Chothani human smORF manifest")
    reference, = manifest.references
    if (
        reference.taxon_id != 9606
        or reference.genome_build != "GRCh38"
        or reference.annotation_name != "ensembl"
        or reference.annotation_version != "92"
    ):
        raise ValueError("Chothani dataset requires GRCh38 / Ensembl 92 reference context")

    expected_tissues = tuple(manifest.processing["aggregate_tissues"])

    ribo_meta = parse_geo_series_matrix(inputs["ribo_matrix.txt.gz"])
    rna_meta = parse_geo_series_matrix(inputs["rna_matrix_gpl11154.txt.gz"]) + parse_geo_series_matrix(
        inputs["rna_matrix_gpl18573.txt.gz"]
    )
    ribo_cols, ribo_rows = parse_geo_count_matrix(inputs["ribo_counts.txt.gz"])
    rna_cols, rna_rows = parse_geo_count_matrix(inputs["rna_counts.txt.gz"])

    ribo_by_desc = {m["description"]: m for m in ribo_meta}
    rna_by_desc = {m["description"]: m for m in rna_meta}
    if set(ribo_cols) != set(ribo_by_desc):
        raise ValueError("GEO Ribo-seq count columns do not reconcile with GSE182371 series matrix")
    if set(rna_cols) != set(rna_by_desc):
        raise ValueError("GEO RNA-seq count columns do not reconcile with GSE182372 series matrix")

    ribo_gene_ids = [r["gene_id"] for r in ribo_rows]
    rna_gene_ids = [r["gene_id"] for r in rna_rows]
    if ribo_gene_ids != rna_gene_ids:
        raise ValueError("GEO Ribo-seq and RNA-seq gene inventories disagree")
    canonical_gene_set = set(ribo_gene_ids)

    qc_by_stem = parse_table_s1_qc(inputs["table_s1.xls"])
    smorf_rows = parse_table_s2_smorfs(inputs["table_s2.xls"])
    smorf_by_iorf = {r["iorf_id"]: r for r in smorf_rows}

    _, tpm_rna_rows = parse_table_s3_tpm_sheet(
        inputs["table_s3.xlsx"], "RNAseqL29_TPM", expected_tissues
    )
    _, tpm_ribo_rows = parse_table_s3_tpm_sheet(
        inputs["table_s3.xlsx"], "Riboseq_TPM", expected_tissues
    )
    if [r[1] for r in tpm_rna_rows] != [r[1] for r in tpm_ribo_rows]:
        raise ValueError("Table S3 RNAseqL29_TPM and Riboseq_TPM target order disagrees")

    tpm_targets = {r[1] for r in tpm_rna_rows}
    expected_tpm_targets = canonical_gene_set | set(smorf_by_iorf)
    if tpm_targets != expected_tpm_targets:
        raise ValueError(
            "Table S3 targets do not reconcile exactly with GEO canonical genes + Table S2 smORFs"
        )

    ms_summaries = parse_table_s8_ms_hits(inputs["table_s8.xlsx"])
    unknown_ms = [s["iorf_id"] for s in ms_summaries if s["iorf_id"] not in smorf_by_iorf]
    if unknown_ms:
        raise ValueError(f"Table S8 MS_HITS references unknown smORFs: {unknown_ms[:5]!r}")

    cov = manifest.coverage
    if (
        len(ribo_rows) != cov["canonical_genes"]
        or len(ribo_cols) != cov["geo_ribo_samples"]
        or len(rna_cols) != cov["geo_rna_samples"]
        or len(smorf_rows) != cov["smorfs"]
        or len(tpm_rna_rows) != cov["canonical_genes"] + cov["smorfs"]
        or len(ms_summaries) != cov["ms_orf_tissue_observations"]
    ):
        raise ValueError("Chothani table dimensions disagree with manifest coverage")

    # Reconcile GEO samples by exact title stem
    ribo_by_stem = {ribo_by_desc[c]["stem"]: ribo_by_desc[c] for c in ribo_cols}
    rna_by_stem = {rna_by_desc[c]["stem"]: rna_by_desc[c] for c in rna_cols}
    if not set(rna_by_stem).issubset(set(ribo_by_stem)):
        raise ValueError("Found GEO RNA-seq stems absent from GSE182371 Ribo-seq samples")

    samples: list[Sample] = []
    assays: list[Assay] = []
    pairings: list[AssayPair] = []

    # A. GEO replicate samples & assays
    paired_count = 0
    for stem in sorted(ribo_by_stem):
        rm = ribo_by_stem[stem]
        qm = qc_by_stem.get(stem, {})
        rna_m = rna_by_stem.get(stem)
        tissue_or_cell = (
            qm.get("cell_type_or_tissue")
            or rm["characteristics"].get("tissue")
            or rm["characteristics"].get("cell type")
        )
        condition = rm["characteristics"].get("treatment")
        reseq_of = qm.get("resequencing_of")
        samples.append(
            Sample(
                f"geo:{stem}",
                reference,
                biological_unit_id=f"geo:{reseq_of or stem}",
                tissue=tissue_or_cell,
                condition=condition,
                attributes={
                    "sample_scope": "geo_replicate",
                    "geo_stem": stem,
                    "gsm_ribo": rm["gsm"],
                    "gsm_rna": rna_m["gsm"] if rna_m else None,
                    "ribo_column": rm["description"],
                    "rna_column": rna_m["description"] if rna_m else None,
                    "resequencing_of": reseq_of,
                    "characteristics": rm["characteristics"],
                },
                provenance={"source_asset": "ribo_matrix.txt.gz", "gsm": rm["gsm"]},
            )
        )
        assays.append(
            Assay(
                f"geo_ribo:{stem}",
                f"geo:{stem}",
                "ribo_seq",
                reference,
                run_id=rm["gsm"],
                search_reference=reference.key,
                normalization={
                    "method": (
                        "STAR v2.2.1 unique alignments (--outFilterMultimapNmax 20, unique "
                        "alignments retained) counted by featureCounts subread v1.5.1 "
                        "(-t CDS -g gene_id -O -s 2) on GRCh38 Ensembl 92"
                    ),
                    "pct_periodicity_28bp": qm.get("pct_periodicity_28bp"),
                    "pct_periodicity_29bp": qm.get("pct_periodicity_29bp"),
                    "pct_periodicity_30bp": qm.get("pct_periodicity_30bp"),
                    "high_quality_psite_reads": qm.get("high_quality_psite_reads"),
                    "uniquely_mapped_percent": qm.get("uniquely_mapped_percent"),
                },
                calibration={"absolute_protein_production": False},
                attributes={
                    "source_view": "geo_ribo_counts",
                    "source_column": rm["description"],
                    "resequencing_of": reseq_of,
                },
                provenance={"source_asset": "ribo_counts.txt.gz", "gsm": rm["gsm"]},
            )
        )
        if rna_m is not None:
            paired_count += 1
            assays.append(
                Assay(
                    f"geo_rna:{stem}",
                    f"geo:{stem}",
                    "rna_seq",
                    reference,
                    run_id=rna_m["gsm"],
                    search_reference=reference.key,
                    normalization={
                        "method": (
                            "29-bp length-matched RNA-seq (I29) aligned with STAR v2.2.1 "
                            "unique alignments and counted by featureCounts subread v1.5.1 "
                            "(-t CDS -g gene_id -O -s 2) on GRCh38 Ensembl 92"
                        )
                    },
                    calibration={"absolute_molecule_counts": False},
                    attributes={
                        "source_view": "geo_rna_l29_counts",
                        "source_column": rna_m["description"],
                    },
                    provenance={"source_asset": "rna_counts.txt.gz", "gsm": rna_m["gsm"]},
                )
            )
            pairings.append(
                AssayPair(
                    f"geo_pair:{stem}",
                    reference,
                    manifest.dataset_id,
                    manifest.version,
                    f"geo_rna:{stem}",
                    f"geo_ribo:{stem}",
                    "same_specimen",
                    {
                        "source_asset": "ribo_matrix.txt.gz",
                        "geo_stem": stem,
                        "gsm_rna": rna_m["gsm"],
                        "gsm_ribo": rm["gsm"],
                        "methods": "matched RNA-seq (GSE182372) and Ribo-seq (GSE182371) libraries",
                    },
                    "concurrent",
                )
            )
        else:
            pairings.append(
                AssayPair(
                    f"geo_ribo_only:{stem}",
                    reference,
                    manifest.dataset_id,
                    manifest.version,
                    None,
                    f"geo_ribo:{stem}",
                    "same_specimen",
                    {
                        "source_asset": "ribo_matrix.txt.gz",
                        "geo_stem": stem,
                        "gsm_ribo": rm["gsm"],
                        "resequencing_of": reseq_of,
                        "methods": "GSE182371 Ribo-seq library without a paired GSE182372 RNA-seq column",
                    },
                    "unknown",
                )
            )

    if paired_count != cov["paired_same_specimen"]:
        raise ValueError(
            f"Paired GEO RNA/Ribo specimen count {paired_count} disagrees with manifest "
            f"{cov['paired_same_specimen']}"
        )

    # B. Tissue/cell-type aggregate TPM samples & assays (distinct from replicates!)
    for tissue in expected_tissues:
        agg_sid = f"agg:{tissue}"
        samples.append(
            Sample(
                agg_sid,
                reference,
                biological_unit_id=agg_sid,
                tissue=tissue,
                attributes={
                    "sample_scope": "tissue_or_cell_type_aggregate",
                    "independent_biological_replicate": False,
                    "aggregate_of_geo_replicates": True,
                },
                provenance={"source_asset": "table_s3.xlsx", "column": tissue},
            )
        )
        assays.append(
            Assay(
                f"tpm_rna_l29:{tissue}",
                agg_sid,
                "rna_seq",
                reference,
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Chothani et al. 2022 Table S3 RNAseqL29_TPM: 29-bp trimmed RNA-seq "
                        "TPM across 20,423 canonical genes and 7,767 smORFs"
                    )
                },
                calibration={"absolute_molecule_counts": False},
                attributes={
                    "source_view": "table_s3_rna_l29_tpm",
                    "independent_biological_replicate": False,
                },
                provenance={"source_asset": "table_s3.xlsx", "sheet": "RNAseqL29_TPM"},
            )
        )
        assays.append(
            Assay(
                f"tpm_ribo:{tissue}",
                agg_sid,
                "ribo_seq",
                reference,
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Chothani et al. 2022 Table S3 Riboseq_TPM: RPF TPM across 20,423 "
                        "canonical genes and 7,767 smORFs (RiboTaper / P-site periodicity QC)"
                    )
                },
                calibration={"absolute_protein_production": False},
                attributes={
                    "source_view": "table_s3_ribo_tpm",
                    "independent_biological_replicate": False,
                },
                provenance={"source_asset": "table_s3.xlsx", "sheet": "Riboseq_TPM"},
            )
        )
        pairings.append(
            AssayPair(
                f"agg_pair:{tissue}",
                reference,
                manifest.dataset_id,
                manifest.version,
                f"tpm_rna_l29:{tissue}",
                f"tpm_ribo:{tissue}",
                "tissue_aggregate",
                {
                    "source_asset": "table_s3.xlsx",
                    "tissue_or_cell_type": tissue,
                    "methods": (
                        "Chothani et al. 2022 tissue/cell-type aggregate RNAseqL29_TPM "
                        "and Riboseq_TPM; not independent biological replicates"
                    ),
                },
                "concurrent",
            )
        )

    # C. Separate externally integrated MS assays (ZERO pairings to RNA/Ribo!)
    ms_tissues = sorted({s["tissue"] for s in ms_summaries})
    for ms_tissue in ms_tissues:
        ms_sid = f"ms:{ms_tissue}"
        samples.append(
            Sample(
                ms_sid,
                reference,
                biological_unit_id=ms_sid,
                tissue=ms_tissue,
                attributes={
                    "sample_scope": "externally_integrated_ms_proteomics",
                    "paired_with_riboseq": False,
                    "whole_cell_protein_abundance": False,
                },
                provenance={"source_asset": "table_s8.xlsx", "sheet": "MS_HITS"},
            )
        )
        assays.append(
            Assay(
                f"ms_psm:{ms_tissue}",
                ms_sid,
                "digest_ms",
                reference,
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Chothani et al. 2022 Table S8 MS_HITS: externally integrated "
                        "proteomics PSM counts; identification support only, not whole-cell "
                        "protein abundance or same-specimen Ribo-seq pairing"
                    )
                },
                calibration={"absolute_protein_abundance": False},
                attributes={
                    "source_view": "table_s8_ms_hits",
                    "externally_integrated_ms": True,
                    "paired_with_riboseq": False,
                },
                provenance={"source_asset": "table_s8.xlsx", "sheet": "MS_HITS"},
            )
        )

    def gene_target(gene_id):
        ns = "ensembl" if gene_id.startswith("ENSG") else "fantom-cat"
        return ScopedTarget(reference, "gene", gene_id, ns)

    def orf_target(iorf_id):
        return ScopedTarget(reference, "orf", iorf_id, "Chothani2022:smORF")

    def relations():
        for gene_id in ribo_gene_ids:
            gt = gene_target(gene_id)
            yield TargetRelation(
                f"gene:{gene_id}",
                manifest.dataset_id,
                manifest.version,
                gt,
                gt,
                "same_target",
                "one_to_one",
                {"source_asset": "ribo_counts.txt.gz", "scope": "canonical gene CDS"},
            )
        for rec in smorf_rows:
            ot = orf_target(rec["iorf_id"])
            gt = gene_target(rec["gene_id"])
            yield TargetRelation(
                f"smorf:{rec['line']}",
                manifest.dataset_id,
                manifest.version,
                ot,
                ot,
                "same_target",
                "one_to_one",
                {
                    "source_asset": "table_s2.xls",
                    "row": rec["line"],
                    "orf_id": rec["orf_id"],
                    "orf_type": rec["orf_type"],
                    "start_codon": rec["start_codon"],
                    "non_aug_start": rec["non_aug_start"],
                },
            )
            yield TargetRelation(
                f"parent_rna:{rec['line']}",
                manifest.dataset_id,
                manifest.version,
                gt,
                ot,
                "parent_rna_context",
                "many_to_many",
                {
                    "source_asset": "table_s2.xls",
                    "row": rec["line"],
                    "orf_id": rec["orf_id"],
                    "orf_type": rec["orf_type"],
                    "transcript_id": rec["transcript_id"],
                    "transcript_source": rec["transcript_source"],
                    "parent_rna_not_copied_to_orf": True,
                },
            )

    def mappings():
        for rec in smorf_rows:
            tx_source = rec["transcript_source"]
            binder_status = f"{tx_source}_{'non_aug' if rec['non_aug_start'] else 'aug'}"
            # Ensembl-transcript AUG smORFs have unambiguous Ensembl transcript anchor;
            # non-AUG or FANTOM-CAT smORFs are kept explicitly classified rather than dropped.
            status = "unique" if tx_source == "ensembl" and not rec["non_aug_start"] else "unresolved"
            reason = (
                None
                if status == "unique"
                else (
                    f"Chothani smORF ({binder_status}; start={rec['start_codon']}, "
                    f"transcript={rec['transcript_id']}) retained without silent alteration"
                )
            )
            yield TargetMapping(
                f"smorf:{rec['line']}",
                "Chothani2022:smORF",
                rec["iorf_id"],
                reference,
                targets=(orf_target(rec["iorf_id"]),),
                status=status,
                method="Chothani Table S2 (mmc3.xls) smORF inventory and reference/start classification",
                reason=reason,
                evidence={
                    "orf_id": rec["orf_id"],
                    "orf_type": rec["orf_type"],
                    "gene_id": rec["gene_id"],
                    "gene_name": rec["gene_name"],
                    "gene_type": rec["gene_type"],
                    "transcript_id": rec["transcript_id"],
                    "transcript_source": tx_source,
                    "start_codon": rec["start_codon"],
                    "non_aug_start": rec["non_aug_start"],
                    "binder_status": binder_status,
                    "length_nt": rec["length_nt"],
                    "pif": rec["pif"],
                    "uniformity": rec["uniformity"],
                    "dropoff": rec["dropoff"],
                    "aa_sequence": rec["aa_sequence"],
                },
                provenance={"source_asset": "table_s2.xls", "sheet": "smORF list", "row": rec["line"]},
            )

    def measurements():
        # 1. GEO Ribo-seq integer counts
        ribo_stems = [ribo_by_desc[col]["stem"] for col in ribo_cols]
        ribo_zeros = 0
        ribo_cells = 0
        for row in ribo_rows:
            gt = gene_target(row["gene_id"])
            line = row["line"]
            for stem, col_name, count in zip(ribo_stems, ribo_cols, row["counts"]):
                ribo_cells += 1
                if count == 0:
                    ribo_zeros += 1
                yield Measurement(
                    f"geo_ribo:{line}:{stem}",
                    gt,
                    f"geo:{stem}",
                    f"geo_ribo:{stem}",
                    "ribosome_occupancy",
                    float(count),
                    "read_count",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={"source_asset": "ribo_counts.txt.gz", "row": line, "column": col_name},
                )
        if ribo_cells != cov["geo_ribo_cells"] or ribo_zeros != cov["geo_ribo_zero_cells"]:
            raise ValueError("Chothani GEO Ribo-seq cell/zero coverage disagrees with manifest")

        # 2. GEO RNA-seq integer counts
        rna_stems = [rna_by_desc[col]["stem"] for col in rna_cols]
        rna_zeros = 0
        rna_cells = 0
        for row in rna_rows:
            gt = gene_target(row["gene_id"])
            line = row["line"]
            for stem, col_name, count in zip(rna_stems, rna_cols, row["counts"]):
                rna_cells += 1
                if count == 0:
                    rna_zeros += 1
                yield Measurement(
                    f"geo_rna:{line}:{stem}",
                    gt,
                    f"geo:{stem}",
                    f"geo_rna:{stem}",
                    "rna_abundance",
                    float(count),
                    "read_count",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={"source_asset": "rna_counts.txt.gz", "row": line, "column": col_name},
                )
        if rna_cells != cov["geo_rna_cells"] or rna_zeros != cov["geo_rna_zero_cells"]:
            raise ValueError("Chothani GEO RNA-seq cell/zero coverage disagrees with manifest")

        # 3. Table S3 RNAseqL29_TPM & Riboseq_TPM across 11 tissue/cell-type aggregates
        tpm_rna_zeros = 0
        tpm_ribo_zeros = 0
        for (line_r, tid, rna_vals), (_, _, ribo_vals) in zip(tpm_rna_rows, tpm_ribo_rows):
            tgt = gene_target(tid) if tid in canonical_gene_set else orf_target(tid)
            for tissue, rna_v, ribo_v in zip(expected_tissues, rna_vals, ribo_vals):
                if rna_v == 0.0:
                    tpm_rna_zeros += 1
                if ribo_v == 0.0:
                    tpm_ribo_zeros += 1
                yield Measurement(
                    f"tpm_rna:{line_r}:{tissue}",
                    tgt,
                    f"agg:{tissue}",
                    f"tpm_rna_l29:{tissue}",
                    "rna_abundance",
                    rna_v,
                    "TPM",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={"source_asset": "table_s3.xlsx", "sheet": "RNAseqL29_TPM", "row": line_r},
                )
                yield Measurement(
                    f"tpm_ribo:{line_r}:{tissue}",
                    tgt,
                    f"agg:{tissue}",
                    f"tpm_ribo:{tissue}",
                    "ribosome_occupancy",
                    ribo_v,
                    "TPM",
                    manifest.dataset_id,
                    manifest.version,
                    status="measured",
                    origin="observed",
                    scale="linear",
                    provenance={"source_asset": "table_s3.xlsx", "sheet": "Riboseq_TPM", "row": line_r},
                )
        if (
            tpm_rna_zeros != cov["tpm_rna_l29_zero_cells"]
            or tpm_ribo_zeros != cov["tpm_ribo_zero_cells"]
        ):
            raise ValueError("Chothani Table S3 TPM zero coverage disagrees with manifest")

        # 4. Separate Table S8 MS_HITS PSM counts (never protein abundance, never paired)
        total_psms = 0
        for idx, summary in enumerate(ms_summaries, 1):
            total_psms += summary["psm_count"]
            yield Measurement(
                f"ms_psm:{idx}:{summary['tissue']}",
                orf_target(summary["iorf_id"]),
                f"ms:{summary['tissue']}",
                f"ms_psm:{summary['tissue']}",
                "spectrum_count",
                float(summary["psm_count"]),
                "PSM",
                manifest.dataset_id,
                manifest.version,
                status="measured",
                origin="observed",
                scale="linear",
                provenance={
                    "source_asset": "table_s8.xlsx",
                    "sheet": "MS_HITS",
                    "first_row": summary["first_row"],
                    "distinct_peptides": summary["distinct_peptides"],
                    "min_evalue": summary["min_evalue"],
                    "externally_integrated_ms": True,
                },
            )
        if total_psms != cov["ms_total_psms"]:
            raise ValueError("Chothani Table S8 total PSM count disagrees with manifest")

    return QuantitativeDataset.create(
        output,
        manifest,
        samples=samples,
        assays=assays,
        pairings=pairings,
        relations=relations(),
        mappings=mappings(),
        measurements=measurements(),
    )
