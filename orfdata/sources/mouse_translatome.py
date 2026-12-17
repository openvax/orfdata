"""Wang et al. 2021 mouse tissue/stage RNA-seq, Ribo-seq, ncORF, and PXD025201 proteomics importer.

Imports the Wang et al. 2021 *Nucleic Acids Research* mouse developmental
translatome atlas (``PMC8216458``, ``doi:10.1093/nar/gkab482``, CC-BY-4.0)
together with its GEO TPM matrices (``GSE94982``, public domain) and linked
PRIDE LC-MS/MS MaxQuant proteomics (``PXD025201``, CC0 1.0 Public Domain):

- **Matched RNA-seq & Ribo-seq** (``GSE94982``, GRCm38.p6 / GENCODE M18,
  C57BL/6 wild type): 6 mouse tissues (``Brain``, ``Heart``, ``Kidney``,
  ``Liver``, ``Lung``, ``Retina``) × 2 developmental stages (``E15.5``
  embryonic and ``P42`` adult) × 2 biological replicates = 24 matched
  specimens (48 libraries) across 22,055 genes (1,058,640 exon-level TPM
  measurements, all 24 RNA/Ribo pairs scoped as ``same_specimen``).
- **Mouse noncanonical translated ORFs** (``Table S7-R1.xls`` from
  ``gkab482_supplemental_files.zip``, called by Ribo-TISH): 9,555 actual mouse
  ncORFs (6,702 ``uORF``, 830 ``dORF``, 2,023 ``lncRNA_smORF``) with GRCm38
  coordinates, spliced exon blocks, coding DNA/AA sequences, 12 tissue×stage
  translation calls, and 827 MS-evidence flags (451 uORFs, 113 dORFs, 263
  lncRNA smORFs) retained verbatim without synthetic data or human ortholog
  transfer.
- **Linked LC-MS/MS proteomics** (PRIDE ``PXD025201``, ``maxquant_txt.zip`` +
  SDRF): 6,453 MaxQuant protein groups across 16 LC-MS/MS runs covering **Brain
  and Liver ONLY** at E15.5 and P42 (8 biological samples × 2 technical
  replicates; 103,248 intensity cells with 45,027 zeros stored as
  ``not_measured``). Heart, Kidney, Lung, and Retina have explicit missing-mate
  ``AssayPair`` records documenting the 4-tissue proteomics gap.

Design invariants:

- **Developmental stages stay separate**: E15.5 embryonic and P42 adult
  samples/assays are never collapsed or silently joined to unrelated adult
  mouse atlases.
- **Technical vs biological replicates**: Technical LC-MS/MS injections
  (``EB1-1``, ``EB1-2``) share their biological ``sample_id`` so technical runs
  never inflate biological replicate counts.
- **Honest cross-modality pairing & search scope**: Brain and Liver MS runs
  pair to Ribo-seq via ``biological_replicate`` (not ``same_material``), and
  ``PXD025201`` searched canonical UniProt mouse sequences (0 custom ncORF IDs
  in ``proteinGroups.txt``); protein groups retain ``ReferenceMapping(status=
  "unresolved")`` and explicit Reverse/Contaminant/Only-by-site flags.
"""

import csv
import gzip
import io
import math
import re
import tempfile
import zipfile
from typing import Any

from ..dataset import QuantitativeDataset
from ..measurements import Assay, Measurement, Sample, TargetMapping
from ..pairing import AssayPair, TargetRelation
from ..reference import ScopedTarget
from ..reference_mapping import ReferenceMapping
from ..xls import read_xls_sheets

MOUSE_TRANSLATOME_CITATION = (
    "Wang H, Wang Y, Yang J, Zhao Q, Tang N, Chen C, Li H, Cheng C, Xie M, "
    "Yang Y, Xie Z. Tissue- and stage-specific landscape of the mouse "
    "translatome. Nucleic Acids Research. 2021;49(11):6165-6180. "
    "doi:10.1093/nar/gkab482"
)

MOUSE_TISSUES = ("Brain", "Heart", "Kidney", "Liver", "Lung", "Retina")
MOUSE_STAGES = ("E15.5", "P42")
PROTEOMICS_TISSUES = ("Brain", "Liver")

TABLE_S7_SHEETS = (
    ("upstream ORFs (uORFs)", "uORF"),
    ("downstream ORFs (dORFs)", "dORF"),
    ("lncRNA-derived smORFs", "lncRNA_smORF"),
)

TABLE_S7_CONTEXT_COLUMNS = (
    ("Embryo_brain", "E15.5", "Brain"),
    ("Embryo_retina", "E15.5", "Retina"),
    ("Embryo_heart", "E15.5", "Heart"),
    ("Embryo_kidney", "E15.5", "Kidney"),
    ("Embryo_liver", "E15.5", "Liver"),
    ("Embryo_lung", "E15.5", "Lung"),
    ("Adult_brain", "P42", "Brain"),
    ("Adult_retina", "P42", "Retina"),
    ("Adult_heart", "P42", "Heart"),
    ("Adult_kidney", "P42", "Kidney"),
    ("Adult_liver", "P42", "Liver"),
    ("Adult_lung", "P42", "Lung"),
)


def mouse_translatome_manifest():
    """Return the pinned ``wang-mouse-developmental-translatome`` manifest offline."""
    from ..datasets import DatasetRegistry

    return DatasetRegistry().info("wang-mouse-developmental-translatome")


def build_mouse_translatome(*, cache_root=None, source_paths=None, force=False, download_options=None):
    """Explicitly build ``wang-mouse-developmental-translatome`` locally from pinned sources."""
    from ..datasets import build_dataset

    manifest = mouse_translatome_manifest()
    return build_dataset(
        manifest,
        lambda inputs, output: import_mouse_translatome(inputs, output, manifest),
        cache_root=cache_root,
        source_paths=source_paths,
        force=force,
        download_options=download_options,
    )


def mouse_translatome_coverage():
    """Return the audited Wang et al. 2021 mouse translatome + PXD025201 coverage offline.

    Returns
    -------
    dict
        Reconciled GEO RNA/Ribo TPM counts, 9,555 mouse ncORFs from Table S7,
        PRIDE ``PXD025201`` Brain/Liver-only proteomics coverage, and explicit
        sample-by-modality pairing audit.
    """
    return {
        "dataset_id": "wang-mouse-developmental-translatome",
        "dataset_version": "2026-12-17.1",
        "citation": MOUSE_TRANSLATOME_CITATION,
        "geo_accession": "GSE94982",
        "pride_accession": "PXD025201",
        "pmc_accession": "PMC8216458",
        "reference": "GRCm38.p6 / GENCODE Release M18 (C57BL/6 wild type)",
        "redistributable": True,
        "tissues": list(MOUSE_TISSUES),
        "stages": list(MOUSE_STAGES),
        "rna_ribo_geo": {
            "genes": 22055,
            "samples": 24,
            "rna_libraries": 24,
            "ribo_libraries": 24,
            "paired_same_specimen": 24,
            "e15_rna_zero_cells": 49735,
            "e15_ribo_zero_cells": 64110,
            "p42_rna_zero_cells": 55784,
            "p42_ribo_zero_cells": 57204,
            "total_tpm_cells": 1058640,
        },
        "mouse_ncorfs_table_s7": {
            "total_orfs": 9555,
            "uorfs": 6702,
            "uorfs_ms_evidence": 451,
            "dorfs": 830,
            "dorfs_ms_evidence": 113,
            "lncrna_smorfs": 2023,
            "lncrna_smorfs_ms_evidence": 263,
            "total_ms_evidence_flags": 827,
            "uorf_host_genes_in_gse_tpm": 4297,
            "dorf_host_genes_in_gse_tpm": 637,
            "lncrna_host_genes_outside_coding_tpm": 1034,
        },
        "proteomics_pxd025201": {
            "tissues_profiled": list(PROTEOMICS_TISSUES),
            "tissues_without_proteomics": ["Heart", "Kidney", "Lung", "Retina"],
            "biological_samples": 8,
            "technical_replicates_per_sample": 2,
            "lcms_runs": 16,
            "protein_groups": 6453,
            "clean_protein_groups": 6356,
            "reverse_decoys": 65,
            "potential_contaminants": 24,
            "only_identified_by_site": 13,
            "intensity_cells": 103248,
            "zero_not_measured_cells": 45027,
            "custom_ncorfs_in_protein_groups": 0,
            "pairing_basis_to_riboseq": "biological_replicate",
        },
        "total_measurements": 1161888,
    }


def parse_nonnegative_float(value):
    """Parse a finite nonnegative numeric string or scalar."""
    if isinstance(value, bool) or not isinstance(value, (int, float, str)):
        raise ValueError(f"Expected numeric value, got {value!r}")
    if isinstance(value, str):
        text = value.strip()
        if not re.fullmatch(r"[+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][+-]?\d+)?", text):
            raise ValueError(f"Invalid numeric text: {value!r}")
        number = float(text)
    else:
        number = float(value)
    if not math.isfinite(number) or number < 0:
        raise ValueError(f"Value must be finite and nonnegative, got {value!r}")
    return number


def parse_gse94982_column(column_name):
    """Parse a GSE94982 TPM header such as ``E15_mrna_brain_1`` into structured metadata.

    Parameters
    ----------
    column_name : str
        Column label from a GSE94982 exon-level TPM table.

    Returns
    -------
    tuple[str, str, str, str]
        ``(stage, modality, tissue, replicate)`` where ``stage`` is ``"E15.5"``
        or ``"P42"`` and ``modality`` is ``"rna"`` or ``"ribo"``.
    """
    match = re.fullmatch(r"(E15|P42)_(mrna|ribo)_([A-Za-z]+)_(\d+)", column_name.strip())
    if match is None:
        raise ValueError(f"Unexpected GSE94982 column header: {column_name!r}")
    raw_stage, raw_mod, raw_tissue, rep = match.groups()
    stage = "E15.5" if raw_stage == "E15" else "P42"
    modality = "rna" if raw_mod == "mrna" else "ribo"
    tissue = raw_tissue.capitalize()
    return stage, modality, tissue, rep


def parse_gse94982_series_matrix(path):
    """Parse GSM accessions and sample metadata from ``GSE94982_series_matrix.txt.gz``.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``GSE94982_series_matrix.txt.gz``.

    Returns
    -------
    dict[tuple[str, str, str, str], dict[str, Any]]
        Mapping keyed by ``(stage, modality, tissue, replicate)``.
    """
    gsms: list[str] = []
    titles: list[str] = []
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        for line in handle:
            if line.startswith("!Sample_geo_accession\t"):
                gsms = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
            elif line.startswith("!Sample_title\t"):
                titles = [v.strip('"') for v in line.rstrip("\r\n").split("\t")[1:]]
    if not gsms or len(gsms) != len(titles):
        raise ValueError("GSE94982 series matrix has missing or misaligned GSM/title rows")

    by_key: dict[tuple[str, str, str, str], dict[str, Any]] = {}
    for gsm, title in zip(gsms, titles):
        match = re.fullmatch(r"(E15\.5|P42)_([A-Za-z]+)_(mRNA|Ribo)_rep(\d+)", title.strip())
        if match is None:
            raise ValueError(f"Unexpected GSE94982 sample title: {title!r}")
        stage, tissue, raw_mod, rep = match.groups()
        modality = "rna" if raw_mod == "mRNA" else "ribo"
        key = (stage, modality, tissue.capitalize(), rep)
        if key in by_key:
            raise ValueError(f"Duplicate GSE94982 sample metadata key: {key!r}")
        by_key[key] = {"gsm": gsm, "title": title}
    return by_key


def parse_gse94982_tpm(path, expected_stage, expected_modality):
    """Parse one GSE94982 gzipped exon-level TPM table.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to one of the four ``GSE94982_*_exon_level_tpm.txt.gz`` files.
    expected_stage : str
        Expected stage (``"E15.5"`` or ``"P42"``).
    expected_modality : str
        Expected modality (``"rna"`` or ``"ribo"``).

    Returns
    -------
    tuple[tuple[tuple[str, str, str, str, str], ...], list[tuple[int, str, tuple[float, ...]]]]
        ``(columns, rows)`` where each column entry is
        ``(stage, modality, tissue, replicate, raw_column)`` and each row is
        ``(line_number, gene_id, values)``.
    """
    with gzip.open(path, "rt", encoding="utf-8") as handle:
        header = handle.readline().rstrip("\r\n").split("\t")
        if header and header[0].lower() in ("gene", "gene_id", "geneid", ""):
            header = header[1:]
        columns = []
        for col in header:
            stage, mod, tissue, rep = parse_gse94982_column(col)
            if stage != expected_stage or mod != expected_modality:
                raise ValueError(
                    f"Column {col!r} in {path} disagrees with expected ({expected_stage}, {expected_modality})"
                )
            columns.append((stage, mod, tissue, rep, col))
        ncols = len(columns)
        seen = set()
        rows = []
        for line_num, line in enumerate(handle, 2):
            parts = line.rstrip("\r\n").split("\t")
            if len(parts) != ncols + 1:
                raise ValueError(f"Line {line_num} in {path} has {len(parts)} cols, expected {ncols + 1}")
            gene_id = parts[0].strip()
            if not gene_id or gene_id in seen:
                raise ValueError(f"Missing or duplicate gene ID at line {line_num} of {path}")
            seen.add(gene_id)
            values = tuple(parse_nonnegative_float(v) for v in parts[1:])
            rows.append((line_num, gene_id, values))
    return tuple(columns), rows


def parse_table_s7_ncorfs(zip_path):
    """Parse ``Table S7-R1.xls`` from ``gkab482_supplemental_files.zip`` (9,555 mouse ncORFs).

    Parameters
    ----------
    zip_path : str or pathlib.Path
        Path to ``gkab482_supplemental_files.zip``.

    Returns
    -------
    list[dict[str, Any]]
        Parsed uORF, dORF, and lncRNA-derived smORF records with exact genomic
        coordinates, exon blocks, sequences, tissue/stage calls, and MS flags.
    """
    with zipfile.ZipFile(zip_path) as archive:
        raw_xls = archive.read("Table S7-R1.xls")
    with tempfile.NamedTemporaryFile(suffix=".xls") as tf:
        tf.write(raw_xls)
        tf.flush()
        sheets = read_xls_sheets(tf.name)

    records = []
    seen_scoped = set()
    for sheet_name, orf_type in TABLE_S7_SHEETS:
        if sheet_name not in sheets:
            raise ValueError(f"Table S7-R1.xls missing sheet {sheet_name!r}")
        rows = sheets[sheet_name]
        header_idx = 0 if rows and str(rows[0][0]).strip() == "Index" else 1
        header = [str(c).strip() for c in rows[header_idx]]
        if len(header) < 23 or header[1] != "orf_name" or header[14] != "Gid" or header[22] != "MS_evidence":
            raise ValueError(f"Unexpected headers in Table S7[{sheet_name}]: {header[:23]!r}")
        for offset, row in enumerate(rows[header_idx + 1 :], header_idx + 2):
            if not row or len(row) < 23 or not str(row[1]).strip():
                continue
            orf_name = str(row[1]).strip()
            scoped_id = f"{orf_type}:{orf_name}"
            if scoped_id in seen_scoped:
                raise ValueError(f"Duplicate mouse ncORF {scoped_id!r} in Table S7[{sheet_name}]")
            seen_scoped.add(scoped_id)
            contexts = []
            for idx, (_, stage, tissue) in enumerate(TABLE_S7_CONTEXT_COLUMNS):
                if str(row[2 + idx]).strip().upper() == "YES":
                    contexts.append(f"{stage}:{tissue}")
            seq = str(row[19]).strip().upper()
            aa_seq = str(row[20]).strip()
            ms_flag = str(row[22]).strip().upper() == "YES"
            records.append(
                {
                    "sheet": sheet_name,
                    "row": offset,
                    "orf_type": orf_type,
                    "orf_name": orf_name,
                    "scoped_id": scoped_id,
                    "gene_id": str(row[14]).strip(),
                    "symbol": str(row[15]).strip(),
                    "genome_pos": str(row[16]).strip(),
                    "gene_type": str(row[17]).strip(),
                    "aa_len": int(round(float(row[18]))),
                    "start_codon": seq[:3] if len(seq) >= 3 else "",
                    "coding_dna": seq,
                    "aa_seq": aa_seq,
                    "blocks": str(row[21]).strip(),
                    "contexts": tuple(contexts),
                    "ms_evidence": ms_flag,
                }
            )
    return records


def parse_pxd025201_sdrf(path):
    """Parse ``PXD025201_community_annotated.sdrf.tsv`` into biological/technical run metadata.

    Parameters
    ----------
    path : str or pathlib.Path
        Path to ``PXD025201_community_annotated.sdrf.tsv``.

    Returns
    -------
    dict[str, dict[str, Any]]
        Mapping keyed by MaxQuant assay name (e.g. ``"EB1-1"``).
    """
    runs: dict[str, dict[str, Any]] = {}
    with open(path, encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        try:
            src_i = header.index("source name")
            part_i = header.index("characteristics[organism part]")
            bio_i = header.index("characteristics[biological replicate]")
            stage_i = header.index("characteristics[developmental stage]")
            assay_i = header.index("assay name")
            tech_i = header.index("comment[technical replicate]")
            file_i = header.index("comment[data file]")
        except ValueError as exc:
            raise ValueError(f"PXD025201 SDRF missing expected column: {exc}") from exc

        for row in reader:
            if not row:
                continue
            assay = row[assay_i].strip()
            raw_stage = row[stage_i].strip().lower()
            stage = "E15.5" if "15.5" in raw_stage or assay.startswith("E") else "P42"
            tissue = row[part_i].strip().capitalize()
            biorep = row[bio_i].strip()
            techrep = row[tech_i].strip()
            runs[assay] = {
                "source_name": row[src_i].strip(),
                "stage": stage,
                "tissue": tissue,
                "biological_replicate": biorep,
                "technical_replicate": techrep,
                "data_file": row[file_i].strip(),
            }
    return runs


def parse_pxd025201_protein_groups(zip_path, expected_assays):
    """Parse MaxQuant ``proteinGroups.txt`` from PRIDE ``PXD025201/maxquant_txt.zip``.

    Parameters
    ----------
    zip_path : str or pathlib.Path
        Path to ``maxquant_txt.zip``.
    expected_assays : sequence of str
        Expected run identifiers matching ``Intensity <assay>`` columns.

    Returns
    -------
    tuple[tuple[str, ...], list[dict[str, Any]]]
        ``(assays, records)`` with reverse, contaminant, and site-only flags preserved.
    """
    with zipfile.ZipFile(zip_path) as archive, archive.open("proteinGroups.txt") as raw:
        text = io.TextIOWrapper(raw, encoding="utf-8")
        header = text.readline().rstrip("\r\n").split("\t")
        id_i = header.index("Protein IDs")
        q_i = header.index("Q-value")
        score_i = header.index("Score")
        rev_i = header.index("Reverse")
        cont_i = header.index("Potential contaminant")
        site_i = header.index("Only identified by site")

        int_cols = [c for c in header if c.startswith("Intensity ") and c != "Intensity"]
        assays = tuple(c[len("Intensity ") :] for c in int_cols)
        if set(assays) != set(expected_assays):
            raise ValueError(
                f"PXD025201 proteinGroups intensity columns {assays!r} disagree with SDRF {tuple(expected_assays)!r}"
            )
        int_indices = [header.index(c) for c in int_cols]

        records = []
        for line_num, line in enumerate(text, 2):
            parts = line.rstrip("\r\n").split("\t")
            protein_ids = parts[id_i].strip()
            if not protein_ids:
                raise ValueError(f"Empty Protein IDs at PXD025201 proteinGroups line {line_num}")
            intensities = tuple(parse_nonnegative_float(parts[i]) for i in int_indices)
            records.append(
                {
                    "line": line_num,
                    "protein_ids": protein_ids,
                    "members": tuple(m.strip() for m in protein_ids.split(";") if m.strip()),
                    "q_value": float(parts[q_i]) if parts[q_i].strip() else None,
                    "score": float(parts[score_i]) if parts[score_i].strip() else None,
                    "is_reverse": parts[rev_i].strip() == "+",
                    "is_contaminant": parts[cont_i].strip() == "+",
                    "only_identified_by_site": parts[site_i].strip() == "+",
                    "intensities": intensities,
                }
            )
    return assays, records


def import_mouse_translatome(inputs, output, manifest):
    """Import Wang et al. 2021 mouse RNA/Ribo TPMs, 9,555 ncORFs, and PXD025201 proteomics.

    Parameters
    ----------
    inputs : mapping
        Mapping of pinned ``asset_id`` keys to local file paths.
    output : str or pathlib.Path
        Destination SQLite path (must not already exist).
    manifest : DatasetManifest
        Pinned manifest declaring coverage counts and GRCm38 / GENCODE M18 context.

    Returns
    -------
    QuantitativeDataset
        Newly materialized mouse developmental translatome dataset.
    """
    if (
        manifest.processing.get("importer") != "wang-mouse-translatome-v1"
        or len(manifest.references) != 1
    ):
        raise ValueError("Not a single-reference mouse developmental translatome manifest")
    reference, = manifest.references
    if (
        reference.taxon_id != 10090
        or reference.genome_build != "GRCm38"
        or reference.annotation_name != "gencode"
        or reference.annotation_version != "M18"
    ):
        raise ValueError("Mouse translatome requires GRCm38 / GENCODE M18 reference context")

    gsm_map = parse_gse94982_series_matrix(inputs["series_matrix.txt.gz"])
    e15_rna_cols, e15_rna_rows = parse_gse94982_tpm(inputs["e15_rna_tpm.txt.gz"], "E15.5", "rna")
    e15_ribo_cols, e15_ribo_rows = parse_gse94982_tpm(inputs["e15_ribo_tpm.txt.gz"], "E15.5", "ribo")
    p42_rna_cols, p42_rna_rows = parse_gse94982_tpm(inputs["p42_rna_tpm.txt.gz"], "P42", "rna")
    p42_ribo_cols, p42_ribo_rows = parse_gse94982_tpm(inputs["p42_ribo_tpm.txt.gz"], "P42", "ribo")

    gene_order = [r[1] for r in e15_rna_rows]
    if (
        [r[1] for r in e15_ribo_rows] != gene_order
        or [r[1] for r in p42_rna_rows] != gene_order
        or [r[1] for r in p42_ribo_rows] != gene_order
    ):
        raise ValueError("GSE94982 RNA/Ribo TPM files disagree on gene inventory/order")

    ncorfs = parse_table_s7_ncorfs(inputs["supplemental_files.zip"])
    sdrf_runs = parse_pxd025201_sdrf(inputs["sdrf.tsv"])
    pg_assays, pg_rows = parse_pxd025201_protein_groups(inputs["maxquant_txt.zip"], sorted(sdrf_runs))

    cov = manifest.coverage
    if (
        len(gene_order) != cov["genes"]
        or len(ncorfs) != cov["mouse_ncorfs"]
        or len(pg_rows) != cov["protein_groups"]
        or len(pg_assays) != cov["proteomics_runs"]
    ):
        raise ValueError("Mouse translatome source dimensions disagree with manifest coverage")

    samples: list[Sample] = []
    assays: list[Assay] = []
    pairings: list[AssayPair] = []

    # 1. GEO matched RNA-seq + Ribo-seq samples & assays across stages/tissues/replicates
    geo_specs = sorted({(stage, tissue, rep) for stage, _, tissue, rep, _ in e15_rna_cols + p42_rna_cols})
    pxd_runs_by_key: dict[tuple[str, str, str], list[str]] = {}
    for run_name, meta in sorted(sdrf_runs.items()):
        pxd_runs_by_key.setdefault((meta["stage"], meta["tissue"], meta["biological_replicate"]), []).append(run_name)

    for stage, tissue, rep in geo_specs:
        rna_gsm = gsm_map[(stage, "rna", tissue, rep)]["gsm"]
        ribo_gsm = gsm_map[(stage, "ribo", tissue, rep)]["gsm"]
        sid = f"gse:{stage}:{tissue}:rep{rep}"
        samples.append(
            Sample(
                sid,
                reference,
                biological_unit_id=sid,
                tissue=tissue,
                condition=stage,
                biological_replicate=rep,
                attributes={
                    "strain": "C57BL/6",
                    "genotype": "wild type",
                    "developmental_stage": stage,
                    "gsm_rna": rna_gsm,
                    "gsm_ribo": ribo_gsm,
                    "independent_from_adult_protein_atlases": True,
                },
                provenance={"source_asset": "series_matrix.txt.gz", "gsm_rna": rna_gsm, "gsm_ribo": ribo_gsm},
            )
        )
        assays.append(
            Assay(
                f"gse_rna:{stage}:{tissue}:rep{rep}",
                sid,
                "rna_seq",
                reference,
                run_id=rna_gsm,
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Cutadapt/Sickle length [20,50], rRNA/tRNA removed, unique alignments "
                        "to GENCODE M18 (GRCm38.p6), featureCounts exon-level TPM"
                    )
                },
                calibration={"absolute_molecule_counts": False},
                attributes={"developmental_stage": stage, "source_view": "gse94982_rna_tpm"},
                provenance={"source_asset": "series_matrix.txt.gz", "gsm": rna_gsm},
            )
        )
        assays.append(
            Assay(
                f"gse_ribo:{stage}:{tissue}:rep{rep}",
                sid,
                "ribo_seq",
                reference,
                run_id=ribo_gsm,
                search_reference=reference.key,
                normalization={
                    "method": (
                        "Cutadapt/Sickle length [25,34], rRNA/tRNA removed, unique alignments "
                        "to GENCODE M18 (GRCm38.p6), featureCounts exon-level TPM; Ribo-TISH "
                        "P-site periodicity used for Table S7 ncORF calling"
                    )
                },
                calibration={"absolute_protein_production": False},
                attributes={"developmental_stage": stage, "source_view": "gse94982_ribo_tpm"},
                provenance={"source_asset": "series_matrix.txt.gz", "gsm": ribo_gsm},
            )
        )
        pairings.append(
            AssayPair(
                f"rna_ribo:{stage}:{tissue}:rep{rep}",
                reference,
                manifest.dataset_id,
                manifest.version,
                f"gse_rna:{stage}:{tissue}:rep{rep}",
                f"gse_ribo:{stage}:{tissue}:rep{rep}",
                "same_specimen",
                {
                    "source_asset": "series_matrix.txt.gz",
                    "stage": stage,
                    "tissue": tissue,
                    "replicate": rep,
                    "gsm_rna": rna_gsm,
                    "gsm_ribo": ribo_gsm,
                },
                "concurrent",
            )
        )

    # 2. PRIDE PXD025201 biological samples (Brain & Liver only) + technical LC-MS/MS runs
    pxd_bio_keys = sorted(pxd_runs_by_key)
    for stage, tissue, biorep in pxd_bio_keys:
        pxd_sid = f"pxd:{stage}:{tissue}:rep{biorep}"
        run_names = pxd_runs_by_key[(stage, tissue, biorep)]
        first_meta = sdrf_runs[run_names[0]]
        samples.append(
            Sample(
                pxd_sid,
                reference,
                biological_unit_id=pxd_sid,
                tissue=tissue,
                condition=stage,
                biological_replicate=biorep,
                attributes={
                    "strain": "C57BL/6",
                    "developmental_stage": stage,
                    "sdrf_source_name": first_meta["source_name"],
                    "pride_accession": "PXD025201",
                },
                provenance={"source_asset": "sdrf.tsv", "source_name": first_meta["source_name"]},
            )
        )
        for run_name in run_names:
            meta = sdrf_runs[run_name]
            ms_assay_id = f"pxd_ms:{run_name}"
            assays.append(
                Assay(
                    ms_assay_id,
                    pxd_sid,
                    "digest_ms",
                    reference,
                    run_id=run_name,
                    technical_replicate=meta["technical_replicate"],
                    search_reference=reference.key,
                    normalization={
                        "method": (
                            "MaxQuant 1.6.15.0 DDA label-free Intensity searched against "
                            "Mouse_library_merge.fa (UniProt mouse; 1% PSM/protein FDR, "
                            "MBR=False, iBAQ=False); zeros are unquantified not_measured"
                        )
                    },
                    calibration={"absolute_standard_measurement": False},
                    attributes={
                        "developmental_stage": stage,
                        "data_file": meta["data_file"],
                        "source_view": "pxd025201_protein_groups",
                    },
                    provenance={"source_asset": "sdrf.tsv", "assay_name": run_name},
                )
            )

    # 3. Cross-modality Ribo-seq <-> Proteomics pairings (Brain & Liver matched at biological_replicate;
    #    Heart, Kidney, Lung, Retina recorded as explicit missing-mate pairings!)
    for stage, tissue, rep in geo_specs:
        ribo_assay_id = f"gse_ribo:{stage}:{tissue}:rep{rep}"
        matched_ms = pxd_runs_by_key.get((stage, tissue, rep), [])
        if matched_ms:
            for run_name in matched_ms:
                pairings.append(
                    AssayPair(
                        f"ribo_ms:{stage}:{tissue}:rep{rep}:{run_name}",
                        reference,
                        manifest.dataset_id,
                        manifest.version,
                        ribo_assay_id,
                        f"pxd_ms:{run_name}",
                        "biological_replicate",
                        {
                            "source_asset": "sdrf.tsv",
                            "stage": stage,
                            "tissue": tissue,
                            "biological_replicate": rep,
                            "ms_run": run_name,
                            "methods": (
                                "Matched C57BL/6 developmental stage and tissue biological replicate "
                                "between GSE94982 Ribo-seq and PXD025201 LC-MS/MS (not identical material)"
                            ),
                        },
                        "concurrent",
                    )
                )
        else:
            pairings.append(
                AssayPair(
                    f"ribo_ms_unmatched:{stage}:{tissue}:rep{rep}",
                    reference,
                    manifest.dataset_id,
                    manifest.version,
                    ribo_assay_id,
                    None,
                    "biological_replicate",
                    {
                        "source_asset": "sdrf.tsv",
                        "stage": stage,
                        "tissue": tissue,
                        "biological_replicate": rep,
                        "methods": (
                            "PXD025201 deposits LC-MS/MS proteomics for Brain and Liver only; "
                            f"{tissue} has no matched proteomics assay"
                        ),
                    },
                    "unknown",
                )
            )

    def gene_target(gene_id):
        return ScopedTarget(reference, "gene", gene_id, "gencode-m18")

    def orf_target(scoped_id):
        return ScopedTarget(reference, "orf", scoped_id, "Wang2021:mouse-ncORF")

    def group_target(line_num):
        return ScopedTarget(reference, "protein_group", f"row:{line_num}", "PXD025201:protein-group")

    def relations():
        for gene_id in gene_order:
            gt = gene_target(gene_id)
            yield TargetRelation(
                f"gene:{gene_id}",
                manifest.dataset_id,
                manifest.version,
                gt,
                gt,
                "same_target",
                "one_to_one",
                {"source_asset": "e15_rna_tpm.txt.gz", "scope": "GENCODE M18 gene exon-level TPM"},
            )
        gene_set = set(gene_order)
        for idx, rec in enumerate(ncorfs, 1):
            yield TargetRelation(
                f"ncorf_parent:{idx}",
                manifest.dataset_id,
                manifest.version,
                gene_target(rec["gene_id"]),
                orf_target(rec["scoped_id"]),
                "parent_rna_context",
                "many_to_many",
                {
                    "source_asset": "supplemental_files.zip",
                    "sheet": rec["sheet"],
                    "row": rec["row"],
                    "orf_type": rec["orf_type"],
                    "host_gene_in_coding_tpm": rec["gene_id"] in gene_set,
                    "ms_evidence": rec["ms_evidence"],
                },
            )

    def mappings():
        gene_set = set(gene_order)
        for idx, rec in enumerate(ncorfs, 1):
            yield TargetMapping(
                f"ncorf:{idx}",
                "Wang2021:mouse-ncORF",
                rec["scoped_id"],
                reference,
                targets=(orf_target(rec["scoped_id"]),),
                status="unique",
                method="Wang et al. 2021 Table S7 Ribo-TISH mouse ncORF annotation (GRCm38 / GENCODE M18)",
                evidence={
                    "orf_name": rec["orf_name"],
                    "orf_type": rec["orf_type"],
                    "gene_id": rec["gene_id"],
                    "symbol": rec["symbol"],
                    "gene_type": rec["gene_type"],
                    "genome_pos": rec["genome_pos"],
                    "blocks": rec["blocks"],
                    "aa_len": rec["aa_len"],
                    "start_codon": rec["start_codon"],
                    "coding_dna": rec["coding_dna"],
                    "aa_seq": rec["aa_seq"],
                    "translated_contexts": list(rec["contexts"]),
                    "ms_evidence": rec["ms_evidence"],
                    "host_gene_in_coding_tpm": rec["gene_id"] in gene_set,
                },
                provenance={
                    "source_asset": "supplemental_files.zip",
                    "member": "Table S7-R1.xls",
                    "sheet": rec["sheet"],
                    "row": rec["row"],
                },
            )

    def reference_mappings():
        for rec in pg_rows:
            candidate_targets = tuple(
                ScopedTarget(reference, "protein", m, "uniprot") for m in rec["members"]
            )
            yield ReferenceMapping(
                f"pxd_group:{rec['line']}",
                manifest.dataset_id,
                manifest.version,
                group_target(rec["line"]),
                reference,
                candidate_targets,
                "unresolved",
                "PXD025201 MaxQuant proteinGroups.txt candidate member IDs (UniProt mouse search)",
                {
                    "native_protein_ids": rec["protein_ids"],
                    "q_value": rec["q_value"],
                    "score": rec["score"],
                    "is_reverse": rec["is_reverse"],
                    "is_contaminant": rec["is_contaminant"],
                    "only_identified_by_site": rec["only_identified_by_site"],
                },
                reason=(
                    "MaxQuant protein group; candidate UniProt members are not individual "
                    "isoform or ncORF measurements"
                ),
                provenance={
                    "source_asset": "maxquant_txt.zip",
                    "member": "proteinGroups.txt",
                    "row": rec["line"],
                },
            )

    def measurements():
        tpm_tables = (
            ("e15_rna_tpm.txt.gz", "e15_rna", "rna_abundance", e15_rna_cols, e15_rna_rows, "e15_rna_zero_cells"),
            ("e15_ribo_tpm.txt.gz", "e15_ribo", "ribosome_occupancy", e15_ribo_cols, e15_ribo_rows, "e15_ribo_zero_cells"),
            ("p42_rna_tpm.txt.gz", "p42_rna", "rna_abundance", p42_rna_cols, p42_rna_rows, "p42_rna_zero_cells"),
            ("p42_ribo_tpm.txt.gz", "p42_ribo", "ribosome_occupancy", p42_ribo_cols, p42_ribo_rows, "p42_ribo_zero_cells"),
        )
        for asset_id, prefix, quantity, cols, rows, zero_key in tpm_tables:
            zeros = 0
            for line_num, gene_id, values in rows:
                gt = gene_target(gene_id)
                for (stage, mod, tissue, rep, col_name), val in zip(cols, values):
                    if val == 0.0:
                        zeros += 1
                    yield Measurement(
                        f"{prefix}:{line_num}:{tissue}:rep{rep}",
                        gt,
                        f"gse:{stage}:{tissue}:rep{rep}",
                        f"gse_{mod}:{stage}:{tissue}:rep{rep}",
                        quantity,
                        val,
                        "TPM",
                        manifest.dataset_id,
                        manifest.version,
                        status="measured",
                        origin="observed",
                        scale="linear",
                        provenance={"source_asset": asset_id, "row": line_num, "column": col_name},
                    )
            if zeros != cov[zero_key]:
                raise ValueError(f"Mouse translatome {asset_id} zero count {zeros} != {cov[zero_key]}")

        # PXD025201 MaxQuant Intensity (0 = not_measured, value=None)
        ms_zeros = 0
        for rec in pg_rows:
            gt = group_target(rec["line"])
            line_num = rec["line"]
            for run_name, val in zip(pg_assays, rec["intensities"]):
                meta = sdrf_runs[run_name]
                sid = f"pxd:{meta['stage']}:{meta['tissue']}:rep{meta['biological_replicate']}"
                is_zero = val == 0.0
                if is_zero:
                    ms_zeros += 1
                yield Measurement(
                    f"pxd_int:{line_num}:{run_name}",
                    gt,
                    sid,
                    f"pxd_ms:{run_name}",
                    "protein_abundance",
                    None if is_zero else val,
                    "intensity",
                    manifest.dataset_id,
                    manifest.version,
                    status="not_measured" if is_zero else "measured",
                    origin="observed",
                    scale="linear",
                    provenance={
                        "source_asset": "maxquant_txt.zip",
                        "row": line_num,
                        "column": f"Intensity {run_name}",
                        "is_reverse": rec["is_reverse"],
                        "is_contaminant": rec["is_contaminant"],
                        "only_identified_by_site": rec["only_identified_by_site"],
                    },
                )
        if ms_zeros != cov["proteomics_zero_cells"]:
            raise ValueError(
                f"PXD025201 zero cell count {ms_zeros} != {cov['proteomics_zero_cells']}"
            )

    return QuantitativeDataset.create(
        output,
        manifest,
        samples=samples,
        assays=assays,
        pairings=pairings,
        relations=relations(),
        mappings=mappings(),
        reference_mappings=reference_mappings(),
        measurements=measurements(),
    )
