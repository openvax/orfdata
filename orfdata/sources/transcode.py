"""Curated TransCODE human ncORF mass-spectrometry evidence and run-level peptide observations.

Integrates the Deutsch et al. 2026 *Nature* curated non-HLA and HLA PeptideAtlas
reanalyses (Supplementary Tables 2, 3, 4, 6, 7, 8, 12, 15, 16; CC BY-NC-ND 4.0),
author run-level HLA peptide count exports from ``VanHeeschLab/deutsch_kok_et_al_2024``
(``peptide_sample_msrun_counts.tar.bz2``; MIT License), and deposited targeted PRM
Skyline results from PRIDE ``PXD066599`` (``ZenoTOF8600.xlsx``, ``OrbitrapAstral.xlsx``;
CC0 1.0 Public Domain).

Design invariants:

- **License separation**: Nature supplementary workbooks are CC BY-NC-ND 4.0 and
  are never redistributed by ``orfdata`` (``redistributable: false``, build-only
  from pinned upstream URLs).
- **Assay separation**: Bulk digest proteomics (``digest_ms``, Human non-HLA
  PeptideAtlas 2023-06), HLA immunopeptidomics (``mhc_ms``, Human HLA
  PeptideAtlas 2023-11), synthetic-peptide PSM validation (``targeted_ms``), and
  targeted PRM Skyline transition areas (``targeted_ms``) remain strictly
  separate assays and units.
- **Run vs biological sample distinction**: Individual MS runs of one
  PeptideAtlas sample share a ``sample_id`` so technical runs never inflate
  biological replication. Every pooled HLA peptide count links directly to its
  contributing run-level measurements via ``input_measurements``, and every ORF
  summary links to its contributing peptide measurements.
- **No replication inflation on shared peptides**: Peptide measurements target
  the peptide sequence once per run/build; uniqueness, shared mappings, decoys,
  and source ``exclude`` flags live in ``TargetMapping``.
- **Tier vs review vs function separation**: TransCODE evidence tiers,
  ``peptidein`` / annotation outcomes (Table S12), synthetic-spectrum ratings
  (Table S4), community spectrum reviews, and functional protein proof are kept
  as distinct fields.
"""

import hashlib
import math
import re
import tarfile
from collections import Counter, defaultdict
from typing import Any

from ..dataset import QuantitativeDataset
from ..measurements import Assay, Measurement, Sample, TargetMapping
from ..pairing import TargetRelation
from ..reference import ScopedTarget

TRANSCODE_CITATION = (
    "Deutsch EW, Kok L, Mudge JM, Valls-Comamala V, Jungreis I, et al. "
    "High-quality peptide evidence for annotating non-canonical open reading "
    "frames as human proteins. Nature. 2026. doi:10.1038/s41586-026-10459-x"
)

TRANSCODE_AUTHOR_REPO = (
    "https://github.com/VanHeeschLab/deutsch_kok_et_al_2024 "
    "(commit b65ae0c09a53e9efe083d806d617581e6139bdde; MIT License)"
)

TRANSCODE_PRM_DEPOSIT = "https://www.ebi.ac.uk/pride/archive/projects/PXD066599"


def transcode_manifest():
    """Return the pinned ``transcode-human-ms-evidence`` manifest offline."""
    from ..datasets import DatasetRegistry

    return DatasetRegistry().info("transcode-human-ms-evidence")


def build_transcode(*, cache_root=None, source_paths=None, force=False, download_options=None):
    """Explicitly build ``transcode-human-ms-evidence`` locally from pinned sources."""
    from ..datasets import build_dataset

    manifest = transcode_manifest()
    return build_dataset(
        manifest,
        lambda inputs, output: import_transcode(inputs, output, manifest),
        cache_root=cache_root,
        source_paths=source_paths,
        force=force,
        download_options=download_options,
    )


def transcode_source_coverage():
    """Return the verified TransCODE MS table, run-level, license, and PRM audit offline.

    Returns
    -------
    dict
        Reconciled table counts, FDR thresholds from Tables S15 and S16,
        license/redistribution boundaries, and the PRIDE ``PXD066599``
        targeted-PRM calibration audit.
    """
    return {
        "citation": TRANSCODE_CITATION,
        "author_repository": TRANSCODE_AUTHOR_REPO,
        "prm_deposit": TRANSCODE_PRM_DEPOSIT,
        "dataset_id": "transcode-human-ms-evidence",
        "dataset_version": "2026-12-16.1",
        "build_only": True,
        "licenses": {
            "nature_supplementary_tables": {
                "license": "CC BY-NC-ND 4.0",
                "license_url": "https://creativecommons.org/licenses/by-nc-nd/4.0/",
                "redistributable": False,
                "tables": ["S2", "S3", "S4", "S6", "S7", "S8", "S12", "S15", "S16"],
            },
            "author_github_repository": {
                "license": "MIT",
                "redistributable": True,
                "assets": ["peptide_sample_msrun_counts.tar.bz2"],
            },
            "pride_pxd066599_prm": {
                "license": "CC0 1.0 Public Domain",
                "license_url": "https://creativecommons.org/publicdomain/zero/1.0/",
                "redistributable": True,
                "assets": ["ZenoTOF8600.xlsx", "OrbitrapAstral.xlsx"],
            },
        },
        "reconciliation": {
            "nonhla_peptides_table_s2": 516,
            "nonhla_decoy_rows": 32,
            "nonhla_excluded_rows": {
                "Maps2Core": 323,
                "TooShort": 7,
                "Maps2CompleteProteome": 1,
                "none": 185,
            },
            "nonhla_orfs_table_s3": 183,
            "hla_peptides_table_s6": 3116,
            "hla_orfs_table_s7": 1785,
            "hla_ms_runs_table_s8": 9776,
            "hla_run_level_observations": 51179,
            "hla_run_level_linked_to_table_s8": 51179,
            "hla_pooled_psm_exact_matches": 3116,
            "hla_orf_psm_exact_matches": 1785,
            "synthetic_validation_rows_table_s4": 31,
            "synthetic_validation_footer_rows_skipped": 1,
            "annotation_outcomes_table_s12": 137,
            "peptideins_table_s12": 121,
        },
        "fdr_scope": {
            "nonhla_peptideatlas_2023_06": {
                "psms": 573579510,
                "model_psm_fdr_threshold": 0.0001,
                "decoy_psms": 641,
                "distinct_peptides": 2847132,
                "decoy_peptides": 26,
            },
            "hla_peptideatlas_2023_11": {
                "psms": 28089642,
                "model_psm_fdr_threshold": 0.0005,
                "decoy_psms": 136,
                "distinct_peptides": 1342941,
                "decoy_peptides": 55,
            },
        },
        "prm_audit_pxd066599": {
            "peptides": {
                "AEPLQTAGQAGR": ["c11norep190"],
                "ATPGHTGCLSPGCPDQPAR": ["c11norep6", "c11riboseqorf4"],
            },
            "instruments": ["Sciex ZenoTOF 8600", "Thermo Orbitrap Astral"],
            "cell_lines": ["HEK293", "HeLa S3", "K562"],
            "run_level_observations": 14,
            "heavy_isotope_ratios_supplied": False,
            "absolute_calibration_supplied": False,
            "summary": (
                "Skyline light transition peak areas confirm endogenous PRM detection above "
                "background for two ncORF peptides; no heavy-isotope area ratios or molar "
                "abundances are deposited."
            ),
        },
    }


def read_transcode_sheet(path, sheet=0):
    """Read non-empty rows from an Excel worksheet as header-keyed dictionaries.

    Parameters
    ----------
    path : str or os.PathLike
        Path to an ``.xlsx`` workbook (file suffix need not end in ``.xlsx``).
    sheet : int or str, optional
        Worksheet index or name. Defaults to ``0`` (first sheet).

    Returns
    -------
    tuple of (list of str, list of dict)
        ``(headers, rows)`` excluding blank trailing rows.
    """
    from openpyxl import load_workbook

    with open(path, "rb") as stream:
        workbook = load_workbook(stream, read_only=True, data_only=True)
        try:
            worksheet = workbook[workbook.sheetnames[sheet]] if isinstance(sheet, int) else workbook[sheet]
            raw_rows = [row for row in worksheet.iter_rows(values_only=True) if any(v is not None for v in row)]
        finally:
            workbook.close()
    if not raw_rows:
        raise ValueError(f"TransCODE worksheet {sheet!r} in {path} is empty")
    headers = [str(cell).strip() if cell is not None else "" for cell in raw_rows[0]]
    rows = []
    for raw in raw_rows[1:]:
        record = {}
        for index, key in enumerate(headers):
            if key:
                record[key] = raw[index] if index < len(raw) else None
        rows.append(record)
    return headers, rows


def strip_peptide_modifications(peptide_text):
    """Extract the bare unmodified amino-acid sequence from a modified peptide string.

    Handles bracketed mass/PTM annotations (such as ``[TMT6plex]-SASSATQVHK[TMT6plex]``,
    ``NC[Carbamidomethyl]GDSPYSELGLR``, and ``ATPGHTGC[+57]LSPGC[+57]PDQPAR``) and
    trailing parenthetical notes (such as ``PAAPPAPGPGQL (corrected)``).

    Parameters
    ----------
    peptide_text : str
        Raw peptide string from Table S4 or Skyline PRM workbooks.

    Returns
    -------
    str
        Uppercase unmodified amino-acid sequence.

    Raises
    ------
    ValueError
        If the stripped token is not a valid amino-acid string.
    """
    token = str(peptide_text).strip().split()[0]
    cleaned = re.sub(r"\[[^\]]+\]", "", token).replace("-", "").upper()
    if not re.fullmatch(r"[ACDEFGHIKLMNPQRSTVWY]+", cleaned):
        raise ValueError(f"Invalid TransCODE peptide sequence: {peptide_text!r}")
    return cleaned


def parse_fdr_metrics(path):
    """Parse key-value FDR build metrics from Table S15 or Table S16.

    Parameters
    ----------
    path : str or os.PathLike
        Path to Table S15 (non-HLA) or Table S16 (HLA) Excel workbook.

    Returns
    -------
    dict of str to float or str
        Mapping from metric description to finite numeric or text value.
    """
    headers, rows = read_transcode_sheet(path, 0)
    if headers[:2] != ["Value", "Metric"]:
        raise ValueError(f"Unexpected TransCODE FDR table headers in {path}: {headers[:2]!r}")
    metrics = {}
    for row in rows:
        metric = _text(row.get("Metric"))
        value = row.get("Value")
        if not metric or value is None:
            continue
        if isinstance(value, (int, float)) and not isinstance(value, bool) and math.isfinite(value):
            metrics[metric] = int(value) if float(value).is_integer() else float(value)
        else:
            metrics[metric] = str(value).strip()
    return metrics


def parse_prm_workbook(path, *, instrument):
    """Parse Skyline PRM ``Transition Results`` and ``Peptide RT Results`` from ``PXD066599``.

    Sums fragment-ion transition peak areas and backgrounds per ``(peptide, file_name)``
    while recording retention time, peak-found ratio, and modified sequence without
    inventing heavy-isotope calibration ratios.

    Parameters
    ----------
    path : str or os.PathLike
        Path to ``ZenoTOF8600.xlsx`` or ``OrbitrapAstral.xlsx``.
    instrument : str
        Mass spectrometer name (for example ``"Sciex ZenoTOF 8600"``).

    Returns
    -------
    list of dict
        Run-level Skyline PRM peptide observations sorted by ``(file_name, peptide)``.
    """
    _, rt_rows = read_transcode_sheet(path, "Peptide RT Results")
    _, tr_rows = read_transcode_sheet(path, "Transition Results")
    _, pb_rows = read_transcode_sheet(path, "Peak Boundaries")

    rt_by_key = {}
    for row in rt_rows:
        peptide = strip_peptide_modifications(row["Peptide"])
        file_name = _text(row["File Name"])
        rt_by_key[(peptide, file_name)] = dict(
            retention_time=_optional_float(row.get("Peptide Retention Time")),
            peak_found_ratio=_optional_float(row.get("Peptide Peak Found Ratio")),
        )

    mod_by_peptide = {}
    for row in pb_rows:
        mod_seq = _text(row.get("Peptide Modified Sequence"))
        if mod_seq:
            mod_by_peptide.setdefault(strip_peptide_modifications(mod_seq), mod_seq)

    grouped: dict[tuple[str, str], dict[str, Any]] = defaultdict(
        lambda: dict(
            total_area=0.0,
            total_background=0.0,
            transitions=0,
            nonzero_transitions=0,
            precursor_charges=set(),
        )
    )
    for row in tr_rows:
        peptide = strip_peptide_modifications(row["Peptide"])
        file_name = _text(row["File Name"])
        area = _optional_float(row.get("Area"))
        background = _optional_float(row.get("Background"))
        if area is None:
            continue
        bucket = grouped[(peptide, file_name)]
        bucket["total_area"] += area
        if background is not None:
            bucket["total_background"] += background
        bucket["transitions"] += 1
        if area > 0:
            bucket["nonzero_transitions"] += 1
        charge = _optional_int(row.get("Precursor Charge"))
        if charge is not None:
            bucket["precursor_charges"].add(charge)

    observations = []
    for (peptide, file_name), stats in sorted(grouped.items(), key=lambda item: (item[0][1], item[0][0])):
        rt_info = rt_by_key.get((peptide, file_name), {})
        observations.append(
            dict(
                peptide=peptide,
                modified_sequence=mod_by_peptide.get(peptide, peptide),
                file_name=file_name,
                instrument=instrument,
                cell_line=infer_prm_cell_line(file_name),
                total_area=stats["total_area"],
                total_background=stats["total_background"],
                transitions=stats["transitions"],
                nonzero_transitions=stats["nonzero_transitions"],
                precursor_charges=sorted(stats["precursor_charges"]),
                retention_time=rt_info.get("retention_time"),
                peak_found_ratio=rt_info.get("peak_found_ratio"),
            )
        )
    return observations


def infer_prm_cell_line(file_name):
    """Extract the cell-line label declared in a ``PXD066599`` Skyline file name."""
    lower = file_name.lower()
    if "helas3" in lower or "hela" in lower:
        return "HeLa S3"
    if "hek293" in lower:
        return "HEK293"
    if "k562" in lower:
        return "K562"
    return "unspecified"


def parse_other_mappings(raw_value):
    """Split comma- or semicolon-delimited ``Other mappings`` protein/ORF tokens."""
    text = _text(raw_value)
    if not text:
        return ()
    tokens = [part.strip() for part in re.split(r"[,;]", text) if part.strip()]
    return tuple(dict.fromkeys(tokens))


def build_peptide_target_mapping(
    *,
    mapping_id,
    sequence,
    orf_id,
    reference,
    n_other_mappings,
    other_mappings,
    n_orf_per_peptide=1,
    exclude=None,
    evidence=None,
    provenance=None,
):
    """Construct a strict :class:`~orfdata.TargetMapping` without inflating shared mappings.

    Parameters
    ----------
    mapping_id : str
        Unique mapping identifier within the dataset.
    sequence : str
        Unmodified peptide amino-acid sequence.
    orf_id : str
        Primary source ORF identifier (or ``DECOY_*`` token).
    reference : orfdata.ReferenceContext
        Reference context scoping every target.
    n_other_mappings : int
        Number of additional mappings reported by PeptideAtlas/TransCODE.
    other_mappings : sequence of str
        Parsed accessions from ``Other mappings`` / ``Other.mappings``.
    n_orf_per_peptide : int, optional
        Number of Phase 1 ncORFs carrying ``sequence``. Defaults to ``1``.
    exclude : str or None, optional
        Source exclusion flag (for example ``"Maps2Core"``, ``"TooShort"``).
    evidence : mapping, optional
        Source-level confidence, tier, USI, and synthetic-validation metadata.
    provenance : mapping, optional
        Asset and row provenance metadata.

    Returns
    -------
    orfdata.TargetMapping
        Validated mapping with explicit ``unique``, ``ambiguous``, ``unresolved``,
        or ``unmapped`` status.
    """
    evidence = dict(evidence or {})
    provenance = dict(provenance or {})
    if str(orf_id).startswith("DECOY_"):
        return TargetMapping(
            mapping_id=mapping_id,
            source_namespace="amino-acid-sequence",
            source_identifier=sequence,
            reference=reference,
            targets=(),
            status="unmapped",
            method=None,
            reason=f"Decoy entry ({orf_id}) retained for FDR transparency",
            evidence=evidence,
            provenance=provenance,
        )

    candidates = [ScopedTarget(reference, "orf", orf_id, "gencode_phase1")]
    seen_keys = {candidates[0].key}
    for token in other_mappings:
        if token.startswith("DECOY_"):
            continue
        if token.startswith("CONTRIB_GENCODE_"):
            other_orf = token.removeprefix("CONTRIB_GENCODE_")
            candidate = ScopedTarget(reference, "orf", other_orf, "gencode_phase1")
        else:
            candidate = ScopedTarget(reference, "protein", token, "PeptideAtlas:other_mapping")
        if candidate.key not in seen_keys:
            seen_keys.add(candidate.key)
            candidates.append(candidate)

    targets = tuple(candidates)
    if exclude:
        return TargetMapping(
            mapping_id=mapping_id,
            source_namespace="amino-acid-sequence",
            source_identifier=sequence,
            reference=reference,
            targets=targets,
            status="unresolved",
            method="TransCODE PeptideAtlas mapping with source exclusion flag",
            reason=f"Source exclude flag: {exclude}",
            evidence=evidence,
            provenance=provenance,
        )
    if n_other_mappings > 0 or n_orf_per_peptide > 1:
        if len(targets) >= 2:
            return TargetMapping(
                mapping_id=mapping_id,
                source_namespace="amino-acid-sequence",
                source_identifier=sequence,
                reference=reference,
                targets=targets,
                status="ambiguous",
                method="TransCODE PeptideAtlas mapping; shared across multiple ncORFs or proteins",
                reason=None,
                evidence=evidence,
                provenance=provenance,
            )
        return TargetMapping(
            mapping_id=mapping_id,
            source_namespace="amino-acid-sequence",
            source_identifier=sequence,
            reference=reference,
            targets=targets,
            status="unresolved",
            method="TransCODE PeptideAtlas mapping; multiple mappings reported",
            reason="Source reports multiple mappings without distinct non-decoy candidate IDs",
            evidence=evidence,
            provenance=provenance,
        )
    return TargetMapping(
        mapping_id=mapping_id,
        source_namespace="amino-acid-sequence",
        source_identifier=sequence,
        reference=reference,
        targets=targets,
        status="unique",
        method="TransCODE PeptideAtlas mapping unique within source build search space",
        reason=None,
        evidence=evidence,
        provenance=provenance,
    )


def import_transcode(inputs, output, manifest):
    """Build the ``transcode-human-ms-evidence`` SQLite dataset from pinned upstream files.

    Parameters
    ----------
    inputs : mapping of str to str or os.PathLike
        Verified local paths for ``table_s2``, ``table_s3``, ``table_s4``,
        ``table_s6``, ``table_s7``, ``table_s8``, ``table_s12``, ``table_s15``,
        ``table_s16``, ``run_counts``, ``prm_zenotof``, and ``prm_astral``.
    output : str or os.PathLike
        Destination path for the ``QuantitativeDataset`` SQLite file.
    manifest : orfdata.DatasetManifest
        Registered release manifest declaring source pins and expected coverage.

    Raises
    ------
    ValueError
        On checksum mismatch, malformed rows, unresolved run-to-Table-S8 joins,
        or pooled PSM reconciliation discrepancies.
    """
    if manifest.processing.get("importer") != "transcode-ms-v1":
        raise ValueError("TransCODE importer requires importer='transcode-ms-v1'")
    if len(manifest.references) != 1:
        raise ValueError("TransCODE importer requires exactly one human ReferenceContext")
    reference = manifest.references[0]
    if reference.taxon_id != 9606 or reference.genome_build != "GRCh38":
        raise ValueError("TransCODE importer requires a human GRCh38 ReferenceContext")

    required_assets = {
        "table_s2",
        "table_s3",
        "table_s4",
        "table_s6",
        "table_s7",
        "table_s8",
        "table_s12",
        "table_s15",
        "table_s16",
        "run_counts",
        "prm_zenotof",
        "prm_astral",
    }
    assets = {asset.asset_id: asset for asset in manifest.sources}
    if set(assets) != required_assets or set(inputs) != required_assets:
        raise ValueError("TransCODE importer requires all 12 declared source assets")
    for asset_id, path in inputs.items():
        with open(path, "rb") as stream:
            if hashlib.file_digest(stream, "sha256").hexdigest() != assets[asset_id].sha256:
                raise ValueError(f"TransCODE source checksum mismatch: {asset_id}")

    _, s2_rows = read_transcode_sheet(inputs["table_s2"], 0)
    _, s3_rows = read_transcode_sheet(inputs["table_s3"], 0)
    _, s4_raw = read_transcode_sheet(inputs["table_s4"], 0)
    _, s6_rows = read_transcode_sheet(inputs["table_s6"], 0)
    _, s7_rows = read_transcode_sheet(inputs["table_s7"], 0)
    _, s8_rows = read_transcode_sheet(inputs["table_s8"], 0)
    _, s12_rows = read_transcode_sheet(inputs["table_s12"], 0)
    fdr_nonhla = parse_fdr_metrics(inputs["table_s15"])
    fdr_hla = parse_fdr_metrics(inputs["table_s16"])

    # Table S4 includes an optional Excel average footer row where Peptide is blank.
    s4_rows = [row for row in s4_raw if _text(row.get("Peptide"))]
    s4_footer_skipped = len(s4_raw) - len(s4_rows)
    synthetic_by_peptide = defaultdict(list)
    for idx, row in enumerate(s4_rows, 2):
        bare = strip_peptide_modifications(row["Peptide"])
        synthetic_by_peptide[bare].append(
            dict(
                row=idx,
                raw_peptide=_text(row["Peptide"]),
                hla_assay=_text(row.get("HLA?")),
                charge=_optional_int(row.get("Charge")),
                visual_match_stars=_optional_float(row.get("Visual match score (5 stars)")),
                synth_dot_product=_optional_float(row.get("Synth dot product")),
                ms2pip_dot_product=_optional_float(row.get("MS2PIP dot product")),
                pepcentric=_text(row.get("PepCentric")),
                fragmentation=_text(row.get("%CE and Fragmentation from Publication Source")),
                original_usi=_text(row.get("Original USI")),
                synthetic_usi=_text(row.get("Synthetic spectrum interim USI")),
                ms2pip_usi=_text(row.get("MS2PIP USI")),
            )
        )

    s12_by_orf = {}
    for idx, row in enumerate(s12_rows, 2):
        orf_id = _text(row["Ribo-Seq_ORF"])
        if not orf_id or orf_id in s12_by_orf:
            raise ValueError(f"Missing or duplicate Table S12 ORF ID at row {idx}: {orf_id!r}")
        decision = _text(row.get("annotation decision")) or ""
        s12_by_orf[orf_id] = dict(
            row=idx,
            orf_id=orf_id,
            orf_biotype=_text(row.get("orf_biotype")),
            gene_name=_text(row.get("gene_name")),
            new_locus_gene_id=_text(row.get("New locus gene ID")),
            final_tier=_text(row.get("Final.tier.for.level.of.evidence")),
            nonhla_peptides=_text(row.get("non-HLA peptides")),
            hla_peptides=_text(row.get("HLA peptides")),
            annotation_decision=decision,
            is_peptidein=decision.lower() == "peptidein",
        )

    s8_by_ds_run: dict[tuple[str, str], dict[str, Any]] = {}
    for idx, row in enumerate(s8_rows, 2):
        dataset = _text(row["dataset"])
        ms_run = _text(row["ms_run_name"])
        if not dataset or not ms_run:
            raise ValueError(f"Table S8 row {idx} lacks dataset or ms_run_name")
        key = (dataset, ms_run)
        if key in s8_by_ds_run:
            raise ValueError(f"Duplicate Table S8 (dataset, ms_run_name): {key!r}")
        s8_by_ds_run[key] = dict(
            row=idx,
            dataset=dataset,
            pa_sample_id=str(_require_int(row["PA_sample_id"], f"Table S8 row {idx} PA_sample_id")),
            sample_category=_text(row.get("sample_category")),
            experiment_tag=_text(row.get("PA_experiment_tag")),
            experiment_title=_text(row.get("PA_experiment_title")),
            ms_run_name=ms_run,
            run_psm_count=_optional_int(row.get("psm_count")),
            hla_class=_text(row.get("HLA_class")),
            disease_state=_text(row.get("disease_state")),
            sample_type=_text(row.get("sample_type")),
            hla_typing=_text(row.get("hla_typing")),
            used_for_binding_predictions=_text(row.get("Used for binding predictions")),
        )

    s6_by_seq = {}
    for idx, row in enumerate(s6_rows, 2):
        seq = strip_peptide_modifications(row["sequence"])
        if seq in s6_by_seq:
            raise ValueError(f"Duplicate Table S6 peptide sequence: {seq}")
        s6_by_seq[seq] = (idx, row)

    # Stream MIT run-level peptide counts (supports plain TSV or tar.bz2 archive).
    run_observations = []
    run_counts_by_pep = defaultdict(int)
    run_obs_ids_by_pep = defaultdict(list)
    observed_hla_samples: dict[str, dict[str, Any]] = {}
    observed_hla_runs: dict[str, tuple[str, dict[str, Any], str]] = {}
    for pep, count_sample_id, psm_count, dataset, tag, ms_run in iter_run_count_rows(inputs["run_counts"]):
        if pep not in s6_by_seq:
            continue
        s8_info = s8_by_ds_run.get((dataset, ms_run))
        if s8_info is None:
            raise ValueError(f"Run-level observation {(dataset, ms_run)!r} is absent from Table S8")
        sample_id = f"pa_sample:{dataset}:{count_sample_id}"
        assay_id = f"hla_run:{dataset}:{count_sample_id}:{ms_run}"
        observed_hla_samples.setdefault(
            sample_id,
            dict(
                dataset=dataset,
                counts_sample_id=count_sample_id,
                experiment_tag=tag,
                s8_sample_id=s8_info["pa_sample_id"],
                sample_category=s8_info["sample_category"],
                disease_state=s8_info["disease_state"],
                sample_type=s8_info["sample_type"],
                experiment_title=s8_info["experiment_title"],
                hla_typings=set(),
                hla_classes=set(),
            ),
        )
        if s8_info["hla_typing"]:
            observed_hla_samples[sample_id]["hla_typings"].add(s8_info["hla_typing"])
        if s8_info["hla_class"]:
            observed_hla_samples[sample_id]["hla_classes"].add(s8_info["hla_class"])
        observed_hla_runs.setdefault(assay_id, (sample_id, s8_info, tag))
        meas_id = f"hla_run:{dataset}:{count_sample_id}:{ms_run}:{pep}"
        run_observations.append((meas_id, pep, sample_id, assay_id, psm_count, dataset, count_sample_id, ms_run, tag, s8_info))
        run_counts_by_pep[pep] += psm_count
        run_obs_ids_by_pep[pep].append(meas_id)

    # Reconcile every Table S6 peptide's pooled PSM total against the exact sum of run-level counts.
    for seq, (idx, row) in s6_by_seq.items():
        expected_psms = _require_int(row["peptide_PSMs"], f"Table S6 row {idx} peptide_PSMs")
        actual_psms = run_counts_by_pep.get(seq, 0)
        if actual_psms != expected_psms:
            raise ValueError(
                f"HLA pooled PSM reconciliation mismatch for {seq}: "
                f"Table S6 has {expected_psms}, run counts sum to {actual_psms}"
            )

    # Parse PRIDE PXD066599 PRM Skyline results (CC0).
    prm_obs = parse_prm_workbook(inputs["prm_zenotof"], instrument="Sciex ZenoTOF 8600") + parse_prm_workbook(
        inputs["prm_astral"], instrument="Thermo Orbitrap Astral"
    )

    # Build Samples & Assays.
    samples = []
    assays = []

    for sample_id in sorted(observed_hla_samples):
        info = observed_hla_samples[sample_id]
        samples.append(
            Sample(
                sample_id=sample_id,
                reference=reference,
                biological_unit_id=f"{info['dataset']}:{info['counts_sample_id']}",
                condition=info["disease_state"],
                attributes=dict(
                    dataset=info["dataset"],
                    counts_sample_id=info["counts_sample_id"],
                    table_s8_pa_sample_id=info["s8_sample_id"],
                    sample_category=info["sample_category"],
                    sample_type=info["sample_type"],
                    experiment_tag=info["experiment_tag"],
                    experiment_title=info["experiment_title"],
                    hla_classes=sorted(info["hla_classes"]),
                    hla_typings=sorted(info["hla_typings"]),
                ),
                provenance=dict(source_asset="run_counts", metadata_asset="table_s8"),
            )
        )

    for assay_id in sorted(observed_hla_runs):
        sample_id, s8_info, tag = observed_hla_runs[assay_id]
        assays.append(
            Assay(
                assay_id=assay_id,
                sample_id=sample_id,
                kind="mhc_ms",
                reference=reference,
                run_id=s8_info["ms_run_name"],
                normalization=dict(method="none; per-run PeptideAtlas PSM counts"),
                calibration=dict(absolute_molecule_counts=False, quantitative_abundance=False),
                attributes=dict(
                    dataset=s8_info["dataset"],
                    hla_class=s8_info["hla_class"],
                    hla_typing=s8_info["hla_typing"],
                    experiment_tag=tag,
                    run_total_psms=s8_info["run_psm_count"],
                    used_for_binding_predictions=s8_info["used_for_binding_predictions"],
                    psm_fdr_threshold=fdr_hla.get("Model-based PSM FDR threshold"),
                ),
                provenance=dict(source_asset="table_s8", row=s8_info["row"]),
            )
        )

    # Pooled HLA build summary sample & assay (pool_members links to individual HLA samples).
    hla_build_sample_id = "transcode_hla_build_2023_11"
    samples.append(
        Sample(
            sample_id=hla_build_sample_id,
            reference=reference,
            condition="Combined Human HLA PeptideAtlas 2023-11 build (not a physical pool)",
            pool_members=tuple(sorted(observed_hla_samples)),
            attributes=dict(pooling="combined_build_summary", physical_pool=False),
            provenance=dict(source_asset="table_s6", fdr_asset="table_s16"),
        )
    )
    assays.append(
        Assay(
            assay_id=hla_build_sample_id,
            sample_id=hla_build_sample_id,
            kind="mhc_ms",
            reference=reference,
            normalization=dict(method="none; pooled PeptideAtlas 2023-11 HLA PSM counts"),
            calibration=dict(absolute_molecule_counts=False, quantitative_abundance=False),
            attributes=dict(
                peptideatlas_build="Human HLA 2023-11",
                fdr_metrics=fdr_hla,
                additional_biological_replicate=False,
            ),
            provenance=dict(source_asset="table_s6", fdr_asset="table_s16"),
        )
    )

    # Pooled non-HLA build summary sample & assay.
    nonhla_build_sample_id = "transcode_nonhla_build_2023_06"
    samples.append(
        Sample(
            sample_id=nonhla_build_sample_id,
            reference=reference,
            condition="Combined Human non-HLA PeptideAtlas 2023-06 build (not a physical pool)",
            attributes=dict(pooling="combined_build_summary", physical_pool=False),
            provenance=dict(source_asset="table_s2", fdr_asset="table_s15"),
        )
    )
    assays.append(
        Assay(
            assay_id=nonhla_build_sample_id,
            sample_id=nonhla_build_sample_id,
            kind="digest_ms",
            reference=reference,
            normalization=dict(method="none; pooled PeptideAtlas 2023-06 non-HLA digest PSM counts"),
            calibration=dict(absolute_molecule_counts=False, quantitative_abundance=False),
            attributes=dict(
                peptideatlas_build="Human non-HLA 2023-06",
                fdr_metrics=fdr_nonhla,
                additional_biological_replicate=False,
            ),
            provenance=dict(source_asset="table_s2", fdr_asset="table_s15"),
        )
    )

    # Synthetic-peptide PSM validation assay (Table S4).
    synth_sample_id = "transcode_synthetic_validation"
    samples.append(
        Sample(
            sample_id=synth_sample_id,
            reference=reference,
            condition="Synthetic peptide reference library matched against endogenous TransCODE spectra",
            attributes=dict(validation_assay=True, distinct_from_community_spectrum_review=True),
            provenance=dict(source_asset="table_s4"),
        )
    )
    assays.append(
        Assay(
            assay_id=synth_sample_id,
            sample_id=synth_sample_id,
            kind="targeted_ms",
            reference=reference,
            normalization=dict(method="none; synthetic vs endogenous spectrum validation"),
            calibration=dict(absolute_molecule_counts=False, quantitative_abundance=False),
            attributes=dict(
                validation_method="synthetic peptide spectrum mirror and dot-product comparison",
                distinct_from_community_spectrum_review=True,
            ),
            provenance=dict(source_asset="table_s4"),
        )
    )

    # Targeted PRM cell-line samples & per-run assays (PRIDE PXD066599, CC0).
    prm_samples_seen = set()
    prm_assays_seen = set()
    for obs in prm_obs:
        cell_slug = re.sub(r"[^A-Za-z0-9]+", "_", obs["cell_line"]).strip("_").lower()
        sample_id = f"pxd066599_cell:{cell_slug}"
        if sample_id not in prm_samples_seen:
            prm_samples_seen.add(sample_id)
            samples.append(
                Sample(
                    sample_id=sample_id,
                    reference=reference,
                    biological_unit_id=obs["cell_line"],
                    cell_type=obs["cell_line"],
                    condition="cultured human cell line tryptic digest (PXD066599 PRM)",
                    attributes=dict(deposit="PXD066599", cell_line=obs["cell_line"]),
                    provenance=dict(source_asset="prm_zenotof" if "ZenoTOF" in obs["instrument"] else "prm_astral"),
                )
            )
        inst_slug = "zenotof" if "ZenoTOF" in obs["instrument"] else "astral"
        assay_id = f"pxd066599_prm:{inst_slug}:{obs['file_name']}"
        if assay_id not in prm_assays_seen:
            prm_assays_seen.add(assay_id)
            assays.append(
                Assay(
                    assay_id=assay_id,
                    sample_id=sample_id,
                    kind="targeted_ms",
                    reference=reference,
                    run_id=obs["file_name"],
                    normalization=dict(method="none; summed Skyline fragment-ion peak area"),
                    calibration=dict(
                        absolute_molecule_counts=False,
                        isotope_standard_ratios_supplied=False,
                        note=(
                            "Endogenous light transition peak areas confirm targeted PRM detection "
                            "above background; no heavy/light area ratios or molar abundances deposited"
                        ),
                    ),
                    attributes=dict(deposit="PXD066599", instrument=obs["instrument"], cell_line=obs["cell_line"]),
                    provenance=dict(source_asset="prm_zenotof" if inst_slug == "zenotof" else "prm_astral"),
                )
            )

    def build_mappings():
        for idx, row in enumerate(s2_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            seq = strip_peptide_modifications(row["sequence"])
            exclude = _text(row.get("exclude"))
            other = parse_other_mappings(row.get("Other mappings"))
            n_other = _optional_int(row.get("n_other_mappings")) or 0
            yield build_peptide_target_mapping(
                mapping_id=f"nonhla:{idx}:{seq}",
                sequence=seq,
                orf_id=orf_id,
                reference=reference,
                n_other_mappings=n_other,
                other_mappings=other,
                n_orf_per_peptide=1,
                exclude=exclude,
                evidence=dict(
                    assay_category="digest_ms",
                    peptideatlas_id=_text(row.get("PeptideAtlas identifier")),
                    protein_category=_text(row.get("protein_category")),
                    final_tier=_text(row.get("Final_tier")),
                    manual_evaluation_rank=_optional_int(row.get("manual evaluation rank")),
                    notes=_text(row.get("notes")),
                    usi=_text(row.get("USI")),
                    n_other_mappings=n_other,
                    other_mappings=list(other),
                    synthetic_validation=synthetic_by_peptide.get(seq, []),
                ),
                provenance=dict(source_asset="table_s2", row=idx),
            )
        for idx, row in enumerate(s6_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            seq = strip_peptide_modifications(row["sequence"])
            other = parse_other_mappings(row.get("Other.mappings"))
            n_other = _optional_int(row.get("n_other_mappings")) or 0
            n_orfs = _optional_int(row.get("n_orf_per_peptide")) or 1
            yield build_peptide_target_mapping(
                mapping_id=f"hla:{idx}:{seq}",
                sequence=seq,
                orf_id=orf_id,
                reference=reference,
                n_other_mappings=n_other,
                other_mappings=other,
                n_orf_per_peptide=n_orfs,
                exclude=None,
                evidence=dict(
                    assay_category="mhc_ms",
                    peptideatlas_id=_text(row.get("PeptideAtlas.identifier")),
                    protein_category=_text(row.get("protein_category")),
                    msrun_hla_classes=_text(row.get("msrun_hla_classes")),
                    notes=_text(row.get("notes")),
                    usi=_text(row.get("USI")),
                    n_orf_per_peptide=n_orfs,
                    n_peptide_per_orf=_optional_int(row.get("n_peptide_per_orf")),
                    n_other_mappings=n_other,
                    other_mappings=list(other),
                    synthetic_validation=synthetic_by_peptide.get(seq, []),
                ),
                provenance=dict(source_asset="table_s6", row=idx),
            )

    def build_relations():
        for orf_id, info in sorted(s12_by_orf.items()):
            orf_target = ScopedTarget(reference, "orf", orf_id, "gencode_phase1")
            yield TargetRelation(
                relation_id=f"s12:{orf_id}",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                left=orf_target,
                right=orf_target,
                relation="same_target",
                cardinality="one_to_one",
                evidence=dict(
                    source_asset="table_s12",
                    row=info["row"],
                    orf_biotype=info["orf_biotype"],
                    gene_name=info["gene_name"],
                    new_locus_gene_id=info["new_locus_gene_id"],
                    final_tier=info["final_tier"],
                    nonhla_peptides=info["nonhla_peptides"],
                    hla_peptides=info["hla_peptides"],
                    annotation_decision=info["annotation_decision"],
                    is_peptidein=info["is_peptidein"],
                    functional_protein_proof=False,
                    distinct_from_community_spectrum_review=True,
                ),
            )

    def build_measurements():
        # 1. Run-level HLA peptide observations (must precede derived pooled HLA peptide counts).
        for meas_id, pep, sample_id, assay_id, psm_count, dataset, count_sid, ms_run, tag, s8_info in run_observations:
            yield Measurement(
                measurement_id=meas_id,
                target=ScopedTarget(reference, "peptide", pep, "amino-acid-sequence"),
                sample_id=sample_id,
                assay_id=assay_id,
                quantity="spectrum_count",
                value=float(psm_count),
                unit="PSM",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="observed",
                provenance=dict(
                    source_asset="run_counts",
                    metadata_asset="table_s8",
                    dataset=dataset,
                    counts_sample_id=count_sid,
                    table_s8_pa_sample_id=s8_info["pa_sample_id"],
                    ms_run_name=ms_run,
                    experiment_tag=tag,
                    hla_class=s8_info["hla_class"],
                    hla_typing=s8_info["hla_typing"],
                    disease_state=s8_info["disease_state"],
                ),
            )

        # 2. Pooled HLA peptide counts (Table S6), derived directly from contributing run-level measurements.
        s6_meas_by_orf = defaultdict(list)
        s6_psm_by_orf = defaultdict(int)
        for idx, row in enumerate(s6_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            seq = strip_peptide_modifications(row["sequence"])
            psms = _require_int(row["peptide_PSMs"], f"Table S6 row {idx} peptide_PSMs")
            meas_id = f"hla_pep:{idx}:{seq}"
            s6_meas_by_orf[orf_id].append(meas_id)
            s6_psm_by_orf[orf_id] += psms
            yield Measurement(
                measurement_id=meas_id,
                target=ScopedTarget(reference, "peptide", seq, "amino-acid-sequence"),
                sample_id=hla_build_sample_id,
                assay_id=hla_build_sample_id,
                quantity="spectrum_count",
                value=float(psms),
                unit="PSM",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="derived",
                input_measurements=tuple(run_obs_ids_by_pep[seq]),
                derivation=dict(
                    method="sum_of_contributing_ms_run_spectrum_counts",
                    contributing_runs=len(run_obs_ids_by_pep[seq]),
                    note="Pooled PeptideAtlas 2023-11 HLA PSM sum; repeated runs are not biological replicates",
                ),
                provenance=dict(
                    source_asset="table_s6",
                    row=idx,
                    primary_orf_id=orf_id,
                    protein_category=_text(row.get("protein_category")),
                    msrun_hla_classes=_text(row.get("msrun_hla_classes")),
                    n_orf_per_peptide=_optional_int(row.get("n_orf_per_peptide")) or 1,
                    n_other_mappings=_optional_int(row.get("n_other_mappings")) or 0,
                    usi=_text(row.get("USI")),
                ),
            )

        # 3. HLA ORF-level summary counts and tiers (Table S7), derived from contributing Table S6 peptides.
        for idx, row in enumerate(s7_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            n_psms = _require_int(row["n_psms"], f"Table S7 row {idx} n_psms")
            if s6_psm_by_orf.get(orf_id, 0) != n_psms:
                raise ValueError(
                    f"Table S7 PSM reconciliation mismatch for {orf_id}: "
                    f"Table S7 has {n_psms}, Table S6 sums to {s6_psm_by_orf.get(orf_id, 0)}"
                )
            outcome = s12_by_orf.get(orf_id)
            yield Measurement(
                measurement_id=f"hla_orf:{orf_id}",
                target=ScopedTarget(reference, "orf", orf_id, "gencode_phase1"),
                sample_id=hla_build_sample_id,
                assay_id=hla_build_sample_id,
                quantity="spectrum_count",
                value=float(n_psms),
                unit="PSM",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="derived",
                input_measurements=tuple(s6_meas_by_orf[orf_id]),
                derivation=dict(
                    method="sum_of_table_s6_orf_peptide_psms",
                    contributing_peptides=len(s6_meas_by_orf[orf_id]),
                    note="ORF-level HLA PSM aggregate; tier and peptidein status are not functional proof",
                ),
                provenance=dict(
                    source_asset="table_s7",
                    row=idx,
                    initial_tier=_text(row.get("Initial.tier.for.level.of.evidence.prior.to.manual.inspection")),
                    final_tier=_text(row.get("Final.tier.for.level.of.evidence")),
                    category=_text(row.get("Category")),
                    hla_class=_text(row.get("HLA_class")),
                    n_peptides_in_entry=_optional_int(row.get("n_peptides_in_entry")),
                    n_covered_residues=_optional_int(row.get("n_covered_residues")),
                    percent_coverage=_optional_float(row.get("Percent.coverage")),
                    n_other_mappings=_optional_int(row.get("n_other_mappings")) or 0,
                    gwips_inspection=_text(row.get("Manual.inspection.of.GWIPS-Viz.RiboSeq.Data")),
                    ribo_pif=_optional_float(row.get("PIF")),
                    ribo_uniformity=_optional_float(row.get("Uniformity")),
                    annotation_decision=outcome["annotation_decision"] if outcome else None,
                    is_peptidein=outcome["is_peptidein"] if outcome else False,
                    functional_protein_proof=False,
                    distinct_from_community_spectrum_review=True,
                ),
            )

        # 4. Non-HLA peptide counts (Table S2), retaining excluded and decoy rows with explicit flags.
        s2_meas_by_orf = defaultdict(list)
        s2_psm_by_orf = defaultdict(int)
        s2_non_excluded_by_orf = Counter()
        s2_excluded_by_orf = Counter()
        for idx, row in enumerate(s2_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            seq = strip_peptide_modifications(row["sequence"])
            psms = _require_int(row["peptide_PSMs"], f"Table S2 row {idx} peptide_PSMs")
            exclude = _text(row.get("exclude"))
            meas_id = f"nonhla_pep:{idx}:{seq}"
            if not str(orf_id).startswith("DECOY_"):
                s2_meas_by_orf[orf_id].append(meas_id)
                s2_psm_by_orf[orf_id] += psms
                if exclude:
                    s2_excluded_by_orf[orf_id] += 1
                else:
                    s2_non_excluded_by_orf[orf_id] += 1
            yield Measurement(
                measurement_id=meas_id,
                target=ScopedTarget(reference, "peptide", seq, "amino-acid-sequence"),
                sample_id=nonhla_build_sample_id,
                assay_id=nonhla_build_sample_id,
                quantity="spectrum_count",
                value=float(psms),
                unit="PSM",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="observed",
                provenance=dict(
                    source_asset="table_s2",
                    row=idx,
                    primary_orf_id=orf_id,
                    is_decoy=str(orf_id).startswith("DECOY_"),
                    exclude=exclude,
                    protein_category=_text(row.get("protein_category")),
                    final_tier=_text(row.get("Final_tier")),
                    manual_evaluation_rank=_optional_int(row.get("manual evaluation rank")),
                    notes=_text(row.get("notes")),
                    usi=_text(row.get("USI")),
                    n_other_mappings=_optional_int(row.get("n_other_mappings")) or 0,
                ),
            )

        # 5. Non-HLA ORF-level summaries and tiers (Table S3), linked to contributing Table S2 peptides.
        for idx, row in enumerate(s3_rows, 2):
            orf_id = _text(row["Ribo-Seq_ORF"])
            if not s2_meas_by_orf.get(orf_id):
                raise ValueError(f"Table S3 ORF {orf_id} has no contributing rows in Table S2")
            outcome = s12_by_orf.get(orf_id)
            yield Measurement(
                measurement_id=f"nonhla_orf:{orf_id}",
                target=ScopedTarget(reference, "orf", orf_id, "gencode_phase1"),
                sample_id=nonhla_build_sample_id,
                assay_id=nonhla_build_sample_id,
                quantity="spectrum_count",
                value=float(s2_psm_by_orf[orf_id]),
                unit="PSM",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="derived",
                input_measurements=tuple(s2_meas_by_orf[orf_id]),
                derivation=dict(
                    method="sum_of_table_s2_orf_peptide_psms",
                    contributing_peptides=len(s2_meas_by_orf[orf_id]),
                    non_excluded_peptides=s2_non_excluded_by_orf[orf_id],
                    excluded_peptides=s2_excluded_by_orf[orf_id],
                    note="ORF-level non-HLA digest PSM aggregate; includes excluded peptides as tracked in provenance",
                ),
                provenance=dict(
                    source_asset="table_s3",
                    row=idx,
                    initial_tier=_text(row.get("Initial.tier.for.level.of.evidence.prior.to.manual.inspection")),
                    final_tier=_text(row.get("Final.tier.for.level.of.evidence")),
                    hpp_category=_text(row.get("HPP.Category")),
                    n_peptides_in_entry=_optional_int(row.get("n_peptides_in_entry")),
                    n_covered_residues=_optional_int(row.get("n_covered_residues.by.peptides.>=.8aa")),
                    n_hla_peptides=_optional_int(row.get("n_hla_peptides")) or 0,
                    n_other_mappings=_optional_int(row.get("n_other_mappings")) or 0,
                    gwips_inspection=_text(row.get("Manual.inspection.of.GWIPS-Viz.RiboSeq.Data")),
                    ribo_pif=_optional_float(row.get("PIF")),
                    ribo_uniformity=_optional_float(row.get("Uniformity")),
                    commentary_peptide=_text(row.get("Commentary.on.peptide.evidence")),
                    commentary_annotation=_text(row.get("Commentary.on.annotation")),
                    annotation_decision=outcome["annotation_decision"] if outcome else None,
                    is_peptidein=outcome["is_peptidein"] if outcome else False,
                    functional_protein_proof=False,
                    distinct_from_community_spectrum_review=True,
                ),
            )

        # 6. Synthetic-peptide spectrum validation (Table S4), distinct from discovery counts and community reviews.
        for idx, row in enumerate(s4_rows, 2):
            bare = strip_peptide_modifications(row["Peptide"])
            yield Measurement(
                measurement_id=f"synth:{idx}:{bare}",
                target=ScopedTarget(reference, "peptide", bare, "amino-acid-sequence"),
                sample_id=synth_sample_id,
                assay_id=synth_sample_id,
                quantity="spectrum_count",
                value=1.0,
                unit="validated_synthetic_spectrum",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="observed",
                provenance=dict(
                    source_asset="table_s4",
                    row=idx,
                    raw_peptide=_text(row["Peptide"]),
                    hla_assay=_text(row.get("HLA?")),
                    charge=_optional_int(row.get("Charge")),
                    visual_match_stars=_optional_float(row.get("Visual match score (5 stars)")),
                    synth_dot_product=_optional_float(row.get("Synth dot product")),
                    ms2pip_dot_product=_optional_float(row.get("MS2PIP dot product")),
                    pepcentric=_text(row.get("PepCentric")),
                    fragmentation=_text(row.get("%CE and Fragmentation from Publication Source")),
                    original_usi=_text(row.get("Original USI")),
                    synthetic_usi=_text(row.get("Synthetic spectrum interim USI")),
                    ms2pip_usi=_text(row.get("MS2PIP USI")),
                    distinct_from_community_spectrum_review=True,
                ),
            )

        # 7. Targeted PRM Skyline transition peak areas (PRIDE PXD066599, CC0).
        for obs in prm_obs:
            cell_slug = re.sub(r"[^A-Za-z0-9]+", "_", obs["cell_line"]).strip("_").lower()
            inst_slug = "zenotof" if "ZenoTOF" in obs["instrument"] else "astral"
            sample_id = f"pxd066599_cell:{cell_slug}"
            assay_id = f"pxd066599_prm:{inst_slug}:{obs['file_name']}"
            yield Measurement(
                measurement_id=f"prm:{inst_slug}:{obs['file_name']}:{obs['peptide']}",
                target=ScopedTarget(reference, "peptide", obs["peptide"], "amino-acid-sequence"),
                sample_id=sample_id,
                assay_id=assay_id,
                quantity="peptide_abundance",
                value=float(obs["total_area"]),
                unit="skyline_transition_area",
                dataset_id=manifest.dataset_id,
                dataset_version=manifest.version,
                status="measured",
                origin="observed",
                provenance=dict(
                    source_asset="prm_zenotof" if inst_slug == "zenotof" else "prm_astral",
                    deposit="PXD066599",
                    instrument=obs["instrument"],
                    file_name=obs["file_name"],
                    cell_line=obs["cell_line"],
                    modified_sequence=obs["modified_sequence"],
                    total_background=obs["total_background"],
                    transitions=obs["transitions"],
                    nonzero_transitions=obs["nonzero_transitions"],
                    precursor_charges=obs["precursor_charges"],
                    retention_time=obs["retention_time"],
                    peak_found_ratio=obs["peak_found_ratio"],
                    heavy_isotope_ratios_supplied=False,
                ),
            )

    actual_coverage = dict(
        nonhla_peptides=len(s2_rows),
        nonhla_orfs=len(s3_rows),
        hla_peptides=len(s6_rows),
        hla_orfs=len(s7_rows),
        hla_ms_runs_table_s8=len(s8_rows),
        hla_run_level_observations=len(run_observations),
        hla_samples_observed=len(observed_hla_samples),
        hla_runs_observed=len(observed_hla_runs),
        synthetic_validations=len(s4_rows),
        synthetic_footer_rows_skipped=s4_footer_skipped,
        annotation_outcomes=len(s12_by_orf),
        peptideins=sum(1 for item in s12_by_orf.values() if item["is_peptidein"]),
        prm_observations=len(prm_obs),
    )
    for key, value in actual_coverage.items():
        if key in manifest.coverage and manifest.coverage[key] != value:
            raise ValueError(
                f"TransCODE {key} is {value}, but manifest declares {manifest.coverage[key]}"
            )

    return QuantitativeDataset.create(
        output,
        manifest,
        samples=samples,
        assays=assays,
        relations=build_relations(),
        mappings=build_mappings(),
        measurements=build_measurements(),
    )


def iter_run_count_rows(path):
    """Stream 6-column rows from ``peptide_sample_msrun_counts.tar.bz2`` or a plain TSV.

    Parameters
    ----------
    path : str or os.PathLike
        Path to the author ``.tar.bz2`` archive or a plain tab-separated file.

    Yields
    ------
    tuple of (str, str, int, str, str, str)
        ``(peptide, sample_id, psm_count, dataset, experiment_tag, ms_run_name)``.
    """
    with open(path, "rb") as probe:
        magic = probe.read(3)
    if magic == b"BZh":
        with tarfile.open(path, "r|bz2") as archive:
            for member in archive:
                if member.name.endswith("peptide_sample_msrun_counts.tsv"):
                    extracted = archive.extractfile(member)
                    if extracted is None:
                        continue
                    for line_number, raw in enumerate(extracted, 1):
                        yield _parse_run_count_line(raw.decode("utf-8"), line_number)
    else:
        with open(path, encoding="utf-8") as handle:
            for line_number, line in enumerate(handle, 1):
                if not line.strip():
                    continue
                yield _parse_run_count_line(line, line_number)


def _parse_run_count_line(line, line_number):
    parts = line.rstrip("\r\n").split("\t")
    if len(parts) != 6:
        raise ValueError(f"Run-count row {line_number} must have 6 tab-separated fields")
    peptide, sample_id, count_text, dataset, tag, ms_run = parts
    return peptide.strip().upper(), sample_id.strip(), int(count_text), dataset.strip(), tag.strip(), ms_run.strip()


def _text(value):
    if value is None:
        return None
    text = str(value).strip()
    return text if text and text.lower() != "na" else None


def _optional_int(value):
    if value is None or value == "" or str(value).strip() in ("#N/A", "NA", "na"):
        return None
    number = float(value)
    if not math.isfinite(number) or not number.is_integer():
        raise ValueError(f"Expected integer cell, got {value!r}")
    return int(number)


def _require_int(value, label):
    parsed = _optional_int(value)
    if parsed is None:
        raise ValueError(f"Missing required integer for {label}")
    return parsed


def _optional_float(value):
    if value is None or value == "" or str(value).strip() in ("#N/A", "NA", "na"):
        return None
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Expected finite float cell, got {value!r}")
    return number
