"""Release-scoped Parquet predictions. No joins to assay or peptide records."""

import json
from importlib.resources import files

import numpy as np
import pandas as pd

from ..cache import content_digest, get_data_dir, installed_path, pinned_registry
from ..reference import canonical_species
from .prediction import NATIVE_MODELS, RIBONN_UNITS, RIBONN_VERSION
from .ribonn import MAX_LEADER, MAX_SUFFIX, MAX_TRANSCRIPT, ribonn_tissues

ID_PREFIXES = {
    "homo_sapiens": "ENS",
    "mus_musculus": "ENSMUS",
    "canis_lupus_familiaris": "ENSCAF",
}
PANEL_PREFIX = "ln_translation_efficiency_residual_"
# These names are part of the immutable Ensembl 115 Parquet release.
RELEASE_2026_12_27_COLUMNS = {
    "mean_predicted_te": "mean_ln_translation_efficiency_residual",
    "std_predicted_te": "std_ln_translation_efficiency_residual",
    "human_mean_predicted_te": "human_mean_ln_translation_efficiency_residual",
    "mouse_mean_predicted_te": "mouse_mean_ln_translation_efficiency_residual",
}


def normalize_translation_columns(frame: pd.DataFrame) -> pd.DataFrame:
    """Read the original release schema without changing scores or cached files."""
    if not frame.columns.is_unique:
        raise ValueError("Duplicate prediction columns")
    names = [c for c in frame if isinstance(c, str)]
    renames = {c: RELEASE_2026_12_27_COLUMNS[c] for c in names if c in RELEASE_2026_12_27_COLUMNS}
    renames.update({c: PANEL_PREFIX + c.removeprefix("te_") for c in names if c.startswith("te_")})
    if not renames:
        return frame
    if any(c in RELEASE_2026_12_27_COLUMNS.values() or c.startswith(PANEL_PREFIX) for c in names):
        raise ValueError("Mixed prediction column schemas")
    original_units = "compositional_regression_residual"
    if "units" not in frame or not frame.units.eq(original_units).fillna(False).all():
        raise ValueError(f"Original release columns require units={original_units}")
    return frame.rename(columns=renames).assign(units=RIBONN_UNITS)


def translation_releases() -> list[dict]:
    """List the pinned prediction releases and input checksums without network access."""
    return json.loads(files("orfdata").joinpath("data", "translation", "releases.json").read_text())


def prediction_registry(asset, version, cache_root):
    """Use the same pinned Parquet store for data discovery and transcript lookup."""
    name = asset["url"].rsplit("/", 1)[1]
    return pinned_registry(
        "translation", version, {name: asset},
        get_data_dir(cache_root) / "translation" / content_digest(asset),
    )


def translation_path(*, species, assembly, ensembl_release, include_tissues=False,
                     download=False, cache_root=None):
    """Resolve a reference prediction table through DataCache.

    Parameters
    ----------
    species, assembly, ensembl_release : str, str, int
        Exact annotation scope. Only species aliases are normalized.
    include_tissues : bool
        Select the larger table containing all native tissue predictions.
    download : bool
        Permit downloading the matching checksummed asset.
    cache_root : path-like, optional
        Override the standard OpenVax cache root.

    Returns
    -------
    pathlib.Path
        Verified local Parquet file.
    """
    scope = (canonical_species(species), assembly, ensembl_release)
    for release in translation_releases():
        key = (release["species"], release["assembly"], release["ensembl_release"])
        if type(ensembl_release) is int and key == scope:
            break
    else:
        raise ValueError(f"No translation predictions for species, assembly and Ensembl release {scope}")
    variant = "tissues" if include_tissues else "summary"
    if variant not in release["assets"]:
        raise ValueError("Cross-species transfer has no native tissue predictions")
    asset = release["assets"][variant]
    name = asset["url"].rsplit("/", 1)[1]
    version = release["version"]
    registry = prediction_registry(asset, version, cache_root)
    if download:
        registry.download("translation", version, show_progress=False)
    return installed_path(registry, "translation", version,
                          f"Missing {name}. Pass download=True or --download to install it.",
                          asset=name, verify_files=True)


class TranslationTable:
    """One validated species, assembly and Ensembl release with exact transcript keys.

    Parameters
    ----------
    frame : pandas.DataFrame
        Rows read from a prediction Parquet, including the annotation scope.
    species, assembly, ensembl_release : str, str, int
        Expected reference identity, checked against every row.
    """

    def __init__(self, frame: pd.DataFrame, *, species: str, assembly: str, ensembl_release: int):
        species = canonical_species(species)
        if species not in NATIVE_MODELS or type(ensembl_release) is not int or ensembl_release < 1:
            raise ValueError("Expected supported species and positive integer Ensembl release")
        if not isinstance(assembly, str) or not assembly.strip():
            raise ValueError("An assembly is required")
        frame = normalize_translation_columns(frame)
        transfer = len(NATIVE_MODELS[species]) > 1
        expected = dict(
            species=species,
            assembly=assembly,
            ensembl_release=ensembl_release,
            model="ribonn",
            model_version=RIBONN_VERSION,
            modality="predicted",
            units=RIBONN_UNITS,
            transfer=transfer,
        )
        required = {
            "transcript_id",
            "transcript_version",
            "gene_id",
            "is_canonical",
            "utr5_len",
            "missing_5utr",
            "cds_len",
            "utr3_len",
            "mean_ln_translation_efficiency_residual",
            "std_ln_translation_efficiency_residual",
            "unavailable_reason",
            *expected,
        }
        if transfer:
            required.update(
                (
                    "human_mean_ln_translation_efficiency_residual",
                    "mouse_mean_ln_translation_efficiency_residual",
                )
            )
        if frame.empty or not required.issubset(frame):
            raise ValueError(f"Empty or invalid prediction table, missing {sorted(required - set(frame))}")
        for field, value in expected.items():
            if frame[field].isna().any() or not frame[field].eq(value).all():
                raise ValueError(f"Prediction table {field} mismatch, expected {value!r}")
        for field in ("missing_5utr", "is_canonical", "transfer"):
            if not pd.api.types.is_bool_dtype(frame[field]) or frame[field].isna().any():
                raise ValueError(f"Invalid {field} flag")
        for field in ("transcript_version", "ensembl_release", "utr5_len", "cds_len", "utr3_len"):
            values = frame[field]
            if not pd.api.types.is_integer_dtype(values) or (values < 0).any():
                raise ValueError(f"Invalid {field}")
        prefix = ID_PREFIXES[species]
        for field, letter in (("transcript_id", "T"), ("gene_id", "G")):
            if not frame[field].astype("string").str.fullmatch(prefix + letter + "[0-9]+", na=False).all():
                raise ValueError(f"Invalid {field} for {species}")
        if frame.transcript_version.isna().any() or (frame.transcript_version == 0).any():
            raise ValueError("Missing or invalid transcript version")
        if frame.transcript_id.duplicated().any():
            raise ValueError("Duplicate transcript_id in translation table")
        canonical = frame.loc[frame.is_canonical]
        if canonical.gene_id.duplicated().any():
            raise ValueError("Multiple canonical transcripts for a gene")
        missing = frame.utr5_len.isna() | (frame.utr5_len < (15 if transfer else 1))
        if not missing.eq(frame.missing_5utr).all():
            raise ValueError("missing_5utr disagrees with utr5_len")
        mean = frame.mean_ln_translation_efficiency_residual
        spread = frame.std_ln_translation_efficiency_residual
        scored = mean.notna()
        if (missing & scored).any() or not scored.eq(frame.unavailable_reason.isna()).all():
            raise ValueError("Inconsistent translation efficiency score, unavailable_reason or missing_5utr")
        if (frame.unavailable_reason.dropna().astype("string").str.strip() == "").any():
            raise ValueError("An unscored row requires an unavailable_reason")
        suffix = frame.cds_len + frame.utr3_len
        invalid = (frame.cds_len < 6) | (frame.cds_len % 3 != 0) | (frame.utr5_len > MAX_LEADER)
        invalid |= (suffix > MAX_SUFFIX) | (frame.utr5_len + suffix > MAX_TRANSCRIPT)
        if (scored & invalid.fillna(True)).any():
            raise ValueError("Scored transcript has invalid or unsupported CDS/UTR lengths")
        for field in ("mean_ln_translation_efficiency_residual", "std_ln_translation_efficiency_residual"):
            values = frame[field]
            if not pd.api.types.is_float_dtype(values) or not np.isfinite(
                values.dropna().to_numpy(dtype=float)
            ).all():
                raise ValueError(f"Invalid {field}")
        if transfer:
            human = frame.human_mean_ln_translation_efficiency_residual
            mouse = frame.mouse_mean_ln_translation_efficiency_residual
            if (spread.notna().any() or not human.notna().eq(scored).all()
                    or not mouse.notna().eq(scored).all() or not np.allclose(
                        (human[scored] + mouse[scored]) / 2, mean[scored], atol=1e-6)):
                raise ValueError("Invalid human/mouse transfer consensus")
        elif not spread.notna().eq(scored).all() or (spread < 0).any():
            raise ValueError("Missing or invalid tissue spread")
        tissue_columns = [c for c in frame if isinstance(c, str) and c.startswith(PANEL_PREFIX)]
        if tissue_columns:
            if transfer or set(tissue_columns) != {PANEL_PREFIX + s for s in ribonn_tissues(NATIVE_MODELS[species][0])}:
                raise ValueError("Unexpected RiboNN tissue columns")
            values = frame[tissue_columns].to_numpy(dtype=float, na_value=np.nan)
            present = scored.to_numpy(dtype=bool)
            if (not np.isnan(values[~present]).all() or not np.isfinite(values[present]).all()
                    or not np.allclose(values[present].mean(axis=1), mean[scored], atol=1e-6)
                    or not np.allclose(values[present].std(axis=1), spread[scored], atol=1e-6)):
                raise ValueError("Tissue predictions disagree with row summaries")
        self.species = species
        self.assembly = assembly
        self.ensembl_release = ensembl_release
        self.frame = frame.set_index("transcript_id", drop=False)
        self.canonical_ids = canonical.set_index("gene_id").transcript_id.to_dict()

    def lookup(self, transcript_id: str) -> dict:
        """Return one exact transcript, rejecting absent IDs and mismatched versions."""
        stable, dot, version = transcript_id.partition(".")
        if stable not in self.frame.index:
            raise KeyError(f"Unknown transcript {transcript_id!r} in Ensembl {self.ensembl_release}")
        row = self.frame.loc[stable]
        if dot and str(row["transcript_version"]) != version:
            raise ValueError(f"Transcript version mismatch for {transcript_id}")
        return row.to_dict()

    def canonical(self, gene_id: str) -> dict:
        """Look up only the Ensembl canonical transcript. Never substitute a different isoform."""
        if gene_id not in self.canonical_ids:
            raise KeyError(f"No canonical transcript for {gene_id!r} in Ensembl {self.ensembl_release}")
        return self.lookup(self.canonical_ids[gene_id])


def load_translation_table(*, species: str, assembly: str, ensembl_release: int,
                           include_tissues=False, download=False, cache_root=None, path=None):
    """Open a verified release, or validate a local table against an explicit scope.

    Parameters
    ----------
    species, assembly, ensembl_release : str, str, int
        Expected annotation scope. Transcript versions are checked separately.
    include_tissues, download, cache_root : optional
        As in `translation_path`. Network access is opt-in.
    path : path-like, optional
        Local Parquet instead of a published asset. Its origin is caller-supplied.

    Returns
    -------
    TranslationTable
        Use lookup(transcript_id), canonical(gene_id) or the indexed frame for joins.
    """
    if path is None:
        path = translation_path(species=species, assembly=assembly, ensembl_release=ensembl_release,
                                include_tissues=include_tissues, download=download, cache_root=cache_root)
    elif download or cache_root is not None:
        raise ValueError("A local path cannot be combined with cache or download options")
    table = TranslationTable(pd.read_parquet(path, dtype_backend="numpy_nullable"),
                             species=species, assembly=assembly, ensembl_release=ensembl_release)
    if include_tissues and not any(isinstance(c, str) and c.startswith(PANEL_PREFIX) for c in table.frame):
        raise ValueError("Missing native tissue predictions")
    return table
