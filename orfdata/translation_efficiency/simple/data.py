"""Pinned training measurements, original gene folds and published SimpleTranslationEfficiency weights."""

import logging
import re
from pathlib import Path

import numpy as np
import pandas as pd

from ...cache import content_digest, get_data_dir, installed_path, pinned_registry
from ...reference import canonical_species
from ..prediction import NATIVE_MODELS, RIBONN_UNITS, ribonn_exclusion
from ..ribonn import ribonn_tissues

logger = logging.getLogger(__name__)

REVISION = "c765f17b584af88b9c2d0b09b31be573d1d0bca5"
BASE_URL = f"https://raw.githubusercontent.com/CenikLab/TE_classic_ML/{REVISION}/data/"
SOURCES = {
    "human": {
        "measurements.tsv": dict(
            url=BASE_URL + "data_with_human_TE_cellline_all_NA_plain.csv",
            size=56259715,
            sha256="7cc44feaad8889db66690857b00b30ce3249afe5530085011d2896493e95c490",
        ),
        "folds.tsv": dict(
            url=BASE_URL + "symbol_to_fold.tsv",
            size=93026,
            sha256="2ed344181efcc67746cdfc68f7e94c469e4127f6d5beaa37ca3e71a2bbdae5aa",
        ),
    },
    "mouse": {
        "measurements.tsv": dict(
            url=BASE_URL + "data_with_mouse_TE_cellline_all_plain_NA.csv",
            size=55121079,
            sha256="5610329c86532cbe9e948c5a397213dbb322a8329a2d604df49c263328bfd346",
        ),
        "folds.tsv": dict(
            url=BASE_URL + "mouse_symbol_to_fold.tsv",
            size=96046,
            sha256="1f756debcf0078a42568cf4213412b8971821f7647b23b751355459d06358ad4",
        ),
    },
}


WEIGHTS_VERSION = "v3-c765f17b584a-1"
WEIGHTS_URL = (
    f"https://github.com/openvax/orfdata/releases/download/data-simple-te-{WEIGHTS_VERSION}/"
)
WEIGHTS = {
    key: {
        f"simple-te-{key}.npz": dict(
            url=WEIGHTS_URL + f"simple-te-{key}.npz", size=size, sha256=digest
        )
    }
    for key, size, digest in (
        ("human", 221554, "daa81c81795f4091e431ae42c1bdc1fe18ecfc3e30114424ac7f94ff4853184b"),
        ("mouse", 195871, "46df11cc6e1528940f38a945e99751d2f81e52142800a510630541f2ce95be78"),
        ("human-mouse", 396923, "b1e1f59df6e97cbd9f98a9358fb86fb755c01e2fc70aaca1ce8c2ece81bf4a1a"),
    )
}


def weights_registry(key, cache_root):
    """Keep downloaded weights separate from locally trained models."""
    pins = WEIGHTS[key]
    store = get_data_dir(cache_root) / "translation" / "simple" / key / content_digest(pins)
    return pinned_registry(key, WEIGHTS_VERSION, pins, store)


def native_species(species: str) -> str:
    """Resolve species aliases without applying cross-species transfer."""
    names = NATIVE_MODELS.get(canonical_species(species), ())
    if len(names) != 1:
        raise ValueError("Simple translation efficiency supports only human and mouse")
    return names[0]


def training_species(species: str | tuple[str, ...] | list[str]) -> tuple[str, ...]:
    """Resolve a single species or a joint training set in stable feature order."""
    names = (species,) if isinstance(species, str) else tuple(species)
    group = tuple(sorted(native_species(name) for name in names))
    if not group or len(group) != len(set(group)):
        raise ValueError("Specify each training species once, e.g. human mouse")
    return group


def training_registry(species, cache_root):
    """Resolve a two-file source bundle, without I/O."""
    pins = SOURCES[species]
    store = get_data_dir(cache_root) / "translation" / "training" / content_digest(pins)
    return pinned_registry(species, REVISION, pins, store)


def download_translation_efficiency_training_data(
    species: str, *, cache_root=None, download_options=None
) -> Path:
    """Install checksummed translation efficiency measurements and fold assignments through DataCache.

    Parameters
    ----------
    species : str
        Human or mouse.
    cache_root : path-like, optional
        Override the OpenVax cache root.
    download_options : dict, optional
        DataCache transfer settings such as timeout and show_progress.

    Returns
    -------
    pathlib.Path
        Directory containing measurements.tsv and folds.tsv.
    """
    native = native_species(species)
    registry = training_registry(native, cache_root)
    options = {"timeout": 120, "show_progress": False, **(download_options or {})}
    registry.download(native, REVISION, **options)
    return Path(registry.local_path(native, REVISION))


def read_training_data(species, measurements, assignments):
    """Align the published task order and fold map, retaining missing labels."""
    t = pd.read_csv(measurements, sep="\t").rename(
        columns={"mean_te": "mean_ln_translation_efficiency_residual"}
    )
    folds = pd.read_csv(assignments, sep="\t").set_index("SYMBOL").fold
    if (
        not folds.index.is_unique
        or not np.array_equal(t.SYMBOL.map(folds), t.fold)
        or not t.fold.isin(range(10)).all()
    ):
        raise ValueError("Translation efficiency gene fold assignment mismatch")
    labels = t.filter(regex="^bio_source_")
    names = [str(s).removeprefix("bio_source_").strip().replace(" ", "_") for s in labels]
    if species == "human":
        names = [re.sub("[-+]", ".", name) for name in names]
    if tuple(names) != ribonn_tissues(species):
        raise ValueError("Unexpected translation efficiency cell types or column order")
    if (
        not np.allclose(t.mean_ln_translation_efficiency_residual, labels.mean(axis=1))
        or np.isinf(labels.to_numpy()).any()
    ):
        raise ValueError(
            "Invalid measured translation efficiency or mean across observed cell types"
        )
    if not (
        t.tx_size.eq(t.tx_sequence.str.len()) & t.tx_size.eq(t.utr5_size + t.cds_size + t.utr3_size)
    ).all():
        raise ValueError("Inconsistent translation efficiency transcript lengths")
    # The published input matrices also contain records outside the benchmark domain.
    reasons = pd.Series(
        [
            ribonn_exclusion(seq, int(leader), int(leader) + int(cds), species)
            for seq, leader, cds in t[["tx_sequence", "utr5_size", "cds_size"]].itertuples(
                index=False, name=None
            )
        ]
    )
    logger.info(
        "Excluded %s translation efficiency training rows by reason: %s",
        species,
        reasons.value_counts().to_dict(),
    )
    columns = [
        "transcript_id",
        "gene_id",
        "SYMBOL",
        "tx_sequence",
        "utr5_size",
        "cds_size",
        "utr3_size",
        "fold",
        "mean_ln_translation_efficiency_residual",
    ]
    frame = t.loc[reasons.isna(), [*columns, *labels.columns]].copy()
    frame.columns = [*columns, *names]
    if (
        frame.empty
        or not frame.transcript_id.is_unique
        or not frame.gene_id.str.split(".").str[0].is_unique
        or frame.groupby("tx_sequence").fold.nunique().max() != 1
    ):
        raise ValueError("Expected unique genes and transcripts with consistent sequence folds")
    frame.attrs["units"] = RIBONN_UNITS
    return frame.reset_index(drop=True)


def load_translation_efficiency_training_data(
    species: str, *, cache_root=None, download=False
) -> pd.DataFrame:
    """Read eligible spliced transcripts, measured translation efficiency and original test folds.

    Parameters
    ----------
    species : str
        Human or mouse.
    cache_root : path-like, optional
        Override the OpenVax cache root.
    download : bool
        Allow DataCache to install the pinned inputs.

    Returns
    -------
    pandas.DataFrame
        One versioned representative transcript per gene, with fold, mean_ln_translation_efficiency_residual
        and native cell columns in checkpoint order. Missing labels remain NaN.
    """
    native = native_species(species)
    if download:
        directory = download_translation_efficiency_training_data(native, cache_root=cache_root)
    else:
        directory = installed_path(
            training_registry(native, cache_root),
            native,
            REVISION,
            f"Run orfdata translation-efficiency download-training --species {native} or pass download=True",
        )
    return read_training_data(native, directory / "measurements.tsv", directory / "folds.tsv")
