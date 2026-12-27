"""Train and reuse simple species-specific TE models through DataCache."""

from pathlib import Path

import datacache

from ...cache import content_digest, get_data_dir
from ...errors import NotInstalledError
from ..ribonn import ribonn_tissues
from .data import (
    REVISION,
    SOURCES,
    download_te_training_data,
    load_te_training_data,
    native_species,
    read_training_data,
)
from .model import MODEL_VERSION, SimpleTE, xgboost

__all__ = [
    "SimpleTE",
    "download_te_training_data",
    "load_simple_te",
    "load_te_training_data",
    "simple_te_path",
    "train_simple_te",
]


def model_store(species, cache_root):
    """Identify a fit by source pins, feature/training version, species and task order."""
    sources = {k: dict(v, source_identity=v["sha256"]) for k, v in SOURCES[species].items()}
    transform = dict(
        version=MODEL_VERSION,
        options=dict(species=species, revision=REVISION, tissues=list(ribonn_tissues(species))),
    )
    store = (
        get_data_dir(cache_root)
        / "translation"
        / "simple"
        / species
        / content_digest([sources, transform])
    )
    return store, sources, transform


def simple_te_path(species: str, *, cache_root=None) -> Path:
    """Locate and verify a fitted model offline, even if the source tables were removed.

    Parameters
    ----------
    species : str
        Human or mouse.
    cache_root : path-like, optional
        Override the OpenVax cache root.

    Returns
    -------
    pathlib.Path
        Verified model archive in the current DataCache generation.
    """
    native = native_species(species)
    store, sources, transform = model_store(native, cache_root)
    state = datacache.inspect_materialization(
        store, sources, transform=transform, outputs={"model.npz": {}}
    )
    if state.status == "missing":
        raise NotInstalledError(f"Run orfdata translation train --species {native} to fit SimpleTE")
    if state.status != "available":
        raise datacache.FileValidationError(state.path, state.status) from state.error
    return Path(state.files["model.npz"].path)


def load_simple_te(species: str, *, cache_root=None) -> SimpleTE:
    """Load a verified local model without training or network access.

    Parameters
    ----------
    species : str
        Human or mouse.
    cache_root : path-like, optional
        Override the OpenVax cache root.

    Returns
    -------
    SimpleTE
        Fitted model for repeated predictions.
    """
    return SimpleTE.load(simple_te_path(species, cache_root=cache_root), species)


def train_simple_te(species: str, *, cache_root=None, force=False) -> SimpleTE:
    """Fit and atomically cache a CPU model from the pinned measurements.

    Parameters
    ----------
    species : str
        Human or mouse.
    cache_root : path-like, optional
        Override the OpenVax cache root for both inputs and trained models.
    force : bool
        Refit even when a current model exists. A failed fit leaves the previous
        generation available.

    Returns
    -------
    SimpleTE
        Verified model, reused offline if already fitted. On a cache miss
        DataCache installs any missing training inputs.
    """
    native = native_species(species)
    if not force:
        try:
            return load_simple_te(native, cache_root=cache_root)
        except NotInstalledError:
            pass
    xgboost()
    store, sources, transform = model_store(native, cache_root)
    directory = download_te_training_data(native, cache_root=cache_root)
    for name, spec in sources.items():
        # The source identity ties these local copies to the checksummed public assets.
        del spec["url"]
        spec["path"] = str(directory / name)

    def build(inputs, outputs):
        data = read_training_data(native, inputs["measurements.tsv"], inputs["folds.tsv"])
        model = SimpleTE.fit(native, data)
        model.save(outputs["model.npz"])
        SimpleTE.load(outputs["model.npz"], native)

    paths = datacache.materialize(
        store,
        sources,
        transform=transform,
        outputs={"model.npz": {}},
        builder=build,
        force=force,
        download_options={"show_progress": False},
    )
    return SimpleTE.load(paths["model.npz"], native)
