"""Train and reuse single-species and joint SimpleTE models through DataCache."""

from dataclasses import replace
from pathlib import Path

import datacache

from ...cache import content_digest, get_data_dir, installed_path
from ..ribonn import ribonn_tissues
from .data import (
    REVISION,
    SOURCES,
    WEIGHTS_VERSION,
    download_te_training_data,
    load_te_training_data,
    read_training_data,
    training_species,
    weights_registry,
)
from .model import MODEL_VERSION, SimpleTE

Species = str | tuple[str, ...] | list[str]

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
    group = training_species(species)
    sources = {
        f"{sp}-{name}": dict(pin, source_identity=pin["sha256"])
        for sp in group
        for name, pin in SOURCES[sp].items()
    }
    transform = dict(
        version=MODEL_VERSION,
        options=dict(revision=REVISION, tissues={sp: list(ribonn_tissues(sp)) for sp in group}),
    )
    store = (
        get_data_dir(cache_root)
        / "translation"
        / "simple"
        / "-".join(group)
        / content_digest([sources, transform])
    )
    return store, sources, transform


def inspect_model(species, cache_root=None, *, verify_files=True):
    """Inspect a fitted model independently of its training downloads."""
    store, sources, transform = model_store(species, cache_root)
    return datacache.inspect_materialization(
        store,
        sources,
        transform=transform,
        outputs={"model.npz": {}},
        verify_files=verify_files,
    )


def fitted_model_path(group, cache_root):
    """Look only for a local training run, never substituting a published fit."""
    state = inspect_model(group, cache_root)
    if state.status == "missing":
        return None
    if state.status != "available":
        raise datacache.FileValidationError(state.path, state.status) from state.error
    return Path(state.files["model.npz"].path)


def simple_te_path(species: Species, *, cache_root=None, download=False) -> Path:
    """Locate verified SimpleTE weights without accessing the training tables.

    Parameters
    ----------
    species : str or sequence of str
        Human, mouse, or both for a joint fit.
    cache_root : path-like, optional
        Override the OpenVax cache root.
    download : bool
        Select the published weights and install them if missing. By default
        look offline for a local fit first, then a cached published model.

    Returns
    -------
    pathlib.Path
        Verified model archive in the current DataCache generation.
    """
    group = training_species(species)
    if not download:
        path = fitted_model_path(group, cache_root)
        if path is not None:
            return path
    key = "-".join(group)
    registry = weights_registry(key, cache_root)
    if download:
        registry.download(key, WEIGHTS_VERSION, show_progress=False)
    return Path(
        installed_path(
            registry,
            key,
            WEIGHTS_VERSION,
            f"Run orfdata data fetch simple-te-weights-{key}, pass download=True, "
            f"or run orfdata translation-efficiency train --species {' '.join(group)}",
            verify_files=True,
        )
    )


def load_simple_te(species: Species, *, cache_root=None, download=False) -> SimpleTE:
    """Load a verified model without training.

    Parameters
    ----------
    species : str or sequence of str
        Human, mouse, or both for a joint fit.
    cache_root : path-like, optional
        Override the OpenVax cache root.
    download : bool
        Select the published weights and install them if missing. By default
        look offline for a local fit first, then a cached published model.

    Returns
    -------
    SimpleTE
        Fitted model for repeated predictions.
    """
    path = simple_te_path(species, cache_root=cache_root, download=download)
    model = SimpleTE.load(path, species)
    if model.training_revision != REVISION:
        raise ValueError("Incompatible SimpleTE training revision")
    return model


def train_simple_te(
    species: Species, *, cache_root=None, force=False, download_options=None
) -> SimpleTE:
    """Fit and atomically cache a CPU model from the pinned measurements.

    Parameters
    ----------
    species : str or sequence of str
        Human, mouse, or both for a joint fit.
    cache_root : path-like, optional
        Override the OpenVax cache root for both inputs and trained models.
    force : bool
        Refit even when a current model exists. A failed fit leaves the previous
        generation available.
    download_options : dict, optional
        DataCache transfer settings for missing training inputs.

    Returns
    -------
    SimpleTE
        Verified model, reused offline if already fitted. On a cache miss
        DataCache installs any missing training inputs.
    """
    group = training_species(species)
    if not force:
        path = fitted_model_path(group, cache_root)
        if path is not None:
            return SimpleTE.load(path, group)
    store, sources, transform = model_store(group, cache_root)
    for sp in group:
        directory = download_te_training_data(
            sp, cache_root=cache_root, download_options=download_options
        )
        for name in SOURCES[sp]:
            spec = sources[f"{sp}-{name}"]
            del spec["url"]
            spec["path"] = str(directory / name)

    def build(inputs, outputs):
        tables = {
            sp: read_training_data(sp, inputs[f"{sp}-measurements.tsv"], inputs[f"{sp}-folds.tsv"])
            for sp in group
        }
        model = replace(SimpleTE.fit_tables(tables), training_revision=REVISION)
        model.save(outputs["model.npz"])
        SimpleTE.load(outputs["model.npz"], group)

    paths = datacache.materialize(
        store,
        sources,
        transform=transform,
        outputs={"model.npz": {}},
        builder=build,
        force=force,
        download_options={"show_progress": False},
    )
    return SimpleTE.load(paths["model.npz"], group)
