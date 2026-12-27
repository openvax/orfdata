"""Train and reuse single-species and joint SimpleTE models through DataCache."""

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
    read_training_data,
    training_species,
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


def simple_te_path(species: Species, *, cache_root=None) -> Path:
    """Locate and verify a fitted model offline, even if the source tables were removed.

    Parameters
    ----------
    species : str or sequence of str
        Human, mouse, or both for a joint fit.
    cache_root : path-like, optional
        Override the OpenVax cache root.

    Returns
    -------
    pathlib.Path
        Verified model archive in the current DataCache generation.
    """
    group = training_species(species)
    state = inspect_model(group, cache_root)
    if state.status == "missing":
        raise NotInstalledError(
            f"Run orfdata translation-efficiency train --species {' '.join(group)} to fit SimpleTE"
        )
    if state.status != "available":
        raise datacache.FileValidationError(state.path, state.status) from state.error
    return Path(state.files["model.npz"].path)


def load_simple_te(species: Species, *, cache_root=None) -> SimpleTE:
    """Load a verified local model without training or network access.

    Parameters
    ----------
    species : str or sequence of str
        Human, mouse, or both for a joint fit.
    cache_root : path-like, optional
        Override the OpenVax cache root.

    Returns
    -------
    SimpleTE
        Fitted model for repeated predictions.
    """
    return SimpleTE.load(simple_te_path(species, cache_root=cache_root), species)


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
        try:
            return load_simple_te(group, cache_root=cache_root)
        except NotInstalledError:
            pass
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
        model = SimpleTE.fit_tables(tables)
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
