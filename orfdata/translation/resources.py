"""Translation efficiency entries in the shared ORFdata resource inventory."""

from dataclasses import dataclass

from datacache import VersionedDatasetRegistry

from ..downloads import DataStatus, format_species_label, normalize_status
from ..reference import canonical_species, species_taxon
from . import table
from .simple import MODEL_VERSION, inspect_model, model_store
from .simple.data import (
    REVISION,
    SOURCES,
    WEIGHTS,
    WEIGHTS_VERSION,
    training_registry,
    weights_registry,
)


@dataclass(frozen=True, slots=True)
class TranslationResource:
    """A downloadable DataCache bundle or a SimpleTranslationEfficiency fit derived from measurements."""

    name: str
    title: str
    species: tuple[str, ...]
    version: str
    sources: dict
    registry: VersionedDatasetRegistry | None = None
    key: str | None = None

    def status(self, kind, cache_root, verify_files) -> DataStatus:
        """Inspect just this bundle or model, without training or reading its sources."""
        size = sum(pin["size"] for pin in self.sources.values())
        if self.registry is None:
            state = inspect_model(self.species, cache_root, verify_files=verify_files)
            acquire = "build"
            asset = "model.npz"
            installed_size = state.files[asset].size if asset in state.files else None
        else:
            state = self.registry.inspect(self.key, self.version, verify_files=verify_files)
            acquire = "download"
            asset = next(iter(self.sources)) if len(self.sources) == 1 else None
            installed_size = size
        path = state.bundle or state.path
        if asset and asset in state.files:
            path = state.files[asset].path
        names = tuple(canonical_species(sp) for sp in self.species)
        return DataStatus(
            kind=kind,
            name=self.name,
            version=self.version,
            title=self.title,
            species=names,
            taxon_ids=tuple(species_taxon(sp) for sp in names),
            contexts=(),
            status=normalize_status(state.status),
            path=str(path),
            datacache_status=state.status,
            origin=acquire if state.status == "available" else None,
            acquire=acquire,
            command=None,
            download_size=size,
            installed_size=installed_size,
        )


def translation_resources(cache_root):
    """Enumerate all translation efficiency training inputs, supported fits and Ensembl prediction assets."""
    for sp, pins in SOURCES.items():
        yield TranslationResource(
            f"translation-efficiency-training-{sp}",
            f"Measured {sp} translation efficiency and gene folds from CenikLab",
            (sp,),
            REVISION,
            pins,
            training_registry(sp, cache_root),
            sp,
        )
    for group in (("human",), ("mouse",), ("human", "mouse")):
        key = "-".join(group)
        yield TranslationResource(
            f"simple-translation-efficiency-weights-{key}",
            "Pretrained SimpleTranslationEfficiency weights for " + " and ".join(group),
            group,
            WEIGHTS_VERSION,
            WEIGHTS[key],
            weights_registry(key, cache_root),
            key,
        )
        _, pins, _ = model_store(group, cache_root)
        yield TranslationResource(
            f"simple-translation-efficiency-{key}",
            "Locally trained SimpleTranslationEfficiency model for " + " and ".join(group),
            group,
            MODEL_VERSION,
            pins,
        )
    for release in table.translation_releases():
        species = (release["species"],)
        label = format_species_label(species)
        version = release["version"]
        assembly, number = release["assembly"], release["ensembl_release"]
        for variant, asset in release["assets"].items():
            filename = asset["url"].rsplit("/", 1)[1]
            yield TranslationResource(
                f"ribonn-{label}-{assembly}-{number}-{variant}",
                f"RiboNN {variant} predictions for {label} {assembly}, Ensembl {number}",
                species,
                version,
                {filename: asset},
                table.prediction_registry(asset, version, cache_root),
                "translation",
            )
