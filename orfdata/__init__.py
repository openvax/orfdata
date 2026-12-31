"""Reference ORFs and evidence, independent of disease and patient variants.

Core domain types and entry points are importable directly from ``orfdata``
(for example ``from orfdata import Proteome, load_catalog``), with their
submodules imported lazily on first use (PEP 562). ``import orfdata`` and tab
completion therefore load neither pandas, NumPy, nor PyArrow until needed.

Domain namespaces live on their own submodules (``orfdata.translation_initiation``,
``orfdata.translation_efficiency``, ``orfdata.liftover``, ``orfdata.viral``, ``orfdata.rna``, ``orfdata.datasets``,
``orfdata.catalogs``, ``orfdata.genomes``, ``orfdata.downloads``, etc.).
Submodules remain reachable as attributes such as ``orfdata.liftover``.
Deprecated flat re-exports and legacy aliases emit ``DeprecationWarning`` and
are scheduled for removal in ``orfdata 1.0.0``.
"""

import warnings
from importlib import import_module
from typing import TYPE_CHECKING

from .version import __version__

# Release in which deprecated top-level flat re-exports and legacy aliases will be removed.
API_REMOVAL_VERSION = "1.0.0"

# ``viral_subsets`` names both a submodule and a deprecated top-level function.
# Importing the cheap submodule first keeps the callable shim bound on ``orfdata``
# even after other modules import ``orfdata.viral_subsets``, until 1.0.0 removes it.
from . import viral_subsets as _viral_subsets_module  # noqa: E402


def viral_subsets():
    """Return named viral subsets (deprecated at top level; use ``orfdata.viral.viral_subsets``)."""
    warnings.warn(
        f"Using 'viral_subsets' from top-level 'orfdata' is deprecated and will be "
        f"removed in orfdata {API_REMOVAL_VERSION}; import it from 'orfdata.viral' instead.",
        DeprecationWarning,
        stacklevel=2,
    )
    return _viral_subsets_module.viral_subsets()


if TYPE_CHECKING:  # What type checkers and IDEs read; at run time, __getattr__ imports these lazily.
    # Core top-level public API (listed in __all__).
    # Deprecated legacy aliases and flat submodule re-exports (scheduled for removal in 1.0.0).
    from ._pinned_genome import PinnedEnsemblGenome as PinnedEnsemblGenome
    from .catalog import (
        EVIDENCE_METHODS as EVIDENCE_METHODS,
    )
    from .catalog import (
        CatalogStatus,
        ORFCatalog,
        ORFEvidence,
        ORFRecord,
        PeptideEvidence,
        catalog_status,
        load_catalog,
        merge_catalogs,
    )
    from .catalog import (
        UORFCatalog as UORFCatalog,
    )
    from .catalog import (
        UORFPeptide as UORFPeptide,
    )
    from .catalog import (
        UORFRecord as UORFRecord,
    )
    from .catalog import (
        load_uorf_catalog as load_uorf_catalog,
    )
    from .catalog_manifest import CatalogManifest as CatalogManifest
    from .catalogs import CatalogRegistry as CatalogRegistry
    from .catalogs import build_catalog as build_catalog
    from .data_resources import data_info as data_info
    from .data_resources import data_path as data_path
    from .data_resources import fetch_data as fetch_data
    from .dataset import QuantitativeDataset as QuantitativeDataset
    from .datasets import DatasetRegistry as DatasetRegistry
    from .datasets import build_dataset as build_dataset
    from .downloads import ACQUISITION_ACTIONS as ACQUISITION_ACTIONS
    from .downloads import RESOURCE_STATES as RESOURCE_STATES
    from .downloads import DataStatus as DataStatus
    from .downloads import acquisition_action as acquisition_action
    from .downloads import list_data as list_data
    from .downloads import normalize_status as normalize_status
    from .errors import NotInstalledError, TermsNotAccepted
    from .evidence import MS, EvidenceRule, RiboSeq
    from .evidence_summary import EvidenceSummary
    from .genomes import PinnedGenome as PinnedGenome
    from .genomes import contig_aliases as contig_aliases
    from .genomes import install_genome as install_genome
    from .genomes import load_genome
    from .genomes import pinned_genomes as pinned_genomes
    from .genomes import reference_names as reference_names
    from .gtf import orf_gtf_lines as orf_gtf_lines
    from .initiation_context import KOZAK_PREFERENCES as KOZAK_PREFERENCES
    from .initiation_context import (
        InitiationContext,
        InitiationEfficiency,
        annotate_initiation_context,
    )
    from .initiation_context import predict_initiation_efficiency as predict_initiation_efficiency
    from .install import install_species as install_species
    from .liftover import ChainFile as ChainFile
    from .liftover import Liftover as Liftover
    from .liftover import PinnedChain as PinnedChain
    from .liftover import chain_routes as chain_routes
    from .liftover import download_chain as download_chain
    from .liftover import download_chains as download_chains
    from .liftover import lift_catalog as lift_catalog
    from .liftover import lift_to as lift_to
    from .liftover import load_chain as load_chain
    from .liftover import pinned_chains as pinned_chains
    from .measurements import Assay as Assay
    from .measurements import DatasetManifest as DatasetManifest
    from .measurements import Measurement as Measurement
    from .measurements import MeasurementReference as MeasurementReference
    from .measurements import Sample as Sample
    from .measurements import SourceAsset as SourceAsset
    from .measurements import TargetMapping as TargetMapping
    from .model import ORFModel, TranscriptORF
    from .model import ReferenceORF as ReferenceORF
    from .pairing import AssayPair as AssayPair
    from .pairing import MatchedMeasurements as MatchedMeasurements
    from .pairing import OrthologyComparison as OrthologyComparison
    from .pairing import OrthologyMapping as OrthologyMapping
    from .pairing import TargetRelation as TargetRelation
    from .pairing import compare_orthologs as compare_orthologs
    from .proteome import BindingFailure as BindingFailure
    from .proteome import DerivedProtein as DerivedProtein
    from .proteome import ExtraORFs as ExtraORFs
    from .proteome import (
        Occurrence,
        ProducerInfo,
        ProducerLink,
        ProducerRecord,
        ProteinSequence,
        ProteinSet,
        Proteome,
        ReferenceTranscriptome,
        annotated_orfs,
        extra_orfs,
    )
    from .proteome import ProteinDerivation as ProteinDerivation
    from .reference import ReferenceContext, ScopedTarget
    from .reference_mapping import MappedMeasurement as MappedMeasurement
    from .reference_mapping import ReferenceMapping as ReferenceMapping
    from .resource_kinds import RESOURCE_KINDS as RESOURCE_KINDS
    from .resource_kinds import ResourceKind as ResourceKind
    from .resource_kinds import ResourceKindRegistry as ResourceKindRegistry
    from .resource_kinds import get_resource_kind as get_resource_kind
    from .resource_kinds import register_resource_kind as register_resource_kind
    from .resource_kinds import registered_resource_kinds as registered_resource_kinds
    from .resource_kinds import resolve_source_paths as resolve_source_paths
    from .rna import IRES as IRES
    from .rna import GenomicSegment as GenomicSegment
    from .rna import IRESImportReport as IRESImportReport
    from .rna import IRESRecord as IRESRecord
    from .rna import ProteinProduct as ProteinProduct
    from .rna import RecodingEvent as RecodingEvent
    from .rna import RNAEdit as RNAEdit
    from .rna import RNAFeature as RNAFeature
    from .rna import SourceRNA as SourceRNA
    from .rna import import_ires_entries as import_ires_entries
    from .rna import products_from_genbank as products_from_genbank
    from .rna import products_from_uniprot as products_from_uniprot
    from .rna import rfam_ires as rfam_ires
    from .search_reference import SearchMembership as SearchMembership
    from .search_reference import SearchReference as SearchReference
    from .search_reference import SearchReferenceSpec as SearchReferenceSpec
    from .search_reference import SearchSequence as SearchSequence
    from .sequence import GeneticCode, genetic_code, read_orf_path
    from .source_store import SourceStore as SourceStore
    from .source_store import prune_source_store as prune_source_store
    from .source_store import source_store_dir as source_store_dir
    from .translation_efficiency import (
        SimpleTranslationEfficiency,
        download_translation_efficiency_training_data,
        load_simple_translation_efficiency,
        load_translation_efficiency_training_data,
        load_translation_table,
        predict_translation_efficiency,
        simple_translation_efficiency_path,
        train_simple_translation_efficiency,
    )
    from .translation_initiation.titer import TITER_UPSTREAM_REVISION as TITER_UPSTREAM_REVISION
    from .translation_initiation.titer import TITER_WEIGHT_ASSETS as TITER_WEIGHT_ASSETS
    from .translation_initiation.titer import TiterEnsemble as TiterEnsemble
    from .translation_initiation.titer import TiterPrediction as TiterPrediction
    from .translation_initiation.titer import TiterSiteScorer as TiterSiteScorer
    from .translation_initiation.titer import (
        evaluate_titer_gao_validation as evaluate_titer_gao_validation,
    )
    from .translation_initiation.titer import load_titer_ensemble as load_titer_ensemble
    from .translation_initiation.titer import predict_titer_context as predict_titer_context
    from .translation_initiation.titer import predict_titer_contexts as predict_titer_contexts
    from .translation_initiation.titer import titer_site_scorer as titer_site_scorer
    from .viral import HostAssociation as HostAssociation
    from .viral import ViralProduct as ViralProduct
    from .viral import ViralReference as ViralReference
    from .viral import viral_orfs as viral_orfs
    from .viral import viral_reference as viral_reference
    from .viral import viral_reference_sequence as viral_reference_sequence
    from .viral import viral_references as viral_references
    from .viral import viral_taxonomy as viral_taxonomy
    from .viral_coverage import download_viral_inventory as download_viral_inventory
    from .viral_coverage import inspect_viral_inventory as inspect_viral_inventory
    from .viral_coverage import viral_contexts as viral_contexts
    from .viral_coverage import viral_inventory_path as viral_inventory_path
    from .viral_coverage import viral_panel_coverage as viral_panel_coverage
    from .viral_panel import ViralReferenceFiles as ViralReferenceFiles
    from .viral_panel import download_viral_references as download_viral_references
    from .viral_panel import open_viral_references as open_viral_references
    from .viral_panel import prune_viral_references as prune_viral_references
    from .viral_panel import select_viral_references as select_viral_references
    from .viral_panel import viral_annotation_survey as viral_annotation_survey
    from .viral_panel import viral_genome as viral_genome
    from .viral_panel import viral_reference_context as viral_reference_context
    from .viral_panel import viral_reference_summary as viral_reference_summary
    from .viral_registry import ViralCollection as ViralCollection
    from .viral_registry import viral_collection as viral_collection
    from .viral_registry import viral_collections as viral_collections
    from .viral_subsets import normalize_viral_subsets as normalize_viral_subsets
    from .viral_subsets import viral_subset_abbreviations as viral_subset_abbreviations


# Core top-level public API: {name: defining_submodule}.
EXPORTED_FROM: dict[str, str] = {
    name: module
    for module, names in {
        "catalog": (
            "CatalogStatus",
            "ORFCatalog",
            "ORFEvidence",
            "ORFRecord",
            "PeptideEvidence",
            "catalog_status",
            "load_catalog",
            "merge_catalogs",
        ),
        "errors": ("NotInstalledError", "TermsNotAccepted"),
        "evidence": ("EvidenceRule", "MS", "RiboSeq"),
        "evidence_summary": ("EvidenceSummary",),
        "genomes": ("load_genome",),
        "initiation_context": (
            "InitiationContext",
            "InitiationEfficiency",
            "annotate_initiation_context",
        ),
        "model": ("ORFModel", "TranscriptORF"),
        "proteome": (
            "Occurrence",
            "ProducerInfo",
            "ProducerLink",
            "ProducerRecord",
            "ProteinSequence",
            "ProteinSet",
            "Proteome",
            "ReferenceTranscriptome",
            "annotated_orfs",
            "extra_orfs",
        ),
        "reference": ("ReferenceContext", "ScopedTarget"),
        "sequence": ("GeneticCode", "genetic_code", "read_orf_path"),
        "translation_efficiency": (
            "SimpleTranslationEfficiency",
            "download_translation_efficiency_training_data",
            "load_simple_translation_efficiency",
            "load_translation_efficiency_training_data",
            "simple_translation_efficiency_path",
            "train_simple_translation_efficiency",
            "load_translation_table",
            "predict_translation_efficiency",
        ),
    }.items()
    for name in names
}

# Legacy compatibility aliases scheduled for removal in 1.0.0: {name: (source_submodule, replacement_hint)}.
DEPRECATED_ALIASES: dict[str, tuple[str, str]] = {
    "predict_initiation_efficiency": (
        "initiation_context",
        "score_start_codon_context from 'orfdata.translation_initiation' (read .value for the score)",
    ),
    "PinnedEnsemblGenome": ("_pinned_genome", "load_genome from 'orfdata' or pyensembl.Genome"),
    "ReferenceORF": ("model", "TranscriptORF from 'orfdata'"),
    "UORFCatalog": ("catalog", "ORFCatalog from 'orfdata'"),
    "UORFPeptide": ("catalog", "PeptideEvidence from 'orfdata'"),
    "UORFRecord": ("catalog", "ORFRecord from 'orfdata'"),
    "load_uorf_catalog": ("catalog", "load_catalog from 'orfdata'"),
}

# Flat submodule re-exports deprecated at top level (removed in 1.0.0):
# {name: (source_submodule, canonical_submodule)}.
DEPRECATED_EXPORTS: dict[str, tuple[str, str]] = {
    name: (source_module, canonical_module)
    for (source_module, canonical_module), names in {
        ("catalog", "catalog"): ("EVIDENCE_METHODS",),
        ("catalog_manifest", "catalog_manifest"): ("CatalogManifest",),
        ("catalogs", "catalogs"): ("CatalogRegistry", "build_catalog"),
        ("data_resources", "data_resources"): ("data_info", "data_path", "fetch_data"),
        ("dataset", "dataset"): ("QuantitativeDataset",),
        ("datasets", "datasets"): ("DatasetRegistry", "build_dataset"),
        ("downloads", "downloads"): (
            "ACQUISITION_ACTIONS",
            "RESOURCE_STATES",
            "DataStatus",
            "acquisition_action",
            "list_data",
            "normalize_status",
        ),
        ("genomes", "genomes"): (
            "PinnedGenome",
            "contig_aliases",
            "install_genome",
            "pinned_genomes",
            "reference_names",
        ),
        ("gtf", "gtf"): ("orf_gtf_lines",),
        ("initiation_context", "initiation_context"): ("KOZAK_PREFERENCES",),
        ("install", "install"): ("install_species",),
        ("liftover", "liftover"): (
            "ChainFile",
            "Liftover",
            "PinnedChain",
            "chain_routes",
            "download_chain",
            "download_chains",
            "lift_catalog",
            "lift_to",
            "load_chain",
            "pinned_chains",
        ),
        ("measurements", "measurements"): (
            "Assay",
            "DatasetManifest",
            "Measurement",
            "MeasurementReference",
            "Sample",
            "SourceAsset",
            "TargetMapping",
        ),
        ("translation_initiation.titer", "translation_initiation"): (
            "TITER_UPSTREAM_REVISION",
            "TITER_WEIGHT_ASSETS",
            "TiterEnsemble",
            "TiterPrediction",
            "TiterSiteScorer",
            "evaluate_titer_gao_validation",
            "load_titer_ensemble",
            "predict_titer_context",
            "predict_titer_contexts",
            "titer_site_scorer",
        ),
        ("pairing", "pairing"): (
            "AssayPair",
            "MatchedMeasurements",
            "OrthologyComparison",
            "OrthologyMapping",
            "TargetRelation",
            "compare_orthologs",
        ),
        ("proteome", "proteome"): (
            "BindingFailure",
            "DerivedProtein",
            "ExtraORFs",
            "ProteinDerivation",
        ),
        ("reference_mapping", "reference_mapping"): ("MappedMeasurement", "ReferenceMapping"),
        ("resource_kinds", "resource_kinds"): (
            "RESOURCE_KINDS",
            "ResourceKind",
            "ResourceKindRegistry",
            "get_resource_kind",
            "register_resource_kind",
            "registered_resource_kinds",
            "resolve_source_paths",
        ),
        ("rna", "rna"): (
            "IRES",
            "GenomicSegment",
            "IRESImportReport",
            "IRESRecord",
            "ProteinProduct",
            "RecodingEvent",
            "RNAEdit",
            "RNAFeature",
            "SourceRNA",
            "import_ires_entries",
            "products_from_genbank",
            "products_from_uniprot",
            "rfam_ires",
        ),
        ("search_reference", "search_reference"): (
            "SearchMembership",
            "SearchReference",
            "SearchReferenceSpec",
            "SearchSequence",
        ),
        ("source_store", "source_store"): (
            "SourceStore",
            "prune_source_store",
            "source_store_dir",
        ),
        ("viral", "viral"): (
            "HostAssociation",
            "ViralProduct",
            "ViralReference",
            "viral_orfs",
            "viral_reference",
            "viral_reference_sequence",
            "viral_references",
            "viral_taxonomy",
        ),
        ("viral_coverage", "viral"): (
            "download_viral_inventory",
            "inspect_viral_inventory",
            "viral_contexts",
            "viral_inventory_path",
            "viral_panel_coverage",
        ),
        ("viral_panel", "viral"): (
            "ViralReferenceFiles",
            "download_viral_references",
            "open_viral_references",
            "prune_viral_references",
            "select_viral_references",
            "viral_annotation_survey",
            "viral_genome",
            "viral_reference_context",
            "viral_reference_summary",
        ),
        ("viral_registry", "viral"): (
            "ViralCollection",
            "viral_collection",
            "viral_collections",
        ),
        ("viral_subsets", "viral"): (
            "normalize_viral_subsets",
            "viral_subset_abbreviations",
        ),
    }.items()
    for name in names
}


def __getattr__(name):
    """Import a public name's submodule, a deprecated compatibility export, or a submodule itself (PEP 562).

    Parameters
    ----------
    name : str
        A core public name in ``__all__``, a deprecated compatibility name in
        ``DEPRECATED_EXPORTS`` or ``DEPRECATED_ALIASES``, or a submodule such as
        ``"liftover"``.

    Returns
    -------
    object
        The resolved public object or submodule.

    Raises
    ------
    AttributeError
        If ``name`` is not a public export, deprecated alias, or submodule.
    """
    module = EXPORTED_FROM.get(name)
    if module is not None:
        value = getattr(import_module(f".{module}", __name__), name)
        globals()[name] = value
        return value
    alias = DEPRECATED_ALIASES.get(name)
    if alias is not None:
        source_module, replacement = alias
        warnings.warn(
            f"{name!r} is a legacy compatibility alias scheduled for removal in orfdata "
            f"{API_REMOVAL_VERSION}; use {replacement} instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        value = getattr(import_module(f".{source_module}", __name__), name)
        globals()[name] = value
        return value
    deprecated = DEPRECATED_EXPORTS.get(name)
    if deprecated is not None:
        source_module, canonical_module = deprecated
        warnings.warn(
            f"Importing {name!r} from top-level 'orfdata' is deprecated and will be "
            f"removed in orfdata {API_REMOVAL_VERSION}; import it from 'orfdata.{canonical_module}' instead.",
            DeprecationWarning,
            stacklevel=2,
        )
        value = getattr(import_module(f".{source_module}", __name__), name)
        globals()[name] = value
        return value
    if not name.startswith("__"):
        try:
            return import_module(f".{name}", __name__)  # The import system sets it as an attribute too.
        except ModuleNotFoundError as error:
            if error.name != f"{__name__}.{name}":  # The submodule exists but needs something missing.
                raise
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    """List the core public top-level namespace.

    Returns
    -------
    list of str
        Sorted core public names from ``__all__``.
    """
    return sorted(__all__)


__all__ = [
    "__version__",
    "Proteome",
    "ProteinSet",
    "ProteinSequence",
    "ReferenceTranscriptome",
    "Occurrence",
    "ProducerInfo",
    "ProducerLink",
    "ProducerRecord",
    "extra_orfs",
    "annotated_orfs",
    "ReferenceContext",
    "ScopedTarget",
    "ORFCatalog",
    "ORFRecord",
    "ORFEvidence",
    "EvidenceSummary",
    "PeptideEvidence",
    "CatalogStatus",
    "load_catalog",
    "merge_catalogs",
    "catalog_status",
    "ORFModel",
    "TranscriptORF",
    "RiboSeq",
    "MS",
    "EvidenceRule",
    "load_genome",
    "InitiationContext",
    "InitiationEfficiency",
    "annotate_initiation_context",
    "SimpleTranslationEfficiency",
    "download_translation_efficiency_training_data",
    "load_simple_translation_efficiency",
    "load_translation_efficiency_training_data",
    "simple_translation_efficiency_path",
    "train_simple_translation_efficiency",
    "load_translation_table",
    "predict_translation_efficiency",
    "GeneticCode",
    "genetic_code",
    "read_orf_path",
    "NotInstalledError",
    "TermsNotAccepted",
]
