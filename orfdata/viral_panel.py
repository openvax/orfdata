"""Cached viral source records for one analysis target, in three explicit layers.

A downloaded collection keeps the three molecular layers apart and names them
the same way everywhere:

``genome``
    Viral genomic DNA: one record per source reference, the same molecules a
    DNA reference such as GDC's ``GRCh38.d1.vd1`` carries as extra contigs.
``transcriptome``
    One coding transcript per source-annotated CDS, with the spliced
    nucleotide sequence and a GTF placing it on the viral genome.
``proteome``
    The source translation of each of those transcripts.

The GTF, transcript FASTA and protein FASTA use matching identifiers, so the
set opens as a PyEnsembl genome (:func:`viral_genome`) that varcode, isovar,
topiary and vaxrank can annotate viral transcripts with.
"""

from os import PathLike
from pathlib import Path

from ._viral_bundle import (
    _ANNOTATION_GTF as _ANNOTATION_GTF,
)
from ._viral_bundle import (
    _BASE_OUTPUTS as _BASE_OUTPUTS,
)
from ._viral_bundle import (
    _CHECKSUMS as _CHECKSUMS,
)
from ._viral_bundle import (
    _COLLECTIONS as _COLLECTIONS,
)
from ._viral_bundle import (
    _DOWNLOADS as _DOWNLOADS,
)
from ._viral_bundle import (
    _GENOME_COLUMNS as _GENOME_COLUMNS,
)
from ._viral_bundle import (
    _GENOME_FASTA as _GENOME_FASTA,
)
from ._viral_bundle import (
    _GENOME_TABLE as _GENOME_TABLE,
)
from ._viral_bundle import (
    _LEGACY_COLLECTIONS as _LEGACY_COLLECTIONS,
)
from ._viral_bundle import (
    _LEGACY_SELECTIONS as _LEGACY_SELECTIONS,
)
from ._viral_bundle import (
    _METADATA as _METADATA,
)
from ._viral_bundle import (
    _PROTEIN_FASTA as _PROTEIN_FASTA,
)
from ._viral_bundle import (
    _RECORD_DIRECTORY as _RECORD_DIRECTORY,
)
from ._viral_bundle import (
    _SELECTIONS as _SELECTIONS,
)
from ._viral_bundle import (
    _TRANSCRIPT_COLUMNS as _TRANSCRIPT_COLUMNS,
)
from ._viral_bundle import (
    _TRANSCRIPT_FASTA as _TRANSCRIPT_FASTA,
)
from ._viral_bundle import (
    _TRANSCRIPT_TABLE as _TRANSCRIPT_TABLE,
)
from ._viral_bundle import (
    BUNDLE_SCHEMA as BUNDLE_SCHEMA,
)
from ._viral_bundle import (
    BUNDLE_SCHEMA_VERSION as BUNDLE_SCHEMA_VERSION,
)
from ._viral_bundle import (
    INDEX_SCHEMA as INDEX_SCHEMA,
)
from ._viral_bundle import (
    VIRAL_LAYERS as VIRAL_LAYERS,
)
from ._viral_bundle import (
    DownloadedViralReferences as DownloadedViralReferences,
)
from ._viral_bundle import (
    SelectedViralReferences as SelectedViralReferences,
)
from ._viral_bundle import (
    SequenceFiles as SequenceFiles,
)
from ._viral_bundle import (
    ViralInspection as ViralInspection,
)
from ._viral_bundle import (
    ViralReferenceFiles as ViralReferenceFiles,
)
from ._viral_bundle import (
    _annotate_from_alternate as _annotate_from_alternate,
)
from ._viral_bundle import (
    _annotation_index as _annotation_index,
)
from ._viral_bundle import (
    _build_collection_bundle as _build_collection_bundle,
)
from ._viral_bundle import (
    _bundle_count as _bundle_count,
)
from ._viral_bundle import (
    _bundle_path as _bundle_path,
)
from ._viral_bundle import (
    _bundle_readme as _bundle_readme,
)
from ._viral_bundle import (
    _bundle_result as _bundle_result,
)
from ._viral_bundle import (
    _collection_repair as _collection_repair,
)
from ._viral_bundle import (
    _count_fasta as _count_fasta,
)
from ._viral_bundle import (
    _DegradedOutputs as _DegradedOutputs,
)
from ._viral_bundle import (
    _discover_viral_stores as _discover_viral_stores,
)
from ._viral_bundle import (
    _existing_bundle as _existing_bundle,
)
from ._viral_bundle import (
    _genome_row as _genome_row,
)
from ._viral_bundle import (
    _installed_bundle as _installed_bundle,
)
from ._viral_bundle import (
    _installed_files as _installed_files,
)
from ._viral_bundle import (
    _is_directory as _is_directory,
)
from ._viral_bundle import (
    _is_store_level_error as _is_store_level_error,
)
from ._viral_bundle import (
    _legacy_directory as _legacy_directory,
)
from ._viral_bundle import (
    _metadata as _metadata,
)
from ._viral_bundle import (
    _Molecule as _Molecule,
)
from ._viral_bundle import (
    _paths as _paths,
)
from ._viral_bundle import (
    _predict_record_outputs as _predict_record_outputs,
)
from ._viral_bundle import (
    _primary_ledger as _primary_ledger,
)
from ._viral_bundle import (
    _quote_empty_final_tsv_fields as _quote_empty_final_tsv_fields,
)
from ._viral_bundle import (
    _read_table as _read_table,
)
from ._viral_bundle import (
    _resolve_molecule as _resolve_molecule,
)
from ._viral_bundle import (
    _selection as _selection,
)
from ._viral_bundle import (
    _transcript_row as _transcript_row,
)
from ._viral_bundle import (
    _validate_bundle_path as _validate_bundle_path,
)
from ._viral_bundle import (
    _verified_existing_bundle as _verified_existing_bundle,
)
from ._viral_bundle import (
    _verify_checksums as _verify_checksums,
)
from ._viral_bundle import (
    _verify_counts as _verify_counts,
)
from ._viral_bundle import (
    _write_bundle as _write_bundle,
)
from ._viral_bundle import (
    _write_checksums as _write_checksums,
)
from ._viral_bundle import (
    _write_table as _write_table,
)
from ._viral_bundle import (
    bundle_version as bundle_version,
)
from ._viral_bundle import (
    inspect_viral_collection as inspect_viral_collection,
)
from ._viral_bundle import (
    prune_viral_references as prune_viral_references,
)
from ._viral_bundle import (
    viral_download_registry as viral_download_registry,
)
from ._viral_bundle import (
    viral_store_path as viral_store_path,
)
from ._viral_selection import (
    _copy_fasta as _copy_fasta,
)
from ._viral_selection import (
    _copy_gtf as _copy_gtf,
)
from ._viral_selection import (
    _copy_table as _copy_table,
)
from ._viral_selection import (
    _index_path as _index_path,
)
from ._viral_selection import (
    _index_result as _index_result,
)
from ._viral_selection import (
    _resolved as _resolved,
)
from ._viral_selection import (
    _selected_abbreviations as _selected_abbreviations,
)
from ._viral_selection import (
    _selected_genomes as _selected_genomes,
)
from ._viral_selection import (
    _verified_existing_index as _verified_existing_index,
)
from ._viral_selection import (
    select_viral_references as select_viral_references,
)
from ._viral_selection import (
    viral_annotation_survey as viral_annotation_survey,
)
from ._viral_selection import (
    viral_genome as viral_genome,
)
from ._viral_selection import (
    viral_reference_context as viral_reference_context,
)
from ._viral_selection import (
    viral_reference_summary as viral_reference_summary,
)
from .cache import DOWNLOAD_TIMEOUT
from .errors import NotInstalledError
from .viral_coverage import (
    normalize_viral_contexts as normalize_viral_contexts,
)
from .viral_coverage import (
    viral_panel_coverage as viral_panel_coverage,
)
from .viral_registry import ViralCollection
from .viral_registry import viral_collection as viral_collection
from .viral_subsets import (
    normalize_viral_subsets as normalize_viral_subsets,
)
from .viral_subsets import (
    viral_subset_abbreviations as viral_subset_abbreviations,
)


def open_viral_references(
    *,
    species: str | int | None = None,
    collection: ViralCollection | str | None = None,
    download_if_missing: bool = False,
    cache_root: str | PathLike[str] | None = None,
    force: bool = False,
    timeout: float | None = DOWNLOAD_TIMEOUT,
) -> ViralReferenceFiles:
    """Open, or explicitly download and open, a viral source-reference collection.

    ``download_if_missing=True`` calls :func:`download_viral_references` when
    needed; otherwise this performs an offline, checksummed cache lookup.
    ``force=True`` explicitly refreshes or repairs the cache, which downloads
    a published artifact or rebuilds from pinned sources.
    ``species`` describes the target analysis species and ``collection`` names
    one of the published collections, which :func:`viral_collections` lists.
    Analysis contexts are nonexclusive metadata and never determine cache
    identity.
    """
    if type(download_if_missing) is not bool:
        raise ValueError("download_if_missing must be True or False")
    species, collection = _selection(species, collection)
    if download_if_missing or force:
        return download_viral_references(
            species=species, collection=collection.name, cache_root=cache_root,
            force=force, timeout=timeout)
    path = _installed_bundle(cache_root, species, collection)
    if path is None:
        raise NotInstalledError(
            f"The {collection.name} viral references are not installed; run "
            f"'orfdata data fetch {collection.name}', or pass "
            "download_if_missing=True."
        )
    return _verified_existing_bundle(path, species=species, collection=collection)


def _check_existing_collection(collection, species, cache_root, store_path):
    """Return an existing verified bundle if available, or raise on inaccessible/damaged stores."""
    inspected = inspect_viral_collection(
        collection, species=species, cache_root=cache_root, verify_files=True,
    )
    if inspected.status == "available":
        return _existing_bundle(inspected.path, species=species, collection=collection)
    if inspected.status == "inaccessible":
        raise ValueError(
            f"The {collection.name} viral references at {inspected.path} can't be read "
            f"({inspected.error}); fix their permissions, or replace them with force=True "
            "(--force on the command line)"
        ) from inspected.error
    if inspected.status == "damaged":
        if _is_store_level_error(inspected, store_path):
            raise ValueError(
                f"The viral reference store {store_path} is damaged ({inspected.error}); "
                f"{_collection_repair(collection)}"
            ) from inspected.error
        raise FileNotFoundError(
            f"The {collection.name} viral references at {inspected.path} are incomplete or invalid; "
            "rebuild them with force=True (--force on the command line)"
        ) from inspected.error
    return None


def download_viral_references(
    *,
    species: str | int | None = None,
    collection: ViralCollection | str | None = None,
    cache_root: str | PathLike[str] | None = None,
    force: bool = False,
    timeout: float | None = DOWNLOAD_TIMEOUT,
    prefer_reference_molecule: bool = True,
    annotate_from_alternate: bool = True,
    prefer_alternate_annotation: bool = False,
    source_paths: dict[str, str | PathLike[str]] | None = None,
    download_options: dict[str, object] | None = None,
) -> ViralReferenceFiles:
    """Install a viral genome, transcript and protein collection for an analysis target.

    Downloads a pinned release artifact through DataCache's
    :class:`~datacache.VersionedDatasetRegistry` when one is registered and
    default content options are used; otherwise builds the collection locally
    from pinned source ledgers and publishes it atomically through
    :func:`datacache.materialize`. Passing any option that changes content
    (``prefer_reference_molecule=False``, ``annotate_from_alternate=False``,
    or ``prefer_alternate_annotation=True``) selects the local build route.

    :func:`viral_collections` lists what can be installed; the one published
    today is ``gdc-viruses``, the 200-reference GDC screen for human
    cancer-transcriptome analysis. Target species does not assert that every
    source virus has that host, collection membership is not a per-virus
    causality classification, and analysis contexts are not exclusive. To
    create a filtered derived set, use :func:`select_viral_references`. The
    collection is stored under ``ORFDATA_CACHE`` (or the normal OpenVax cache);
    a verified cache is reused and ``force=True`` refreshes or repairs it. A
    refresh is published beside the installed collection as a new DataCache
    generation, so a reader finds the old files or the new ones, never a gap;
    the current directory therefore changes with each refresh. Replaced copies
    stay for programs still reading them until :func:`prune_viral_references`
    or ``orfdata data prune`` removes them, and installs of one collection take
    turns. A request that stalls for ``timeout`` seconds is retried, then
    fails; ``timeout=None`` waits.

    This source-record collection is separate from the curated
    :func:`viral_references` catalogue.
    """
    species, collection = _selection(species, collection)
    if type(force) is not bool:
        raise ValueError("force must be True or False")
    if timeout is not None and (not isinstance(timeout, (int, float))
                                or isinstance(timeout, bool) or timeout <= 0):
        raise ValueError("timeout must be a positive number of seconds, or None to wait")

    default_content = (
        prefer_reference_molecule
        and annotate_from_alternate
        and not prefer_alternate_annotation
    )
    if collection.published and default_content:
        registry = viral_download_registry(collection, cache_root)
        version = bundle_version(collection)
        dl_store = viral_store_path(cache_root, species, collection, area=_DOWNLOADS)
        if not force:
            existing = _check_existing_collection(collection, species, cache_root, dl_store)
            if existing is not None:
                return existing
        opts = dict(download_options or {})
        opts.setdefault("timeout", timeout)
        overrides = None if source_paths is None else {k: str(v) for k, v in source_paths.items()}
        registry.download(collection.name, version, force=force, source_paths=overrides, **opts)
        after = registry.inspect(collection.name, version, verify_files=False)
        return _existing_bundle(Path(after.bundle), species=species, collection=collection)

    build_store = viral_store_path(cache_root, species, collection, area=_COLLECTIONS)
    materialize_force = force
    if not force:
        if default_content:
            existing = _check_existing_collection(collection, species, cache_root, build_store)
            if existing is not None:
                return existing
        else:
            import datacache

            desired_options = {
                "collection": collection.name,
                "bundle_version": bundle_version(collection),
                "prefer_reference_molecule": prefer_reference_molecule,
                "annotate_from_alternate": annotate_from_alternate,
                "prefer_alternate_annotation": prefer_alternate_annotation,
            }
            existing = datacache.inspect_materialization(build_store, verify_files=True)
            if existing.status == "available":
                if (isinstance(existing.transform, dict)
                        and existing.transform.get("options") == desired_options):
                    return _verified_existing_bundle(
                        Path(existing.bundle), species=species, collection=collection,
                    )
                materialize_force = True
            elif existing.status == "inaccessible":
                raise ValueError(
                    f"The {collection.name} viral references at {build_store} can't be read "
                    f"({existing.error}); fix their permissions, or replace them with force=True "
                    "(--force on the command line)"
                ) from existing.error
            elif existing.status == "invalid":
                raise FileNotFoundError(
                    f"The {collection.name} viral references at {build_store} are incomplete or invalid; "
                    "rebuild them with force=True (--force on the command line)"
                ) from existing.error

    return _build_collection_bundle(
        build_store,
        collection,
        species,
        timeout=timeout,
        force=materialize_force,
        prefer_reference_molecule=prefer_reference_molecule,
        annotate_from_alternate=annotate_from_alternate,
        prefer_alternate_annotation=prefer_alternate_annotation,
    )
