"""Selection, summary, annotation survey, and PyEnsembl genome helpers for viral panels."""

import csv
import hashlib
import json
import shutil
from collections import Counter, defaultdict
from collections.abc import Iterable
from os import PathLike
from pathlib import Path

from ._viral_bundle import (
    _ANNOTATION_GTF,
    _BASE_OUTPUTS,
    _CHECKSUMS,
    _GENOME_FASTA,
    _GENOME_TABLE,
    _LEGACY_SELECTIONS,
    _METADATA,
    _PROTEIN_FASTA,
    _SELECTIONS,
    _TRANSCRIPT_FASTA,
    _TRANSCRIPT_TABLE,
    BUNDLE_SCHEMA,
    INDEX_SCHEMA,
    SelectedViralReferences,
    ViralReferenceFiles,
    _annotation_index,
    _legacy_directory,
    _metadata,
    _panel_attr,
    _paths,
    _read_table,
    _verify_checksums,
    _verify_counts,
    _write_checksums,
    _write_table,
    bundle_version,
)
from .cache import DOWNLOAD_TIMEOUT, get_data_dir
from .reference import canonical_species
from .reference_ledger import empty_ledger, ledger_row, published
from .viral_annotation import NON_CANONICAL_START
from .viral_coverage import normalize_viral_contexts, viral_panel_coverage
from .viral_registry import ViralCollection, viral_collection
from .viral_subsets import normalize_viral_subsets, viral_subset_abbreviations


def _open_viral_references(**kwargs):
    from . import viral_panel

    return viral_panel.open_viral_references(**kwargs)


def _copy_fasta(source, destination, keys):
    """Copy the records whose identifier is selected, keeping their order."""
    keep, count = False, 0
    with source.open() as input_stream, destination.open("w") as output_stream:
        for line in input_stream:
            if line.startswith(">"):
                keep = line[1:].split(maxsplit=1)[0] in keys
                count += keep
            if keep:
                output_stream.write(line)
    return count


def _copy_table(source, destination, column, values):
    rows = [row for row in _read_table(source) if row[column] in values]
    with source.open(newline="") as stream:
        columns = tuple(csv.DictReader(stream, delimiter="\t").fieldnames or ())
    _write_table(destination, columns, rows)
    return len(rows)


def _copy_gtf(source, destination, genome_ids):
    """Keep the header and every row on a selected viral genome."""
    with source.open() as input_stream, destination.open("w") as output_stream:
        for line in input_stream:
            if line.startswith("#") or line.split("\t", 1)[0] in genome_ids:
                output_stream.write(line)


def _index_path(cache_root, species, collection, contexts, excluded_contexts,
                context_match, subsets, genome_ids, *, area=_SELECTIONS):
    """The store a selection is published in; ``area`` selects the 0.43 directory."""
    version = bundle_version(viral_collection(collection))
    identity = json.dumps({
        "schema": INDEX_SCHEMA,
        "bundle_version": version,
        "contexts": contexts,
        "excluded_contexts": excluded_contexts,
        "context_match": context_match,
        "subsets": subsets,
        "genomes": genome_ids,
    }, sort_keys=True, separators=(",", ":"))
    digest = hashlib.sha256(identity.encode("utf-8")).hexdigest()
    return (get_data_dir(cache_root) / "viral" / area / species / collection /
            version / digest)


def _resolved(path):
    try:
        return Path(path).resolve()
    except (OSError, RuntimeError):
        return Path(path).absolute()


def _index_result(path, *, bundle, contexts, excluded_contexts, context_match, subsets):
    metadata = _metadata(path, expected_schema=INDEX_SCHEMA)
    if metadata.get("bundle_version") != bundle_version(viral_collection(bundle.collection)):
        raise ValueError(f"Viral reference index identity mismatch: {path}")
    expected = {
        "target_species": bundle.target_species,
        "target_taxon_id": bundle.target_taxon_id,
        "collection": bundle.collection,
        "contexts": list(contexts),
        "excluded_contexts": list(excluded_contexts),
        "context_match": context_match,
        "subsets": list(subsets),
    }
    if any(metadata.get(key) != value for key, value in expected.items()):
        raise ValueError(f"Viral reference index identity mismatch: {path}")
    source = Path(str(metadata.get("source_bundle")))
    if _resolved(source) != _resolved(bundle.path):
        # Built from a collection bundle a refresh has since replaced: never
        # reused under the current collection's name, so it is rebuilt.
        raise ValueError(f"Viral reference index {path} was built from {source}, "
                         f"not the current collection {bundle.path}")
    return SelectedViralReferences(
        target_species=bundle.target_species,
        target_taxon_id=bundle.target_taxon_id,
        collection=bundle.collection,
        genome_count=metadata["genome_count"],
        transcript_count=metadata["transcript_count"],
        protein_count=metadata["protein_count"],
        contexts=contexts,
        excluded_contexts=excluded_contexts,
        context_match=context_match,
        subsets=subsets,
        source_collection=source,
        **_paths(path),
    )


def _verified_existing_index(path, *, bundle, contexts, excluded_contexts, context_match, subsets):
    result = _index_result(
        path, bundle=bundle, contexts=contexts, excluded_contexts=excluded_contexts,
        context_match=context_match, subsets=subsets)
    required = (result.genome_fasta, result.transcript_fasta, result.protein_fasta,
                result.annotation_gtf, result.genome_table, result.transcript_table,
                path / _CHECKSUMS)
    if any(not item.is_file() for item in required):
        raise ValueError(f"Incomplete viral reference index: {path}")
    _panel_attr("_verify_checksums", _verify_checksums)(path)
    _verify_counts(result)
    return result


def _selected_abbreviations(contexts, excluded_contexts, context_match, subsets):
    """The inventory entries a context and subset selection resolves to."""
    coverage_fn = _panel_attr("viral_panel_coverage", viral_panel_coverage)
    inventory = coverage_fn(
        contexts=contexts or None, exclude_contexts=excluded_contexts or None,
        context_match=context_match, installed=False)
    if subsets:
        selected = list(viral_subset_abbreviations(subsets))
        inventory = inventory[inventory["abbreviation"].isin(selected)]
    return tuple(inventory["abbreviation"])


def _selected_genomes(installed, abbreviations):
    """The genome identifiers an installed collection carries for those entries.

    A collection names its genomes after the molecules it carries, which is not
    always the identifier the inventory lists first, so the installed table is
    what a selection resolves against.
    """
    rows = {row["abbreviation"]: row["genome_id"] for row in _read_table(installed.genome_table)}
    missing = [name for name in abbreviations if name not in rows]
    if missing:
        raise ValueError(
            f"The installed collection has no genome for {', '.join(missing[:5])}")
    return tuple(rows[name] for name in abbreviations)


def select_viral_references(
    *,
    contexts: Iterable[str] | None = None,
    exclude_contexts: Iterable[str] | None = None,
    context_match: str = "any",
    subsets: Iterable[str] | None = None,
    species: str | int | None = None,
    collection: ViralCollection | str | None = None,
    download_if_missing: bool = False,
    cache_root: str | PathLike[str] | None = None,
    force: bool = False,
    timeout: float | None = DOWNLOAD_TIMEOUT,
) -> ViralReferenceFiles:
    """Select reusable reference files by viral context or named subset.

    The current collection targets human analysis; future collections may
    target other species. Context membership is an association and never
    changes a FASTA record's accession-based identity. Repeated ``contexts``
    select their union by default or their intersection with
    ``context_match='all'``; excluded contexts are then removed. Excluding a
    context without naming one starts from every context. The source
    GenBank collection is cached once; selections reuse it rather than downloading the
    same reference for each context.

    The derived set carries the same genome, transcriptome and proteome layers
    as the collection, including its GTF. ``force=True`` rebuilds the selection from
    the collection, and also repairs the collection itself when ``download_if_missing``
    allows the network. A damaged selection, or a selection store that lost its
    marker, is rebuilt either way, since it is derived from local files; a path
    in the store's place that ORFdata didn't write is reported, never removed.
    Each rebuild is a new bundle, so the selection's directory changes, and
    replaced ones stay until :func:`prune_viral_references` removes them.
    """
    import datacache

    contexts = normalize_viral_contexts(contexts)
    excluded_contexts = normalize_viral_contexts(exclude_contexts)
    subsets = normalize_viral_subsets(subsets)
    if not contexts and not subsets and not excluded_contexts:
        raise ValueError("At least one viral context, subset or excluded context is required")
    if context_match not in ("any", "all"):
        raise ValueError("context_match must be 'any' or 'all'")
    bundle = _open_viral_references(
        species=species, collection=collection, download_if_missing=download_if_missing,
        cache_root=cache_root, force=force and download_if_missing, timeout=timeout)
    abbreviations = _selected_abbreviations(contexts, excluded_contexts, context_match, subsets)
    if not abbreviations:
        raise ValueError("No viral references match the selected contexts and subsets")
    genome_ids = _selected_genomes(bundle, abbreviations)
    selected = set(genome_ids)
    location = (cache_root, bundle.target_species, bundle.collection, contexts,
                excluded_contexts, context_match, subsets, genome_ids)
    identity = dict(bundle=bundle, contexts=contexts, excluded_contexts=excluded_contexts,
                    context_match=context_match, subsets=subsets)
    store_path = _index_path(*location)
    legacy = _index_path(*location, area=_LEGACY_SELECTIONS)

    if not force:
        inspected = datacache.inspect_materialization(store_path, verify_files=True)
        if inspected.status == "available":
            try:
                return _index_result(Path(inspected.bundle), **identity)
            except (OSError, ValueError):
                pass
        elif inspected.status == "missing" and _legacy_directory(legacy):
            try:
                return _verified_existing_index(legacy, **identity)
            except (OSError, ValueError):
                pass

    sources = {
        _GENOME_FASTA: {"path": str(bundle.genome_fasta)},
        _TRANSCRIPT_FASTA: {"path": str(bundle.transcript_fasta)},
        _PROTEIN_FASTA: {"path": str(bundle.protein_fasta)},
        _ANNOTATION_GTF: {"path": str(bundle.annotation_gtf)},
        _GENOME_TABLE: {"path": str(bundle.genome_table)},
        _TRANSCRIPT_TABLE: {"path": str(bundle.transcript_table)},
    }
    version = bundle_version(viral_collection(bundle.collection))
    transform = {
        "version": INDEX_SCHEMA,
        "options": {
            "bundle_version": version,
            "collection": bundle.collection,
            "target_species": bundle.target_species,
            "target_taxon_id": bundle.target_taxon_id,
            "contexts": list(contexts),
            "excluded_contexts": list(excluded_contexts),
            "context_match": context_match,
            "subsets": list(subsets),
            "genome_ids": list(genome_ids),
            "source_bundle": str(bundle.path),
        },
    }
    declared_outputs = {name: {} for name in _BASE_OUTPUTS}

    def build(source_paths, output_paths):
        staging = Path(output_paths[_METADATA]).parent
        transcript_table = Path(source_paths[_TRANSCRIPT_TABLE])
        genome_table = Path(source_paths[_GENOME_TABLE])
        transcripts = [row for row in _read_table(transcript_table)
                       if row["genome_id"] in selected]
        genome_count = _copy_fasta(Path(source_paths[_GENOME_FASTA]), staging / _GENOME_FASTA, selected)
        transcript_count = _copy_fasta(
            Path(source_paths[_TRANSCRIPT_FASTA]), staging / _TRANSCRIPT_FASTA,
            {row["transcript_id"] for row in transcripts})
        protein_count = _copy_fasta(
            Path(source_paths[_PROTEIN_FASTA]), staging / _PROTEIN_FASTA,
            {row["protein_id"] for row in transcripts})
        genome_rows = _copy_table(genome_table, staging / _GENOME_TABLE,
                                  "genome_id", selected)
        transcript_rows = _copy_table(transcript_table, staging / _TRANSCRIPT_TABLE,
                                      "genome_id", selected)
        _copy_gtf(Path(source_paths[_ANNOTATION_GTF]), staging / _ANNOTATION_GTF, selected)
        if (genome_count != genome_rows or genome_count != len(selected)
                or transcript_count != transcript_rows or protein_count != transcript_rows):
            raise ValueError("Viral reference index counts disagree")
        (staging / _METADATA).write_text(json.dumps({
            "schema": INDEX_SCHEMA,
            "bundle_version": version,
            "collection": bundle.collection,
            "target_species": bundle.target_species,
            "target_taxon_id": bundle.target_taxon_id,
            "contexts": list(contexts),
            "excluded_contexts": list(excluded_contexts),
            "context_match": context_match,
            "subsets": list(subsets),
            "genome_ids": list(genome_ids),
            "source_bundle": str(bundle.path),
            "genome_count": genome_count,
            "transcript_count": transcript_count,
            "protein_count": protein_count,
            "annotation_sources": dict(sorted(
                Counter(row["annotation_source"] for row in transcripts).items())),
        }, indent=2, sort_keys=True) + "\n", encoding="utf-8")
        (staging / "README.md").write_text(
            "# ORFdata viral reference index\n\n"
            f"Contexts ({context_match}): {', '.join(contexts) or 'all'}\n\n"
            f"Excluded contexts: {', '.join(excluded_contexts) or 'none'}\n\n"
            f"Named subsets: {', '.join(subsets) or 'none'}\n\n"
            f"Genome, transcriptome and proteome layers for {genome_count} of the "
            f"{bundle.genome_count} references in the `{bundle.collection}` collection, "
            f"version `{version}`, with the same "
            "identifiers and the matching GTF rows. Context, subset and collection membership "
            "are evidence associations and do not alter identity.\n",
            encoding="utf-8",
        )
        _write_checksums(staging)
        result = _index_result(staging, **identity)
        _verify_counts(result)

    paths = datacache.materialize(
        store_path,
        sources,
        transform=transform,
        outputs=declared_outputs,
        builder=build,
        force=True,
        verify_files=False,
        download_options={"show_progress": False},
    )
    return _index_result(Path(paths[_METADATA]).parent, **identity)


def viral_reference_summary(*, contexts=None, exclude_contexts=None, context_match="any",
                            subsets=None, species=None, collection=None,
                            cache_root=None):
    """Describe an installed collection, or one selection of it, without writing anything.

    The result is a plain dictionary: the collection's identity and cache
    path, its genome, transcriptome and proteome layers with their record
    counts, how many coding transcripts carry whole start and stop codons,
    which source annotated them, and which selected genomes have no annotated
    CDS feature at all.
    A context or subset selection narrows the counts to the matching genomes;
    it does not build a derived selection, which :func:`select_viral_references`
    does.
    """
    contexts = normalize_viral_contexts(contexts)
    excluded_contexts = normalize_viral_contexts(exclude_contexts)
    subsets = normalize_viral_subsets(subsets)
    if context_match not in ("any", "all"):
        raise ValueError("context_match must be 'any' or 'all'")
    bundle = _open_viral_references(species=species, collection=collection, cache_root=cache_root)
    metadata = _metadata(bundle.path, expected_schema=BUNDLE_SCHEMA)
    genomes = _read_table(bundle.genome_table)
    transcripts = _read_table(bundle.transcript_table)
    selected = bool(contexts or excluded_contexts or subsets)
    if selected:
        chosen = set(_selected_abbreviations(contexts, excluded_contexts, context_match, subsets))
        genomes = [row for row in genomes if row["abbreviation"] in chosen]
        carried = {row["genome_id"] for row in genomes}
        transcripts = [row for row in transcripts if row["genome_id"] in carried]
    counts = (len(genomes), len(transcripts), len(transcripts))
    return {
        "collection": bundle.collection,
        "bundle_version": bundle_version(viral_collection(bundle.collection)),
        "panel": bundle.panel,
        "target_species": bundle.target_species,
        "target_taxon_id": bundle.target_taxon_id,
        "retrieved": bundle.retrieved,
        "path": str(bundle.path),
        "selection": {
            "selected": selected,
            "contexts": list(contexts),
            "excluded_contexts": list(excluded_contexts),
            "context_match": context_match,
            "subsets": list(subsets),
        },
        "genome_count": counts[0],
        "transcript_count": counts[1],
        "protein_count": counts[2],
        "complete_transcript_count": sum(row["annotation_complete"] == "yes"
                                         for row in transcripts),
        # How the selected transcripts begin, and which ones the source says
        # the ribosome recodes rather than reading straight through.
        "initiations": dict(sorted(Counter(row["initiation"] for row in transcripts).items())),
        "non_canonical_starts": [row["transcript_id"] for row in transcripts
                                 if row["initiation"] == NON_CANONICAL_START],
        "recoded_transcripts": {row["transcript_id"]: row["recoding"]
                                for row in transcripts if row["recoding"]},
        # Which source annotated the selected transcripts.
        "annotation_sources": dict(sorted(
            Counter(row["annotation_source"] for row in transcripts).items())),
        # A source record can carry no CDS feature at all: its genome is still
        # selectable, but it contributes no transcript and no protein.
        "genomes_without_transcripts": [row["abbreviation"] for row in genomes
                                        if int(row["transcript_count"]) == 0],
        # Where filling that gap was tried and did not check out.
        "annotation_fill_skipped": {name: reason for name, reason
                                    in metadata.get("annotation_fill_skipped", {}).items()
                                    if any(row["abbreviation"] == name for row in genomes)},
        # Where each molecule came from, and any entry still carrying a record
        # that is not the alternate reference its inventory row names.
        "genome_sources": dict(sorted(Counter(row["genome_source"] for row in genomes).items())),
        "genomes_unlike_alternate": [row["abbreviation"] for row in genomes
                                     if row.get("alternate_sequence") == "differs"],
        "layers": [dict(layer.to_dict(), records=count)
                   for layer, count in zip(bundle.layers, counts, strict=True)],
    }


def viral_annotation_survey(*, contexts=None, exclude_contexts=None, context_match="any",
                            subsets=None, species=None, collection=None,
                            cache_root=None):
    """Say, genome by genome, how complete an installed collection's annotation is.

    A reference inventory is only as good as the submissions behind it, and
    those differ in how much of a genome they annotate: some name every gene,
    some leave the name in free text, some annotate no coding feature at all,
    and few annotate spliced products. This walks the installed collection and
    reports what each genome actually carries.

    Where a collection names an alternate source, that source's packaged ledger
    records how many coding features it publishes for the same entry, so a
    genome can be measured against it without fetching anything: ``shortfall``
    is how many more coding features the alternate publishes, and is only
    counted where the alternate publishes the identical molecule, so it is a
    difference of annotation and never of sequence. No gene list is built in,
    which is what keeps this true of any collection, species and source.
    """
    summary = viral_reference_summary(
        contexts=contexts, exclude_contexts=exclude_contexts, context_match=context_match,
        subsets=subsets, species=species, collection=collection, cache_root=cache_root)
    bundle = _open_viral_references(species=species, collection=collection, cache_root=cache_root)
    chosen = viral_collection(bundle.collection)
    ledger = (chosen.source_summary(chosen.alternate_source)
              if chosen.alternate_source else empty_ledger())
    genomes = _read_table(bundle.genome_table)
    if summary["selection"]["selected"]:
        wanted = {row["abbreviation"] for row in genomes} & set(_selected_abbreviations(
            normalize_viral_contexts(contexts), normalize_viral_contexts(exclude_contexts),
            context_match, normalize_viral_subsets(subsets)))
        genomes = [row for row in genomes if row["abbreviation"] in wanted]
    carried = {row["genome_id"] for row in genomes}
    transcripts = defaultdict(list)
    for row in _read_table(bundle.transcript_table):
        if row["genome_id"] in carried:
            transcripts[row["abbreviation"]].append(row)

    surveyed = []
    for genome in genomes:
        rows = transcripts.get(genome["abbreviation"], [])
        alternate = ledger_row(ledger, genome["abbreviation"])
        # Only an alternate publishing this very molecule can be compared: a
        # different molecule's feature count says nothing about this one.
        comparable = published(alternate) and genome["alternate_sequence"] == "same"
        surveyed.append({
            "abbreviation": genome["abbreviation"],
            "genome_id": genome["genome_id"],
            "genome_source": genome["genome_source"],
            "annotation_source": genome["annotation_source"],
            "transcripts": len(rows),
            "complete": sum(row["annotation_complete"] == "yes" for row in rows),
            # A reading frame the source does not close, whether or not it also
            # marks an end as running past the record.
            "incomplete": sum(row["annotation_complete"] != "yes" for row in rows),
            "partial_ends": sum(bool(row["partial"]) for row in rows),
            # A gene whose name is only in free-text prose cannot be looked up.
            "unnamed_genes": sum(not row["gene"] for row in rows),
            "spliced": sum(int(row["exon_count"]) > 1 for row in rows),
            "non_canonical_starts": sum(row["initiation"] == NON_CANONICAL_START for row in rows),
            "recoded": sum(bool(row["recoding"]) for row in rows),
            "alternate_source": genome["alternate_source"],
            "alternate_features": int(alternate["coding_features"]) if comparable else None,
            "shortfall": max(int(alternate["coding_features"]) - len(rows), 0)
            if comparable else None,
        })
    return dict(summary, genomes=surveyed, totals={
        "genomes": len(surveyed),
        "genomes_fully_annotated": sum(
            row["transcripts"] > 0 and row["incomplete"] == 0 and row["unnamed_genes"] == 0
            and not row["shortfall"] for row in surveyed),
        "genomes_with_unnamed_genes": sum(bool(row["unnamed_genes"]) for row in surveyed),
        "genomes_with_incomplete_transcripts": sum(bool(row["incomplete"])
                                                   for row in surveyed),
        "genomes_with_spliced_transcripts": sum(bool(row["spliced"]) for row in surveyed),
        "genomes_behind_alternate": sum(bool(row["shortfall"]) for row in surveyed),
        "coding_features_behind_alternate": sum(row["shortfall"] or 0 for row in surveyed),
    })


def viral_reference_context(reference_set: ViralReferenceFiles):
    """The :class:`ReferenceContext` that declares what :func:`viral_genome` opens.

    A PyEnsembl genome over viral contigs carries no species, so consumers that
    check a host reference against the analysis (vaxrank's ``reference_context``)
    need it stated. The context names the collection's *target* species, the
    analysis the set is for; it asserts no source host. It validates against the
    genome ``viral_genome(reference_set)`` returns.
    """
    from .reference import ReferenceContext

    collection = viral_collection(reference_set.collection)
    return ReferenceContext(
        taxon_id=reference_set.target_taxon_id,
        species=canonical_species(reference_set.target_species),
        genome_build=f"{collection.panel}-viral",
        annotation_name=f"orfdata-{collection.name}",
        annotation_version=bundle_version(collection))


def viral_genome(
    reference_set: ViralReferenceFiles,
    *,
    cache_root: str | PathLike[str] | None = None,
    rebuild: bool = False,
):
    """Open viral reference files as a PyEnsembl genome of coding transcripts.

    The GTF, transcript FASTA and protein FASTA of the set are indexed into a
    PyEnsembl database kept beside the cache, never inside the checksummed
    reference directory. varcode, isovar, topiary and vaxrank take the result
    wherever they take a PyEnsembl genome, so a variant called on a viral
    contig gets its coding effect from the source CDS annotation, including a
    non-standard genetic code declared by the source record.
    """
    if not isinstance(reference_set, ViralReferenceFiles):
        raise TypeError("viral_genome needs ViralReferenceFiles")
    from pyensembl import Genome

    collection = viral_collection(reference_set.collection)
    version = bundle_version(collection)
    # Each published bundle has its own directory, so its index is never one
    # built from a bundle it replaced.
    index = _annotation_index(cache_root, collection, reference_set.path)
    if rebuild:
        shutil.rmtree(index, ignore_errors=True)
    genome = Genome(
        reference_name=f"{collection.panel}-viral",
        annotation_name=f"orfdata-{collection.name}",
        annotation_version=version,
        gtf_path_or_url=str(Path(reference_set.annotation_gtf).absolute()),
        transcript_fasta_paths_or_urls=[str(Path(reference_set.transcript_fasta).absolute())],
        protein_fasta_paths_or_urls=[str(Path(reference_set.protein_fasta).absolute())],
        genome_fasta_path_or_url=str(Path(reference_set.genome_fasta).absolute()),
        cache_directory_path=str(index),
    )
    genome.index()  # Local files only; done once.
    return genome
