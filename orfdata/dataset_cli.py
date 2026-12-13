"""Discover, download, inspect and query quantitative datasets."""

import sqlite3
import sys
from contextlib import redirect_stdout

from . import data_resources
from .cli_output import manifest_summary, print_fields, print_record_stream, print_result
from .cli_parser import UsageError, parse_source_paths
from .command_parsers import datasets_parser
from .datasets import DATASET_ASSET, DatasetRegistry, SearchReferenceSelectionError
from .downloads import normalize_status
from .reference import ScopedTarget
from .registry import load_registry


def _reference(references, key, option):
    """The dataset reference ``option`` names, or a usage error listing the dataset's references."""
    if key not in references:
        raise UsageError(f"{option} {key!r} is not a reference of this dataset; choose from "
                         f"{', '.join(references)}")
    return references[key]


def _check_query(registry, args, parser):
    """The dataset's references, after checking the query or pairs options its manifest settles.

    This needs only the registered manifest, so a command-line mistake exits 2
    whether or not the dataset is installed.
    """
    references = {r.key: r for r in registry.info(args.name, args.version).references}
    if args.reference is not None:
        _reference(references, args.reference, "--reference")
    if args.command == "pairs":
        for side in ("left", "right"):
            values = [getattr(args, f"{side}_{field}") for field in ("target", "kind", "namespace", "reference")]
            if any(values) and not all(values):
                parser.error(f"{side.title()} target queries require --{side}-target, --{side}-kind, "
                             f"--{side}-namespace and --{side}-reference")
            if values[3] is not None:
                _reference(references, values[3], f"--{side}-reference")
        return references
    if any((args.target, args.kind, args.namespace)) and not all((args.target, args.kind, args.namespace,
                                                                   args.reference)):
        parser.error("Target queries require --target, --kind, --namespace and --reference")
    if args.mapped and not args.target:
        parser.error("--mapped requires an exact target and reference")
    if not args.mapped and (args.mapping_status or args.require_sequence):
        parser.error("Mapping filters require --mapped")
    return references


_PAIR_COLUMNS = (
    ("PAIR", "pairing.pair_id"),
    ("BASIS", "pairing.basis"),
    ("TEMPORAL", "pairing.temporal_relation"),
    ("RELATION", "target_relation.relation"),
    ("LEFT REF", "target_relation.left.reference"),
    ("LEFT", "target_relation.left.identifier"),
    ("RIGHT REF", "target_relation.right.reference"),
    ("RIGHT", "target_relation.right.identifier"),
)
_MEASUREMENT_COLUMNS = (
    ("REF", "target.reference"),
    ("TARGET", "target.identifier"),
    ("SAMPLE", "sample_id"),
    ("QUANTITY", "quantity"),
    ("VALUE", "value"),
    ("UNIT", "unit"),
    ("SCALE", "scale"),
    ("STATUS", "status"),
)


def _handle_list(registry, args):
    return [
        m.to_dict()
        for m in registry.list(species=args.species, taxon_id=args.taxon_id, assay=args.assay)
    ]


def _handle_info(registry, args):
    result = registry.info(args.name, args.version).to_dict()
    result["download"] = registry.download_metadata(args.name, args.version)
    return result


def _handle_references(registry, args):
    return [spec.to_dict() for spec in registry.search_references(args.name, args.version)]


def _handle_inspect_reference(registry, args):
    inspected = registry.inspect_reference(
        args.name, args.version, reference=args.reference, asset_id=args.asset
    )
    return dict(
        status=normalize_status(inspected.status),
        datacache_status=inspected.status,
        path=str(inspected.path),
        error=str(inspected.error) if inspected.error else None,
    )


def _handle_download_reference(registry, args):
    from .download_cli import fetch_dataset_reference

    with redirect_stdout(sys.stderr):
        asset_id, fetched = fetch_dataset_reference(args, registry=registry)
    return {asset_id: fetched["path"]}


def _handle_query_reference(registry, args):
    reference = registry.open_reference(
        args.name, args.version, reference=args.reference, asset_id=args.asset
    )
    target = ScopedTarget(
        reference.reference, args.kind, args.target, args.namespace or reference.spec.namespace
    )
    result = dict(source=reference.spec.to_dict(), membership=reference.membership(target).to_dict())
    if args.json:
        return result
    membership = result["membership"]
    return dict(
        target=args.target,
        namespace=target.namespace,
        status=membership["status"],
        reason=membership["reason"],
        reference=target.reference.key,
        source_asset=reference.spec.source.asset_id,
    )


def _handle_inspect(registry, args):
    inspect = registry.inspect_build if args.built else registry.inspect
    inspected = inspect(args.name, args.version)
    result = dict(
        status=normalize_status(inspected.status),
        datacache_status=inspected.status,
        path=str(inspected.path),
        error=str(inspected.error) if inspected.error else None,
    )
    if args.built or not registry.published(args.name, args.version):
        result.update(origin="source_build", verified=inspected.verified)
    return result


def _handle_download(registry, args):
    paths = parse_source_paths(args.source_path)
    registry.require_published(args.name, args.version)
    with redirect_stdout(sys.stderr):
        fetched = data_resources.fetch_data(
            args.name,
            kind="dataset",
            version=args.version,
            cache_root=args.cache_root,
            force=args.force,
            source_paths=paths,
            timeout=args.timeout,
            show_progress=not args.quiet,
            resume=args.resume,
            options={"registry": registry},
        )
    inspected = registry.inspect(args.name, args.version, verify_files=False)
    asset_path = (
        inspected.files[DATASET_ASSET].path
        if inspected.files and DATASET_ASSET in inspected.files
        else fetched["path"]
    )
    return {DATASET_ASSET: str(asset_path)}


def _handle_build(registry, args):
    sources = parse_source_paths(args.source_path)
    with redirect_stdout(sys.stderr):
        data_resources.fetch_data(
            args.name,
            kind="dataset",
            version=args.version,
            cache_root=args.cache_root,
            force=args.force,
            source_paths=sources,
            timeout=args.timeout,
            show_progress=not args.quiet,
            resume=args.resume,
            options={"registry": registry, "build": True},
        )
    dataset = registry.open_build(args.name, args.version, verify_files=False)
    return dict(
        path=str(dataset.path),
        counts=dataset.counts,
        dataset_id=dataset.manifest.dataset_id,
        version=dataset.manifest.version,
    )


def _handle_pairs(registry, args, parser):
    references = _check_query(registry, args, parser)
    open_dataset = registry.open_build if args.built else registry.open
    dataset = open_dataset(args.name, args.version)
    selections = {}
    for side in ("left", "right"):
        identifier, kind, namespace, reference = (
            getattr(args, f"{side}_{field}") for field in ("target", "kind", "namespace", "reference")
        )
        if identifier:
            selections[f"{side}_target"] = ScopedTarget(references[reference], kind, identifier, namespace)
        selections[f"{side}_filters"] = {
            field: getattr(args, f"{side}_{field}")
            for field in ("quantity", "status", "unit", "scale", "log_base")
            if getattr(args, f"{side}_{field}") is not None
        }
    matches = dataset.matched_measurements(
        allowed_bases=args.basis,
        allowed_temporal=args.temporal or ["concurrent"],
        reference=args.reference,
        pair_ids=args.pair_id,
        relation_ids=args.relation_id,
        **selections,
    )
    print_record_stream(
        (match.to_table_row() for match in matches),
        format=args.format,
        limit=args.limit,
        columns=_PAIR_COLUMNS,
    )


def _handle_query(registry, args, parser):
    references = _check_query(registry, args, parser)
    open_dataset = registry.open_build if args.built else registry.open
    dataset = open_dataset(args.name, args.version)
    target = (
        ScopedTarget(references[args.reference], args.kind, args.target, args.namespace)
        if args.target
        else None
    )
    filters = dict(
        sample_id=args.sample,
        assay_id=args.assay_id,
        quantity=args.quantity,
        status=args.status,
        unit=args.unit,
        scale=args.scale,
        log_base=args.log_base,
    )
    if args.mapped:
        assert target is not None
        measurements = dataset.mapped_measurements(
            target,
            mapping_statuses=args.mapping_status or ["unique"],
            require_sequence=args.require_sequence,
            **filters,
        )
        columns = tuple((label, "measurement." + path) for label, path in _MEASUREMENT_COLUMNS) + (
            ("MAPPING", "attribution"),
        )
        if args.format == "table":
            print_fields(
                dict(
                    requested_target=target.identifier,
                    namespace=target.namespace,
                    requested_reference=target.reference.key,
                )
            )
            print("Values retain their original targets; group membership supplies context only.\n")
    else:
        measurements = dataset.measurements(target=target, reference=args.reference, **filters)
        columns = _MEASUREMENT_COLUMNS
    print_record_stream(
        (measurement.to_dict() for measurement in measurements),
        format=args.format,
        limit=args.limit,
        columns=columns,
    )


_RESULT_HANDLERS = {
    "list": _handle_list,
    "info": _handle_info,
    "references": _handle_references,
    "inspect-reference": _handle_inspect_reference,
    "download-reference": _handle_download_reference,
    "query-reference": _handle_query_reference,
    "inspect": _handle_inspect,
    "download": _handle_download,
    "build": _handle_build,
}

_STREAM_HANDLERS = {
    "pairs": _handle_pairs,
    "query": _handle_query,
}


def _emit_result(args, result):
    columns = (
        ("dataset_id", "version", "assay_kinds")
        if args.command == "list"
        else ("source.asset_id", "namespace", "reference.species", "reference.genome_build")
    )
    if args.command == "info" and not args.json:
        result = dict(manifest_summary(result), download=result["download"])
    print_result(result, json_output=args.json, columns=columns, limit=getattr(args, "limit", 25))
    if args.command in ("info", "query-reference") and not args.json:
        print("\nUse --json for full source, reference, and provenance metadata.")
    if not args.json and args.command == "list":
        print("\nDetails: orfdata datasets info NAME\nInstall: orfdata data fetch NAME")


def run(argv=None, prog=None):
    """Run the ``orfdata datasets`` command line."""
    parser = datasets_parser(prog)
    args = parser.parse_args(argv)
    try:
        registry = load_registry(DatasetRegistry, args.registry, cache_root=args.cache_root)
        result_handler = _RESULT_HANDLERS.get(args.command)
        if result_handler is not None:
            _emit_result(args, result_handler(registry, args))
        else:
            stream_handler = _STREAM_HANDLERS.get(args.command, _handle_query)
            stream_handler(registry, args, parser)
    except SearchReferenceSelectionError as exc:
        parser.fail(UsageError(str(exc)))
    except (ValueError, OSError, ImportError, RuntimeError, sqlite3.Error) as exc:
        parser.fail(exc)
