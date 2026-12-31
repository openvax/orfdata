# PYTHON_ARGCOMPLETE_OK
"""The ``orfdata`` command: its command guide, dispatch to each command, and the ``query`` and ``setup`` commands.

Importing this module is cheap, because the shell's Tab key runs it up to
argcomplete on every press: commands import pandas, DataCache and the data
modules only when they run.
"""

import csv
import json
import os
import re
import sys
import warnings
from collections.abc import Callable
from contextlib import redirect_stdout
from dataclasses import dataclass
from importlib import import_module
from typing import Any

import argcomplete

from .cli_parser import ArgumentParser, UsageError
from .command_parsers import (
    catalogs_parser,
    chains_parser,
    data_parser,
    datasets_parser,
    genomes_parser,
    initiation_parser,
    lift_parser,
    proteome_parser,
    query_parser,
    setup_parser,
    translation_parser,
    viral_parser,
)
from .evidence import MS, RiboSeq, evidence_rule


@dataclass(frozen=True)
class Command:
    """One top-level ``orfdata`` command: its line in the command guide, the function that runs it, and its parser.

    Attributes
    ----------
    description : str
        What the command guide says the command does.
    function : str or None
        ``"module:name"`` of the function that runs the command, called as
        ``function(argv, prog=...)`` with the arguments after the command name.
        It is imported only when the command runs, so the guide and the other
        commands never load it. None for ``help``, which :func:`run` answers
        itself.
    parser : callable or None
        Builds the parser ``function`` parses its arguments with, called as
        ``parser(prog=...)``; tab completion reads it. None for ``help``.
    """

    description: str
    function: str | None = None
    parser: Callable[..., ArgumentParser] | None = None

    def load(self):
        """Import and return the function that runs this command.

        Returns
        -------
        callable
            Takes the command's own arguments and ``prog``.

        Raises
        ------
        ValueError
            If the command has no function of its own, as for ``help``.
        """
        if self.function is None:
            raise ValueError("This command is answered by orfdata.cli.run itself")
        module, name = self.function.split(":")
        return getattr(import_module(module), name)


# Every top-level command, in the command guide's order. Adding one here lists it and runs it.
COMMAND_TABLE = {
    "data": Command("Find, inspect and download data",
                    "orfdata.download_cli:run", data_parser),
    "query": Command("Find ORFs and export catalogue records", "orfdata.cli:query", query_parser),
    "initiation": Command(
        "Score translation initiation site (TIS) candidates",
        "orfdata.cli:initiation",
        initiation_parser,
    ),
    "translation-efficiency": Command("Train translation efficiency models or predict and query scores",
                           "orfdata.cli:translation", translation_parser),
    "catalogs": Command("Manage optional ORF catalogues", "orfdata.catalog_cli:run", catalogs_parser),
    "datasets": Command("Manage and query quantitative RNA/protein datasets", "orfdata.dataset_cli:run",
                        datasets_parser),
    "proteome": Command("Build a reference proteome and export FASTA", "orfdata.proteome_cli:run", proteome_parser),
    "viral": Command("Inspect viral coverage, subsets and installed layers", "orfdata.viral_cli:run",
                     viral_parser),
    "setup": Command("Install catalogues and references by species", "orfdata.cli:setup",
                     setup_parser),
    "genomes": Command("Manage pinned genome annotations", "orfdata.genomes_cli:run", genomes_parser),
    "chains": Command("List and download assembly mapping files", "orfdata.liftover_cli:chains", chains_parser),
    "lift": Command("Map an ORF catalogue to another genome assembly", "orfdata.liftover_cli:lift", lift_parser),
    "help": Command("Show help for a command"),
}
# Other names a command answers to; its help and errors name it as typed.
COMMAND_ALIASES = {"download": "data", "downloads": "data"}
# Each command's guide line by name, as before COMMAND_TABLE existed.
COMMANDS = {name: command.description for name, command in COMMAND_TABLE.items()}
# Release in which deprecated CLI compatibility aliases and root-query fallback will be removed.
CLI_REMOVAL_VERSION = "1.0.0"
ROOT_QUERY_REMOVAL_VERSION = CLI_REMOVAL_VERSION


def command_guide(prog="orfdata", *, parsers=None):
    """Return the parser whose help is the ``orfdata`` command guide.

    It lists every command in :data:`COMMAND_TABLE`, and parses nothing else:
    :func:`run` uses it to print the guide and to report an unknown command.

    Parameters
    ----------
    prog : str, optional
        The program name the guide shows, ``orfdata`` by default.
    parsers : dict, optional
        Parsers to put under the guide by command name or alias, in place of
        the empty ones it lists, as :func:`completion_parser` does so tab
        completion reaches a command's options. The guide's help is the same.

    Returns
    -------
    ArgumentParser
        Its ``print_help()`` prints the guide; its ``error()`` exits with
        status 2.
    """
    parser = ArgumentParser(
        prog=prog, description="ORFdata: discover reference data, query ORFs, and build proteomes.",
        epilog=f"  {prog} data list                 See what can be downloaded or built\n"
               f"  {prog} data status               See what is available locally\n"
               f"  {prog} data info NAME            Inspect a resource before fetching it\n"
               f"  {prog} help COMMAND              Find subcommands and options\n\n"
               "Use --json for machine-readable output.\n"
               "'download' and 'downloads' are deprecated aliases for 'data' (removed in 1.0.0).\n"
               "Documentation: https://openvax.github.io/orfdata/")
    parser.add_argument("--version", action="store_true", help="Show the installed version")
    commands = parser.add_subparsers()
    for name, command in COMMAND_TABLE.items():
        commands.add_parser(name, help=command.description)
    # Only tab completion reads this: run() answers 'help COMMAND' itself.
    commands.choices["help"].add_argument("command", nargs="?", metavar="COMMAND",
                                          choices=[name for name in COMMAND_TABLE if name != "help"])
    commands.choices.update(parsers or {})
    return parser


def completion_words(environ=None):
    """Return the words typed after the program name and before the cursor, from a tab-completion request.

    Parameters
    ----------
    environ : mapping, optional
        The environment argcomplete's shell hook sets, with ``COMP_LINE``,
        ``COMP_POINT`` and ``_ARGCOMPLETE``; :data:`os.environ` by default.

    Returns
    -------
    list of str
        The complete words, without the program name and without the word
        being completed.
    """
    environ = os.environ if environ is None else environ
    words = argcomplete.split_line(environ["COMP_LINE"], int(environ["COMP_POINT"]))[3]
    # _ARGCOMPLETE is where the program's own arguments start: 1 for 'orfdata', 3 for 'python -m orfdata.cli'.
    return words[int(environ["_ARGCOMPLETE"]):]


def completion_parser(words, prog="orfdata"):
    """Return the parser tab completion reads: the command guide, with the typed command's parser under it.

    Only the command named in ``words`` gets its parser built, so a Tab press
    builds one command's options at most, and imports none of the modules that
    run commands.

    Parameters
    ----------
    words : list of str
        The words already typed after the program name, as
        :func:`completion_words` returns them.
    prog : str, optional
        The program name, ``orfdata`` by default.

    Returns
    -------
    ArgumentParser
        Completes command names, and the options and subcommands of the
        command in ``words``, aliases included.
    """
    name = next((word for word in words if not word.startswith("-")), None)
    command = COMMAND_TABLE.get(COMMAND_ALIASES.get(name, name))
    if command is None or command.parser is None:
        return command_guide(prog)
    return command_guide(prog, parsers={name: command.parser(prog=f"{prog} {name}")})


def run(argv=None, prog=None, *, catalog_loader=None):
    """Run the ``orfdata`` command line: the command guide, ``--version``, or one command.

    ``help COMMAND`` shows that command's help. A command named in
    :data:`COMMAND_TABLE` or :data:`COMMAND_ALIASES` runs with the arguments
    after its name. Arguments that start with an option, such as
    ``--gene TP53``, still fall through to ``query`` with a deprecation
    warning until :data:`ROOT_QUERY_REMOVAL_VERSION`. When the shell's Tab key
    runs it, through argcomplete, it prints the completions and exits instead.

    Parameters
    ----------
    argv : list of str, optional
        The arguments after the program name; ``sys.argv[1:]`` by default.
    prog : str, optional
        The program name that help and errors show, ``orfdata`` by default.
    catalog_loader : callable, optional
        What ``query`` opens catalogues with, as in :func:`query`; other
        commands don't use it. None means :func:`~orfdata.load_catalog`.

    Returns
    -------
    object
        What the command's function returns; None for the guide and
        ``--version``.

    Raises
    ------
    SystemExit
        With status 2 for an unknown command, and however the command exits.
    """
    argv = list(sys.argv[1:] if argv is None else argv)
    prog = prog or "orfdata"
    if "_ARGCOMPLETE" in os.environ:  # A Tab press: argcomplete prints the completions and exits.
        argcomplete.autocomplete(completion_parser(completion_words(), prog))
    if argv[:1] == ["help"]:
        argv = argv[1:] + ["--help"]
    if not argv or argv in (["--help"], ["-h"]):
        command_guide(prog).print_help()
        return
    if argv == ["--version"]:
        from .version import __version__

        print(f"orfdata {__version__}")
        return
    name, arguments = argv[0], argv[1:]
    if name.startswith("-"):
        message = (
            f"Running '{prog} {name} ...' without the 'query' subcommand is deprecated "
            f"and will be removed in orfdata {ROOT_QUERY_REMOVAL_VERSION}; "
            f"use '{prog} query ...' instead."
        )
        warnings.warn(message, DeprecationWarning, stacklevel=2)
        print(f"{prog}: warning: {message}", file=sys.stderr)
        return query(argv, prog + " query", catalog_loader=catalog_loader)
    if name == "query":  # The one command that takes a catalogue loader.
        return query(arguments, prog + " query", catalog_loader=catalog_loader)
    canonical = COMMAND_ALIASES.get(name)
    if canonical is not None:
        message = (
            f"Running '{prog} {name} ...' is deprecated and will be removed in "
            f"orfdata {CLI_REMOVAL_VERSION}; use '{prog} {canonical} ...' instead."
        )
        warnings.warn(message, DeprecationWarning, stacklevel=2)
        print(f"{prog}: warning: {message}", file=sys.stderr)
        command = COMMAND_TABLE[canonical]
    else:
        command = COMMAND_TABLE.get(name)
    if command is None or command.function is None:
        command_guide(prog).error(f"Unknown command {name!r}")  # Exits with status 2.
        raise SystemExit(2)
    return command.load()(arguments, prog=f"{prog} {name}")


def translation(argv=None, prog="orfdata translation-efficiency"):
    """Inspect spliced mRNA features or retrieve predicted translation efficiency."""
    from dataclasses import asdict

    from .cli_output import print_result

    parser = translation_parser(prog)
    args = parser.parse_args(argv)
    from . import translation_efficiency as predictions

    try:
        if args.action == "list":
            result = predictions.translation_releases()
        elif args.action == "query":
            table = predictions.load_translation_table(
                species=args.species, assembly=args.assembly, ensembl_release=args.release,
                path=args.path, download=args.download, cache_root=args.cache_root,
                include_tissues=args.tissues,
            )
            result = (
                table.canonical(args.canonical)
                if args.canonical
                else table.lookup(args.transcript_id)
            )
        elif args.action == "download-training":
            directory = predictions.download_translation_efficiency_training_data(
                args.species, cache_root=args.cache_root
            )
            result = dict(species=args.species, directory=str(directory))
        elif args.action == "train":
            model = predictions.train_simple_translation_efficiency(
                args.species, cache_root=args.cache_root, force=args.force
            )
            result = dict(
                species=model.species,
                model=model.name,
                model_version=model.model_version,
                training_revision=model.training_revision,
                tissues=sum(len(predictions.ribonn_tissues(sp)) for sp in model.training_species),
                path=str(
                    predictions.simple_translation_efficiency_path(
                        args.species, cache_root=args.cache_root
                    )
                ),
            )
        elif args.action == "features":
            tx = predictions.spliced_transcript(args.utr5, args.cds, args.utr3)
            result = asdict(predictions.translation_features(tx, fold=args.fold))
        else:
            model, weights = args.model, args.weights
            if args.download_weights:
                if model == "ribonn":
                    weights = predictions.download_ribonn_weights(cache_root=args.cache_root)
                else:
                    group = ("human", "mouse") if model == "joint" else args.species
                    model = predictions.load_simple_translation_efficiency(
                        group, cache_root=args.cache_root, download=True
                    )
            result = predictions.predict_translation_efficiency(
                args.utr5,
                args.cds,
                args.utr3,
                species=args.species,
                weights=weights,
                device=args.device,
                model=model,
                cache_root=args.cache_root,
            ).to_dict()
    except (KeyError, ValueError, OSError, ImportError, RuntimeError) as error:
        parser.fail(error)
        return
    print_result(result, json_output=args.json,
                 columns=("species", "assembly", "ensembl_release", "version", "transcripts", "scored"))


def initiation(argv=None, prog="orfdata initiation"):
    """Predict single-site Noderer/TITER translation initiation site (TIS) scores or assess a transcript."""
    from dataclasses import asdict

    from .initiation_context import predict_initiation_efficiency

    parser = initiation_parser(prog)
    args = parser.parse_args(argv)
    use_titer = args.titer or args.titer_weights_dir is not None or args.titer_download
    if args.start_offset is not None:
        if (
            args.cds_start is not None
            or args.cds_end is not None
            or args.table != 1
            or args.five_prime_complete
            or args.include_near_cognate
            or args.titer_affects_selection
        ):
            parser.error(
                "Transcript-wide options (--cds-start, --cds-end, --table, "
                "--five-prime-complete, --include-near-cognate, --titer-affects-selection) "
                "require omitting START_OFFSET"
            )
            return
        try:
            score = predict_initiation_efficiency(args.sequence, args.start_offset)
        except ValueError as error:
            parser.error(str(error))
            return
        titer_pred = None
        if use_titer:
            from .translation_initiation.titer import predict_titer_context

            try:
                titer_pred = predict_titer_context(
                    args.sequence,
                    args.start_offset,
                    weights_dir=args.titer_weights_dir,
                    download=args.titer_download,
                )
            except FileNotFoundError as error:
                parser.fail(f"{error} Use --titer-weights-dir DIR or explicitly allow --titer-download.")
                return
            except (ValueError, OSError, ImportError) as error:
                parser.fail(error)
                return
        if args.json:
            payload = asdict(score) if score else {"efficiency": None}
            if use_titer:
                payload["titer"] = titer_pred.to_dict() if titer_pred is not None else None
            print(json.dumps(payload))
        else:
            if score is None:
                print("Unscored. Requires six upstream bases, AUG and two downstream bases without ambiguity.")
            else:
                print(
                    f"Model prediction ({score.model}): {score.efficiency} relative reporter units "
                    f"(95% CI {score.lower_bound}–{score.upper_bound}); reporter model, not experimental proof"
                )
            if use_titer:
                if titer_pred is None:
                    print("titer_context  Unscored. Requires 100 upstream bases, AUG and 100 downstream bases without ambiguity.")
                else:
                    print(
                        f"Model prediction ({titer_pred.model}): {titer_pred.sequence_score:.6f} "
                        f"mean context score ({titer_pred.model_count} models, "
                        f"range {titer_pred.min_score:.4f}–{titer_pred.max_score:.4f}); experimental sequence model"
                    )
        return

    from .translation_initiation import format_initiation_summary, predict_start_sites

    if args.titer_affects_selection and not use_titer:
        parser.error("--titer-affects-selection requires --titer, --titer-weights-dir or --titer-download")
        return

    extra_scorers = ()
    if use_titer:
        from .translation_initiation.titer import titer_site_scorer

        try:
            extra_scorers = (
                titer_site_scorer(
                    weights_dir=args.titer_weights_dir,
                    download=args.titer_download,
                    affects_selection=args.titer_affects_selection,
                ),
            )
        except FileNotFoundError as error:
            parser.fail(f"{error} Use --titer-weights-dir DIR or explicitly allow --titer-download.")
            return
        except (ValueError, OSError, ImportError) as error:
            parser.fail(error)
            return

    try:
        assessment = predict_start_sites(
            args.sequence,
            cds_start=args.cds_start,
            cds_end=args.cds_end,
            translation_table=args.table,
            five_prime_complete=True if args.five_prime_complete else None,
            extra_scorers=extra_scorers,
        )
    except ValueError as error:
        parser.error(str(error))
        return
    if args.json:
        print(json.dumps(assessment.to_dict(), indent=2))
        return
    print(format_initiation_summary(assessment))
    print()
    print(assessment.format_table(limit=args.limit, include_near_cognate=args.include_near_cognate))


def query(argv=None, prog="orfdata query", *, catalog_loader=None):
    """Run the ``query`` command on its own, under ``prog``.

    Another tool can expose ORF queries as one of its commands with its own catalogue loader. Its help,
    errors and examples name ``prog``, and exit statuses follow :func:`run`. Any ``catalog_loader`` other
    than :func:`~orfdata.load_catalog`, which None stands for, reads one catalogue, so ``--species`` is not
    offered.
    """
    from .catalog import load_catalog

    argv = list(sys.argv[1:] if argv is None else argv)
    catalog_loader = load_catalog if catalog_loader is None else catalog_loader
    parser = query_parser(prog, species=catalog_loader is load_catalog)
    args = parser.parse_args(argv)
    return _query(args, parser, catalog_loader)


def setup(argv=None, prog="orfdata setup"):
    """Run the ``setup`` command: install a species' catalogues, chains and default reference collections.

    Parameters
    ----------
    argv : list of str, optional
        The command's arguments, such as ``["--species", "human"]``;
        ``sys.argv[1:]`` by default.
    prog : str, optional
        The program name that help and errors show.

    Raises
    ------
    SystemExit
        With status 2 when the arguments don't parse, and 1 when the species
        is unknown or anything failed to install; what did install is still
        reported first.
    """
    from .cli_output import print_result
    from .install import InstallError, install_species

    parser = setup_parser(prog)
    args = parser.parse_args(argv)
    try:
        with redirect_stdout(sys.stderr):
            result = install_species(args.species, accept_terms=args.accept_terms, force=args.force,
                                     cache_root=args.cache_root, timeout=args.timeout, catalogs=args.catalogs,
                                     collections=args.collections, resume=args.resume)
    except InstallError as error:  # What did install is still reported.
        print_result(error.result, json_output=args.json)
        parser.exit(1, f"{parser.prog}: error: {error}\n")
    except (ValueError, OSError, ImportError, RuntimeError) as error:
        parser.fail(error)
    print_result(result, json_output=args.json)


def _rule(args, method, flag, *, default=None):
    """The evidence rule from the Ribo-seq/MS requirements, or from ``method`` (set with ``flag``).

    Without requirements, ``method`` (or ``default``) and the --require-* options
    give the rule; ``"all"`` selects every ORF.
    """
    ribo = args.min_ribo_seq_studies is not None
    ms = args.min_ms_peptides is not None or args.ms_methods is not None
    if args.either and not (ribo and ms):
        raise UsageError("--either needs both --min-ribo-seq-studies and an MS requirement")
    if not (ribo or ms):
        method = default if method is None else method
        if method in (None, "all") and (args.require_unique or args.require_reviewed or args.require_resolved):
            raise UsageError(f"--require-unique, --require-reviewed and --require-resolved need {flag} "
                             "or a Ribo-seq/MS requirement")
        try:
            return evidence_rule(None if method == "all" else method, require_unique=args.require_unique,
                                 require_reviewed=args.require_reviewed, require_resolved=args.require_resolved)
        except ValueError as error:  # The evidence name and --require-* options don't combine.
            raise UsageError(str(error)) from error
    if method is not None:
        raise UsageError(f"Use {flag} or the Ribo-seq/MS requirements, not both")
    if not ms and (args.require_unique or args.require_reviewed):
        raise UsageError("--require-unique and --require-reviewed need an MS requirement")
    try:  # Values the rules reject, such as an unknown MS kind, are command-line mistakes.
        rules: list[RiboSeq | MS] = (
            [RiboSeq(args.min_ribo_seq_studies, resolved=args.require_resolved)] if ribo else []
        )
        if ms:
            rules.append(MS(1 if args.min_ms_peptides is None else args.min_ms_peptides,
                            unique=args.require_unique, reviewed=args.require_reviewed,
                            resolved=args.require_resolved,
                            methods=args.ms_methods.split(",") if args.ms_methods is not None else None))
    except ValueError as error:
        raise UsageError(str(error)) from error
    if len(rules) == 1:
        return rules[0]
    return rules[0] | rules[1] if args.either else rules[0] & rules[1]


_TSV_BASE_FIELDS = (
    "orf_id",
    "gene_id",
    "gene_name",
    "transcript_id",
    "genome_build",
    "taxon_id",
    "species",
    "translation_table",
    "source",
    "contig",
    "strand",
    "biotype",
    "protein_sequence",
    "coding_blocks_json",
    "ribosome_studies_json",
    "peptides_json",
    "initiation_context_json",
)
_TSV_PROVENANCE_FIELDS = ("members", "liftover", "lifted_from", "reference_mapping")


def _validate_query_args(args, parser):
    """Validate mutually constrained CLI options for ``orfdata query``."""
    if args.region and args.position:
        parser.error("Choose --region or --position")
    if args.position and args.format not in ("table", "json"):
        parser.error("--position requires --format json")
    if (args.region or args.position) and not args.genome_build:
        parser.error("--region and --position require --genome-build")
    if (args.ref is not None or args.alt is not None) and (
        not args.ref or not args.alt or not args.position
    ):
        parser.error("SNV annotation requires --position, --ref and --alt")
    if args.ref and (
        args.ref not in ("A", "C", "G", "T")
        or args.alt not in ("A", "C", "G", "T")
        or args.ref == args.alt
    ):
        parser.error("Provide distinct single-base forward-genomic REF and ALT")


def _build_query_options(args):
    """Build validated keyword options for `ORFCatalog.query`."""
    options = {
        "gene": args.gene,
        "transcript_id": args.transcript,
        "evidence": _rule(args, args.evidence, "--evidence"),
        "biotype": args.biotype,
        "min_protein_length": args.min_protein_length,
        "genome_build": args.genome_build,
        "include_initiation_context": args.include_initiation_context or bool(args.ref),
    }
    locus = args.region or args.position
    if locus:
        pattern = r"([^:]+):([0-9]+)-([0-9]+)" if args.region else r"([^:]+):([0-9]+)"
        match = re.fullmatch(pattern, locus)
        if match is None:
            raise UsageError(
                f"Invalid locus {locus!r}; use CONTIG:START-END for --region, CONTIG:POSITION "
                "for --position"
            )
        start = int(match.group(2))
        end = int(match.group(3)) if args.region else start
        if start < 1 or end < start:
            raise UsageError(
                f"Invalid locus {locus!r}; positions are 1-based and END must be at least START"
            )
        options.update(contig=match.group(1), start=start, end=end)
    if args.min_protein_length is not None and args.min_protein_length < 1:
        raise UsageError("--min-protein-length must be a positive number of amino acids")
    return options


def _annotate_position_initiation(args, options, records):
    """Return initiation-context annotations (and optional SNV effects) for ``--position``."""
    annotations = []
    for record in records:
        annotation = record.map_initiation_position(
            options["start"], genome_build=args.genome_build
        )
        if args.ref and annotation is not None:
            annotation = record.annotate_initiation_snv(
                options["start"], args.ref, args.alt, genome_build=args.genome_build
            )
        annotations.append(annotation)
    if args.ref and not any(a is not None for a in annotations):
        raise ValueError(
            "No mapped initiation context covers the SNV; coding consequences require full transcript reconstruction"
        )
    return annotations


def _load_and_query(args, options, catalog_loader):
    """Load requested catalogues, run the ORF query, and compute optional position annotations."""
    from .catalog import load_catalog, merge_catalogs

    paths = args.catalog or [None]
    if args.species or (args.genome_build and not args.catalog and catalog_loader is load_catalog):
        # The assembly picks the catalogue too, not only checks it.
        catalogs = [catalog_loader(p, species=args.species, genome_build=args.genome_build) for p in paths]
    else:
        catalogs = [catalog_loader(p) for p in paths]
    catalog = catalogs[0] if len(catalogs) == 1 else merge_catalogs(catalogs)
    records = catalog.query(**options)
    if args.orf_id:
        try:
            orf_id = catalog.get(args.orf_id).orf_id  # Any source's ID; a misspelled one is an error.
        except KeyError:
            raise ValueError(f"No ORF {args.orf_id!r} in {catalog.source}") from None
        records = tuple(r for r in records if r.orf_id == orf_id)
    initiation_annotations = (
        _annotate_position_initiation(args, options, records) if args.position else None
    )
    return catalog, records, initiation_annotations


@dataclass(frozen=True)
class _QueryContext:
    args: Any
    parser: ArgumentParser
    catalog: Any
    records: tuple
    position_start: int | None
    initiation_annotations: list | None


def _format_query_table(ctx: _QueryContext):
    from .cli_output import print_table

    args, catalog, records = ctx.args, ctx.catalog, ctx.records
    print(f"{catalog.source}: {len(records)} matching ORFs ({catalog.genome_build})")
    print_table(
        ("ORF", "GENE", "TRANSCRIPT", "CLASS", "AA"),
        [
            (r.orf_id, r.gene_name or r.gene_id, r.transcript_id, r.biotype, len(r.protein_sequence))
            for r in records
        ],
        limit=args.limit,
        empty="No matching ORFs",
    )
    if args.position:
        print("\nPosition annotations")
        positions = [
            r.map_genomic_position(ctx.position_start, genome_build=args.genome_build) or {}
            for r in records
        ]
        print_table(
            ("ORF", "ROLE", "AA POSITION", "REF AA", "REFERENCE MS"),
            [
                (
                    r.orf_id,
                    a.get("role"),
                    a.get("amino_acid_position"),
                    a.get("reference_amino_acid"),
                    a.get("reference_ms_support"),
                )
                for r, a in zip(records, positions, strict=True)
            ],
            limit=args.limit,
        )
        if ctx.initiation_annotations and any(a is not None for a in ctx.initiation_annotations):
            print("\nInitiation context (sequence assessment; translation change is not measured)")
            print_table(
                ("ORF", "CONTEXT POSITION", "REFERENCE", "ALTERNATE"),
                [
                    (
                        a["orf_id"],
                        a.get("context_position"),
                        (a.get("initiation_assessment") or {}).get("display"),
                        ((a.get("alternate_context") or {}).get("assessment") or {}).get("display"),
                    )
                    for a in ctx.initiation_annotations
                    if a is not None
                ],
                limit=args.limit,
            )
    print("\nUse --json for evidence and provenance; --format fasta, tsv, or gtf for export.")


def _format_query_json(ctx: _QueryContext):
    from .catalog import UORFCatalog

    args, catalog, records = ctx.args, ctx.catalog, ctx.records
    output = {
        "schema": "isovar.uorf_query.v1" if isinstance(catalog, UORFCatalog) else "orfdata.query.v1",
        "metadata": catalog.metadata,
        "records": [r.to_dict() for r in records],
    }
    if args.position:
        output["position_annotations"] = [
            r.map_genomic_position(ctx.position_start, genome_build=args.genome_build)
            for r in records
        ]
        output["initiation_annotations"] = ctx.initiation_annotations
    json.dump(output, sys.stdout, indent=2)
    sys.stdout.write("\n")


def _format_query_gtf(ctx: _QueryContext):
    from .gtf import orf_gtf_lines

    # One transcript per ORF on its host gene: concatenate with the assembly's
    # reference GTF to annotate variants in ncORFs with PyEnsembl-based tools.
    sys.stdout.writelines(orf_gtf_lines(ctx.records))


def _format_query_fasta(ctx: _QueryContext):
    from .catalog import UORFCatalog

    catalog = ctx.catalog
    legacy = isinstance(catalog, UORFCatalog)
    for r in ctx.records:
        reference = "" if r.reference_context is None else " reference=" + r.reference_context.key
        scope = "" if legacy else f" taxon={r.taxon_id}{reference}"
        sys.stdout.write(
            f">{r.orf_id} gene={r.gene_name} transcript={r.transcript_id} assembly={r.genome_build} "
            f"biotype={r.biotype}{scope} kind=extra_orf source={catalog.source} gene_id={r.gene_id}\n"
            f"{r.protein_sequence}\n"
        )


def _format_query_tsv(ctx: _QueryContext):
    from .catalog import UORFCatalog

    scoped = not isinstance(ctx.catalog, UORFCatalog)
    fields = _TSV_BASE_FIELDS
    if scoped:
        fields += ("start_codon", "reference_context_json", "summaries_json") + tuple(
            f + "_json" for f in _TSV_PROVENANCE_FIELDS
        )
    else:
        _check_legacy_tsv_records(ctx.records, ctx.parser)
    writer = csv.DictWriter(sys.stdout, fieldnames=fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    for r in ctx.records:
        row = r.to_dict()
        for field in ("coding_blocks", "ribosome_studies", "peptides", "initiation_context"):
            row[field + "_json"] = json.dumps(row.pop(field), separators=(",", ":"))
        if scoped:
            row["reference_context_json"] = json.dumps(
                row.pop("reference_context", None), separators=(",", ":")
            )
            # Full native records keep source, metric definition, None/0 and shared keys.
            row["summaries_json"] = json.dumps(row.pop("summaries", []), separators=(",", ":"))
            for field in _TSV_PROVENANCE_FIELDS:  # Present only on merged or lifted records.
                row[field + "_json"] = json.dumps(row.pop(field, None), separators=(",", ":"))
        writer.writerow(row)


def _check_legacy_tsv_records(records, parser):
    """Reject fields that cannot be represented in the legacy upstream-ORF TSV schema."""
    if any(r.summaries for r in records):
        # The released upstream-only columns have no place for aggregate counts.
        parser.error("The legacy upstream-ORF TSV cannot export aggregate evidence; use --format json")
    if any(r.members or r.lifted_from for r in records):
        parser.error("The legacy upstream-ORF TSV cannot export merged or lifted records; use --format json")
    if any(getattr(r, "start_codon", None) for r in records):
        parser.error("The legacy upstream-ORF TSV cannot export declared start codons; use --format json")


_QUERY_FORMATTERS = {
    "table": _format_query_table,
    "json": _format_query_json,
    "gtf": _format_query_gtf,
    "fasta": _format_query_fasta,
    "tsv": _format_query_tsv,
}


def _query(args, parser, catalog_loader):
    _validate_query_args(args, parser)
    try:
        # The whole command line is checked before any catalogue is read, so a mistake in it exits 2
        # whatever is installed.
        options = _build_query_options(args)
        catalog, records, initiation_annotations = _load_and_query(args, options, catalog_loader)
    except (ValueError, OSError, ImportError, RuntimeError) as exc:
        parser.fail(exc)
    ctx = _QueryContext(
        args=args,
        parser=parser,
        catalog=catalog,
        records=records,
        position_start=options.get("start"),
        initiation_annotations=initiation_annotations,
    )
    formatter = _QUERY_FORMATTERS.get(args.format, _format_query_tsv)
    formatter(ctx)


if __name__ == "__main__":
    run()
