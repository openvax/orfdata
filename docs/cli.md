# Command-line guide

Run `orfdata` to see the command index and common starting points. It prints
help and exits without reading a catalogue or acquiring data.

```sh
orfdata
orfdata help data
orfdata data list --species dog
orfdata data status
orfdata data info pfizer-atlas-dog-protein
orfdata data fetch pfizer-atlas-dog-protein
orfdata data path pfizer-atlas-dog-protein
```

`list` shows registered resources, including resources that need a local build.
`status` shows resources with files in the selected local cache, including bundled
data, damaged installs that `data fetch` will repair, and unreadable ones, whose
permissions need fixing (or `--force` to replace them). Each damaged or unreadable
row's exact fetch command is printed below the table. Neither command downloads
anything. Use `--cache-root DIR` if your data
lives outside the default cache, and `--verify` when you want to hash local files.

## Finding commands

`orfdata help COMMAND` and `orfdata COMMAND --help` are equivalent. Bare command
groups such as `orfdata datasets` show their subcommands.

The Tab key completes commands, subcommands, options and the values an option
lists, such as `orfdata data list --kind`. Turn it on once with
`activate-global-python-argcomplete`, for every command that supports
argcomplete, or for `orfdata` alone with
`eval "$(register-python-argcomplete orfdata)"` in your shell's startup file.
Both come with [argcomplete](https://github.com/kislyuk/argcomplete), which
ORFdata installs.

| Command | Purpose | Subcommands |
| --- | --- | --- |
| `data` | Discover and acquire resources across all sources | `list`, `status`, `info`, `path`, `fetch`, `dirs`, `prune`, `catalog`, `dataset`, `reference`, `genome`, `chains`, `viral` |
| `query` | Preview or export ORF records | Use `--gene`, `--transcript`, `--orf-id`, `--species`, or `--catalog` |
| `initiation` | Predict mammalian AUG translation initiation site (TIS) efficiency or compare competing transcript starts | `orfdata initiation AACAUCAUGUG 6`, `orfdata initiation SEQUENCE` |
| `catalogs` | Manage optional ORF catalogues | `list`, `status`, `info`, `inspect`, `download`, `build`, `query` |
| `translation-efficiency` | [Spliced mRNA features and predicted translation efficiency](technical-report.md) | `list`, `query`, `features`, `download-training`, `train`, `predict` |
| `datasets` | Manage quantitative measurements and their source references | `list`, `info`, `inspect`, `download`, `build`, `query`, `pairs`, `references`, `download-reference`, `inspect-reference`, `query-reference` |
| `proteome` | Export a reference proteome as FASTA | Use `--species` and `--release`, or `--genome` |
| `viral` | Inspect viral reference coverage and installed layers | `coverage`, `contexts`, `subsets`, `summary`, `completeness`, `inventory download` |
| `setup` | Install a species' default catalogues, chains and collections | Requires `--species` |
| `genomes` | Manage pinned annotations and the names their assemblies go by | `list`, `names`, `contigs`, `install` |
| `chains` | Manage assembly mapping files | `list`, `download` |
| `lift` | Write an ORF catalogue on another assembly | Requires `--to` and `--output` |

`--cache-root DIR` works before or after a subcommand in every command group, so
these are the same (`viral coverage`, `contexts` and `subsets` read packaged data
only and refuse it):

```sh
orfdata datasets --cache-root /path/to/cache query pfizer-atlas-dog-protein
orfdata datasets query pfizer-atlas-dog-protein --cache-root /path/to/cache
```

`orfdata data fetch` accepts `--timeout SECONDS` to specify how long a download may
stall before it is retried, then fails (default 60; `--timeout none` waits
indefinitely), `--resume` to continue interrupted transfers, and `--source-path`
using one grammar (`ASSET=PATH`, or a bare `PATH` for single-asset resources).
`orfdata data fetch` accepts every kind-specific option (`--genome-fasta`,
`--inventory-molecules`, `--no-annotation-fill`, `--alternate-annotations`),
validated per kind; focused acquisition commands remain as thin compatibility
aliases. The chromosome FASTA that `--genome-fasta` passes to PyEnsembl is
downloaded without a timeout. Use `orfdata data prune --sources --yes` to
reclaim cached build source files from `sources/`. The hidden `--registry`
option of `catalogs` and `datasets` works before or after the subcommand.

## Human previews and complete exports

Tables and short field summaries are the default. Tables show up to 25 entries;
`--limit N` changes the preview and `--limit 0` shows every row. Tables wrap to
terminal width. Metadata summaries omit bulky pins, processing details and long
lists with a pointer to the full export.

Use explicit formats in scripts:

```sh
orfdata data list --species dog --json
orfdata catalogs info ncorf-mammals-mouse --json
orfdata query --gene TPST1 --json
orfdata query --species mouse --format fasta > mouse-ncorfs.fasta
orfdata datasets query pfizer-atlas-dog-protein --unit iBAQ --format jsonl
orfdata datasets pairs canine-mammary-stroma --basis same_specimen --json
```

`--json` emits one complete JSON document. Dataset `query` and `pairs` return
JSON arrays; `--format jsonl` streams one original record per line. ORF queries
also support `--format tsv`, `fasta`, and `gtf`. Viral coverage supports TSV.
The preview limit never truncates a machine export.

Measurement previews keep native units, scales and statuses, display values to
six significant digits, and abbreviate long identifiers. Exports retain full
identifiers and numeric precision. Reference
labels distinguish scoped identifiers that happen to have the same spelling.
Mapped measurements show the original observation and its mapping attribution;
pair previews show their pairing basis, temporal relationship and target
relationship. Full reference identities and provenance remain in JSON/JSONL.

## Exit statuses

| Status | Meaning |
| --- | --- |
| 0 | The command succeeded. |
| 1 | The command failed: a download or checksum failed, local data or a file you passed is damaged or inconsistent, or a name the data is searched for isn't there (for example an unknown resource name or ORF ID). |
| 2 | The command line is invalid, as the parser or the command's own checks find it: an unknown command or option, a missing argument, options that can't be combined, a restricted resource without `--accept-terms`, an out-of-range locus or length, or a value the command checks against the choices it lists (for example a dataset `--reference`). The message points to `--help`. |
| 3 | A resource the command needs isn't installed. The message names the command that installs it, such as `orfdata data fetch NAME`. |

Those checks run before anything is read, so the mistakes they catch exit 2
whatever is installed. Some option values are checked only by the library code
that uses them, and a bad one there exits 1 like any other failure: for example,
an unknown `orfdata viral coverage --context` or `datasets pairs --basis`.

In Python, a missing installation raises `orfdata.NotInstalledError`, which is
also a `FileNotFoundError` and a `ValueError`. Up to 0.43, nearly every failure
exited 2 (a partial `setup` exited 1); scripts that tested for 2 should test for
a nonzero status, or for 3 before installing what is missing.

## Output streams

Results and exports go to stdout. Progress and errors go to stderr. `data path`
and `viral inventory download` print a plain path by default. `proteome` writes
FASTA to stdout unless `--output` is supplied, and `lift` writes its catalogue
to `--output`; each also prints a human summary on stderr. For the complete
summary as JSON:

```sh
orfdata lift --species human --to GRCh37 --output orfs.json.gz --json | jq .unmapped
orfdata proteome --species human --release 115 --output human.fa --json > summary.json
orfdata proteome --species human --release 115 --summary summary.json | gzip > human.fa.gz
```

`--json` writes the summary to stdout, as it does in every other command, and
replaces the human summary. `proteome --json` requires `--output`, since the
FASTA would otherwise share stdout; it exits 2 without it. `--summary FILE`
writes the same JSON document to a file and leaves both streams as they are, so
it also works while the FASTA is piped.

## Migrating scripts from 0.52 or earlier

Up to 0.52, `proteome --json` and `lift --json` wrote the JSON summary to
stderr. Scripts that read it from there (`2> summary.json`) should use
`--summary summary.json`, or read stdout: `lift ... --json > summary.json`,
and `proteome ... --output FILE --json > summary.json`. `proteome --json`
without `--output` is now a command-line mistake (exit 2) rather than FASTA on
stdout and JSON on stderr.

## Migrating scripts before 1.0.0

The following spellings warn in 0.x and are scheduled for removal in 1.0.0.
Keep the same filters and output options when changing the command.

| Previous command | Supported command |
| --- | --- |
| `orfdata download list` or `orfdata downloads list` | `orfdata data list` |
| `orfdata --gene TPST1` | `orfdata query --gene TPST1` |

Use `orfdata data fetch` to install resources. Keep using `orfdata genomes names`
and `orfdata genomes contigs` for genome-specific queries.

## Migrating scripts from 0.42 or 0.43

Bare `orfdata` now shows help. Use `orfdata query --json` for the previous
unfiltered JSON catalogue export. For a human-readable preview, use `orfdata query`.

Add `--json` to management commands or ORF queries whose JSON output your script
parses. Add `--format jsonl` to dataset queries or paired-measurement exports to
retain their previous streaming representation. Explicit FASTA, TSV and GTF
exports retain their formats.

Check exit statuses again: failures now exit 1, command-line mistakes 2 and a
missing installation 3, where 0.42 and 0.43 exited 2 for nearly every failure (see
[Exit statuses](#exit-statuses)). `orfdata data status` and
`list_data(local=True)` now include damaged and unreadable installations, so a
script that reads them as usable installations only should filter on
`installed`.

Stored data keeps its format, apart from viral collections: new installs go to a
store that earlier versions don't read, and collections they installed still
open. The [release notes](https://github.com/openvax/orfdata/blob/main/CHANGELOG.md)
list every change, including those to Python APIs.

The [CLI design and audit](cli-design.md) explains the conventions and the
fixture-backed command audit that checks them in CI.
