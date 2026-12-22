"""Lift catalogue ORFs between assemblies of one species with a chain file.

A lift makes a new catalogue; nothing is downloaded to make it. A
record lifts only when every coding block lies inside one ungapped alignment
block, and all blocks land on one contig and strand in order; otherwise it is
left out with the reason. A lifted record keeps the original record in
``lifted_from`` and the chain file's identity in ``liftover``. Placement on the
target genome then re-checks the exact coding path and protein, so a lift that
changes the sequence is excluded rather than trusted.

Chain files are never downloaded implicitly. :func:`download_chains` fetches
the pinned files listed by :func:`pinned_chains`, or :func:`download_chain`
one of them, verifying each checksum; :func:`load_chain` then opens it
offline, and :func:`lift_to` lifts through as many as a route needs.
``load_catalog`` uses them to lift catalogues from other assemblies.
"""

import gzip
import hashlib
import json
import re
from bisect import bisect_left
from dataclasses import asdict, dataclass, replace
from importlib.resources import files
from pathlib import Path

from .cache import content_digest, get_data_dir, pinned_registry
from .errors import NotInstalledError, TermsNotAccepted


@dataclass(frozen=True)
class Liftover:
    """The chain file that moved an ORF from one assembly to another."""

    source_build: str
    target_build: str
    chain: str
    sha256: str


# UCSC names unlocalized and unplaced scaffolds chr1_GL456210v1_random or chrUn_JH584304v1; Ensembl GL456210.1.
_UCSC_SCAFFOLD = re.compile(r"chr(?:[0-9]+|[XYM]|Un)_([A-Za-z]+[0-9]+)v([0-9]+)(?:_random)?")


def _chain_contig(name):
    found = _UCSC_SCAFFOLD.fullmatch(name)
    return name if found is None else f"{found.group(1)}.{found.group(2)}"


class _NotLifted(ValueError):
    """Why a record did not lift; ``contigs`` names the places a block aligns to, when several."""

    def __init__(self, reason, contigs=()):
        super().__init__(reason)
        self.contigs = tuple(contigs)


class ChainFile:
    """Ungapped alignment blocks from a UCSC or Ensembl chain file.

    ``source_build`` is the assembly the chain maps from (UCSC's "target" or
    reference side) and ``target_build`` the one it maps to. Ensembl's
    ``GRCh37_to_GRCh38.chain.gz`` and UCSC's ``mm10ToMm39.over.chain.gz`` both
    work; contig names are compared as PyEnsembl normalizes them.
    ``contig_names`` renames the chain's target contigs to the target genome's,
    for example from the RefSeq accessions UCSC uses for GCF assemblies, using
    the NCBI assembly report. Check each file's terms of use before
    redistributing what it produces.

    The builds can't be read from a chain file, so they are checked only when
    the file is one of the pinned ones: then they must be its builds, and
    ``species`` is its species. Otherwise ``species`` is None.
    """

    def __init__(self, path, *, source_build, target_build, name=None, contig_names=None):
        from .model import normalize_contig

        if source_build == target_build:
            raise ValueError(f"A chain maps between two assemblies, not from {source_build} to itself")
        raw = Path(path).read_bytes()
        self.liftover = Liftover(source_build, target_build, name or Path(path).name,
                                 hashlib.sha256(raw).hexdigest())
        pin = next((c for c in pinned_chains() if c.sha256 == self.liftover.sha256), None)
        if pin is not None and (pin.source_build, pin.target_build) != (source_build, target_build):
            raise ValueError(f"{self.liftover.chain} is the pinned {pin.species} {pin.source_build} to "
                             f"{pin.target_build} chain, not {source_build} to {target_build}")
        self.species = None if pin is None else pin.species
        text = (gzip.decompress(raw) if raw[:2] == b"\x1f\x8b" else raw).decode()
        renamed = dict(contig_names or {})
        blocks = {}
        header = None
        for line in text.splitlines():
            fields = line.split()
            if not fields or fields[0].startswith("#"):
                continue
            if fields[0] == "chain":
                # chain score tName tSize tStrand tStart tEnd qName qSize qStrand qStart qEnd id
                if fields[4] != "+":
                    raise ValueError(f"{self.liftover.chain} has a chain whose source strand is {fields[4]}; "
                                     "chain files align the source's forward strand")
                # Ensembl's GRCh37 files call the rCRS chrM, as UCSC's hg19 does
                # its own chrM; the length tells them apart.
                header = (normalize_contig(_chain_contig(fields[2]), source_build, int(fields[3])),
                          normalize_contig(_chain_contig(renamed.get(fields[7], fields[7])), target_build, int(fields[8])),
                          fields[9], int(fields[8]))
                t, q = int(fields[5]), int(fields[10])
                continue
            size = int(fields[0])
            if header is None:
                raise ValueError(f"{self.liftover.chain} has alignment data before any chain header")
            source, contig, strand, length = header
            blocks.setdefault(source, set()).add((t, t + size, contig, strand, q, length))
            if len(fields) == 3:
                t, q = t + size + int(fields[1]), q + size + int(fields[2])
        self._index = {}
        # Ensembl's files repeat each chain under UCSC and Ensembl contig names; the copies coincide here.
        for source, items in blocks.items():
            items = sorted(items)
            self._index[source] = ([s for s, *_ in items], max(e - s for s, e, *_ in items), items)

    def map(self, contig, start, end):
        """Where a 1-based inclusive interval lands: ``(contig, orientation, start, end)``.

        ``orientation`` is ``"+"`` when the target keeps the source's strand and
        ``"-"`` when it reverses it. None unless the whole interval lies in one
        ungapped block. Where a region also aligns to fix patches or alternate
        haplotypes, the block on the same-named contig is used.
        """
        hits, _ = self.locate(contig, start, end, prefer_same_contig=True)
        return hits[0] if len(hits) == 1 else None

    def locate(self, contig, start, end, *, prefer_same_contig=False):
        """Every full placement of a 1-based inclusive interval, and whether a block covers only part of it.

        Parameters
        ----------
        contig : str
            Source contig name (normalized for ``source_build``).
        start, end : int
            1-based inclusive coordinates on ``contig``.
        prefer_same_contig : bool, optional
            If ``True``, discard competing placements on other contigs (such as
            fix patches or alternate haplotypes) when exactly one placement
            lands on the same normalized contig name as the input. Defaults to
            ``False`` so callers see every full placement for ambiguity checks.

        Returns
        -------
        tuple of (list of tuple[str, str, int, int], bool)
            ``(hits, partial)`` where ``hits`` is the sorted, deduplicated list
            of ``(target_contig, orientation, target_start, target_end)``
            1-based inclusive placements and ``partial`` is ``True`` when at
            least one alignment block overlaps only part of ``[start, end]``.
        """
        from .model import normalize_contig

        if type(start) is not int or type(end) is not int or start < 1 or end < start:
            raise ValueError(f"Expected 1-based inclusive coordinates with 1 <= start <= end, got ({start!r}, {end!r})")
        source = normalize_contig(contig, self.liftover.source_build)
        starts, widest, items = self._index.get(source, ((), 0, ()))
        low, high = start - 1, end
        hits_set = set()
        partial = False
        for t, t_end, target, strand, q, length in items[bisect_left(starts, low - widest + 1) : bisect_left(starts, high)]:
            if t <= low and high <= t_end:
                a, b = q + low - t, q + high - t
                if strand == "-":
                    a, b = length - b, length - a
                hits_set.add((target, strand, a + 1, b))
            elif t < high and low < t_end:
                partial = True
        hits = sorted(hits_set)
        if prefer_same_contig and len(hits) > 1:
            same = [h for h in hits if h[0] == source]
            if len(same) == 1:
                return same, partial
        return hits, partial


@dataclass(frozen=True)
class PinnedChain:
    """A published chain file orfdata can download, pinned by URL, size and SHA-256."""

    name: str
    species: str
    source_build: str
    target_build: str
    url: str
    sha256: str
    size: int
    provider: str
    terms: str
    terms_url: str
    restricted: bool

    @property
    def filename(self):
        return self.url.rsplit("/", 1)[-1]


def _pins():
    return json.loads(files("orfdata").joinpath("data/chains.json").read_text())


def pinned_chains(*, species=None):
    """The pinned chain files, without downloading any."""
    from .reference import canonical_species

    found = tuple(PinnedChain(name, **entry) for name, entry in sorted(_pins().items()))
    return found if species is None else tuple(c for c in found if c.species == canonical_species(species))


def find_pinned_chain(source_build, target_build, *, species=None):
    """Return the :class:`PinnedChain` mapping ``source_build`` to ``target_build``."""
    found = [c for c in pinned_chains(species=species) if (c.source_build, c.target_build) == (source_build, target_build)]
    if not found:
        known = ", ".join(c.name for c in pinned_chains(species=species)) or "none"
        raise ValueError(f"No pinned chain file maps {source_build} to {target_build} (pinned: {known}); "
                         "use your own: ChainFile(path, source_build=..., target_build=...), or "
                         "'orfdata lift --chain FILE'")
    return found[0]


def chain_routes(species, source_build):
    """Every assembly the pinned chains reach from ``source_build``, with the chains that get there.

    Each route has the fewest hops, for example GRCm39 to NCBIM37 through
    GRCm38; among equally short routes the first by chain name is used.
    """
    routes: dict[str, tuple[PinnedChain, ...]] = {source_build: ()}
    frontier = [source_build]
    pins = pinned_chains(species=species)
    while frontier:
        reached = []
        for build in frontier:
            for pin in pins:
                if pin.source_build == build and pin.target_build not in routes:
                    routes[pin.target_build] = routes[build] + (pin,)
                    reached.append(pin.target_build)
        frontier = reached
    return {build: route for build, route in routes.items() if build != source_build}


def chain_downloaded(chain, *, cache_root=None):
    """Whether a pinned chain file is installed, without hashing or downloading it."""
    return chain_registry(chain, cache_root).inspect(chain.name, "1", verify_files=False).status != "missing"


def download_chains(*, species=None, accept_terms=False, force=False, cache_root=None, download_options=None):
    """Download every pinned chain file, or a species' ones, verifying each checksum.

    Returns ``{"downloaded": {name: path}, "skipped": {name: reason}}``:
    chains with usage restrictions, such as UCSC's non-commercial terms, are
    skipped unless ``accept_terms=True``. ``download_options``, such as
    ``timeout``, go to each download.
    """
    pins = pinned_chains(species=species)
    if not pins:
        raise ValueError(f"No chain files are pinned for {species}; "
                         f"pinned species: {', '.join(sorted({c.species for c in pinned_chains()}))}")
    result = dict(downloaded={}, skipped={})
    for chain in pins:
        if chain.restricted and accept_terms is not True:
            result["skipped"][chain.name] = (f"{chain.provider}'s terms need accept_terms=True (--accept-terms): "
                                             f"{chain.terms}")
            continue
        result["downloaded"][chain.name] = download_chain(
            chain.source_build, chain.target_build, species=chain.species, accept_terms=accept_terms, force=force,
            cache_root=cache_root, download_options=download_options)
    return result


def lift_to(catalog, target_build, *, cache_root=None):
    """``catalog`` lifted to ``target_build`` through downloaded pinned chains, in as many hops as needed."""
    from .reference import canonical_species

    species = canonical_species(catalog.species)
    route = chain_routes(species, catalog.genome_build).get(target_build)
    if route is None:
        raise ValueError(f"No pinned chain files lift {species} {catalog.genome_build} to {target_build}; "
                         "use your own: ChainFile(path, source_build=..., target_build=...), or "
                         "'orfdata lift --chain FILE'")
    for chain in route:
        catalog = lift_catalog(catalog, load_chain(chain.source_build, chain.target_build, species=species,
                                                   cache_root=cache_root))
    return catalog


def chain_registry(chain, cache_root=None):
    """Return the DataCache registry that installs a pinned chain file.

    The release is named ``chain.name``, version ``"1"``, and its store is
    ``chains/<name>/<digest of the file pin>`` in the cache, so a new pin never
    reuses an old file. Nothing is downloaded until the registry is asked to;
    usage terms are checked by :func:`download_chain`, not here.

    Parameters
    ----------
    chain : PinnedChain
        The chain file, as :func:`pinned_chains` lists it.
    cache_root : str or os.PathLike, optional
        A cache root instead of ``ORFDATA_CACHE``, ``OPENVAX_DATA_CACHE`` or the
        default.

    Returns
    -------
    datacache.VersionedDatasetRegistry
        Holds the one file, named ``chain.filename``.
    """
    assets = {chain.filename: dict(url=chain.url, sha256=chain.sha256, size=chain.size)}
    return pinned_registry(chain.name, "1", assets,
                           get_data_dir(cache_root) / "chains" / chain.name / content_digest(assets))


def download_chain(source_build, target_build, *, species=None, accept_terms=False, force=False,
                   source_path=None, cache_root=None, download_options=None):
    """Download the pinned chain file from ``source_build`` to ``target_build``; return its path.

    The file's SHA-256 and size must match the pin. ``source_path`` installs a
    copy you already have instead of downloading, checked the same way. A
    chain with usage restrictions, such as UCSC's non-commercial terms, needs
    ``accept_terms=True``.
    """
    chain = find_pinned_chain(source_build, target_build, species=species)
    if chain.restricted and accept_terms is not True:
        raise TermsNotAccepted(
            f"{chain.filename} comes from {chain.provider} with these terms: {chain.terms} "
            f"({chain.terms_url}). Pass accept_terms=True (or --accept-terms) to download it."
        )
    registry = chain_registry(chain, cache_root)
    try:
        registry.download(chain.name, "1", force=force,
                          source_paths=None if source_path is None else {chain.filename: str(source_path)},
                          **(download_options or {}))
    except ValueError as error:
        if force or registry.inspect(chain.name, "1", verify_files=False).status == "missing":
            raise
        raise ValueError(f"The installed {chain.name} chain file is damaged ({error}); "
                         f"{_download_hint(chain, cache_root, force=True)}") from error
    return registry.local_path(chain.name, "1", asset=chain.filename)


def _download_hint(chain, cache_root, *, force=False):
    root = "" if cache_root is None else f", cache_root={str(cache_root)!r}"
    cli_root = "" if cache_root is None else f" --cache-root {cache_root}"
    flags = (", force=True", " --force") if force else ("", "")
    terms = (", accept_terms=True", " --accept-terms") if chain.restricted else ("", "")
    return (f"download it again with download_chain({chain.source_build!r}, {chain.target_build!r}"
            f"{terms[0]}{flags[0]}{root}) or 'orfdata data fetch {chain.name}{cli_root}"
            f"{terms[1]}{flags[1]}'")


def load_chain(source_build, target_build, *, species=None, cache_root=None):
    """The downloaded pinned chain file from ``source_build`` to ``target_build``, opened offline."""
    chain = find_pinned_chain(source_build, target_build, species=species)
    registry = chain_registry(chain, cache_root)
    status = registry.inspect(chain.name, "1", verify_files=False).status
    if status == "missing":
        raise NotInstalledError(
            f"The {chain.name} chain file is not downloaded; "
            f"{_download_hint(chain, cache_root).replace('download it again', 'download it', 1)}")
    try:
        path = registry.local_path(chain.name, "1", asset=chain.filename)
    except ValueError as error:
        raise ValueError(f"The downloaded {chain.name} chain file is damaged ({error}); "
                         f"{_download_hint(chain, cache_root, force=True)}") from error
    return ChainFile(path, source_build=source_build, target_build=target_build, name=chain.filename)


def lift_catalog(catalog, chain):
    """A copy of ``catalog`` on ``chain``'s target assembly, with every record that lifts.

    The result's metadata lists the records left out and why under
    ``liftover["unmapped"]``. Its ``source`` is the original catalogue's
    followed by ``@`` and the target assembly.
    """
    from .catalog import ORFCatalog
    from .reference import canonical_species

    if catalog.genome_build != chain.liftover.source_build:
        raise ValueError(f"The chain maps from {chain.liftover.source_build}, not {catalog.genome_build}")
    if getattr(chain, "species", None) not in (None, canonical_species(catalog.species)):
        raise ValueError(f"{chain.liftover.chain} is a {chain.species} chain; the catalogue is "
                         f"{canonical_species(catalog.species)}")
    lifted, unmapped = [], []
    for record in catalog.records:
        try:
            lifted.append(_lift(record, chain))
        except ValueError as error:
            # The record itself is kept, so placements can report it under the rule that selects it.
            entry = dict(orf_id=record.orf_id, reason=str(error), record=record.to_dict())
            contigs = getattr(error, "contigs", ())
            if contigs:
                entry["contigs"] = list(contigs)
            unmapped.append(entry)
    original = catalog.metadata
    metadata = dict(species=original["species"], taxon_id=original["taxon_id"],
                    genome_build=chain.liftover.target_build, coordinates=original["coordinates"],
                    sources=original.get("sources", []))
    # The input catalogue's own description, including any earlier lift, is kept whole.
    metadata["liftover"] = dict(
        source=catalog.source, **asdict(chain.liftover), lifted=len(lifted), unmapped=unmapped,
        input=dict(sha256=hashlib.sha256(json.dumps(catalog.to_dict(), sort_keys=True).encode()).hexdigest(),
                   metadata={k: v for k, v in original.items() if k != "sources"}))
    return ORFCatalog(lifted, metadata)


def _lift(record, chain):
    from .reference import ReferenceContext

    mapped = []
    for a, b in record.coding_blocks:
        hits, partial = chain.locate(record.contig, a, b, prefer_same_contig=True)
        if len(hits) > 1:
            raise _NotLifted("A coding block aligns to several places", sorted({h[0] for h in hits}))
        if not hits:
            raise _NotLifted("A coding block crosses an alignment gap or edge" if partial
                             else "A coding block is not aligned")
        mapped.append(hits[0])
    if len({(contig, strand) for contig, strand, _, _ in mapped}) != 1:
        raise _NotLifted("Coding blocks land on different contigs or strands",
                         sorted({contig for contig, _, _, _ in mapped}))
    contig, orientation = mapped[0][:2]
    blocks = tuple((a, b) for _, _, a, b in mapped)
    if orientation == "-":
        blocks = blocks[::-1]
    if any(b >= c for (_, b), (c, _) in zip(blocks, blocks[1:])):
        raise _NotLifted("Coding blocks land out of order")
    strand = record.strand if orientation == "+" else {"+": "-", "-": "+"}[record.strand]
    members = tuple(_lift(m, chain) for m in record.members)
    pinned = record.reference_context
    if pinned is not None:  # Keep species and strain; the annotation is gone, the chain pins the coordinates.
        pinned = ReferenceContext(pinned.taxon_id, pinned.species, chain.liftover.target_build, None,
                                  strain=pinned.strain, strain_taxon_id=pinned.strain_taxon_id,
                                  source_sha256=chain.liftover.sha256)
    lifted = replace(record, contig=contig, strand=strand, coding_blocks=blocks,
                     genome_build=chain.liftover.target_build, reference_context=pinned,
                     initiation_context=None, members=members, lifted_from=record, liftover=chain.liftover,
                     reference_mapping=None)
    context = record.initiation_context
    if context is not None:
        positions = [chain.map(record.contig, p, p) for p in context.genomic_positions]
        moved = tuple(m[2] for m in positions if m is not None and m[:2] == (contig, orientation))
        step = 1 if strand == "+" else -1
        if len(moved) == len(positions) and all((b - a) * step > 0 for a, b in zip(moved, moved[1:])) and all(
                (lifted._coding_offset(p) is None) if relative < 0 else lifted._coding_offset(p) == relative - 1
                for relative, p in zip(context.relative_positions, moved)):
            context = replace(context, genomic_positions=moved)
        else:  # The flanks did not move with the coding path; keep their sequence only.
            context = replace(context, genomic_positions=())
        lifted = replace(lifted, initiation_context=context)
    return lifted


def unlifted(metadata):
    """Every record a catalogue's lifts left out, through each hop and merged input: (record, assembly, reason)."""
    from .catalog import _record

    for entry in metadata.get("unresolved", ()):
        if entry.get("native_record") is not None and entry.get("reference_mapping") is not None:
            yield _record(entry["native_record"]), metadata["genome_build"], entry["reason"]
    lift = metadata.get("liftover")
    if lift:
        yield from unlifted(lift["input"]["metadata"])
        for entry in lift["unmapped"]:
            if entry.get("record") is not None:  # Written by orfdata 0.23.0 or later.
                yield _record(entry["record"], False), lift["target_build"], entry["reason"]
    for merged in metadata.get("merged_from", ()):
        yield from unlifted(merged["metadata"])
