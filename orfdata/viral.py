"""Offline, sequence-qualified viral CDSs, curated host/ICTV taxonomy, and polyprotein products."""

import gzip
import hashlib
import json
from dataclasses import asdict, dataclass
from functools import cached_property, lru_cache
from importlib import import_module
from typing import TYPE_CHECKING, Any

from .reference import ReferenceContext, species_name_for_taxon, species_taxon
from .reference_table import CheckedTSV, packaged_bytes
from .rna import ProteinProduct, RNAEdit
from .source_cds import source_cds_orf

if TYPE_CHECKING:
    from .viral_coverage import (
        download_viral_inventory,
        inspect_viral_inventory,
        viral_contexts,
        viral_inventory_path,
        viral_panel_coverage,
    )
    from .viral_panel import (
        ViralReferenceFiles,
        download_viral_references,
        open_viral_references,
        prune_viral_references,
        select_viral_references,
        viral_annotation_survey,
        viral_genome,
        viral_reference_context,
        viral_reference_summary,
    )
    from .viral_registry import ViralCollection, viral_collection, viral_collections
    from .viral_subsets import (
        normalize_viral_subsets,
        viral_subset_abbreviations,
        viral_subsets,
    )

_CATALOG_SHA256 = "aca0c72948d4cda896d14b32203981bce4759e0c70212c05dca6f3d0e16ed4b4"
_HDV_CATALOG_SHA256 = "d6b6096eac200eade9611e37db1a3fd5e92b76643c2cb15752eb71e9f77086cc"
_TAXONOMY_SHA256 = "0047a975963cbdeccda322e7dd20befd11505fee53a88bf442f693aa14711f05"
_PRODUCTS_SHA256 = "c9e15042824117ebc8f14318c5882feab27e484291d1ea247002cb54b9d8577f"

_BUNDLED_CATALOGS = (
    ("data/viral/hpv16-refseq-CDS.json.gz", _CATALOG_SHA256),
    ("data/viral/hdv-refseq-CDS.json.gz", _HDV_CATALOG_SHA256),
)

TAXONOMY_SCHEMA = "orfdata.viral_taxonomy.v1"
TAXONOMY_COLUMNS = (
    "index",
    "abbreviation",
    "group",
    "genus",
    "virus_type",
    "ictv_species",
    "taxonomy_status",
    "taxonomy_source",
    "host_taxon_ids",
    "host_evidence_kind",
    "host_source",
    "cancer_evidence",
    "aliases",
    "refseq_accession",
    "annotation_notes",
)
_TAXONOMY_TABLE = CheckedTSV(
    resource="data/viral/gdc-grch38-d1-vd1-taxonomy.tsv",
    sha256=_TAXONOMY_SHA256,
    schema=TAXONOMY_SCHEMA,
    columns=TAXONOMY_COLUMNS,
    numeric=("index",),
)
_HOST_EVIDENCE_KINDS = ("documented_curated", "isolation_host", "experimental")
_TAXONOMY_STATUSES = ("classified", "unclassified", "pending_classification")


@dataclass(frozen=True)
class HostAssociation:
    """One source-attributed host link for a viral reference."""

    taxon_id: int
    species: str
    evidence_kind: str
    source: str
    checked_date: str = ""

    def __post_init__(self):
        if type(self.taxon_id) is not int or self.taxon_id < 1:
            raise ValueError("HostAssociation taxon_id must be a positive integer")
        if not isinstance(self.species, str) or not self.species.strip():
            raise ValueError("HostAssociation requires a nonempty species name")
        if self.evidence_kind not in _HOST_EVIDENCE_KINDS:
            raise ValueError(f"evidence_kind must be one of {_HOST_EVIDENCE_KINDS}")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("HostAssociation requires a nonempty source")

    def to_dict(self) -> dict[str, Any]:
        """Serialize this host association to a JSON-compatible dictionary."""
        return asdict(self)


@dataclass(frozen=True)
class ViralProduct:
    """One source-labelled protein product in a viral coding reference."""

    protein_id: str
    gene: str
    product: str


@dataclass(frozen=True)
class ViralReference:
    """One exact viral reference and its source-defined coding paths.

    ``dna`` and ``orfs`` load only when accessed. Host associations describe
    documented hosts with explicit evidence kinds, never an exhaustive host range.
    """

    id: str
    species: str
    taxon_id: int
    host_taxon_ids: tuple[int, ...]
    host_source: str
    group: str
    virus_type: str
    ictv_species: str
    taxonomy_source: str
    length: int
    sequence_md5: str
    sequence_sha256: str
    native_to_reference_rotation: int
    source_accession: str
    source_sha256: str
    source_url: str
    coding_models: int
    products: tuple[ViralProduct, ...]
    scope: str
    catalogue_sha256: str
    bundle: str | None = None  # The installed collection this came from; None when bundled.
    genus: str = ""
    taxonomy_status: str = "classified"
    host_associations: tuple[HostAssociation, ...] = ()
    cancer_evidence: str = ""
    aliases: tuple[str, ...] = ()

    @cached_property
    def dna(self):
        """Complete, checksum-verified forward FASTA bases for this reference."""
        if self.bundle is not None:
            from .viral_installed import installed_sequence
            return installed_sequence(self)
        return viral_reference_sequence(self.id)

    @cached_property
    def orfs(self):
        """Source-defined CDS paths placed on this exact reference."""
        if self.bundle is not None:
            from .viral_installed import installed_orfs
            return installed_orfs(self)
        return viral_orfs(reference_id=self.id)

    def to_dict(self):
        """Return serializable metadata without loading DNA or ORF models."""
        row = asdict(self)
        row.pop("bundle")  # A local path is not part of the reference's identity.
        row["host_taxon_ids"] = list(self.host_taxon_ids)
        row["host_associations"] = [assoc.to_dict() for assoc in self.host_associations]
        row["aliases"] = list(self.aliases)
        row["products"] = list(row["products"])
        row["virus"] = dict(
            group=row.pop("group"),
            genus=row.pop("genus"),
            type=row.pop("virus_type"),
            ictv_species=row.pop("ictv_species"),
            taxonomy_status=row.pop("taxonomy_status"),
            taxonomy_source=row.pop("taxonomy_source"),
        )
        row["source"] = dict(
            accession=row.pop("source_accession"),
            sha256=row.pop("source_sha256"),
            url=row.pop("source_url"),
        )
        return row


def parse_host_associations(
    host_taxon_ids: tuple[int, ...],
    host_source: str,
    evidence_kind: str = "documented_curated",
    checked_date: str = "",
) -> tuple[HostAssociation, ...]:
    """Parse per-host provenance into structured :class:`HostAssociation` records."""
    if not host_taxon_ids:
        return ()
    by_taxon: dict[int, tuple[str, str]] = {}
    for chunk in str(host_source or "").split("; "):
        parts = chunk.split(":", 2)
        if len(parts) == 3 and parts[0].isdigit() and parts[1] in _HOST_EVIDENCE_KINDS:
            by_taxon[int(parts[0])] = (parts[1], parts[2])
    associations = []
    for tid in host_taxon_ids:
        kind, src = by_taxon.get(tid, (evidence_kind if evidence_kind in _HOST_EVIDENCE_KINDS else "documented_curated", host_source or "curated"))
        species = species_name_for_taxon(tid) or f"taxon:{tid}"
        associations.append(HostAssociation(tid, species, kind, src, checked_date))
    return tuple(associations)


@lru_cache(maxsize=1)
def _catalog():
    references = []
    first_cds = []
    for resource, sha256 in _BUNDLED_CATALOGS:
        raw = packaged_bytes(resource, sha256)
        data = json.loads(gzip.decompress(raw))
        if data["schema"] != "orfdata.viral_cds.v2":
            raise ValueError("Unsupported viral CDS catalogue schema")
        if not first_cds:
            first_cds = data["cds"]
        for row in data["references"]:
            enriched = dict(row)
            enriched["_cds"] = data["cds"]
            enriched["_scope"] = data["scope"]
            enriched["_catalogue_sha256"] = sha256
            references.append(enriched)
    return {"schema": "orfdata.viral_cds.v2", "references": references, "cds": first_cds}


def _reference(row, data):
    virus = row["virus"]
    source = row["source"]
    cds_list = row.get("_cds", data["cds"])
    scope = row.get("_scope", data.get("scope", ""))
    cat_sha = row.get("_catalogue_sha256", _CATALOG_SHA256)
    host_tids = tuple(row["host_taxon_ids"])
    if "host_associations" in row:
        assocs = tuple(
            HostAssociation(
                taxon_id=item["taxon_id"],
                species=item["species"],
                evidence_kind=item["evidence_kind"],
                source=item["source"],
                checked_date=item.get("checked_date", ""),
            )
            for item in row["host_associations"]
        )
    else:
        assocs = parse_host_associations(host_tids, row["host_source"], "documented_curated", "2026-10-16")
    genus = virus.get("genus") or ("Alphapapillomavirus" if virus["type"] == "HPV16" else "")
    cancer_evidence = row.get("cancer_evidence") or (
        "IARC Group 1 (carcinogenic to humans)" if virus["type"] == "HPV16" else ""
    )
    return ViralReference(
        id=row["id"],
        species=row["species"],
        taxon_id=row["taxon_id"],
        host_taxon_ids=host_tids,
        host_source=row["host_source"],
        group=virus["group"],
        virus_type=virus["type"],
        ictv_species=virus["ictv_species"],
        taxonomy_source=virus["taxonomy_source"],
        length=row["length"],
        sequence_md5=row["sequence_md5"],
        sequence_sha256=row["sequence_sha256"],
        native_to_reference_rotation=row["native_to_reference_rotation"],
        source_accession=source["accession"],
        source_sha256=source["sha256"],
        source_url=source["url"],
        coding_models=len(row["coding_blocks"]),
        products=tuple(ViralProduct(cds["protein_id"], cds["gene"], cds["product"]) for cds in cds_list),
        scope=scope,
        catalogue_sha256=cat_sha,
        genus=genus,
        taxonomy_status=virus.get("taxonomy_status", "classified"),
        host_associations=assocs,
        cancer_evidence=cancer_evidence,
        aliases=tuple(row.get("aliases", ())),
    )


@lru_cache(maxsize=1)
def _gdc_taxonomy_by_sha256() -> dict[str, dict[str, Any]]:
    """Map exact GDC GenBank and PaVE genome SHA-256 digests to curated taxonomy rows."""
    from .viral_registry import GDC_VIRUSES

    tax_df = _TAXONOMY_TABLE.read()
    checked_date = str(tax_df.attrs.get("checked_date", ""))
    by_abbrev = {}
    for rec in tax_df.to_dict(orient="records"):
        rec["checked_date"] = checked_date
        by_abbrev[str(rec["abbreviation"])] = rec

    by_sha: dict[str, dict[str, Any]] = {}
    for source_name in GDC_VIRUSES.sources():
        ledger = GDC_VIRUSES.source_summary(source_name)
        for row in ledger.itertuples():
            abbrev = str(row.Index)
            sha = str(row.sequence_sha256)
            if sha and abbrev in by_abbrev:
                by_sha[sha] = by_abbrev[abbrev]
    return by_sha


@lru_cache(maxsize=1)
def _curated_products_index() -> dict[tuple[str, str], tuple[ProteinProduct, ...]]:
    """Index curated INSDC polyprotein products by exact ``(genome_sha256, protein_sha256)``."""
    raw = packaged_bytes("data/viral/gdc-grch38-d1-vd1-products.json", _PRODUCTS_SHA256)
    data = json.loads(raw.decode("utf-8"))
    if data.get("schema") != "orfdata.viral_products.v1":
        raise ValueError("Unsupported viral products schema")
    index: dict[tuple[str, str], tuple[ProteinProduct, ...]] = {}
    for entry in data["entries"]:
        key = (entry["genome_sha256"], entry["protein_sha256"])
        index[key] = tuple(ProteinProduct.from_dict(p) for p in entry["products"])
    return index


def curated_viral_products(genome_sha256: str, protein_sequence: str) -> tuple[ProteinProduct, ...]:
    """Return curated INSDC :class:`~orfdata.ProteinProduct` slices matching exact genome and protein hashes."""
    prot_sha = hashlib.sha256(str(protein_sequence).encode("ascii")).hexdigest()
    return _curated_products_index().get((genome_sha256, prot_sha), ())


def viral_taxonomy(*, host=None, group=None, virus_type=None, include_non_gdc=True):
    """Return curated host-association, ICTV taxonomy, and cancer-evidence metadata offline.

    Covers all 200 historical GDC ``GRCh38.d1.vd1`` viral entries (preserving
    pending/unknown rows explicitly without guessing human hosts from names or
    panel inclusion) plus separately qualified non-GDC references such as HDV
    (``NC_001653.2``) when ``include_non_gdc=True``.

    Parameters
    ----------
    host : str or int, optional
        Known host name (for example ``"human"``, ``"macaque"``, ``"chimpanzee"``)
        or positive NCBI host taxon ID.
    group : str, optional
        Curated group label (such as ``"HPV"``, ``"Polyomavirus"``, ``"HDV"``)
        or ICTV genus (case-insensitive).
    virus_type : str, optional
        Curated virus type or alias (such as ``"HPV16"``, ``"MCPyV"``, ``"chrEBV"``,
        ``"SV40"``, ``"HDV"``), case-insensitive.
    include_non_gdc : bool, default True
        Whether to include separately qualified non-GDC references (such as HDV).

    Returns
    -------
    pandas.DataFrame
        Curated taxonomy table with ``panel`` distinguishing ``GRCh38.d1.vd1``
        from ``non-GDC`` entries.
    """
    import pandas as pd

    if host is None:
        host_taxon_id = None
    elif type(host) is int and host > 0:
        host_taxon_id = host
    elif isinstance(host, str) and species_taxon(host) is not None:
        host_taxon_id = species_taxon(host)
    else:
        raise ValueError("host must be a known species name or positive NCBI taxon ID")
    if any(value is not None and (not isinstance(value, str) or not value) for value in (group, virus_type)):
        raise ValueError("group and virus_type must be nonempty names")

    frame = _TAXONOMY_TABLE.read().copy()
    attrs = dict(frame.attrs)
    frame["panel"] = "GRCh38.d1.vd1"
    if include_non_gdc:
        hdv_ref = viral_reference("NC_001653.2", installed=False)
        extra = pd.DataFrame([{
            "index": pd.NA,
            "abbreviation": "HDV",
            "group": hdv_ref.group,
            "genus": hdv_ref.genus,
            "virus_type": hdv_ref.virus_type,
            "ictv_species": hdv_ref.ictv_species,
            "taxonomy_status": hdv_ref.taxonomy_status,
            "taxonomy_source": hdv_ref.taxonomy_source,
            "host_taxon_ids": ",".join(str(t) for t in hdv_ref.host_taxon_ids),
            "host_evidence_kind": "documented_curated",
            "host_source": hdv_ref.host_source,
            "cancer_evidence": hdv_ref.cancer_evidence,
            "aliases": ",".join(hdv_ref.aliases),
            "refseq_accession": hdv_ref.source_accession,
            "annotation_notes": "Non-GDC IARC Group 1 circular minus-sense RNA; S-HDAg and ADAR1-edited L-HDAg",
            "panel": "non-GDC",
        }])
        frame = pd.concat([frame, extra], ignore_index=True)
        frame["index"] = frame["index"].astype("Int64")

    keep = pd.Series(True, index=frame.index)
    if host_taxon_id is not None:
        target = str(host_taxon_id)
        keep &= frame["host_taxon_ids"].map(lambda value: target in str(value).split(",") if value else False)
    if group is not None:
        q = group.casefold()
        keep &= (frame["group"].str.casefold() == q) | (frame["genus"].str.casefold() == q)
    if virus_type is not None:
        q = virus_type.casefold()
        keep &= (
            (frame["virus_type"].str.casefold() == q)
            | (frame["abbreviation"].str.casefold() == q)
            | frame["aliases"].map(lambda value: q in {a.casefold() for a in str(value).split(",") if a})
        )
    result = frame[keep].reset_index(drop=True)
    result.attrs.update(attrs)
    return result


def _every_reference(installed, cache_root):
    """Bundled references, then those of installed collections the bundle does not already hold.

    A collection's genome with the sequence of a bundled reference is that
    reference, so it is listed once, as the bundled one. A different sequence
    under a bundled ID would make the ID ambiguous, so that installed genome is
    ignored with a warning, as is a collection that is damaged: bundled
    lookups never fail because of what is installed.
    """
    data = _catalog()
    found = [_reference(row, data) for row in data["references"]]
    if not installed:
        return found
    import warnings

    from .viral_installed import installed_references

    held = {item.sequence_sha256 for item in found}
    taken = {item.id: item for item in found}
    for item in installed_references(cache_root):
        if item.sequence_sha256 in held:
            continue
        if item.id in taken:
            warnings.warn(f"Ignoring installed viral reference {item.id!r}: the bundled catalogue "
                          f"already uses that ID for a different sequence ({item.bundle})",
                          stacklevel=3)
            continue
        held.add(item.sequence_sha256)
        taken[item.id] = item
        found.append(item)
    return found


def viral_references(*, host=None, group=None, virus_type=None, installed=True, cache_root=None):
    """Find released viral references by documented host, group/genus, and type/alias.

    References of installed collections are listed after the bundled ones.

    Parameters
    ----------
    host : str or int, optional
        Known host name such as ``"human"``, ``"macaque"``, ``"chimpanzee"``,
        or an NCBI host taxon ID. A host association is source-attributed and
        is not a complete host range.
    group : str, optional
        Curated group label (such as ``"HPV"``, ``"Polyomavirus"``, ``"HDV"``)
        or ICTV genus name (case-insensitive).
    virus_type : str, optional
        Named virus type or alias (such as ``"HPV16"``, ``"HDV"``, ``"MCPyV"``,
        ``"chrEBV"``); distinct from ICTV species.
    installed : bool, default True
        Also list the references of collections installed under ``cache_root``.
        This reads local files only. Curated GDC molecules carry curated host
        associations, ICTV species, and cancer-evidence metadata matched by
        exact genome SHA-256; uncurated collections retain raw record lineage
        and isolation host. Pass ``False`` for the bundled catalogue alone.
    cache_root : path, optional
        Where collections are installed; the default ORFdata cache otherwise.

    Returns
    -------
    tuple of ViralReference
        Exact sequence hashes, source/host pins, virus identity and coverage.
        A listed reference is not a complete transcript or exhaustive ORF
        catalogue. DNA and ORFs load only when their properties are accessed.
    """
    if host is None:
        host_taxon_id = None
    elif type(host) is int and host > 0:
        host_taxon_id = host
    elif isinstance(host, str) and species_taxon(host) is not None:
        host_taxon_id = species_taxon(host)
    else:
        raise ValueError("host must be a known species name or positive NCBI taxon ID")
    if any(value is not None and (not isinstance(value, str) or not value)
           for value in (group, virus_type)):
        raise ValueError("group and virus_type must be nonempty names")
    group_q = None if group is None else group.casefold()
    type_q = None if virus_type is None else virus_type.casefold()
    return tuple(
        item for item in _every_reference(installed, cache_root)
        if (host_taxon_id is None or host_taxon_id in item.host_taxon_ids)
        and (group_q is None or item.group.casefold() == group_q or item.genus.casefold() == group_q)
        and (
            type_q is None
            or item.virus_type.casefold() == type_q
            or any(alias.casefold() == type_q for alias in item.aliases)
        )
    )


def viral_reference(reference_id, *, installed=True, cache_root=None):
    """Return one exact viral reference by stable ID, without positional selection.

    Installed collections are searched after the bundled catalogue; see
    :func:`viral_references`.
    """
    matches = [item for item in _every_reference(installed, cache_root) if item.id == reference_id]
    if len(matches) != 1:
        raise ValueError("No unique released viral reference ID matches this name")
    return matches[0]


def viral_reference_sequence(reference_id, *, installed=True, cache_root=None):
    """Return checksum-verified reference bases for one exact ID.

    The sequence uses the forward FASTA alphabet (T rather than U) and may
    represent a virus whose biological genome is RNA. No network is accessed.
    An ID not in the bundled catalogue is looked up in installed collections.
    """
    matches = [row for row in _catalog()["references"] if row["id"] == reference_id]
    if not matches and installed:
        return viral_reference(reference_id, cache_root=cache_root).dna
    if len(matches) != 1:
        raise ValueError("No unique released viral reference ID matches this name")
    row = matches[0]
    sequence = row["reference_sequence"]
    if (len(sequence) != row["length"] or
            hashlib.sha256(sequence.encode("ascii")).hexdigest() != row["sequence_sha256"]):
        raise ValueError("Bundled viral reference sequence checksum mismatch")
    return sequence


def viral_orfs(reference_sequence=None, *, reference_id=None, contig=None, installed=True,
               cache_root=None):
    """Load source-defined CDSs for one exactly matching viral DNA reference.

    Parameters
    ----------
    reference_sequence : str, optional
        Complete forward reference DNA from an alignment. This checks actual
        sequence identity rather than transferring annotation by contig name.
    reference_id : str, optional
        Bundled reference ID from ``viral_references()``. Use this to load the
        reference ORFs without obtaining DNA separately. Supply exactly one
        of ``reference_sequence`` or ``reference_id``.
    contig : str, optional
        The caller's name for this exact DNA in an alignment reference (for
        example ``"chrEBV"`` for EBV). The original versioned source identity
        remains on every ORF's context.
    installed : bool, default True
        Also match the references of collections installed under ``cache_root``
        (see :func:`viral_references`). Local files only; nothing is downloaded.
    cache_root : path, optional
        Where collections are installed; the default ORFdata cache otherwise.

    Returns
    -------
    tuple of TranscriptORF
        Source CDS fragments represented with SourceRNA and TranscriptORF.at.
        Their genomic blocks are 1-based inclusive and their RNA sequence is
        only the available CDS. Full transcript boundaries are not asserted.
        No ribosome, peptide or sample protein-expression evidence is inferred.

    Raises
    ------
    ValueError
        No released coding reference matches, or a source model fails to bind
        and translate exactly. Discovery is available through viral_references.
    """
    if (reference_sequence is None) == (reference_id is None):
        raise ValueError("Provide exactly one of reference_sequence or reference_id")
    sequence = (viral_reference_sequence(reference_id, installed=installed, cache_root=cache_root)
                if reference_id is not None else str(reference_sequence).upper())
    fingerprint = hashlib.sha256(sequence.encode("ascii")).hexdigest()
    data = _catalog()
    matches = [row for row in data["references"] if row["sequence_sha256"] == fingerprint
               and row["length"] == len(sequence)]
    if not matches and installed:
        from .viral_installed import installed_orfs, installed_references

        found = [item for item in installed_references(cache_root)
                 if item.sequence_sha256 == fingerprint and item.length == len(sequence)]
        if len(found) == 1:
            return installed_orfs(found[0], sequence=sequence, contig=contig)
    if len(matches) != 1:
        raise ValueError("No unique released viral coding reference matches this DNA; "
                         "inspect viral_references() for available sequence identities")
    reference = matches[0]
    source = reference["source"]
    label = contig if contig is not None else reference["id"]
    if not isinstance(label, str) or not label:
        raise ValueError("contig must be a nonempty name")
    context = ReferenceContext(
        taxon_id=reference["taxon_id"], species=reference["species"],
        genome_build=reference["id"], annotation_name="NCBI RefSeq",
        annotation_version=source["accession"], sequence_sha256=fingerprint,
        source_sha256=source["sha256"])
    cds_list = reference.get("_cds", data["cds"])
    result = []
    for cds in cds_list:
        protein_id = cds["protein_id"]
        blocks = reference["coding_blocks"][protein_id]
        if cds["phase"] != 0:
            raise ValueError(f"Unsupported partial source codon: {protein_id}")
        edits = tuple(RNAEdit.from_dict(e) for e in cds.get("edits", ()))
        orf = source_cds_orf(
            sequence, blocks, cds["strand"], context=context, label=label,
            accession=source["accession"], protein_id=protein_id, gene=cds["gene"],
            source=f"NCBI RefSeq {source['accession']}", protein=cds["protein_sequence"],
            translation_table=cds["translation_table"], start_complete=cds["start_complete"],
            edits=edits)
        if orf.stop_complete != cds["stop_complete"]:
            raise ValueError(f"Source coding boundaries do not translate exactly: {protein_id}")
        result.append(orf)
    return tuple(result)


VIRAL_REEXPORTS = {
    name: module
    for module, names in {
        "viral_coverage": (
            "download_viral_inventory",
            "inspect_viral_inventory",
            "viral_contexts",
            "viral_inventory_path",
            "viral_panel_coverage",
        ),
        "viral_panel": (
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
        "viral_registry": (
            "ViralCollection",
            "viral_collection",
            "viral_collections",
        ),
        "viral_subsets": (
            "normalize_viral_subsets",
            "viral_subset_abbreviations",
            "viral_subsets",
        ),
    }.items()
    for name in names
}


def __getattr__(name):
    """Lazily expose consolidated viral collection, panel, coverage, and subset helpers."""
    module = VIRAL_REEXPORTS.get(name)
    if module is not None:
        value = getattr(import_module(f".{module}", __package__), name)
        globals()[name] = value
        return value
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    """Return the consolidated public viral API namespace."""
    return sorted(__all__)


__all__ = [
    "HostAssociation",
    "ViralCollection",
    "ViralProduct",
    "ViralReference",
    "ViralReferenceFiles",
    "download_viral_inventory",
    "download_viral_references",
    "inspect_viral_inventory",
    "normalize_viral_subsets",
    "open_viral_references",
    "prune_viral_references",
    "select_viral_references",
    "viral_annotation_survey",
    "viral_collection",
    "viral_collections",
    "viral_contexts",
    "viral_genome",
    "viral_inventory_path",
    "viral_orfs",
    "viral_panel_coverage",
    "viral_reference",
    "viral_reference_context",
    "viral_reference_sequence",
    "viral_reference_summary",
    "viral_references",
    "viral_subset_abbreviations",
    "viral_subsets",
    "viral_taxonomy",
]
