"""Core data-model types for `orfdata.proteome`."""

import gzip
import hashlib
import io
import json
import re
from dataclasses import asdict, dataclass, field, replace
from pathlib import Path
from types import MappingProxyType
from typing import Mapping, Optional
from urllib.parse import quote

from .fasta import iter_fasta
from .model import TranscriptORF, versioned_id
from .reference import ReferenceContext
from .viral import ViralProduct

# Evidence labels reported for an included ORF. Snapshots from before 0.28.0 keep "shotgun" and "mhc".
_EVIDENCE_LABELS = ("ribosome", "proteomics", "immunopeptidomics", "ms_unclassified")


def _evidence_labels(evidence):
    """Evidence kinds for a FASTA header; "ms" for MS support whose assay the source doesn't name."""
    labels = [m for m in _EVIDENCE_LABELS if evidence.has_evidence(m)]
    if evidence.has_evidence("ms") and not set(labels) - {"ribosome"}:
        labels.append("ms")
    return tuple(labels)


def _known(value):
    """Spell a three-state boolean without collapsing false into unknown."""
    return "unknown" if value is None else str(value).lower()


def _fasta_description_value(value):
    """Escape one FASTA description value so it cannot add fields or records."""
    return quote(str(value), safe=".,:@+-_")


@dataclass(frozen=True)
class BindingFailure:
    """A catalogue ORF that did not bind to a transcript, and why."""

    orf_id: str
    transcript_id: str
    reason: str


@dataclass(frozen=True)
class Occurrence:
    """One transcript encoding a protein, with the coding path's coordinates.

    ``start`` and ``end`` slice the transcript's spliced sequence; the genomic
    ``coding_blocks`` are 1-based inclusive. ``on_source_transcript`` says
    whether the protein's source defines it on this transcript.
    """

    transcript_id: str
    gene_id: str
    gene_name: Optional[str]
    transcript_biotype: Optional[str]
    contig: str
    strand: str
    start: Optional[int]
    end: Optional[int]
    coding_blocks: tuple
    on_source_transcript: bool

    def __post_init__(self):
        object.__setattr__(self, "coding_blocks", tuple(tuple(block) for block in self.coding_blocks))

    @classmethod
    def from_orf(cls, orf):
        transcript = orf.transcript
        return cls(versioned_id(transcript), transcript.gene_id, transcript.gene_name or None,
                   transcript.biotype, transcript.contig, transcript.strand, orf.start, orf.end,
                   tuple(tuple(b) for b in orf.coding_blocks), orf.on_source_transcript)


_OCCURRENCE_FIELDS = ("transcript_id", "gene_id", "gene_name", "transcript_biotype", "contig", "strand",
                      "start", "end", "coding_blocks", "on_source_transcript")


@dataclass(frozen=True)
class DerivedProtein:
    """A supplied sample-specific protein sequence with explicit parentage.

    The caller supplies amino acids; this record does not infer translation or
    establish expression. ``change_ids`` identify the variants or other events
    used to derive it, in the caller's own namespace.
    """

    accession: str
    sequence: str
    parent_accessions: tuple
    sample_id: str
    change_ids: tuple
    source: str
    source_sha256: Optional[str] = None
    parent_transcript_ids: tuple = ()

    def __post_init__(self):
        if any(isinstance(value, str) for value in
               (self.parent_accessions, self.change_ids, self.parent_transcript_ids)):
            raise TypeError("Parent accessions, transcripts and change IDs must be collections")
        object.__setattr__(self, "parent_accessions", tuple(self.parent_accessions))
        object.__setattr__(self, "change_ids", tuple(self.change_ids))
        object.__setattr__(self, "parent_transcript_ids", tuple(self.parent_transcript_ids))
        if not isinstance(self.accession, str) or not self.accession or re.search(r"\s", self.accession):
            raise ValueError("A derived protein needs a whitespace-free accession")
        if not isinstance(self.sequence, str) or re.fullmatch(r"[A-Z*]+", self.sequence) is None:
            raise ValueError("A derived protein needs an uppercase amino-acid sequence")
        if not self.parent_accessions or any(not isinstance(p, str) or not p or re.search(r"[\s,]", p)
                                               for p in self.parent_accessions):
            raise ValueError("A derived protein needs parent protein accessions")
        if self.parent_transcript_ids and len(self.parent_transcript_ids) != len(self.parent_accessions):
            raise ValueError("Specify one transcript per parent protein")
        if any(t is not None and (not isinstance(t, str) or not t or re.search(r"[\s,]", t))
               for t in self.parent_transcript_ids):
            raise ValueError("Parent transcript IDs must be nonempty IDs or None")
        if not isinstance(self.sample_id, str) or not self.sample_id or re.search(r"[\s,]", self.sample_id):
            raise ValueError("A derived protein needs a sample ID")
        if not self.change_ids or any(not isinstance(c, str) or not c or re.search(r"[\s,]", c)
                                      for c in self.change_ids):
            raise ValueError("A derived protein needs change IDs")
        if not isinstance(self.source, str) or not self.source.strip():
            raise ValueError("A derived protein needs a source")
        if self.source_sha256 is not None and re.fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None:
            raise ValueError("source_sha256 must be a lowercase SHA-256 hex digest")


@dataclass(frozen=True)
class ProteinDerivation:
    """Parent proteins and sample events behind one supplied protein sequence."""

    parent_accessions: tuple
    parent_sources: tuple
    sample_id: str
    change_ids: tuple
    parent_gene_ids: tuple
    parent_transcript_ids: tuple
    source_sha256: Optional[str] = None

    def __post_init__(self):
        if any(not isinstance(value, tuple) for value in
               (self.parent_accessions, self.parent_sources, self.change_ids,
                self.parent_gene_ids, self.parent_transcript_ids)):
            raise TypeError("Derivation parents, sources, changes and annotations must be tuples")
        if not self.parent_accessions or len(self.parent_accessions) != len(self.parent_sources):
            raise ValueError("A derivation needs one parent source per parent accession")
        if len(set(self.parent_accessions)) != len(self.parent_accessions):
            raise ValueError("A derivation cannot repeat a parent accession")
        if (len(self.parent_gene_ids) != len(self.parent_accessions)
                or len(self.parent_transcript_ids) != len(self.parent_accessions)):
            raise ValueError("A derivation needs gene and transcript annotations for each parent")
        if any(value is not None and (not isinstance(value, str) or not value) for value in
               self.parent_gene_ids + self.parent_transcript_ids):
            raise ValueError("Parent gene and transcript IDs must be strings or absent")
        if (any(not isinstance(value, str) or not value or re.search(r"[\s,]", value) for value in
                self.parent_accessions + self.parent_sources + self.change_ids)
                or not isinstance(self.sample_id, str) or not self.sample_id
                or re.search(r"[\s,]", self.sample_id)
                or not self.change_ids):
            raise ValueError("A derivation needs a sample and change IDs")
        if self.source_sha256 is not None and re.fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None:
            raise ValueError("source_sha256 must be a lowercase SHA-256 hex digest")


@dataclass(frozen=True)
class ProducerInfo:
    """Source identity and declared context for an externally supplied protein.

    The producer supplies the amino acids separately. Gene/transcript/ORF IDs
    here are source claims, not fabricated genomic ``Occurrence`` mappings.
    ``reference=None`` means the producer has not qualified an exact reference.
    """

    origin: str
    method: str
    tool: str
    native_id: str
    tool_version: Optional[str] = None
    provider: Optional[str] = None
    exporter: Optional[str] = field(default=None, repr=False, compare=False)
    sample_id: Optional[str] = None
    run_id: Optional[str] = None
    gene_ids: tuple = ()
    gene_names: tuple = ()
    transcript_ids: tuple = ()
    orf_ids: tuple = ()
    reference: Optional[ReferenceContext] = None
    start_complete: Optional[bool] = None
    stop_complete: Optional[bool] = None
    source_sha256: Optional[str] = None
    host_taxon_ids: tuple = ()
    host_source: Optional[str] = None
    orf_kind: Optional[str] = None
    exporters: tuple[str, ...] = ()

    def __post_init__(self):
        for name in ("origin", "method", "tool", "native_id"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"Producer {name} must be a nonempty string")
        for name in ("tool_version", "provider", "exporter", "sample_id", "run_id",
                     "host_source", "orf_kind"):
            value = getattr(self, name)
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise ValueError(f"Producer {name} must be a nonempty string or None")
        for name in ("gene_ids", "gene_names", "transcript_ids", "orf_ids"):
            value = getattr(self, name)
            if isinstance(value, str):
                raise TypeError(f"Producer {name} must be a collection of IDs")
            value = tuple(value)
            if any(not isinstance(item, str) or not item.strip() for item in value):
                raise ValueError(f"Producer {name} must contain nonempty strings")
            object.__setattr__(self, name, value)
        if isinstance(self.exporters, str):
            raise TypeError("Producer exporters must be a collection of names")
        exporters = tuple(sorted(set((*self.exporters,
                                      *((self.exporter,) if self.exporter is not None else ())))))
        if any(not isinstance(value, str) or not value.strip() for value in exporters):
            raise ValueError("Producer exporters must contain nonempty strings")
        object.__setattr__(self, "exporters", exporters)
        object.__setattr__(self, "exporter", exporters[0] if len(exporters) == 1 else None)
        if self.reference is not None and not isinstance(self.reference, ReferenceContext):
            raise TypeError("Producer reference must be a ReferenceContext or None")
        for name in ("start_complete", "stop_complete"):
            if getattr(self, name) is not None and type(getattr(self, name)) is not bool:
                raise ValueError(f"Producer {name} must be True, False, or None")
        if self.source_sha256 is not None and re.fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None:
            raise ValueError("Producer source_sha256 must be a lowercase SHA-256")
        if isinstance(self.host_taxon_ids, (str, int)):
            raise TypeError("Producer host_taxon_ids must be a collection")
        object.__setattr__(self, "host_taxon_ids", tuple(sorted(set(self.host_taxon_ids))))
        if any(type(taxon) is not int or taxon < 1 for taxon in self.host_taxon_ids):
            raise ValueError("Producer host taxa must be positive NCBI taxon IDs")
        if self.origin == "viral":
            if not self.host_taxon_ids or self.host_source is None:
                raise ValueError("A viral producer entry needs sourced host associations")
        elif self.host_taxon_ids or self.host_source is not None:
            raise ValueError("Only viral producer entries may declare host associations")


def _producer_accession(info, taxon_id):
    """A reversible, source-qualified ID; producer-native IDs remain separate."""
    components = dict(taxon=taxon_id, origin=info.origin, method=info.method,
                      tool=info.tool, version=info.tool_version, provider=info.provider,
                      sample=info.sample_id, run=info.run_id,
                      native=info.native_id, reference=None if info.reference is None else info.reference.key,
                      source_sha256=info.source_sha256)
    return "producer|" + "|".join(f"{name}={quote(str(value), safe='')}"
                                    for name, value in components.items() if value is not None)


def _record_key(record):
    fields = dict(namespace=record.namespace, provider=record.provider,
                  sample=record.sample_id, run=record.run_id,
                  kind=record.kind, native=record.native_id)
    return "record|" + "|".join(f"{name}={quote(value, safe='')}"
                                  for name, value in fields.items() if value is not None)


def _freeze_json(value, *, label="Producer payload"):
    """Recursively freeze JSON-compatible metadata so caller or attribute mutations cannot drift."""
    if isinstance(value, Mapping):
        if any(not isinstance(key, str) for key in value):
            raise TypeError(f"{label} object keys must be strings")
        return MappingProxyType({key: _freeze_json(item, label=label) for key, item in value.items()})
    if isinstance(value, (list, tuple)):
        return tuple(_freeze_json(item, label=label) for item in value)
    if value is None or type(value) in (str, int, float, bool):
        if type(value) is float and not (-float("inf") < value < float("inf")):
            raise ValueError(f"{label} numbers must be finite")
        return value
    raise TypeError(f"{label} contains a non-JSON value: {type(value).__name__}")


def _thaw_json(value):
    if isinstance(value, Mapping):
        return {key: _thaw_json(item) for key, item in value.items()}
    if isinstance(value, (list, tuple)):
        return [_thaw_json(item) for item in value]
    return value


def _json(value):
    """Plain JSON form, so identities do not depend on tuples versus lists."""
    return json.loads(json.dumps(_thaw_json(value)))


@dataclass(frozen=True)
class ProducerRecord:
    """Versioned producer record, including translations, evidence and events.

    The core retains ``payload`` without interpreting its producer schema.
    ``status`` distinguishes events without a sequence from an absent record.
    Evidence ``support`` states what was observed, independently of links to
    translations or proteins. ``scope`` identifies the observed material.
    """

    namespace: str
    schema_version: str
    kind: str
    native_id: str
    provider: Optional[str] = None
    exporter: Optional[str] = field(default=None, repr=False, compare=False)
    sample_id: Optional[str] = None
    run_id: Optional[str] = None
    status: Optional[str] = None
    support: Optional[str] = None
    scope: Mapping = field(default_factory=dict)
    complete: Optional[bool] = None
    limits: Mapping = field(default_factory=dict)
    payload: Mapping = field(default_factory=dict)
    exporters: tuple[str, ...] = ()

    def __post_init__(self):
        for name in ("namespace", "schema_version", "kind", "native_id"):
            value = getattr(self, name)
            if not isinstance(value, str) or not value.strip():
                raise ValueError(f"Producer record {name} must be a nonempty string")
        for name in ("provider", "exporter", "sample_id", "run_id", "status", "support"):
            value = getattr(self, name)
            if value is not None and (not isinstance(value, str) or not value.strip()):
                raise ValueError(f"Producer record {name} must be a nonempty string or None")
        if isinstance(self.exporters, str):
            raise TypeError("Producer record exporters must be a collection of names")
        exporters = tuple(sorted(set((*self.exporters,
                                      *((self.exporter,) if self.exporter is not None else ())))))
        if any(not isinstance(value, str) or not value.strip() for value in exporters):
            raise ValueError("Producer record exporters must contain nonempty strings")
        object.__setattr__(self, "exporters", exporters)
        object.__setattr__(self, "exporter", exporters[0] if len(exporters) == 1 else None)
        if self.complete is not None and type(self.complete) is not bool:
            raise ValueError("Producer record complete must be True, False, or None")
        if self.kind == "evidence" and self.support is None:
            raise ValueError("Producer evidence needs an explicit support type")
        if self.kind == "evidence" and not self.scope:
            raise ValueError("Producer evidence needs an explicit observation scope")
        if self.kind == "event" and self.status is None:
            raise ValueError("Producer event needs an explicit outcome status")
        for name in ("scope", "limits", "payload"):
            value = getattr(self, name)
            if not isinstance(value, Mapping):
                raise TypeError(f"Producer record {name} must be a JSON object")
            object.__setattr__(self, name, _freeze_json(dict(value)))

    @property
    def key(self):
        return _record_key(self)

    def to_dict(self):
        result = {name: getattr(self, name) for name in
                  ("namespace", "schema_version", "kind", "native_id", "provider",
                   "sample_id", "run_id", "status", "support", "complete")}
        result.update(exporters=list(self.exporters), scope=_thaw_json(self.scope),
                      limits=_thaw_json(self.limits),
                      payload=_thaw_json(self.payload))
        return result


@dataclass(frozen=True)
class ProducerLink:
    """A typed relationship from a producer record to a record or protein."""

    source: str
    target: str
    target_kind: str
    relation: str
    payload: Mapping = field(default_factory=dict)

    def __post_init__(self):
        if any(not isinstance(getattr(self, name), str) or not getattr(self, name).strip()
               for name in ("source", "target", "relation")):
            raise ValueError("Producer links need source, target and relation IDs")
        if self.target_kind not in ("protein", "record"):
            raise ValueError("Producer link target_kind must be 'protein' or 'record'")
        if not isinstance(self.payload, Mapping):
            raise TypeError("Producer link payload must be a JSON object")
        object.__setattr__(self, "payload", _freeze_json(dict(self.payload)))

    def to_dict(self):
        return dict(source=self.source, target=self.target, target_kind=self.target_kind,
                    relation=self.relation, payload=_thaw_json(self.payload))


@dataclass(frozen=True)
class ProteinSequence:
    """One protein: its sequence, identity, source and every transcript encoding it.

    ``kind`` is ``"annotated"``, ``"extra_orf"``, ``"protein_set"``, ``"viral"``,
    ``"derived"`` or ``"external"``. ``accession``
    is the versioned protein ID, the source ORF ID or the viral protein ID.
    ``occurrences`` lists every transcript of this genome encoding the protein,
    the source's own transcript first; viral proteins have none. ``gene_id``,
    ``gene_name``, ``transcript_id``, ``contig`` and ``transcript_biotype``
    describe the first occurrence. ``source_binding`` explains why an extra ORF
    could not be placed on its source's own transcript; it is None when it was.
    ``orf_type`` is an extra ORF's source category, kept verbatim, and
    ``evidence`` lists its supporting evidence types; ``evidence_detail`` holds
    the source's evidence records. ``equivalent_ids`` lists other sources'
    ``source:id`` for the same extra ORF when catalogues were merged. Bundled
    viral proteins keep their source's gene and product labels separately.
    Supplied sample-derived proteins keep parent accessions and annotations,
    change IDs and sample provenance in ``derivation``; their ``occurrences``
    remain empty because reference coordinates may no longer describe them.
    """

    accession: str
    sequence: str
    kind: str
    taxon_id: Optional[int]
    source: str
    orf_type: Optional[str] = None
    evidence: tuple = ()
    evidence_detail: Optional[Mapping] = field(default=None, compare=False)
    occurrences: tuple = ()
    source_transcript_id: Optional[str] = None
    source_binding: Optional[str] = None
    equivalent_ids: tuple = ()
    orf: Optional[TranscriptORF] = field(default=None, compare=False, repr=False)
    viral_gene: Optional[str] = None
    viral_product: Optional[str] = None
    derivation: Optional[ProteinDerivation] = None
    producer: Optional[ProducerInfo] = None

    def __post_init__(self):
        object.__setattr__(self, "evidence", tuple(self.evidence))
        object.__setattr__(self, "occurrences", tuple(self.occurrences))
        object.__setattr__(self, "equivalent_ids", tuple(self.equivalent_ids))
        if self.evidence_detail is not None:
            object.__setattr__(
                self,
                "evidence_detail",
                _freeze_json(_json(self.evidence_detail), label="Protein evidence metadata"),
            )
        if self.taxon_id is not None and (type(self.taxon_id) is not int or self.taxon_id < 1):
            raise ValueError("Protein taxon_id must be a positive NCBI taxon ID or None")
        if (self.kind == "derived") != (self.derivation is not None):
            raise ValueError("Only derived proteins have derivation metadata")
        if (self.kind == "external") != (self.producer is not None):
            raise ValueError("Only external proteins have producer metadata")
        if self.derivation is not None and self.accession in self.derivation.parent_accessions:
            raise ValueError("A derived protein cannot name itself as a parent")
        if self.producer is not None:
            if not isinstance(self.producer, ProducerInfo):
                raise TypeError("External protein producer metadata must be ProducerInfo")
            if (self.accession != _producer_accession(self.producer, self.taxon_id)
                    or self.occurrences or self.orf is not None or self.derivation is not None
                    or self.source_transcript_id is not None):
                raise ValueError("External proteins require a source-qualified ID and no fabricated occurrence")
            if not isinstance(self.sequence, str) or re.fullmatch(r"[A-Z*]+", self.sequence) is None:
                raise ValueError("An external protein needs its supplied uppercase amino-acid sequence")
            if self.producer.reference is not None and self.producer.reference.taxon_id != self.taxon_id:
                raise ValueError("Producer reference and protein taxon disagree")

    @classmethod
    def from_producer(
        cls, sequence: str, *, producer: ProducerInfo, taxon_id: int | None = None
    ) -> "ProteinSequence":
        """Accept supplied amino acids without requiring a parent or mapping.

        An exact producer reference supplies its taxon when ``taxon_id`` is
        omitted. With neither, the source taxon remains unknown.
        """
        if not isinstance(producer, ProducerInfo):
            raise TypeError("producer must be ProducerInfo")
        if taxon_id is None and producer.reference is not None:
            taxon_id = producer.reference.taxon_id
        if taxon_id is not None and (type(taxon_id) is not int or taxon_id < 1):
            raise ValueError("External protein taxon_id must be a positive NCBI taxon ID or None")
        return cls(_producer_accession(producer, taxon_id), sequence, "external", taxon_id,
                   f"producer:{producer.tool}", producer=producer)

    @property
    def _first(self):
        return self.occurrences[0] if self.occurrences else None

    @property
    def gene_id(self):
        if self.producer is not None:
            return self.producer.gene_ids[0] if len(self.producer.gene_ids) == 1 else None
        return self._first and self._first.gene_id

    @property
    def gene_name(self):
        if self.producer is not None:
            return self.producer.gene_names[0] if len(self.producer.gene_names) == 1 else None
        return self._first.gene_name if self._first else self.viral_gene

    @property
    def transcript_id(self):
        if self.producer is not None:
            return self.producer.transcript_ids[0] if len(self.producer.transcript_ids) == 1 else None
        return self._first and self._first.transcript_id

    @property
    def contig(self):
        return self._first and self._first.contig

    @property
    def transcript_biotype(self):
        return self._first and self._first.transcript_biotype

    @property
    def protein_source(self):
        """The protein source, using names independent of annotation status."""
        if self.producer is not None:
            return self.producer.origin
        if self.kind == "derived" and self.derivation is not None:
            sources = set(self.derivation.parent_sources)
            return next(iter(sources)) if len(sources) == 1 else "mixed"
        return {"annotated": "reference_cds", "extra_orf": "nc_orf",
                "protein_set": "protein_set", "viral": "viral"}[self.kind]

    def fasta_token(self):
        """Readable, source-qualified first FASTA token, stable offline."""
        producer = self.producer
        if producer is not None:
            names = producer.gene_names or producer.gene_ids
            method, tool, sample, native = (producer.method, producer.tool,
                                            producer.sample_id, producer.native_id)
            orf_kind = producer.orf_kind
            producer_fields = [
                ("version", producer.tool_version),
                ("provider", producer.provider),
                ("exporters", ",".join(producer.exporters) or None),
                ("reference", None if producer.reference is None else producer.reference.key),
                ("start", _known(producer.start_complete)),
                ("stop", _known(producer.stop_complete)),
            ]
        else:
            names = tuple(gene for gene in (self.gene_name or self.gene_id,) if gene)
            if self.derivation is not None:
                names = tuple(dict.fromkeys(gene for gene in
                                            self.derivation.parent_gene_ids if gene)) or names
            method = {"annotated": "annotation", "extra_orf": "catalogue",
                      "protein_set": "import", "viral": "reference",
                      "derived": "derivation"}[self.kind]
            tool = self.source.split(":", 1)[0]
            sample = None if self.derivation is None else self.derivation.sample_id
            native = self.accession
            orf_kind = self.orf_type
            producer_fields = []
        if orf_kind is None:
            orf_kind = "CDS" if self.protein_source == "reference_cds" else "unknown"
        fields = [
            ("origin", self.protein_source), ("orf", orf_kind), ("method", method),
            ("tool", tool), ("gene", ",".join(names) if names else "unknown"),
            ("aa", len(self.sequence)),
            ("taxon", self.taxon_id if self.taxon_id is not None else "unknown"),
            ("source", self.source),
            ("sample", sample), ("run", None if producer is None else producer.run_id),
            ("id", native), ("key", hashlib.sha256(self.accession.encode()).hexdigest()[:16]),
        ]
        fields[4:4] = producer_fields
        if len(names) > 1:
            fields.insert(5, ("gene_count", len(names)))
        return "|".join(f"{name}={quote(str(value), safe='')}" for name, value in fields
                        if value is not None)

    def fasta_header(self, *, token=None):
        first = self._first
        fields = dict(kind=self.kind, protein_source=self.protein_source, taxon=self.taxon_id,
                      source=self.source, gene=self.gene_id,
                      gene_name=self.gene_name, transcript=self.transcript_id, contig=self.contig,
                      transcript_biotype=self.transcript_biotype, orf_type=self.orf_type,
                      product=self.viral_product,
                      sample=None if self.derivation is None else self.derivation.sample_id,
                      producer=None if self.producer is None else self.producer.tool,
                      tool_version=None if self.producer is None else self.producer.tool_version,
                      provider=None if self.producer is None else self.producer.provider,
                      exporters=None if self.producer is None or not self.producer.exporters else
                      ",".join(self.producer.exporters),
                      method=None if self.producer is None else self.producer.method,
                      native_id=None if self.producer is None else self.producer.native_id,
                      producer_reference=None if self.producer is None or
                      self.producer.reference is None else self.producer.reference.key,
                      start_complete=None if self.producer is None else
                      _known(self.producer.start_complete),
                      stop_complete=None if self.producer is None else
                      _known(self.producer.stop_complete),
                      producer_source_sha256=None if self.producer is None else
                      self.producer.source_sha256,
                      producer_sample=None if self.producer is None else self.producer.sample_id,
                      producer_genes=None if self.producer is None or
                      len(self.producer.gene_names) < 2 else ",".join(self.producer.gene_names),
                      derived_from=None if self.derivation is None else
                      ",".join(self.derivation.parent_accessions),
                      parent_genes=None if self.derivation is None or
                      not any(self.derivation.parent_gene_ids) else
                      ",".join(gene or "-" for gene in self.derivation.parent_gene_ids),
                      parent_transcripts=None if self.derivation is None or
                      not any(self.derivation.parent_transcript_ids) else
                      ",".join(transcript or "-" for transcript in self.derivation.parent_transcript_ids),
                      changes=None if self.derivation is None else ",".join(self.derivation.change_ids),
                      source_sha256=None if self.derivation is None else self.derivation.source_sha256,
                      evidence=",".join(self.evidence) or None,
                      source_transcript=self.source_transcript_id
                      if first is not None and not first.on_source_transcript else None,
                      equivalent=",".join(self.equivalent_ids) or None,
                      transcripts=len(self.occurrences) if len(self.occurrences) > 1 else None)
        described = " ".join(f"{key}={_fasta_description_value(value)}"
                             for key, value in fields.items() if value is not None)
        return f">{self.fasta_token() if token is None else token} {described}"

    def to_dict(self):
        return dict(accession=self.accession, sequence=self.sequence, kind=self.kind,
                    taxon_id=self.taxon_id, source=self.source, orf_type=self.orf_type,
                    evidence=list(self.evidence),
                    evidence_detail=None if self.evidence_detail is None else _thaw_json(self.evidence_detail),
                    occurrences=[[getattr(o, name) for name in _OCCURRENCE_FIELDS] for o in self.occurrences],
                    source_transcript_id=self.source_transcript_id, source_binding=self.source_binding,
                    **({"equivalent_ids": list(self.equivalent_ids)} if self.equivalent_ids else {}),
                    **({"viral_gene": self.viral_gene} if self.viral_gene is not None else {}),
                    **({"viral_product": self.viral_product} if self.viral_product is not None else {}),
                    **({"derivation": asdict(self.derivation)} if self.derivation is not None else {}),
                    **({"producer": {name: value for name, value in asdict(self.producer).items()
                                      if name != "exporter"
                                      and (name != "orf_kind" or value is not None)}}
                       if self.producer is not None else {}))

    @classmethod
    def from_dict(cls, record):
        record = dict(record)
        record["evidence"] = tuple(record.get("evidence", ()))
        record["equivalent_ids"] = tuple(record.get("equivalent_ids", ()))
        if record.get("derivation") is not None:
            derivation = record["derivation"]
            record["derivation"] = ProteinDerivation(
                parent_accessions=tuple(derivation["parent_accessions"]),
                parent_sources=tuple(derivation["parent_sources"]),
                sample_id=derivation["sample_id"], change_ids=tuple(derivation["change_ids"]),
                parent_gene_ids=tuple(derivation["parent_gene_ids"]),
                parent_transcript_ids=tuple(derivation["parent_transcript_ids"]),
                source_sha256=derivation.get("source_sha256"))
        if record.get("producer") is not None:
            producer = dict(record["producer"])
            producer["exporters"] = tuple(producer.get("exporters", ()))
            if producer.get("reference") is not None:
                producer["reference"] = ReferenceContext(**producer["reference"])
            record["producer"] = ProducerInfo(**producer)
        occurrences = []
        for values in record.get("occurrences", ()):
            row = dict(zip(_OCCURRENCE_FIELDS, values, strict=True))
            occurrences.append(
                Occurrence(
                    transcript_id=row["transcript_id"],
                    gene_id=row["gene_id"],
                    gene_name=row["gene_name"],
                    transcript_biotype=row["transcript_biotype"],
                    contig=row["contig"],
                    strand=row["strand"],
                    start=row["start"],
                    end=row["end"],
                    coding_blocks=tuple(map(tuple, row["coding_blocks"])),
                    on_source_transcript=row["on_source_transcript"],
                )
            )
        record["occurrences"] = tuple(occurrences)
        return cls(**record)


def _merge_protein(first, second):
    """Combine exporter paths for one source protein, rejecting biological conflicts."""
    if first.accession != second.accession:
        raise ValueError("Cannot merge proteins with different accessions")
    if first.producer is None or second.producer is None:
        if first.to_dict() != second.to_dict():
            raise ValueError(f"Conflicting protein identity: {first.accession}")
        return first
    first_base = replace(first, producer=replace(first.producer, exporter=None, exporters=()))
    second_base = replace(second, producer=replace(second.producer, exporter=None, exporters=()))
    if first_base.to_dict() != second_base.to_dict():
        raise ValueError(f"Conflicting protein identity: {first.accession}")
    exporters = tuple(sorted(set(first.producer.exporters + second.producer.exporters)))
    return replace(first, producer=replace(first.producer, exporter=None, exporters=exporters))


def _merge_producer_record(first, second):
    """Combine exporter paths for one source record, rejecting content conflicts."""
    if first.key != second.key:
        raise ValueError("Cannot merge producer records with different keys")
    if (replace(first, exporter=None, exporters=()).to_dict()
            != replace(second, exporter=None, exporters=()).to_dict()):
        raise ValueError(f"Conflicting producer record identity: {first.key}")
    exporters = tuple(sorted(set(first.exporters + second.exporters)))
    return replace(first, exporter=None, exporters=exporters)


@dataclass(frozen=True)
class ProteinSet:
    """Named protein sequences from one source, without inferred placement or use.

    An exact ``reference`` supplies its taxon when ``taxon_id`` is omitted.
    """

    name: str
    proteins: tuple[tuple[str, str], ...]
    source: str
    taxon_id: Optional[int] = None
    reference: Optional[ReferenceContext] = None
    source_sha256: Optional[str] = None

    def __post_init__(self):
        object.__setattr__(self, "proteins", tuple(tuple(p) for p in self.proteins))
        if not all(isinstance(value, str) and value.strip() for value in (self.name, self.source)):
            raise ValueError("A protein set requires a name and source")
        if self.taxon_id is not None and (type(self.taxon_id) is not int or self.taxon_id < 1):
            raise ValueError("Protein set taxon_id must be a positive NCBI taxon ID or None")
        if self.reference is not None and not isinstance(self.reference, ReferenceContext):
            raise TypeError("Protein set reference must be a ReferenceContext or None")
        if self.reference is not None and self.taxon_id is None:
            object.__setattr__(self, "taxon_id", self.reference.taxon_id)
        if self.reference is not None and self.reference.taxon_id != self.taxon_id:
            raise ValueError("Protein set reference and taxon disagree")
        if self.source_sha256 is not None and re.fullmatch(r"[0-9a-f]{64}", self.source_sha256) is None:
            raise ValueError("Protein set source_sha256 must be a lowercase SHA-256")
        if not self.proteins:
            raise ValueError("A protein set requires proteins")
        for accession, sequence in self.proteins:
            if (not isinstance(accession, str) or not accession or re.search(r"\s", accession)
                    or not isinstance(sequence, str)
                    or re.fullmatch(r"[A-Z*]+", sequence) is None):
                raise ValueError(f"Invalid protein record: {accession!r}")
        if len({a for a, _ in self.proteins}) != len(self.proteins):
            raise ValueError("Duplicate protein accessions")

    @classmethod
    def from_fasta(
        cls,
        path: str | Path,
        *,
        name: str,
        taxon_id: int | None = None,
        reference: ReferenceContext | None = None,
        source: str | None = None,
    ) -> "ProteinSet":
        """Read a protein FASTA; a terminal stop character is removed."""
        raw = Path(path).read_bytes()
        text = (gzip.decompress(raw) if raw.startswith(b"\x1f\x8b") else raw).decode("ascii")
        proteins = tuple(
            (accession, sequence.removesuffix("*"))
            for accession, sequence in iter_fasta(io.StringIO(text), upper=True, source_name=str(path))
        )
        return cls(name=name, proteins=proteins, source=source or Path(path).name,
                   taxon_id=taxon_id, reference=reference,
                   source_sha256=hashlib.sha256(raw).hexdigest())

    def to_dict(self) -> dict[str, object]:
        """Return the set's source identity and sequences as plain data."""
        return {
            "name": self.name,
            "proteins": [list(protein) for protein in self.proteins],
            "source": self.source,
            "taxon_id": self.taxon_id,
            "reference": None if self.reference is None else self.reference.to_dict(),
            "source_sha256": self.source_sha256,
        }


@dataclass(frozen=True)
class _ViralInput:
    proteins: ProteinSet
    host_taxon_ids: frozenset[int]
    host_source: str
    products: tuple[ViralProduct, ...] = ()
