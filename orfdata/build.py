"""Rebuild the offline uORF reference from checksum-pinned public source data.

Run as ``python -m orfdata.build --help`` from the checkout.
Only building needs openpyxl; preparing the author's Rdata also needs Rscript.
The installed catalogue and query API need neither, and never access the network.
"""

import csv
import gzip
import json
import os
import subprocess
import tarfile
import tempfile
from collections import defaultdict
from pathlib import Path

from orfdata.cache import file_sha256
from orfdata.catalog import load_catalog, load_uorf_catalog
from orfdata.fasta import iter_fasta
from orfdata.gtf import read_gtf_rows
from orfdata.initiation_context import InitiationContext
from orfdata.sequence import translate_reference

COMMIT = "b65ae0c09a53e9efe083d806d617581e6139bdde"
AUTHOR = "https://raw.githubusercontent.com/VanHeeschLab/deutsch_kok_et_al_2024/" + COMMIT + "/raw/"
BENCHMARK_URL = "https://ndownloader.figshare.com/files/57979642"
BENCHMARK_MEMBER = "input_files/media-4_with_dot_products.csv"
PINS = {
    "ensembl101.ncrna.fa.gz": "6bbf091adb1214942b6f258aa830393b27ad7cc49f8ee2fe18260a7b46a0cc88",
    "ensembl101.gtf.gz": "6f63da87a7f2f7b5e6940f7e2bd9dd2e7aee37494430e6ac7274f7ef8dc214ba",
    "ensembl101.cdna.fa.gz": "519cb4398f7a7904531a0eaaf16a8252f0487f101e00087f6316017bd51a1093",
    "ncorf_list.xlsx": "ca2e2f9389052c62f48ec6f81d53ca88c64152edb5940e556813d4a7bf1e6c62",
    "filtered_peptides.tar.bz2": "a97d73b08b4ee7376a064f9fee3480b3d73639ebe0bd238a6dd0099df6a9e30c",
    "peptide_sample_msrun_counts.tar.bz2": "290658de32de2579d17f0b75c3fcc39b4d50c5e6ce1ceea9ce9f411ccc8a98ba",
    "author-hla-mappings.tsv": "7f97f4ea675ac6abc97217c865019d73135358f448533ad8d98c9479fee9fb8f",
    "author-hla-counts.json": "b1e8e79e74e90d205224cc86663ebf9d64ed97cf0e0290cd86117756ee46a4b6",
    "media-4_with_dot_products.csv": "9e2cbb54765f8a9886cdcbf0bdfefa772f4623f54291add2bf3c47c26b17250f",
}
ENSEMBL_INPUTS = {
    "ensembl101.gtf.gz": "https://ftp.ensembl.org/pub/release-101/gtf/homo_sapiens/Homo_sapiens.GRCh38.101.gtf.gz",
    "ensembl101.cdna.fa.gz": "https://ftp.ensembl.org/pub/release-101/fasta/homo_sapiens/cdna/Homo_sapiens.GRCh38.cdna.all.fa.gz",
}
NCRNA_INPUTS = {
    "ensembl101.ncrna.fa.gz": "https://ftp.ensembl.org/pub/release-101/fasta/homo_sapiens/ncrna/Homo_sapiens.GRCh38.ncrna.fa.gz",
}
RIBOSOME = {
    "Ji_et_al_2015": "26687005",
    "Calviello_et_al_2016": "26657557",
    "Raj_et_al_2016": "27232982",
    "VanHeesch_et_al_2019": "31155234",
    "Martinez_et_al_2020": "31819274",
    "Chen_et_al_2020": "32139545",
    "Gaertner_et_al_2020": "32744504",
}
# These legacy aggregate annotations establish whole-proteome MS/MS only.
# Mixed HLA/whole-proteome or targeted/shotgun studies remain unclassified.
SHOTGUN_STUDIES = {
    "Vanderperre_et_al_2013",
    "Kim_et_al_2014",
    "Calviello_et_al_2016",
    "Raj_et_al_2016",
    "Zhu_et_al_2018",
    "Cao_et_al_2020",
}


def verify(path):
    """Verify that ``path`` matches its pinned SHA-256 digest in :data:`PINS`.

    Parameters
    ----------
    path : str or os.PathLike
        File whose basename is a key in :data:`PINS`.

    Raises
    ------
    ValueError
        If the file's SHA-256 digest does not match ``PINS[Path(path).name]``.
    """
    path = Path(path)
    if file_sha256(path) != PINS[path.name]:
        raise ValueError(f"Source checksum mismatch: {path}")


def fetch_build_input(url, target, expected_sha256, *, timeout=120, resume="auto"):
    """Fetch one checksum-pinned build input into ``target`` through DataCache.

    DataCache stages the download privately, verifies ``expected_sha256``, and
    atomically renames the file into place so an interrupted transfer never
    leaves a truncated file at ``target``.

    Parameters
    ----------
    url : str
        Remote URL to download.
    target : str or os.PathLike
        Destination path for the verified file.
    expected_sha256 : str
        Expected lowercase SHA-256 hex digest of the raw file bytes.
    timeout : float, optional
        Per-attempt transfer timeout in seconds. Defaults to 120.
    resume : bool or str, optional
        DataCache ``resume`` setting. Defaults to ``"auto"``.

    Returns
    -------
    pathlib.Path
        The verified ``target`` path.
    """
    import datacache

    return Path(
        datacache.fetch_file(
            url,
            destination=Path(target),
            expected_sha256=expected_sha256,
            raw=True,
            timeout=timeout,
            resume=resume,
        )
    )


def write_verified_file(target, writer):
    """Stage a derived build file in ``target.parent``, verify its SHA-256, and publish atomically.

    Parameters
    ----------
    target : str or os.PathLike
        Final destination path whose basename is pinned in :data:`PINS`.
    writer : callable
        Callable accepting a temporary :class:`pathlib.Path` (with the same
        basename as ``target`` inside a sibling temporary directory) and
        writing the candidate file contents there.

    Returns
    -------
    pathlib.Path
        The published ``target`` path.

    Raises
    ------
    ValueError
        If the written file fails :func:`verify`; the temporary directory and
        staged file are removed without modifying ``target``.
    """
    target = Path(target)
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix=f".{target.name}-", dir=target.parent) as scratch:
        staged = Path(scratch) / target.name
        writer(staged)
        verify(staged)
        os.replace(staged, target)
    return target


def fetch_benchmark_csv(target, *, url=BENCHMARK_URL, member=BENCHMARK_MEMBER, timeout=120):
    """Extract one checksum-pinned CSV member from a remote ZIP via DataCache.

    Uses :func:`datacache.install_zip_member` to fetch only the requested ZIP
    member over HTTP byte ranges without downloading the full archive, then
    publishes the verified payload atomically to ``target``.

    Parameters
    ----------
    target : str or os.PathLike
        Final destination path whose basename is pinned in :data:`PINS`.
    url : str, optional
        Remote ZIP archive URL. Defaults to :data:`BENCHMARK_URL`.
    member : str, optional
        Member path inside the ZIP archive. Defaults to :data:`BENCHMARK_MEMBER`.
    timeout : float, optional
        Per-request timeout in seconds. Defaults to 120.

    Returns
    -------
    pathlib.Path
        The published ``target`` path.
    """
    import datacache

    target = Path(target)

    def write_member(staged):
        bundle_dir = staged.parent / "zip-member-bundle"
        bundle = datacache.install_zip_member(
            bundle_dir,
            url,
            member,
            expected_sha256=PINS[target.name],
            timeout=timeout,
        )
        os.replace(bundle["payload"], staged)

    return write_verified_file(target, write_member)


def prepare_sources(directory, *, all_orfs=True, timeout=120):
    """Download ~246 MB via DataCache; extract small tables and stream the count archive."""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    inputs = {**ENSEMBL_INPUTS, **NCRNA_INPUTS} if all_orfs else ENSEMBL_INPUTS
    for name, url in inputs.items():
        fetch_build_input(url, directory / name, PINS[name], timeout=timeout)
    for name in (
        "ncorf_list.xlsx",
        "filtered_peptides.tar.bz2",
        "peptide_sample_msrun_counts.tar.bz2",
    ):
        fetch_build_input(AUTHOR + name, directory / name, PINS[name], timeout=timeout)
    mappings = directory / "author-hla-mappings.tsv"
    if not mappings.exists():
        # The source Rdata is ~825 MiB. Load in an isolated R environment,
        # export only the small HLA mapping table, then remove this scratch file.
        def write_mappings(staged):
            with tempfile.TemporaryDirectory(prefix="uorf-rdata-", dir=directory) as scratch:
                rdata = Path(scratch) / "filtered_peptides.Rdata"
                with (
                    tarfile.open(directory / "filtered_peptides.tar.bz2", "r:bz2") as archive,
                    rdata.open("wb") as out,
                ):
                    source = archive.extractfile("filtered_peptides.Rdata")
                    if source is None:
                        raise FileNotFoundError("filtered_peptides.Rdata missing from archive")
                    with source:
                        while block := source.read(1024 * 1024):
                            out.write(block)
                script = (
                    "e<-new.env();load(commandArgs(TRUE)[1],envir=e);"
                    'write.table(e$pep_nonc_long,commandArgs(TRUE)[2],sep="\\t",'
                    'quote=FALSE,row.names=FALSE,na="")'
                )
                subprocess.run(["Rscript", "-e", script, str(rdata), str(staged)], check=True)

        write_verified_file(mappings, write_mappings)
    else:
        verify(mappings)
    counts_path = directory / "author-hla-counts.json"
    if not counts_path.exists():
        def write_counts(staged):
            with mappings.open() as stream:
                peptides = {r["peptide"] for r in csv.DictReader(stream, delimiter="\t")}
            counts, datasets, runs = defaultdict(int), defaultdict(set), defaultdict(set)
            with tarfile.open(directory / "peptide_sample_msrun_counts.tar.bz2", "r|bz2") as archive:
                for member in archive:
                    if member.name.endswith("peptide_sample_msrun_counts.tsv"):
                        extracted = archive.extractfile(member)
                        if extracted is None:
                            continue
                        for raw in extracted:
                            peptide, sample, count, dataset, _tag, run = (
                                raw.decode().rstrip("\n").split("\t")
                            )
                            if peptide in peptides:
                                counts[peptide] += int(count)
                                datasets[peptide].add(dataset)
                                runs[peptide].add((sample, run))
            result = {
                p: {
                    "spectrum_count": counts[p],
                    "datasets": sorted(datasets[p]),
                    "run_count": len(runs[p]),
                }
                for p in sorted(counts)
            }
            staged.write_text(json.dumps(result, sort_keys=True, separators=(",", ":")) + "\n")

        write_verified_file(counts_path, write_counts)
    else:
        verify(counts_path)
    benchmark = directory / "media-4_with_dot_products.csv"
    if not benchmark.exists():
        fetch_benchmark_csv(benchmark, timeout=timeout)
    else:
        verify(benchmark)


def split(value):
    return tuple(x for x in str(value or "").split(";") if x)


def intervals(protein, peptide):
    protein, peptide = protein.replace("I", "L"), peptide.replace("I", "L")
    result, start = [], 0
    while (position := protein.find(peptide, start)) >= 0:
        result.append([position + 1, position + len(peptide)])
        start = position + 1
    return result


def peptide_record(model, peptide, **values):
    locations = intervals(model["protein_sequence"], peptide)
    if not locations:
        raise ValueError("Peptide absent from {}: {}".format(model["orf_id"], peptide))
    return dict(
        sequence=peptide,
        protein_intervals=locations,
        sequence_match="exact"
        if all(model["protein_sequence"][a - 1 : b] == peptide for a, b in locations)
        else "I_L_equivalent",
        **values,
    )


def load_transcript_reference(gtf, fasta, transcript_ids):
    """Stream just the requested transcript models from pinned GTF/cDNA."""
    references = {}
    for seqname, _, start, end, strand, attrs in read_gtf_rows(gtf, features={"exon"}):
        tid = attrs["transcript_id"]
        if tid not in transcript_ids:
            continue
        version = attrs["transcript_version"]
        reference = references.setdefault(
            tid,
            {
                "contig": seqname,
                "strand": strand,
                "transcript_id": tid + "." + version,
                "exons": [],
            },
        )
        if (reference["contig"], reference["strand"], reference["transcript_id"]) != (
            seqname,
            strand,
            tid + "." + version,
        ):
            raise ValueError("Conflicting reference transcript identity")
        reference["exons"].append((start, end))

    for fasta_path in fasta if isinstance(fasta, (tuple, list)) else [fasta]:
        for header, sequence in iter_fasta(fasta_path, upper=True, gzipped=True):
            tid = header.split(".")[0]
            if tid in references:
                reference = references[tid]
                if header != reference["transcript_id"]:
                    raise ValueError("GTF/cDNA transcript versions disagree")
                reference["sequence"] = sequence
    for reference in references.values():
        reference["exons"].sort()
    return references


def transcript_positions(exons, strand, start, end):
    """Return genomic bases only for a requested spliced interval [start,end)."""
    offset, positions = 0, []
    for left, right in exons if strand == "+" else exons[::-1]:
        length = right - left + 1
        a, b = max(0, start - offset), min(length, end - offset)
        if a < b:
            positions.extend(
                range(left + a, left + b) if strand == "+" else range(right - a, right - b, -1)
            )
        offset += length
        if offset >= end:
            break
    return positions


def model_initiation_context(model, reference):
    """Attach context only after validating the complete ORF path/protein."""

    def unavailable(reason):
        return InitiationContext("", "", "", source="ensembl101", unavailable_reason=reason)

    if reference is None or "sequence" not in reference:
        return unavailable("transcript_not_in_reference")
    if (reference["contig"], reference["strand"]) != (model["contig"], model["strand"]):
        return unavailable("transcript_locus_mismatch")
    exons, strand, sequence = reference["exons"], model["strand"], reference["sequence"]
    if len(sequence) != sum(b - a + 1 for a, b in exons):
        return unavailable("transcript_sequence_length_mismatch")
    wanted = [p for a, b in model["coding_blocks"] for p in range(a, b + 1)]
    if strand == "-":
        wanted.reverse()
    start, offset = None, 0
    for a, b in exons if strand == "+" else exons[::-1]:
        if a <= wanted[0] <= b:
            start = offset + (wanted[0] - a if strand == "+" else b - wanted[0])
            break
        offset += b - a + 1
    if start is None or transcript_positions(exons, strand, start, start + len(wanted)) != wanted:
        return unavailable("ORF_splice_path_mismatch")
    coding = sequence[start : start + len(wanted)]
    if any(b not in "ACGT" for b in coding):
        return unavailable("ORF_sequence_ambiguous")
    protein, stop = translate_reference(coding)
    if not stop or protein != model["protein_sequence"]:
        return unavailable("ORF_protein_mismatch")
    left, right = max(0, start - 9), min(len(sequence), start + 9)
    return InitiationContext(
        sequence[left:start],
        sequence[start : start + 3],
        sequence[start + 3 : right],
        genomic_positions=tuple(transcript_positions(exons, strand, left, right)),
        source="ensembl101",
        source_transcript_id=reference["transcript_id"],
        start_offset=start,
    )


def _load_ncorf_workbook(source_dir, *, all_orfs):
    """Read GENCODE Phase I and single-study ORF sheets into model, alias and exclusion tables."""
    import openpyxl

    workbook = openpyxl.load_workbook(
        source_dir / "ncorf_list.xlsx", read_only=True, data_only=True
    )
    models, aliases, excluded = {}, {}, []
    try:
        for sheet in ("S2. PHASE I Ribo-seq ORFs", "S3. Single-study Ribo-seq ORFs"):
            rows = workbook[sheet].iter_rows(values_only=True)
            header = next(rows)
            for values in rows:
                row = dict(zip(header, values))
                if not all_orfs and row.get("orf_biotype") not in ("uORF", "uoORF"):
                    continue
                protein = row["orf_sequence"]
                if not protein.endswith("*") or "*" in protein[:-1]:
                    raise ValueError("Unexpected unterminated ORF: {}".format(row["orf_name"]))
                model = {
                    "orf_id": row["orf_name"],
                    "gene_id": row["gene_id"],
                    "gene_name": row["gene_name"],
                    "transcript_id": row["transcript"],
                    "contig": str(row["chrm"]),
                    "strand": row["strand"],
                    "coding_blocks": [
                        list(x)
                        for x in zip(map(int, split(row["starts"])), map(int, split(row["ends"])))
                    ],
                    "protein_sequence": protein[:-1],
                    "biotype": row["orf_biotype"],
                    "genome_build": "GRCh38",
                    "ribosome_studies": [s for s in RIBOSOME if row[s] == 1],
                    "peptides": [],
                }
                if all_orfs:
                    model.update(
                        taxon_id=9606,
                        species="homo_sapiens",
                        translation_table=1,
                        source="gencode_phase1",
                    )
                models[model["orf_id"]] = model
                aliases[model["orf_id"]] = set(split(row["literature_ORF_names"])) | {
                    model["orf_id"]
                }
                datasets = sorted(set(split(row["MS_datasets"])))
                method = (
                    "proteomics"
                    if datasets and set(datasets) <= SHOTGUN_STUDIES
                    else "ms_unclassified"
                )
                for peptide in sorted(set(split(row["MS_peptides"]))):
                    if not intervals(model["protein_sequence"], peptide):
                        excluded.append(
                            {
                                "orf_id": model["orf_id"],
                                "sequence": peptide,
                                "source": "gencode_phase1",
                                "reason": "sequence_not_in_exact_model",
                            }
                        )
                        continue
                    model["peptides"].append(
                        peptide_record(
                            model,
                            peptide,
                            method=method,
                            source="gencode_phase1",
                            accession=model["orf_id"],
                            datasets=datasets,
                        )
                    )
    finally:
        workbook.close()
    return models, aliases, excluded


def _attach_evidence_and_aliases(source_dir, inputs, models, aliases, excluded):
    """Attach Ensembl initiation contexts, author HLA mappings, and benchmark spectrum reviews.

    Mutates ``models`` and ``excluded`` in place and returns ``(models, excluded)``.
    """
    references = load_transcript_reference(
        source_dir / "ensembl101.gtf.gz",
        [source_dir / name for name in inputs if name.endswith(".fa.gz")],
        {m["transcript_id"] for m in models.values()},
    )
    for model in models.values():
        model["initiation_context"] = model_initiation_context(
            model, references.get(model["transcript_id"])
        ).to_dict()
    counts = json.loads((source_dir / "author-hla-counts.json").read_text())
    with (source_dir / "author-hla-mappings.tsv").open() as stream:
        seen = set()
        for row in csv.DictReader(stream, delimiter="\t"):
            model = models.get(row["orf_name"])
            key = (row["orf_name"], row["peptide_accession"])
            if model is None or key in seen:
                continue
            seen.add(key)
            if model["protein_sequence"].replace("I", "L") != row["protein"].replace("I", "L"):
                excluded.append(
                    {
                        "orf_id": model["orf_id"],
                        "sequence": row["peptide"],
                        "source": "author_hla",
                        "reason": "source_protein_differs_from_exact_model",
                    }
                )
                continue
            count = counts.get(row["peptide"], {})
            model["peptides"].append(
                peptide_record(
                    model,
                    row["peptide"],
                    method="immunopeptidomics",
                    source="author_hla",
                    accession=row["peptide_accession"],
                    mapping_count=int(row["n_pep"]),
                    spectrum_count=count.get("spectrum_count"),
                    datasets=count.get("datasets", []),
                )
            )
    # Keep each spectrum and its reviewers together. A compatible sequence in
    # another isoform is explicit, and never receives a uniqueness claim.
    reviews = defaultdict(list)
    with (source_dir / "media-4_with_dot_products.csv").open(encoding="utf-8-sig") as stream:
        for row in csv.DictReader(stream):
            if row["pmid"] != "Control" and row["Rating..1.5."] not in ("", "NA"):
                reviews[row["USI"]].append(row)
    for usi, rows in sorted(reviews.items()):
        first = rows[0]
        scores = sorted((r["curator"], int(r["Rating..1.5."])) for r in rows)
        quality = (
            "reviewed_support"
            if all(s >= 4 for _, s in scores)
            else "reviewed_low_quality"
            if all(s < 4 for _, s in scores)
            else "reviewed_mixed"
        )
        for model in models.values():
            if intervals(model["protein_sequence"], first["peptide"]):
                model["peptides"].append(
                    peptide_record(
                        model,
                        first["peptide"],
                        method="immunopeptidomics" if first["HLA"] == "TRUE" else "proteomics",
                        source="microprotein_benchmark",
                        accession=usi,
                        spectrum_ids=[usi],
                        quality=quality,
                        review_ratings=scores,
                        datasets=[usi.split(":")[1]],
                        attribution="source_orf"
                        if first["orf"] in aliases[model["orf_id"]]
                        else "sequence_compatible",
                    )
                )
    for model in models.values():
        model["peptides"].sort(key=lambda p: (p["source"], p["sequence"], p["accession"]))
    return models, excluded


def _write_catalog_and_manifest(destination, inputs, models, excluded, *, all_orfs):
    """Write ``catalog.json.gz`` and ``manifest.json`` under ``destination`` and return summary stats."""
    metadata = {
        "dataset_version": "2026-10-08.2",
        "genome_build": "GRCh38",
        "coordinates": "1-based-inclusive",
        "model_scope": "3771 stopped uORF/uoORF models from the GENCODE Phase I 2022 reference (minimum 16 aa)",
        "evidence_scope": "Legacy reported MS, author HLA mapping export, and separately licensed community spectrum reviews; not the complete 2026 Nature curated shotgun tables",
        "missing_evidence": "not_assessed_or_not_reported; never evidence of absence",
        "mutant_translation_evidence": "not_assessed",
        "benchmark_review_policy": "All reviewers score 4 or 5: reviewed_support; all below 4: reviewed_low_quality; otherwise reviewed_mixed",
        "ribosome_study_pmids": RIBOSOME,
        "initiation_policy": "Loose positional Kozak preferences; no model filtering or calibrated initiation probability. Missing positions remain unknown; transcript boundaries are not verified cap sites.",
        "sources": [
            {
                "id": "ensembl101",
                "citation": "Ensembl release 101 human GRCh38 exon annotation and cDNA sequences",
                "inputs": [{"url": url, "sha256": PINS[name]} for name, url in inputs.items()],
                "license": "Ensembl data available without restriction; https://www.ensembl.org/info/about/legal/disclaimer.html",
                "mapping_scope": "Exact entire ORF splice path and protein validated; reference context only, biological 5-prime completeness unverified",
            },
            {
                "id": "kozak_context",
                "citation": "Kozak 1986, Point mutations define a sequence flanking the AUG initiator codon that modulates translation by eukaryotic ribosomes",
                "doi": "10.1016/0092-8674(86)90762-2",
                "consensus_doi": "10.1093/nar/15.20.8125",
                "short_leader_pmid": "1820208",
                "mapping_scope": "Sequence prior, not measured initiation, expression, or an exclusion threshold",
            },
            {
                "id": "gencode_phase1",
                "citation": "Mudge et al. 2022, Standardized annotation of translated open reading frames",
                "doi": "10.1038/s41587-022-01369-0",
                "url": AUTHOR + "ncorf_list.xlsx",
                "sha256": PINS["ncorf_list.xlsx"],
                "license": "MIT (author repository)",
                "mapping_scope": "No peptide uniqueness counts; legacy MS datasets are ORF-level pooled annotations, not peptide-specific sample attribution",
            },
            {
                "id": "author_hla",
                "citation": "Deutsch et al. 2026, Expanding the human proteome with microproteins and peptideins",
                "doi": "10.1038/s41586-026-10459-x",
                "url": AUTHOR + "filtered_peptides.tar.bz2",
                "sha256": PINS["filtered_peptides.tar.bz2"],
                "counts_url": AUTHOR + "peptide_sample_msrun_counts.tar.bz2",
                "counts_sha256": PINS["peptide_sample_msrun_counts.tar.bz2"],
                "license": "MIT (author repository)",
                "mapping_scope": "n_pep in author's filtered HLA reference mappings, excluding canonical peptides; not global proteome uniqueness",
                "count_scope": "Peptide PSMs across source MS runs, shared across ORF mappings; not RNA abundance or independent patient samples",
            },
            {
                "id": "microprotein_benchmark",
                "citation": "Wacholder et al. 2026, Community benchmarking and evaluation of human unannotated microprotein detection by mass spectrometry based proteomics",
                "doi": "10.1038/s41467-025-68002-x",
                "dataset_doi": "10.6084/m9.figshare.30131869.v1",
                "url": BENCHMARK_URL,
                "member": BENCHMARK_MEMBER,
                "sha256": PINS["media-4_with_dot_products.csv"],
                "license": "CC-BY-4.0 (Figshare dataset)",
                "mapping_scope": "Sequence-compatible Phase I models; source_orf only when a published ORF alias also matches; uniqueness unknown",
                "correction": "10.1038/s41467-026-73431-3 corrects figure labels, not source spectra",
            },
        ],
    }
    if all_orfs:
        metadata.update(
            dataset_version="2026-10-11.1",
            taxon_id=9606,
            species="homo_sapiens",
            model_scope="All 7264 complete stopped GENCODE Phase I and single-study ncORFs, including noncoding-transcript, internal and downstream ORFs",
        )
    data = {
        "schema": "orfdata.catalog.v1" if all_orfs else "isovar.uorf_evidence.v1",
        "metadata": metadata,
        "records": sorted(models.values(), key=lambda m: m["orf_id"]),
    }
    destination.mkdir(parents=True, exist_ok=True)
    target = destination / "catalog.json.gz"
    target.write_bytes(
        gzip.compress(
            (json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n").encode(), mtime=0
        )
    )
    catalog = load_catalog(target) if all_orfs else load_uorf_catalog(target)
    stats = dict(
        records=len(catalog.records),
        peptides=sum(len(r.peptides) for r in catalog.records),
        initiation_context_complete=sum(
            r.initiation_context.assessment["status"] == "complete" for r in catalog.records
        ),
        initiation_context_partial=sum(
            r.initiation_context.assessment["status"] == "partial" for r in catalog.records
        ),
        initiation_context_unavailable=sum(
            r.initiation_context.assessment["status"] == "unavailable" for r in catalog.records
        ),
        excluded_legacy_assignments=len(excluded),
        **{
            method + "_orfs": len(catalog.query(evidence=method))
            for method in ("ribosome", "proteomics", "immunopeptidomics", "ms")
        },
        reviewed_ms_orfs=len(catalog.query(evidence="ms", require_reviewed=True)),
    )
    manifest = {
        "schema": "orfdata.manifest.v1" if all_orfs else "isovar.uorf_manifest.v1",
        "dataset_version": metadata["dataset_version"],
        "catalog_sha256": file_sha256(target),
        "statistics": stats,
        "source_sha256": {k: v for k, v in PINS.items() if all_orfs or k not in NCRNA_INPUTS},
        "excluded_assignments": excluded,
    }
    (destination / "manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n"
    )
    return stats


def build(source_dir, destination, *, all_orfs=True):
    """Build the bundled GENCODE ORF catalogue and manifest from verified inputs.

    Verifies all checksum-pinned source files in ``source_dir``, attaches
    Ensembl initiation contexts and MS/immunopeptidomics evidence, writes
    ``catalog.json.gz`` and ``manifest.json`` into ``destination``, and returns
    the manifest's summary statistics dictionary.
    """
    inputs = {**ENSEMBL_INPUTS, **NCRNA_INPUTS} if all_orfs else ENSEMBL_INPUTS
    for name in (
        "ncorf_list.xlsx",
        "author-hla-mappings.tsv",
        "author-hla-counts.json",
        "media-4_with_dot_products.csv",
        *inputs,
    ):
        verify(source_dir / name)
    models, aliases, excluded = _load_ncorf_workbook(source_dir, all_orfs=all_orfs)
    models, excluded = _attach_evidence_and_aliases(source_dir, inputs, models, aliases, excluded)
    return _write_catalog_and_manifest(destination, inputs, models, excluded, all_orfs=all_orfs)


def main():
    from .cli_help import HelpArgumentParser

    parser = HelpArgumentParser(description=__doc__)
    parser.add_argument("--source-dir", type=Path, required=True)
    parser.add_argument(
        "--all-orfs",
        action="store_true",
        default=True,
        help="Include all source ORF classes (the default)",
    )
    parser.add_argument(
        "--prepare-sources",
        action="store_true",
        help="Download checksum-pinned inputs; requires Rscript",
    )
    parser.add_argument("--output", type=Path, default=Path("orfdata/data/orf-evidence"))
    args = parser.parse_args()
    if args.prepare_sources:
        prepare_sources(args.source_dir, all_orfs=args.all_orfs)
    stats = build(args.source_dir, args.output, all_orfs=args.all_orfs)
    print(json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    main()
