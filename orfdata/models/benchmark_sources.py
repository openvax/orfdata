"""Checksum-pinned public datasets and reporter contexts for initiation benchmarks (#259).

External files are acquired explicitly through :class:`~orfdata.SourceStore`
(OpenVax DataCache) and re-verified by SHA-256 on every read. Non-commercial
supplementary archives (such as Diaz de Arce et al. 2018, CC BY-NC 4.0) are
fetched from their upstream open-access locations by the user and are never
redistributed inside the ``orfdata`` package.
"""

from __future__ import annotations

from dataclasses import dataclass
from os import PathLike
from pathlib import Path
from typing import Mapping

from ..source_store import SourceStore

# Sample et al. (2019, Nature Biotechnology, PMC7100133) Online Methods:
# T7 promoter + 25-nt defined 5' UTR leader + 50-nt library insert + eGFP CDS + truncated polyA.
SAMPLE_LEADER_25NT = "GGGACATCGTAGAGAGTCGTACTTA"
SAMPLE_EGFP_SEQUENCE = (
    "ATGGGCGAATTAAGTAAGGGCGAGGAGCTGTTCACCGGGGTGGTGCCCATCCTGGTCGAGCTGGACGGCGACGTAA"
    "ACGGCCACAAGTTCAGCGTGTCCGGCGAGGGCGAGGGCGATGCCACCTACGGCAAGCTGACCCTGAAGTTCATCTG"
    "CACCACCGGCAAGCTGCCCGTGCCCTGGCCCACCCTCGTGACCACCCTGACCTACGGCGTGCAGTGCTTCAGCCGC"
    "TACCCCGACCACATGAAGCAGCACGACTTCTTCAAGTCCGCCATGCCCGAAGGCTACGTCCAGGAGCGCACCATCT"
    "TCTTCAAGGACGACGGCAACTACAAGACCCGCGCCGAGGTGAAGTTCGAGGGCGACACCCTGGTGAACCGCATCGA"
    "GCTGAAGGGCATCGACTTCAAGGAGGACGGCAACATCCTGGGGCACAAGCTGGAGTACAACTACAACAGCCACAAC"
    "GTCTATATCATGGCCGACAAGCAGAAGAACGGCATCAAGGTGAACTTCAAGATCCGCCACAACATCGAGGACGGCA"
    "GCGTGCAGCTCGCCGACCACTACCAGCAGAACACCCCCATCGGCGACGGCCCCGTGCTGCTGCCCGACAACCACTA"
    "CCTGAGCACCCAGTCCAAGCTGAGCAAAGACCCCAACGAGAAGCGCGATCACATGGTCCTGCTGGAGTTCGTGACC"
    "GCCGCCGGGATCACTCTCGGCATGGACGAGCTGTACAAGTTCGAATAAAGCTAGCGCCTCGACTGTGCCTTCTAGT"
    "TGCCAGCCATCTGTTGTTTG"
)

# Ambrosini et al. (2022, NAR, PMC9561285) Table S1: XhoI-EcoRI reporter cloning
# contributes "GC" immediately upstream of the 11-mer (positions -6 and -5).
AMBROSINI_UPSTREAM_PREFIX = "GC"


@dataclass(frozen=True, slots=True)
class BenchmarkSourceAsset:
    """One checksum-pinned public benchmark file."""

    asset_id: str
    study: str
    url: str
    sha256: str
    size: int
    filename: str
    license: str
    redistributable: bool
    citation: str


BENCHMARK_SOURCES: dict[str, BenchmarkSourceAsset] = {
    "sample_gsm3130443": BenchmarkSourceAsset(
        asset_id="sample_gsm3130443",
        study="Sample et al. 2019 (GSE114002 / GSM3130443)",
        url="https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM3130nnn/GSM3130443/suppl/GSM3130443_designed_library.csv.gz",
        sha256="b72ac298cb0f4d21f911d330c0def06f8d94f15d9f8cc22f3a50ae87a7ef7ee5",
        size=17332142,
        filename="GSM3130443_designed_library.csv.gz",
        license="NCBI GEO public domain",
        redistributable=True,
        citation="Sample PJ et al. Nat Biotechnol. 2019;37(7):803-809. PMC7100133",
    ),
    "ambrosini_counts": BenchmarkSourceAsset(
        asset_id="ambrosini_counts",
        study="Ambrosini et al. 2022 (GSE210035)",
        url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210035/suppl/GSE210035_highThroughput_rawcounts_sequences.tsv.gz",
        sha256="30f6db8dd62cb35842f927e27c2216dcb77e1917e6192c76e95f03273ebd3b8d",
        size=74149,
        filename="GSE210035_highThroughput_rawcounts_sequences.tsv.gz",
        license="NCBI GEO public domain / CC BY 4.0",
        redistributable=True,
        citation="Ambrosini C et al. Nucleic Acids Res. 2022;50(18):10756-10771. PMC9561285",
    ),
    "ambrosini_fasta": BenchmarkSourceAsset(
        asset_id="ambrosini_fasta",
        study="Ambrosini et al. 2022 (GSE210035)",
        url="https://ftp.ncbi.nlm.nih.gov/geo/series/GSE210nnn/GSE210035/suppl/GSE210035_sequenceIdentifier.fa.gz",
        sha256="803ced2ae918a6be64ac8338c3f66647d6e6bdae836fa0a49c328f7fd0d0237c",
        size=33722,
        filename="GSE210035_sequenceIdentifier.fa.gz",
        license="NCBI GEO public domain / CC BY 4.0",
        redistributable=True,
        citation="Ambrosini C et al. Nucleic Acids Res. 2022;50(18):10756-10771. PMC9561285",
    ),
    "plassmeyer_mmc2": BenchmarkSourceAsset(
        asset_id="plassmeyer_mmc2",
        study="Plassmeyer et al. 2025 (PMC12859497 Table S1)",
        url="https://pmc-oa-opendata.s3.amazonaws.com/PMC12859497.1/mmc2.xlsx",
        sha256="5972cd773a6d0f013919fabe0acb8bdf9b09596f1efef612560aefec2b9f4168",
        size=5420231,
        filename="PMC12859497_mmc2.xlsx",
        license="CC BY 4.0",
        redistributable=True,
        citation="Plassmeyer SP et al. Cell Rep Methods. 2025;101247. PMC12859497",
    ),
    "plassmeyer_mmc3": BenchmarkSourceAsset(
        asset_id="plassmeyer_mmc3",
        study="Plassmeyer et al. 2025 (PMC12859497 Table S2)",
        url="https://pmc-oa-opendata.s3.amazonaws.com/PMC12859497.1/mmc3.xlsx",
        sha256="5fce140e9a3c9e5b59562b9c81dfa06041fbfca8509cf6124f86917f3bc06b0b",
        size=744465,
        filename="PMC12859497_mmc3.xlsx",
        license="CC BY 4.0",
        redistributable=True,
        citation="Plassmeyer SP et al. Cell Rep Methods. 2025;101247. PMC12859497",
    ),
    "plassmeyer_mmc4": BenchmarkSourceAsset(
        asset_id="plassmeyer_mmc4",
        study="Plassmeyer et al. 2025 (PMC12859497 Table S3)",
        url="https://pmc-oa-opendata.s3.amazonaws.com/PMC12859497.1/mmc4.xlsx",
        sha256="86b3390541df34390ace86d35f7576db7b1a319c53bca3cd88c2724197c45897",
        size=23625,
        filename="PMC12859497_mmc4.xlsx",
        license="CC BY 4.0",
        redistributable=True,
        citation="Plassmeyer SP et al. Cell Rep Methods. 2025;101247. PMC12859497",
    ),
    "diaz_de_arce_supp": BenchmarkSourceAsset(
        asset_id="diaz_de_arce_supp",
        study="Diaz de Arce et al. 2018 (PMC5778536)",
        url="https://pmc-oa-opendata.s3.amazonaws.com/PMC5778536.1/gkx1114_supp.zip",
        sha256="9c07a09082722c802d1d3b80fbdce6b0c6e41cded0a0e44d59b7543e8bdc06b5",
        size=1429484,
        filename="PMC5778536_gkx1114_supp.zip",
        license="CC BY-NC 4.0 (fetched from upstream, not redistributed)",
        redistributable=False,
        citation="Diaz de Arce AJ, Noderer WL, Wang CL. Nucleic Acids Res. 2018;46(2):985-994. PMC5778536",
    ),
}


def resolve_benchmark_source(
    asset_id: str,
    *,
    source_paths: Mapping[str, str | PathLike[str]] | None = None,
    cache_root: str | PathLike[str] | None = None,
    download: bool = False,
    download_options: Mapping[str, object] | None = None,
) -> Path:
    """Resolve one benchmark input from local override, verified cache, or explicit download.

    Never downloads unless ``download=True`` is explicitly passed. Local
    overrides supplied via ``source_paths`` are used directly (allowing compact
    offline fixtures in unit tests without modifying the cache).

    Parameters
    ----------
    asset_id : str
        Key in :data:`BENCHMARK_SOURCES`.
    source_paths : mapping of str to path, optional
        Explicit local file overrides keyed by ``asset_id``.
    cache_root : str or os.PathLike, optional
        Optional ORFdata cache root override.
    download : bool, optional
        If ``True``, acquire missing files through :class:`~orfdata.SourceStore`.
    download_options : mapping, optional
        Optional DataCache download options (such as ``timeout``).

    Returns
    -------
    pathlib.Path
        Local path to the input file.

    Raises
    ------
    KeyError
        If ``asset_id`` is unknown.
    FileNotFoundError
        If the asset is absent from ``source_paths`` and the local cache when
        ``download=False``.
    """
    if asset_id not in BENCHMARK_SOURCES:
        raise KeyError(
            f"Unknown benchmark source {asset_id!r}; expected one of {sorted(BENCHMARK_SOURCES)}"
        )
    if source_paths and asset_id in source_paths:
        path = Path(source_paths[asset_id])
        if not path.is_file():
            raise FileNotFoundError(f"Benchmark source override for {asset_id} does not exist: {path}")
        return path

    asset = BENCHMARK_SOURCES[asset_id]
    store = SourceStore(cache_root=cache_root, seed_from_pyensembl=False)
    hit = store.lookup(asset.sha256, size=asset.size, filename=asset.filename)
    if hit is not None:
        return hit
    if not download:
        raise FileNotFoundError(
            f"Benchmark source {asset_id!r} ({asset.filename}) is not cached locally; "
            "pass download=True or provide source_paths."
        )
    return store.acquire(
        asset.url,
        asset.sha256,
        asset.size,
        filename=asset.filename,
        download_options=download_options,
    )
