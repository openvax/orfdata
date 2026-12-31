"""Tests for Chothani et al. 2022 human smORF translation importer and pure-Python BIFF8 reader."""

import hashlib
import struct
from pathlib import Path

import openpyxl
import pytest

from orfdata import ReferenceContext, ScopedTarget
from orfdata.datasets import DatasetRegistry, build_dataset
from orfdata.measurements import DatasetManifest, SourceAsset
from orfdata.sources.chothani import (
    CHOTHANI_AGGREGATE_TISSUES,
    SMORF_LIST_HEADERS,
    chothani_source_coverage,
    classify_smorf_transcript_source,
    import_chothani,
    parse_nonnegative_float,
    parse_nonnegative_int,
)
from orfdata.xls import (
    END_OF_CHAIN,
    FREE_SECTOR,
    OLE2_MAGIC,
    REC_BOF,
    REC_BOUNDSHEET,
    REC_EOF,
    REC_LABELSST,
    REC_NUMBER,
    REC_RK,
    REC_SST,
    read_xls_sheets,
)

GEO_DIR = Path(__file__).parent / "data/chothani"


def build_minimal_biff8_xls(path, sheets):
    """Write a valid OLE2/BIFF8 ``.xls`` workbook containing string, float, and RK cells."""
    sst_list: list[str] = []
    sst_index: dict[str, int] = {}

    def intern(text):
        if text not in sst_index:
            sst_index[text] = len(sst_list)
            sst_list.append(text)
        return sst_index[text]

    for _, rows in sheets:
        for row in rows:
            for val in row:
                if isinstance(val, str):
                    intern(val)

    def rec(opcode, payload):
        return struct.pack("<HH", opcode, len(payload)) + payload

    bof_book = rec(REC_BOF, struct.pack("<HHHHII", 0x0600, 0x0005, 0, 0, 0, 0))
    bof_sheet = rec(REC_BOF, struct.pack("<HHHHII", 0x0600, 0x0010, 0, 0, 0, 0))
    eof_rec = rec(REC_EOF, b"")

    sst_body = bytearray(struct.pack("<II", len(sst_list), len(sst_list)))
    for text in sst_list:
        try:
            raw = text.encode("latin-1")
            sst_body.extend(struct.pack("<HB", len(text), 0))
            sst_body.extend(raw)
        except UnicodeEncodeError:
            raw = text.encode("utf-16-le")
            sst_body.extend(struct.pack("<HB", len(text), 1))
            sst_body.extend(raw)
    sst_rec = rec(REC_SST, bytes(sst_body))

    sheet_blobs = []
    for _, rows in sheets:
        parts = [bof_sheet]
        for r_idx, row in enumerate(rows):
            for c_idx, val in enumerate(row):
                if isinstance(val, str):
                    parts.append(rec(REC_LABELSST, struct.pack("<HHHI", r_idx, c_idx, 0, sst_index[val])))
                elif isinstance(val, int) and -(1 << 29) <= val < (1 << 29):
                    rk = ((val & 0x3FFFFFFF) << 2) | 0x02
                    parts.append(rec(REC_RK, struct.pack("<HHHI", r_idx, c_idx, 0, rk)))
                elif isinstance(val, (int, float)):
                    parts.append(rec(REC_NUMBER, struct.pack("<HHHd", r_idx, c_idx, 0, float(val))))
        parts.append(eof_rec)
        sheet_blobs.append(b"".join(parts))

    # First pass to measure boundsheet header size
    bs_stubs = []
    for name, _ in sheets:
        raw_name = name.encode("latin-1")
        bs_stubs.append(rec(REC_BOUNDSHEET, struct.pack("<IHBB", 0, 0, len(name), 0) + raw_name))
    globals_len = len(bof_book) + sum(len(b) for b in bs_stubs) + len(sst_rec) + len(eof_rec)

    bs_real = []
    offset = globals_len
    for (name, _), blob in zip(sheets, sheet_blobs):
        raw_name = name.encode("latin-1")
        bs_real.append(rec(REC_BOUNDSHEET, struct.pack("<IHBB", offset, 0, len(name), 0) + raw_name))
        offset += len(blob)

    wb_stream = bof_book + b"".join(bs_real) + sst_rec + eof_rec + b"".join(sheet_blobs)

    # Package wb_stream into a standard 512-byte-sector OLE2 CFBF file (mini-cutoff=4096)
    sec_size = 512
    wb_padded = wb_stream.ljust(max(4096, ((len(wb_stream) + sec_size - 1) // sec_size) * sec_size), b"\x00")
    n_wb_secs = len(wb_padded) // sec_size
    dir_sec_id = n_wb_secs
    fat_sec_id = n_wb_secs + 1

    # FAT sector (128 entries)
    fat_entries = [FREE_SECTOR] * 128
    for i in range(n_wb_secs - 1):
        fat_entries[i] = i + 1
    fat_entries[n_wb_secs - 1] = END_OF_CHAIN
    fat_entries[dir_sec_id] = END_OF_CHAIN
    fat_entries[fat_sec_id] = 0xFFFFFFFD  # FATSECT
    fat_block = struct.pack("<128I", *fat_entries)

    def dir_entry(name, obj_type, start_sec, size, child=-1):
        buf = bytearray(128)
        raw_n = (name + "\x00").encode("utf-16-le")
        buf[: len(raw_n)] = raw_n
        struct.pack_into("<H", buf, 64, len(raw_n))
        buf[66] = obj_type
        buf[67] = 1  # black node
        struct.pack_into("<iii", buf, 68, -1, -1, child)
        struct.pack_into("<II", buf, 116, start_sec, size)
        return bytes(buf)

    dir_block = (
        dir_entry("Root Entry", 5, END_OF_CHAIN, 0, child=1)
        + dir_entry("Workbook", 2, 0, len(wb_padded), child=-1)
        + b"\x00" * 256
    )

    header = bytearray(512)
    header[:8] = OLE2_MAGIC
    struct.pack_into("<HHHHHH", header, 24, 0x003E, 0x0003, 0xFFFE, 9, 6, 0)
    struct.pack_into("<I", header, 44, 1)  # num FAT sectors
    struct.pack_into("<I", header, 48, dir_sec_id)
    struct.pack_into("<I", header, 56, 4096)  # mini stream cutoff
    struct.pack_into("<I", header, 60, END_OF_CHAIN)
    struct.pack_into("<I", header, 64, 0)
    struct.pack_into("<I", header, 68, END_OF_CHAIN)
    struct.pack_into("<I", header, 72, 0)
    difat = [fat_sec_id] + [FREE_SECTOR] * 108
    struct.pack_into("<109I", header, 76, *difat)

    Path(path).write_bytes(bytes(header) + wb_padded + dir_block + fat_block)
    return Path(path)


def write_xlsx(path, sheets):
    wb = openpyxl.Workbook()
    first = True
    for name, rows in sheets:
        ws = wb.active if first else wb.create_sheet(title=name)
        if first:
            assert ws is not None
            ws.title = name
            first = False
        for row in rows:
            ws.append(list(row))
    wb.save(path)
    wb.close()
    return Path(path)


def test_biff8_xls_reader_parses_strings_numbers_rk_and_multiple_sheets(tmp_path):
    xls_path = build_minimal_biff8_xls(
        tmp_path / "sample.xls",
        [
            ("SheetA", [["label", "count", "ratio"], ["α-helix", 42, 3.14159]]),
            ("SheetB", [["gene", "flag"], ["ENSG00000183520", -7]]),
        ],
    )
    parsed = read_xls_sheets(xls_path)
    assert list(parsed) == ["SheetA", "SheetB"]
    assert parsed["SheetA"] == [["label", "count", "ratio"], ["α-helix", 42.0, pytest.approx(3.14159)]]
    assert parsed["SheetB"] == [["gene", "flag"], ["ENSG00000183520", -7.0]]

    bad = tmp_path / "not_xls.bin"
    bad.write_bytes(b"not an ole2 file")
    with pytest.raises(ValueError, match="OLE2"):
        read_xls_sheets(bad)


def test_chothani_registry_discovery_and_coverage_offline(monkeypatch):
    import requests

    monkeypatch.setattr(
        requests.sessions.Session,
        "request",
        lambda *a, **k: pytest.fail("Offline discovery contacted network"),
    )
    registry = DatasetRegistry()
    manifest = registry.info("chothani-human-smorf-translation", "2026-12-17.1")
    assert manifest in registry.list(species="human", assay="ribo_seq")
    assert manifest in registry.list(taxon_id=9606, assay="rna_seq")
    assert manifest in registry.list(taxon_id=9606, assay="digest_ms")
    assert manifest not in registry.list(species="mouse")

    cov = manifest.coverage
    assert cov["canonical_genes"] == 20423
    assert cov["smorfs"] == 7767
    assert cov["geo_ribo_samples"] == 79
    assert cov["geo_rna_samples"] == 57
    assert cov["paired_same_specimen"] == 57
    assert cov["unmatched_ribo_only"] == 22
    assert cov["ms_unique_smorfs"] == 614
    assert cov["ms_total_psms"] == 5763
    assert cov["total_measurements"] == 3398485

    sources = {s.asset_id: s for s in manifest.sources}
    assert sources["ribo_counts.txt.gz"].redistributable is True
    assert sources["rna_counts.txt.gz"].redistributable is True
    assert sources["table_s2.xls"].redistributable is False
    assert sources["table_s3.xlsx"].redistributable is False
    assert sources["table_s8.xlsx"].redistributable is False
    assert registry.download_metadata("chothani-human-smorf-translation")["distribution"]["redistributable"] is False

    audit = chothani_source_coverage()
    assert audit["smorf_catalog"]["total_smorfs"] == 7767
    assert sum(audit["smorf_catalog"]["by_orf_type"].values()) == 7767
    assert sum(audit["smorf_catalog"]["by_start_codon"].values()) == 7767
    assert sum(audit["smorf_catalog"]["by_reference_and_start"].values()) == 7767
    assert audit["external_ms_support"]["paired_with_riboseq"] is False
    assert audit["external_ms_support"]["whole_cell_protein_abundance"] is False
    assert list(CHOTHANI_AGGREGATE_TISSUES) == audit["tissue_aggregates"]["tissues_and_cell_types"]


def make_chothani_fixture(tmp_path):
    tissues = ("Brain", "Heart")
    s1 = build_minimal_biff8_xls(
        tmp_path / "table_s1.xls",
        [
            (
                "Sample Info",
                [
                    ["", "Sample ID", "Cell Type or Tissue", "Replicate ID", "Source", "Re-sequencing of given sample"],
                    ["Brain_1", "RibothalamusA2R1001", "Brain", 1, "Brain", "-"],
                    ["Brain_2", "BrainA3R1001", "Brain", 2, "Brain", "Brain_1"],
                    ["HA_EC_1", "HAoEC0380hi1R1001", "HA_EC", 1, "HA_EC", "-"],
                ],
            ),
            (
                "Periodicity",
                [
                    ["", "Sample ID"] + [f"c{i}" for i in range(9)] + ["Pct_periodicity_28bp", "Pct_periodicity_29bp", "Pct_periodicity_30bp"],
                    ["Brain_1", "RibothalamusA2R1001"] + [0] * 9 + [94.98, 77.38, 67.79],
                    ["Brain_2", "BrainA3R1001"] + [0] * 9 + [94.97, 77.26, 67.60],
                    ["HA_EC_1", "HAoEC0380hi1R1001"] + [0] * 9 + [91.20, 82.10, 70.50],
                ],
            ),
            (
                "P-sites",
                [
                    ["", "Sample ID", "Number of high quality Psite reads"],
                    ["Brain_1", "RibothalamusA2R1001", 18841781],
                    ["Brain_2", "BrainA3R1001", 19106701],
                    ["HA_EC_1", "HAoEC0380hi1R1001", 14200000],
                ],
            ),
            (
                "Read Alignment",
                [
                    ["", "Sample", "uniquely_mapped_percent"],
                    ["Brain_1", "RibothalamusA2R1001", 44.26],
                    ["Brain_2", "BrainA3R1001", 44.26],
                    ["HA_EC_1", "HAoEC0380hi1R1001", 52.10],
                ],
            ),
        ],
    )
    s2 = build_minimal_biff8_xls(
        tmp_path / "table_s2.xls",
        [
            (
                "smORF list",
                [
                    list(SMORF_LIST_HEADERS),
                    [
                        "ENSG00000183520_38012803",
                        "ENST00000310473_uORF_2",
                        "uORF",
                        "ENSG00000183520",
                        "UTP11",
                        "protein_coding",
                        90.12,
                        91.89,
                        95.98,
                        111,
                        "ATG",
                        "MTIRCFVSHPFSMENQGDRAMIATGSFEERDTFREA_",
                        "ENSG00000183520",
                        "protein_coding",
                    ],
                    [
                        "ENSG00000233117_4206719",
                        "ENST00000608792_ncRNA_22",
                        "ncORF",
                        "ENSG00000233117",
                        "LINC00702",
                        "lincRNA",
                        83.56,
                        77.78,
                        100.0,
                        27,
                        "AGG",
                        "RMEPLLGR_",
                        "ENSG00000233117",
                        "lincRNA",
                    ],
                    [
                        "ENSG00000255090_122090924",
                        "FTMT24100042345_1253_1382",
                        "ncORF",
                        "ENSG00000255090",
                        "NA",
                        "lncRNA_intergenic",
                        78.67,
                        72.09,
                        97.37,
                        129,
                        "ATA",
                        "IESVEDKIKNKTKQKMSSGEFAIKLAKLTYLGKKVIKQENMR_",
                        "ENSG00000255090",
                        "lncRNA_intergenic",
                    ],
                ],
            )
        ],
    )
    s3 = write_xlsx(
        tmp_path / "table_s3.xlsx",
        [
            (
                "RNAseqL29_TPM",
                [
                    [None, *tissues],
                    ["ENSG00000104177", 28.04, 10.74],
                    ["ENSG00000171295", 2.01, 1.84],
                    ["ENSG00000197790", 0.0, 0.0],
                    ["ENSG00000183520", 51.18, 53.14],
                    ["ENST00000310473_uORF_2", 12.5, 25.0],
                    ["ENST00000608792_ncRNA_22", 4.0, 8.0],
                    ["FTMT24100042345_1253_1382", 0.0, 5.0],
                ],
            ),
            (
                "Riboseq_TPM",
                [
                    [None, *tissues],
                    ["ENSG00000104177", 62.10, 4.93],
                    ["ENSG00000171295", 5.93, 2.55],
                    ["ENSG00000197790", 0.0, 0.0],
                    ["ENSG00000183520", 72.50, 65.00],
                    ["ENST00000310473_uORF_2", 25.0, 75.0],
                    ["ENST00000608792_ncRNA_22", 6.0, 12.0],
                    ["FTMT24100042345_1253_1382", 0.0, 10.0],
                ],
            ),
        ],
    )
    s8 = write_xlsx(
        tmp_path / "table_s8.xlsx",
        [
            (
                "MS_HITS",
                [
                    ["heart_rep1.mgf", "idx=1", -1, "L1", "HCD", 600.0, 0, 1.0, 2, "R.MTIRCFVSHPFSMENQGDR.A", "ENST00000310473_uORF_2", 40, -5, 1e-7, 0.001, 0, 0, "Heart"],
                    ["heart_rep2.mgf", "idx=2", -1, "L2", "HCD", 601.0, 0, 1.0, 2, "R.AMIATGSFEER.D", "ENST00000310473_uORF_2", 45, -6, 2e-8, 0.001, 0, 0, "Heart"],
                    ["esc_rep1.mgf", "idx=3", -1, "L3", "HCD", 510.0, 0, 1.0, 2, "K.IESVEDKIK.N", "FTMT24100042345_1253_1382", 35, -4, 5e-6, 0.005, 0, 0, "ESC"],
                ],
            )
        ],
    )

    inputs = {
        "ribo_counts.txt.gz": GEO_DIR / "ribo_counts_slice.txt.gz",
        "rna_counts.txt.gz": GEO_DIR / "rna_counts_slice.txt.gz",
        "ribo_matrix.txt.gz": GEO_DIR / "ribo_matrix_slice.txt.gz",
        "rna_matrix_gpl11154.txt.gz": GEO_DIR / "rna_matrix_gpl11154_slice.txt.gz",
        "rna_matrix_gpl18573.txt.gz": GEO_DIR / "rna_matrix_gpl18573_slice.txt.gz",
        "table_s1.xls": s1,
        "table_s2.xls": s2,
        "table_s3.xlsx": s3,
        "table_s8.xlsx": s8,
    }
    sources = tuple(
        SourceAsset(
            asset_id=aid,
            url=f"https://example.invalid/chothani/{aid}",
            sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
            size=path.stat().st_size,
            access_terms="test fixture",
            redistributable=aid.endswith(".gz"),
        )
        for aid, path in inputs.items()
    )
    ref = ReferenceContext(
        taxon_id=9606,
        species="human",
        genome_build="GRCh38",
        annotation_name="ensembl",
        annotation_version="92",
    )
    manifest = DatasetManifest(
        dataset_id="chothani-human-smorf-translation",
        version="2026-12-17.1-fixture",
        title="Chothani smORF fixture",
        references=(ref,),
        sources=sources,
        citations=("https://doi.org/10.1016/j.molcel.2022.06.023",),
        assay_kinds=("rna_seq", "ribo_seq", "digest_ms"),
        coverage={
            "canonical_genes": 4,
            "smorfs": 3,
            "geo_ribo_samples": 3,
            "geo_rna_samples": 2,
            "paired_same_specimen": 2,
            "unmatched_ribo_only": 1,
            "geo_ribo_cells": 12,
            "geo_ribo_zero_cells": 3,
            "geo_rna_cells": 8,
            "geo_rna_zero_cells": 2,
            "aggregate_tissues": 2,
            "tpm_rna_l29_zero_cells": 3,
            "tpm_ribo_zero_cells": 3,
            "ms_orf_tissue_observations": 2,
            "ms_unique_smorfs": 2,
            "ms_total_psms": 3,
            "total_measurements": 50,
        },
        processing={
            "importer": "chothani-human-smorf-v1",
            "aggregate_tissues": list(tissues),
        },
    )
    return manifest, inputs


def test_chothani_geo_replicates_smorfs_te_and_separate_ms(tmp_path):
    manifest, inputs = make_chothani_fixture(tmp_path)
    dataset = build_dataset(
        manifest,
        lambda paths, out: import_chothani(paths, out, manifest),
        source_paths=inputs,
        cache_root=tmp_path / "cache",
    )
    ref, = dataset.manifest.references

    # Replicate samples vs aggregate samples vs MS samples remain strictly distinct
    samples = {s.sample_id: s for s in dataset.samples()}
    assert samples["geo:Brain_2"].attributes["resequencing_of"] == "Brain_1"
    assert samples["geo:Brain_2"].biological_unit_id == "geo:Brain_1"
    assert samples["agg:Heart"].attributes["independent_biological_replicate"] is False
    assert samples["ms:Heart"].attributes["paired_with_riboseq"] is False

    # Periodicity and P-site QC attached to GEO Ribo-seq assays
    ribo_assay = next(a for a in dataset.assays() if a.assay_id == "geo_ribo:Brain_1")
    assert ribo_assay.normalization["pct_periodicity_28bp"] == pytest.approx(94.98)
    assert ribo_assay.normalization["high_quality_psite_reads"] == 18841781

    # Unmatched Ribo-only Brain_2 has explicit missing RNA mate
    pairs = {p.pair_id: p for p in dataset.pairings()}
    assert pairs["geo_ribo_only:Brain_2"].left_assay_id is None
    assert pairs["geo_ribo_only:Brain_2"].right_assay_id == "geo_ribo:Brain_2"
    assert not any(p.left_assay_id and p.left_assay_id.startswith("ms_") for p in pairs.values())
    assert not any(p.right_assay_id and p.right_assay_id.startswith("ms_") for p in pairs.values())

    # Canonical control same-specimen RNA-to-RPF query and derived translation efficiency
    canon = ScopedTarget(ref, "gene", "ENSG00000183520", "ensembl")
    match_geo, = dataset.matched_measurements(
        allowed_bases=["same_specimen"],
        pair_ids=["geo_pair:Brain_1"],
        left_target=canon,
        right_target=canon,
    )
    te_geo = match_geo.ratio(
        match_geo.right[0],
        match_geo.left[0],
        measurement_id="te:canon:Brain_1",
        method="RPF/RNA CDS count ratio",
        normalization={"scope": "geo_featurecounts"},
    )
    assert te_geo.quantity == "translation_efficiency"
    assert te_geo.origin == "derived"
    assert te_geo.value == pytest.approx(match_geo.right[0].value / match_geo.left[0].value)

    # uORF and non-AUG ncORF tissue-aggregate TE queries work directly
    uorf = ScopedTarget(ref, "orf", "ENST00000310473_uORF_2", "Chothani2022:smORF")
    ncorf = ScopedTarget(ref, "orf", "ENST00000608792_ncRNA_22", "Chothani2022:smORF")
    match_uorf, = dataset.matched_measurements(
        allowed_bases=["tissue_aggregate"],
        pair_ids=["agg_pair:Heart"],
        left_target=uorf,
        right_target=uorf,
    )
    te_uorf = match_uorf.ratio(
        match_uorf.right[0],
        match_uorf.left[0],
        measurement_id="te:uorf:Heart",
        method="Riboseq_TPM / RNAseqL29_TPM",
        normalization={"scope": "chothani_table_s3_tpm"},
    )
    assert te_uorf.quantity == "translation_efficiency"
    assert te_uorf.value == pytest.approx(75.0 / 25.0)

    match_ncorf, = dataset.matched_measurements(
        allowed_bases=["tissue_aggregate"],
        pair_ids=["agg_pair:Brain"],
        left_target=ncorf,
        right_target=ncorf,
    )
    te_ncorf = match_ncorf.ratio(
        match_ncorf.right[0],
        match_ncorf.left[0],
        measurement_id="te:ncorf:Brain",
        method="Riboseq_TPM / RNAseqL29_TPM",
        normalization={"scope": "chothani_table_s3_tpm"},
    )
    assert te_ncorf.value == pytest.approx(6.0 / 4.0)

    # Parent RNA context cannot fabricate ORF-level TE ratios
    parent_rel = next(
        r for r in dataset.relations() if r.relation == "parent_rna_context" and r.right == uorf
    )
    parent_match, = dataset.matched_measurements(
        allowed_bases=["tissue_aggregate"],
        pair_ids=["agg_pair:Heart"],
        relation_ids=[parent_rel.relation_id],
    )
    with pytest.raises(ValueError, match="Parent RNA"):
        parent_match.ratio(
            parent_match.right[0],
            parent_match.left[0],
            measurement_id="bad_parent_te",
            method="invalid",
            normalization={"scope": "test"},
        )

    # Non-AUG and FANTOM-CAT smORFs are classified explicitly, never altered to ATG or dropped
    mappings = {m.source_identifier: m for m in dataset.mappings()}
    assert mappings["ENST00000310473_uORF_2"].status == "unique"
    assert mappings["ENST00000310473_uORF_2"].evidence["binder_status"] == "ensembl_aug"
    assert mappings["ENST00000608792_ncRNA_22"].status == "unresolved"
    assert mappings["ENST00000608792_ncRNA_22"].evidence["start_codon"] == "AGG"
    assert mappings["ENST00000608792_ncRNA_22"].evidence["aa_sequence"] == "RMEPLLGR_"
    assert mappings["FTMT24100042345_1253_1382"].status == "unresolved"
    assert mappings["FTMT24100042345_1253_1382"].evidence["binder_status"] == "fantom_cat_non_aug"

    # Separate MS evidence stays spectrum_count (PSM), never whole-cell protein abundance
    ms_obs = list(dataset.measurements(target=uorf, quantity="spectrum_count"))
    assert len(ms_obs) == 1
    assert ms_obs[0].value == 2.0 and ms_obs[0].unit == "PSM"
    assert ms_obs[0].provenance["distinct_peptides"] == 2
    assert list(dataset.measurements(target=uorf, quantity="protein_abundance")) == []


def test_chothani_parsers_and_atomic_failure_on_corrupted_inputs(tmp_path):
    assert classify_smorf_transcript_source("ENST00000310473_uORF_2") == ("ENST00000310473", "ensembl")
    assert classify_smorf_transcript_source("FTMT24100042345_1253_1382") == ("FTMT24100042345", "fantom_cat")
    for bad_int in (True, -1, 1.5, "1.5", "NA"):
        with pytest.raises(ValueError):
            parse_nonnegative_int(bad_int)
    for bad_flt in (True, -0.1, float("nan"), float("inf"), "NA"):
        with pytest.raises(ValueError):
            parse_nonnegative_float(bad_flt)

    manifest, inputs = make_chothani_fixture(tmp_path)
    bad_s8 = write_xlsx(
        tmp_path / "bad_s8.xlsx",
        [("MS_HITS", [["f.mgf", "i", -1, "L", "HCD", 500.0, 0, 1.0, 2, "R.PEPTIDE.K", "UNKNOWN_ORF", 10, 0, 1e-5, 0.01, 0, 0, "Heart"]])],
    )
    out = tmp_path / "failed.sqlite"
    with pytest.raises(ValueError, match="unknown smORFs"):
        import_chothani({**inputs, "table_s8.xlsx": bad_s8}, out, manifest)
    assert not out.exists()
