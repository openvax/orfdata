"""Regression tests for reference table parsing (#241, #242) and single-path reference resolution (#240)."""

import hashlib
import json

import pandas as pd
import pytest

from orfdata import ReferenceContext
from orfdata.cli import run
from orfdata.datasets import DatasetRegistry
from orfdata.measurements import DatasetManifest, SourceAsset
from orfdata.reference_table import read_table, write_table
from orfdata.search_reference import SearchReferenceSpec


def test_read_table_rejects_overwide_and_short_rows_while_keeping_quoted_tabs_and_newlines():
    overwide = b"# schema: v1\nid\tlabel\nA\tB\tC\nD\tE\tF\n"
    with pytest.raises(ValueError, match="expected 2 column"):
        read_table(overwide, schema="v1", columns=["id", "label"])

    truncated = b"# schema: v1\nid\tlabel\nA\n"
    with pytest.raises(ValueError, match="expected 2 column"):
        read_table(truncated, schema="v1", columns=["id", "label"])

    # Quoted tabs and multiline cells remain valid logical records.
    rich = pd.DataFrame(
        {"id": ["#1", "2"], "label": ["a\tb", "line1\nline2"]}
    )
    raw = write_table(rich, schema="v1")
    restored = read_table(raw, schema="v1", columns=["id", "label"])
    assert restored.to_dict("records") == rich.to_dict("records")


def test_read_table_rejects_unterminated_quote_before_another_row():
    raw = b'# schema: v1\nid\tlabel\n1\t"alpha\n2\tbeta\n'
    with pytest.raises(ValueError, match="Unreadable reference table TSV"):
        read_table(raw, schema="v1", columns=["id", "label"])


def test_read_table_nullable_int64_preserves_values_above_2_to_53():
    large = (1 << 53) + 1  # 9007199254740993
    frame = pd.DataFrame(
        {"id": ["a", "b"], "n": pd.array([large, None], dtype="Int64")}
    )
    raw = write_table(frame, schema="v1")
    restored = read_table(raw, schema="v1", columns=["id", "n"], numeric=["n"])
    assert str(restored["n"].dtype) == "Int64"
    assert restored["n"].iloc[0] == large
    assert pd.isna(restored["n"].iloc[1])


def test_both_reference_cli_commands_share_single_resolver(tmp_path, monkeypatch, capsys):
    from test_measurements import definition as dataset_definition
    from test_measurements import write_dataset

    from orfdata import dataset_cli, datasets

    f1 = tmp_path / "ref1.fasta"
    f1.write_text(">P1\nMAAA\n")
    f2 = tmp_path / "ref2.fasta"
    f2.write_text(">P2\nMCCC\n")
    ref1 = ReferenceContext(
        9606, "human", None, "uniprot", "1",
        sequence_sha256=hashlib.sha256(f1.read_bytes()).hexdigest(),
    )
    ref2 = ReferenceContext(
        10090, "mouse", None, "uniprot", "1",
        sequence_sha256=hashlib.sha256(f2.read_bytes()).hexdigest(),
    )
    src1 = SourceAsset(
        "human.fasta", f1.as_uri(), hashlib.sha256(f1.read_bytes()).hexdigest(),
        f1.stat().st_size, "CC0", redistributable=True,
    )
    src2 = SourceAsset(
        "mouse.fasta", f2.as_uri(), hashlib.sha256(f2.read_bytes()).hexdigest(),
        f2.stat().st_size, "CC0", redistributable=True,
    )
    manifest = DatasetManifest(
        "multi-ref", "1", "Two search references", (ref1, ref2), (src1, src2),
        ("test",), ("digest_ms",), {"rows": 0},
        {"software": "test", "version": "1", "parameters": {}},
    )
    sqlite_path = write_dataset(tmp_path / "multi.sqlite", (manifest, (), (), ()))
    registry = DatasetRegistry(dataset_definition(sqlite_path), cache_root=tmp_path / "cache")
    specs = (
        SearchReferenceSpec("multi-ref", "1", ref1, src1, "uniprot", "uniprot-fasta"),
        SearchReferenceSpec("multi-ref", "1", ref2, src2, "uniprot", "uniprot-fasta"),
    )
    monkeypatch.setattr(registry, "search_references", lambda name, version=None: specs)
    monkeypatch.setattr(dataset_cli, "DatasetRegistry", lambda definitions=None, **kw: registry)
    monkeypatch.setattr(datasets, "DatasetRegistry", lambda definitions=None, **kw: registry)

    # Ambiguous (no selector) fails with usage exit 2 in both commands.
    for argv in (
        ["datasets", "download-reference", "multi-ref"],
        ["data", "reference", "multi-ref"],
    ):
        with pytest.raises(SystemExit) as exc:
            run(argv)
        assert exc.value.code == 2
        assert "Select an exact reference context" in capsys.readouterr().err

    # Mismatched pair fails with usage exit 2 in both commands.
    for argv in (
        ["datasets", "download-reference", "multi-ref", "--reference", ref1.key, "--asset", "mouse.fasta"],
        ["data", "reference", "multi-ref", "--reference", ref1.key, "--asset", "mouse.fasta"],
    ):
        with pytest.raises(SystemExit) as exc:
            run(argv)
        assert exc.value.code == 2
        assert "do not match the same search reference" in capsys.readouterr().err

    # Single-match succeeds in both commands with exact JSON shapes and single CLI resolution.
    resolve_calls = []
    orig_resolve = registry.resolve_search_reference

    def spy_resolve(*args, **kwargs):
        resolve_calls.append((args, kwargs))
        return orig_resolve(*args, **kwargs)

    monkeypatch.setattr(registry, "resolve_search_reference", spy_resolve)

    run([
        "datasets", "download-reference", "multi-ref",
        "--reference", ref1.key, "--source-path", str(f1), "--quiet", "--json",
    ])
    ds_out = json.loads(capsys.readouterr().out)
    assert list(ds_out.keys()) == ["human.fasta"]
    assert sum(1 for _, kw in resolve_calls if kw.get("asset_id") is None) == 1

    resolve_calls.clear()
    run([
        "data", "reference", "multi-ref",
        "--reference", ref2.key, "--source-path", str(f2), "--quiet", "--json",
    ])
    data_out = json.loads(capsys.readouterr().out)
    assert data_out["name"] == "multi-ref:mouse.fasta"
    assert sum(1 for _, kw in resolve_calls if kw.get("asset_id") is None) == 1
    assert not hasattr(dataset_cli, "_download_options")
