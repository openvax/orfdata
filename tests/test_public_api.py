"""Core top-level exports, consolidated submodule namespaces, and 1.0.0 deprecations."""

import ast
import subprocess
import sys
import warnings
from importlib import import_module
from pathlib import Path

import pytest

import orfdata
from orfdata import (
    API_REMOVAL_VERSION,
    DEPRECATED_ALIASES,
    DEPRECATED_EXPORTS,
    EXPORTED_FROM,
)


def type_checking_imports():
    """Return {name: submodule} for the imports under ``if TYPE_CHECKING:`` in ``orfdata/__init__.py``."""
    tree = ast.parse(Path(orfdata.__file__).read_text())
    block = next(node for node in tree.body if isinstance(node, ast.If) and ast.unparse(node.test) == "TYPE_CHECKING")
    return {alias.name: node.module for node in block.body if isinstance(node, ast.ImportFrom) for alias in node.names}


@pytest.mark.parametrize("name", orfdata.__all__)
def test_every_core_public_name_resolves_without_warning(name):
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        value = getattr(orfdata, name)
        namespace = {}
        exec(f"from orfdata import {name}", namespace)
    assert not [w for w in caught if issubclass(w.category, DeprecationWarning)]
    assert value is not None
    if name in EXPORTED_FROM:
        assert value is getattr(import_module(f"orfdata.{EXPORTED_FROM[name]}"), name)
    assert namespace[name] is value


def test_all_and_dir_expose_only_the_slim_core_namespace():
    assert len(orfdata.__all__) == len(set(orfdata.__all__))
    assert set(EXPORTED_FROM) | {"__version__"} == set(orfdata.__all__)
    assert not (set(orfdata.__all__) & (set(DEPRECATED_EXPORTS) | set(DEPRECATED_ALIASES) | {"viral_subsets"}))
    assert dir(orfdata) == sorted(orfdata.__all__)
    namespace = {}
    exec("from orfdata import *", namespace)
    assert set(orfdata.__all__) == {k for k in namespace if k != "__builtins__"}


def test_type_checkers_see_core_and_deprecated_lazy_exports():
    expected = {
        **EXPORTED_FROM,
        **{name: source for name, (source, _canonical) in DEPRECATED_EXPORTS.items()},
        **{name: source for name, (source, _replacement) in DEPRECATED_ALIASES.items()},
    }
    assert type_checking_imports() == expected


@pytest.mark.parametrize("name", sorted(DEPRECATED_EXPORTS))
def test_deprecated_flat_exports_resolve_with_deprecation_warning(name, monkeypatch):
    source_module, canonical_module = DEPRECATED_EXPORTS[name]
    monkeypatch.delitem(orfdata.__dict__, name, raising=False)
    namespace = {}
    with pytest.warns(DeprecationWarning, match=rf"{API_REMOVAL_VERSION}.*orfdata\.{canonical_module}") as record:
        exec(f"from orfdata import {name}", namespace)
    # Emits exactly one DeprecationWarning per fresh `from orfdata import <name>` (not two).
    assert len([w for w in record if issubclass(w.category, DeprecationWarning)]) == 1
    assert namespace[name] is getattr(import_module(f"orfdata.{source_module}"), name)
    assert namespace[name] is getattr(import_module(f"orfdata.{canonical_module}"), name)
    assert dir(orfdata) == sorted(orfdata.__all__)


@pytest.mark.parametrize("name", sorted(DEPRECATED_ALIASES))
def test_deprecated_aliases_resolve_with_deprecation_warning(name, monkeypatch):
    source_module, _replacement = DEPRECATED_ALIASES[name]
    monkeypatch.delitem(orfdata.__dict__, name, raising=False)
    namespace = {}
    with pytest.warns(DeprecationWarning, match=API_REMOVAL_VERSION) as record:
        exec(f"from orfdata import {name}", namespace)
    assert len([w for w in record if issubclass(w.category, DeprecationWarning)]) == 1
    assert namespace[name] is getattr(import_module(f"orfdata.{source_module}"), name)
    assert dir(orfdata) == sorted(orfdata.__all__)


def test_deprecated_viral_subsets_shim_warns_while_orfdata_viral_is_clean():
    import orfdata.viral_panel  # noqa: F401  Imports the orfdata.viral_subsets module.
    from orfdata.viral import viral_subsets as canonical_viral_subsets
    from orfdata.viral_subsets import viral_subsets as raw_viral_subsets

    assert canonical_viral_subsets is raw_viral_subsets
    assert callable(orfdata.viral_subsets)
    with pytest.warns(DeprecationWarning, match=rf"{API_REMOVAL_VERSION}.*orfdata\.viral"):
        rows = orfdata.viral_subsets()
    assert rows == canonical_viral_subsets()


def test_consolidated_viral_namespace_exposes_all_viral_public_names():
    import orfdata.viral as viral

    assert len(viral.__all__) == len(set(viral.__all__))
    assert dir(viral) == sorted(viral.__all__)
    assert set(viral.VIRAL_REEXPORTS) < set(viral.__all__)
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        for name in viral.__all__:
            value = getattr(viral, name)
            assert value is not None
            if name in viral.VIRAL_REEXPORTS:
                assert value is getattr(import_module(f"orfdata.{viral.VIRAL_REEXPORTS[name]}"), name)
    assert not [w for w in caught if issubclass(w.category, DeprecationWarning)]
    with pytest.raises(AttributeError, match="no attribute 'not_a_viral_name'"):
        viral.not_a_viral_name  # noqa: B018


def test_legacy_uorf_and_pinned_genome_helpers_emit_deprecation_warnings(monkeypatch):
    from orfdata import genomes
    from orfdata.catalog import UORFCatalog, UORFRecord, load_uorf_catalog

    with pytest.warns(DeprecationWarning, match=API_REMOVAL_VERSION) as uorf_warnings:
        record = UORFRecord(
            orf_id="legacy_uorf_1",
            biotype="uORF",
            gene_id="ENSG00000000001",
            gene_name="TEST1",
            transcript_id="ENST00000000001",
            contig="1",
            strand="+",
            coding_blocks=((1, 6),),
            protein_sequence="M",
            ribosome_studies=("study1",),
            peptides=(),
            genome_build="GRCh38",
        )
    assert any(w.filename == __file__ for w in uorf_warnings)
    with pytest.warns(DeprecationWarning, match=API_REMOVAL_VERSION) as cat_warnings:
        UORFCatalog([record], {"genome_build": "GRCh38"})
    assert any(w.filename == __file__ for w in cat_warnings)
    with pytest.warns(DeprecationWarning, match=API_REMOVAL_VERSION) as load_warnings:
        loaded = load_uorf_catalog()
    assert len(loaded.records) > 0
    assert any(w.filename == __file__ for w in load_warnings)
    monkeypatch.delitem(genomes.__dict__, "PinnedEnsemblGenome", raising=False)
    with pytest.warns(DeprecationWarning, match=API_REMOVAL_VERSION) as genome_warnings:
        from orfdata.genomes import PinnedEnsemblGenome

        assert PinnedEnsemblGenome.__module__ == "orfdata._pinned_genome"
    assert len([w for w in genome_warnings if issubclass(w.category, DeprecationWarning)]) == 1
    assert any(w.filename == __file__ for w in genome_warnings)


def test_submodules_are_attributes_and_unknown_names_are_not():
    from orfdata import liftover

    assert liftover is import_module("orfdata.liftover") is orfdata.liftover
    assert orfdata.build is import_module("orfdata.build")
    with pytest.raises(AttributeError, match="no attribute 'not_a_name'"):
        orfdata.not_a_name  # noqa: B018
    with pytest.raises(ImportError):
        exec("from orfdata import not_a_name", {})
    assert not hasattr(orfdata, "__not_a_dunder__")


def test_legacy_prediction_imports_warn_and_share_classes_with_new_packages():
    # Start fresh so other tests cannot suppress the first-import warnings.
    code = """
import warnings
with warnings.catch_warnings(record=True) as caught:
    warnings.simplefilter("always", DeprecationWarning)
    from orfdata.models import assess_initiation, compare_initiation
    from orfdata.models.transcript import TranscriptInput
    from orfdata.models.benchmarks import BenchmarkMetricRow
    from orfdata.translation import spliced_transcript
    from orfdata.translation.simple.model import SimpleTranslationEfficiency

from orfdata import translation_efficiency, translation_initiation
from orfdata.translation_initiation import benchmarks

messages = [str(w.message) for w in caught if issubclass(w.category, DeprecationWarning)]
for old, new in (("models", "translation_initiation"), ("translation", "translation_efficiency")):
    assert any(f"orfdata.{old} is deprecated" in m and f"orfdata.{new}" in m and "1.0.0" in m for m in messages)
assert assess_initiation is translation_initiation.predict_start_sites
assert compare_initiation is translation_initiation.compare_start_sites
assert BenchmarkMetricRow is benchmarks.BenchmarkMetricRow
assert SimpleTranslationEfficiency is translation_efficiency.SimpleTranslationEfficiency
assert TranscriptInput is translation_initiation.TranscriptInput
assert isinstance(spliced_transcript("AACATC", "ATGTAA", "AA"), TranscriptInput)
"""
    subprocess.run([sys.executable, "-c", code], check=True)
