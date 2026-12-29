"""Compatibility imports for orfdata.translation_efficiency through 0.x."""

import sys
import warnings
from importlib import import_module

from ..translation_efficiency import *  # noqa: F403
from ..translation_efficiency import __all__ as public_names

warnings.warn(
    "orfdata.translation is deprecated and will be removed in orfdata 1.0.0. "
    "Import from orfdata.translation_efficiency instead.",
    DeprecationWarning,
    stacklevel=2,
)

# Deep imports and existing pickles must resolve to the very same classes.
for path in (
    "features",
    "prediction",
    "resources",
    "ribonn",
    "simple",
    "simple.data",
    "simple.features",
    "simple.model",
    "simple.trees",
    "table",
):
    module = import_module(f"orfdata.translation_efficiency.{path}")
    sys.modules[f"{__name__}.{path}"] = module
    if "." not in path:
        globals()[path] = module

__all__ = public_names
