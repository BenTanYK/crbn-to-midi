"""A minimal structural editor for converting a CRBN input PDB file to a
construct stable in isolation."""

import importlib.metadata

try:
    __version__ = importlib.metadata.version("crbn_to_midi")
except importlib.metadata.PackageNotFoundError:  # pragma: no cover
    __version__ = "0+unknown"

__all__ = ["__version__"]
