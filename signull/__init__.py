"""signull - competitive-null calibration for gene-phenotype association screens."""
from .core import Screen, bh_fdr, partial_spearman

__version__ = "0.2.0"
__all__ = ["Screen", "bh_fdr", "partial_spearman", "__version__"]
