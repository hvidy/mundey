"""Recalibration of TESS target pixel files for saturated bright stars."""

from __future__ import annotations

from . import _xla_workaround  # noqa: F401  (sets XLA_FLAGS on JAX < 0.11; keep first)
from ._contract import PixelQuality, read_pixel_quality, read_smear_err
from .calibration import CalibrationConfig, desmear_calibrated_cutout, recalibrate_tpf
from .mundey import mundey_tpf
from .plotting import plot_diagnostics

__version__ = "2.1.0"

__all__ = [
    "CalibrationConfig",
    "PixelQuality",
    "__version__",
    "desmear_calibrated_cutout",
    "mundey_tpf",
    "plot_diagnostics",
    "read_pixel_quality",
    "read_smear_err",
    "recalibrate_tpf",
]
