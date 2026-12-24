"""JAX ``@in_float64`` TESS bright-star calibration engine (``mundey`` v2.0).

Implements physical TESS readout calibration in locally scoped 64-bit JAX:
1. Frame-scaled 2D black & output mean-black subtraction with sentinel masking.
2. Cancellation-free discrete orthonormal Legendre 1D-black fitting on clean
   trailing virtual columns (``cols 3..9``) with AIC degree selection.
3. Causal serial LDE undershoot inversion via ``jax.lax.associative_scan`` in
   ADU *before* per-frame ``[0, maxDomain]``-clamped nonlinearity and gain, with
   steady-state restart across ``NaN`` gaps.
4. Exact ``CADENCENO`` collateral pairing across unified 2048-column multi-output
   (``'A'``, ``'B'``, ``'C'``, ``'D'``) CCD cutouts in 4,096-cadence chunks.
5. Concavity-guarded collateral-anchored ``smear='alternate'`` and FFI cutout
   desmearing (:func:`desmear_calibrated_cutout`) under ``HALOCVER = 1``.
"""

from __future__ import annotations

import contextlib
import errno
import hashlib
import importlib.resources
import os
import warnings
import xml.etree.ElementTree as ET
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Literal

import jax
import jax.numpy as jnp
import lightkurve as lk
import numpy as np
from astropy.io import fits
from scipy import linalg as sp_linalg

from ._contract import (
    PIXEL_QUALITY_EXTNAME,
    PixelQuality,
    _is_fred_path,
    append_smear_err_column,
    resolve_cache_dir,
    write_mundey_provenance,
    write_pixel_quality,
)
from ._precision import in_float64
from .archive import (
    ALT_COLS_FIELDS,
    ALT_SMEAR_CACHE_VERSION,
    BLF_CACHE_VERSION,
    DEFAULT_CHUNK_ROWS,
    CadenceKind,
    CollateralSpec,
    StaticModelPaths,
    collateral_blf_cache_path,
    collateral_suffix,
    find_all_cached_blf,
    infer_cadence_kind,
    iter_collateral_chunks,
    read_collateral_headers_and_index,
    resolve_collateral_file,
    resolve_static_models,
    write_onedblack_blf,
    write_smear_blf,
)
from .smear import (
    SMEAR_SRC_NONE,
    TESS_PARALLEL_SHIFTS,
    AlternateSmearConfig,
    BleedSelection,
    SmearColumnRecord,
    _build_clean_rows_2d,
    _detect_bloom_columns,  # noqa: F401
    _dilate_vertical_bool,
    _estimate_alternate_smear_stamp,
    _eval_bloom_from_stats,
    _populate_unresolved_smear_fallback,
    _select_bucket,
    _solve_huber_smear_location,  # noqa: F401
    _unit_normal_median_variance,
    build_smear_column_record,
    select_contaminated_columns,
)

_MISSING = object()

CadenceMatchMode = Literal["cadenceno", "positional"]
MissingCadenceMode = Literal["nan", "error"]
SmearMode = Literal["automatic", "standard", "alternate", "alternate_collateral"]
_SMEAR_MODES: tuple[str, ...] = ("automatic", "standard", "alternate", "alternate_collateral")

# Which columns the alternate estimator replaces when ``smear="automatic"`` resolves to it.
# ``smear="alternate"`` is always "legacy" and ``smear="alternate_collateral"`` is always
# "collateral" (see ``mundey.smear.select_contaminated_columns``). Changing the default for
# automatic mode is this one line. "collateral" (the default) replaces the collateral smear only
# where it is itself saturated or flagged; "legacy" is the older rule (any saturated science
# pixel, saturated collateral smear, or bloom detection), still available as ``smear="alternate"``.
AUTOMATIC_BLEED_SELECTION: BleedSelection = "collateral"


def _bleed_selection_for(smear: str) -> BleedSelection:
    """Column-selection policy implied by the user-facing ``smear`` mode."""
    if smear == "alternate_collateral":
        return "collateral"
    if smear == "alternate":
        return "legacy"
    return AUTOMATIC_BLEED_SELECTION


OUTPUT_ORDER: tuple[str, str, str, str] = ("A", "B", "C", "D")
OUTPUT_BOUNDS_0BASED: dict[str, tuple[int, int, int, int]] = {
    "A": (44, 556, 2092, 2103),
    "B": (556, 1068, 2103, 2114),
    "C": (1068, 1580, 2114, 2125),
    "D": (1580, 2092, 2125, 2136),
}
OUTPUT_REVERSE_READOUT: dict[str, bool] = {"A": False, "B": True, "C": False, "D": True}

DEFAULT_2MIN_EXPOSURE_SECONDS: float = 95.04  # 60 frames * 0.8 CRMITEN * 1.98 s
CRMITEN_BLOCK10_VAR_FACTOR: float = 0.84285
_ONEDBLACK_CAD_BUCKETS: tuple[int, ...] = (32, 256, 512)
_PRESMEAR_WIDTH_BUCKETS: tuple[int, ...] = (16, 64, 512, 1056, 2048)


@dataclass(frozen=True)
class CalibrationConfig:
    """User-facing configuration for :func:`recalibrate_tpf`."""

    smear: SmearMode = "automatic"
    cadence_match: CadenceMatchMode = "cadenceno"
    missing_cadence: MissingCadenceMode = "nan"
    cache_dir: str | os.PathLike[str] | None = None
    ddir: str | os.PathLike[str] | None = None
    offline: bool = False
    strict_hpc: bool = False
    chunk_rows: int = DEFAULT_CHUNK_ROWS
    verbose: bool = False
    strap_buffer_px: int = 2


@dataclass(frozen=True)
class LinearityChannel:
    """Parsed TESS ``linearity.xml`` polynomial specification for a single CCD output."""

    camera: int
    ccd: int
    output: str
    originx: float
    scalex: float
    offsetx: float
    max_domain: float
    coeffs: tuple[float, ...]


def _build_ccid80_strap_cols_1based_imaging() -> tuple[int, ...]:
    left: list[int] = []
    for base in (77, 205, 333, 461, 589, 717, 845, 973):
        left.extend((base, base + 1, base + 4, base + 5, base + 8, base + 9))
    left.extend((516, 517, 520, 521, 524, 525, 673, 674, 675, 676))
    left_sorted = sorted(left)
    return tuple(left_sorted + sorted(2049 - c for c in left_sorted))


CCID80_STRAP_COLS_IMAGING_1BASED: tuple[int, ...] = _build_ccid80_strap_cols_1based_imaging()
CCID80_STRAP_COLS_RAWX_1BASED: np.ndarray = (
    np.asarray(CCID80_STRAP_COLS_IMAGING_1BASED, dtype=np.int64) + 44
)


def strap_mask_for_rawx_columns(cols_1based: np.ndarray, *, buffer_px: int = 2) -> np.ndarray:
    """Return boolean strap mask for 1-based FITS ``RAWX`` columns with ``±buffer_px``."""
    cols = np.asarray(cols_1based, dtype=np.int64)[:, np.newaxis]
    dist = np.min(np.abs(cols - CCID80_STRAP_COLS_RAWX_1BASED[np.newaxis, :]), axis=1)
    return np.asarray(dist <= int(buffer_px), dtype=bool)


def _validate_strap_buffer_px(strap_buffer_px: Any) -> int:
    """Validate ``strap_buffer_px`` is an integer (not ``bool``) in ``0..8``."""
    if isinstance(strap_buffer_px, bool | np.bool_) or not isinstance(
        strap_buffer_px, int | np.integer
    ):
        raise ValueError(
            f"Invalid strap_buffer_px={strap_buffer_px!r}; expected an integer in 0..8."
        )
    val = int(strap_buffer_px)
    if not (0 <= val <= 8):
        raise ValueError(f"Invalid strap_buffer_px={val}; expected an integer in 0..8.")
    return val


def _build_orthonormal_legendre_basis(n_rows: int, max_degree: int) -> np.ndarray:
    x = np.linspace(-1.0, 1.0, n_rows, dtype=np.float64)
    q, r = np.linalg.qr(np.polynomial.legendre.legvander(x, max_degree), mode="reduced")
    return np.asarray(q * np.where(np.diag(r) >= 0.0, 1.0, -1.0)[np.newaxis, :], dtype=np.float64)


_LEGENDRE_Q_SCI_NP: np.ndarray = _build_orthonormal_legendre_basis(2048, 49)
_LEGENDRE_Q_OV_NP: np.ndarray = _build_orthonormal_legendre_basis(30, 2)


def load_linearity_channel(
    xml_path: str | os.PathLike[str], camera: int, ccd: int, output: str
) -> LinearityChannel:
    """Parse ``linearityPoly`` parameters (including ``maxDomain``) from ``linearity.xml``."""
    root = ET.parse(Path(xml_path)).getroot()
    xpath = (
        f".//*[@cameraNumber='{int(camera)}']"
        f"[@ccdNumber='{int(ccd)}']"
        f"[@ccdOutput='{output.upper()}']/linearityPoly"
    )
    poly = root.find(xpath)
    if poly is None:
        raise KeyError(
            f"Linearity polynomial not found in {xml_path} for "
            f"camera={camera}, ccd={ccd}, output={output}."
        )
    coeffs = tuple(float(elem.attrib["value"]) for elem in poly.findall("coeffs/coeff"))
    if not coeffs:
        raise ValueError(
            f"Empty linearity coefficient list for camera={camera}, ccd={ccd}, output={output}."
        )
    return LinearityChannel(
        camera=int(camera),
        ccd=int(ccd),
        output=output.upper(),
        originx=float(poly.attrib["originx"]),
        scalex=float(poly.attrib["scalex"]),
        offsetx=float(poly.attrib.get("offsetx", "0.0")),
        max_domain=float(poly.attrib["maxDomain"]),
        coeffs=coeffs,
    )


def linearity_max_electrons_per_frame(channel: LinearityChannel, gain: float) -> float:
    """Return exact calibrated ``e-/frame`` evaluated at ``dn_per_frame == channel.max_domain``."""
    s_max = channel.offsetx + (channel.max_domain - channel.originx) * channel.scalex
    p_max = float(np.polyval(np.asarray(channel.coeffs, dtype=np.float64)[::-1], s_max))
    return float(channel.max_domain * p_max * float(gain))


def load_undershoot_coeff(camera: int, ccd: int, output: str) -> float:
    """Load the dimensionless LDE undershoot coefficient from bundled ``tess-undershoot.xml``."""
    resource = importlib.resources.files("mundey").joinpath("data/tess-undershoot.xml")
    with resource.open("rb") as fh:
        root = ET.parse(fh).getroot()
    xpath = (
        f".//*[@cameraNumber='{int(camera)}']"
        f"[@ccdNumber='{int(ccd)}']"
        f"[@ccdOutput='{output.upper()}']"
    )
    node = root.find(xpath)
    if node is None:
        raise KeyError(
            f"Undershoot factor not found for camera={camera}, ccd={ccd}, output={output}."
        )
    return float(node.attrib["undershoot"])


def _hdr_lookup(key: str, *headers: fits.Header | None) -> Any:
    for hdr in headers:
        if hdr is not None and key in hdr:
            return hdr[key]
    return None


def effective_frame_count(
    hdr0: fits.Header | None,
    hdr1: fits.Header | None,
    *,
    fallback_hdr0: fits.Header | None = None,
    fallback_hdr1: fits.Header | None = None,
) -> float:
    """Compute effective co-added frame count ``N_eff = factor * NUM_FRM`` from FITS headers."""
    hdrs = (hdr0, hdr1, fallback_hdr0, fallback_hdr1)
    crmiten = bool(_hdr_lookup("CRMITEN", *hdrs) or False)
    if crmiten:
        crblksz_raw = _hdr_lookup("CRBLKSZ", *hdrs)
        crblksz = float(crblksz_raw) if crblksz_raw is not None else 10.0
        if crblksz <= 2.0:
            raise ValueError(f"Invalid CRBLKSZ={crblksz} with CRMITEN=True.")
        factor = (crblksz - 2.0) / crblksz
    else:
        factor = 1.0
    num_frm_raw = _hdr_lookup("NUM_FRM", *hdrs)
    if num_frm_raw is None:
        raise KeyError("Missing NUM_FRM keyword in FITS headers.")
    num_frm = float(num_frm_raw)
    if num_frm <= 0.0:
        raise ValueError(f"NUM_FRM must be positive, got {num_frm}.")
    return factor * num_frm


def _crmiten_variance_factor(
    hdr0: fits.Header | None,
    hdr1: fits.Header | None,
    *,
    fallback_hdr0: fits.Header | None = None,
    fallback_hdr1: fits.Header | None = None,
) -> float:
    hdrs = (hdr0, hdr1, fallback_hdr0, fallback_hdr1)
    if not bool(_hdr_lookup("CRMITEN", *hdrs) or False):
        return 1.0
    crblksz_raw = _hdr_lookup("CRBLKSZ", *hdrs)
    crblksz = int(round(float(crblksz_raw))) if crblksz_raw is not None else 10
    return CRMITEN_BLOCK10_VAR_FACTOR if crblksz == 10 else 1.0


def _frame_transfer_row_weight(
    hdr0: fits.Header | None = None,
    hdr1: fits.Header | None = None,
) -> float:
    """Return dimensionless shutterless row-smear ratio ``t_row / int_time``."""
    readtime, int_time = None, None
    for hdr in (hdr1, hdr0):
        if hdr is None:
            continue
        if readtime is None and "READTIME" in hdr:
            with contextlib.suppress(TypeError, ValueError):
                v = float(hdr["READTIME"])
                if np.isfinite(v) and v > 0.0:
                    readtime = v
        if int_time is None and "INT_TIME" in hdr:
            with contextlib.suppress(TypeError, ValueError):
                v = float(hdr["INT_TIME"])
                if np.isfinite(v) and v > 0.0:
                    int_time = v
    if readtime is not None and int_time is not None:
        return float(readtime / (int_time * float(TESS_PARALLEL_SHIFTS)))

    cr_factor = 1.0
    if bool(_hdr_lookup("CRMITEN", hdr0, hdr1) or False):
        raw_blk = _hdr_lookup("CRBLKSZ", hdr0, hdr1)
        crblksz = 10.0
        if raw_blk is not None:
            with contextlib.suppress(TypeError, ValueError):
                v = float(raw_blk)
                if np.isfinite(v) and v > 2.0:
                    crblksz = v
        cr_factor = (crblksz - 2.0) / crblksz

    deadc = 0.99
    for hdr in (hdr1, hdr0):
        if hdr is not None and "DEADC" in hdr:
            with contextlib.suppress(TypeError, ValueError):
                v = float(hdr["DEADC"])
                if np.isfinite(v) and 0.0 < v < 1.0:
                    adj = v / cr_factor
                    if 0.5 < adj < 1.0:
                        deadc = adj
                        break
                    if 0.5 < v < 1.0:
                        deadc = v
                        break
    return float((1.0 - deadc) / (deadc * float(TESS_PARALLEL_SHIFTS)))


def _extract_positive_int_card(hdr: fits.Header | None, keys: tuple[str, ...]) -> int | None:
    if hdr is None:
        return None
    for key in keys:
        if key in hdr and not isinstance(hdr[key], bool | np.bool_):
            with contextlib.suppress(TypeError, ValueError):
                val = float(hdr[key])
                if np.isfinite(val) and val > 0.0:
                    return int(round(val))
    return None


def _stamp_ccd_origin_1based(
    hdr1: fits.Header | None,
    hdr2: fits.Header | None = None,
    *,
    default: tuple[int, int] | None = None,
) -> tuple[int, int]:
    """Resolve 1-based CCD ``(col0, row0)``, preferring ``HDU[1]`` ``1CRV5P``/``2CRV5P``."""
    col0 = _extract_positive_int_card(hdr1, ("1CRV5P", "1CRV4P")) or _extract_positive_int_card(
        hdr2, ("CRVAL1P",)
    )
    row0 = _extract_positive_int_card(hdr1, ("2CRV5P", "2CRV4P")) or _extract_positive_int_card(
        hdr2, ("CRVAL2P",)
    )
    if col0 is None:
        if default is None:
            raise KeyError("Missing CCD column origin ('1CRV5P', '1CRV4P', or 'CRVAL1P').")
        col0 = int(default[0])
    if row0 is None:
        if default is None:
            raise KeyError("Missing CCD row origin ('2CRV5P', '2CRV4P', or 'CRVAL2P').")
        row0 = int(default[1])
    return col0, row0


def _sync_stamp_ccd_origin(
    hdr1: fits.Header | None, hdr2: fits.Header | None, col0_1based: int, row0_1based: int
) -> None:
    col_i, row_i = int(col0_1based), int(row0_1based)
    if hdr1 is not None:
        for key in list(hdr1.keys()):
            if len(key) >= 6 and key.endswith("P") and key[1:4] == "CRV" and key[4:-1].isdigit():
                if key[0] == "1" and hdr1[key] != col_i:
                    hdr1[key] = col_i
                elif key[0] == "2" and hdr1[key] != row_i:
                    hdr1[key] = row_i
    if hdr2 is not None:
        hdr2["CRVAL1P"] = col_i
        hdr2["CRVAL2P"] = row_i


def _source_mask_digest(source_mask_2d: np.ndarray | None) -> str:
    """Return a deterministic 16-hex-char SHA-256 digest of ``source_mask_2d``, or ``'NONE'``."""
    if source_mask_2d is None:
        return "NONE"
    mask_bool = np.asarray(source_mask_2d, dtype=bool)
    if not np.any(mask_bool):
        return "NONE"
    h = hashlib.sha256()
    h.update(f"{mask_bool.shape[0]}x{mask_bool.shape[1]}:".encode("ascii"))
    h.update(np.ascontiguousarray(mask_bool, dtype=np.uint8).tobytes())
    return h.hexdigest()[:16]


def _effective_exposure_seconds(
    hdr0: fits.Header | None, hdr1: fits.Header | None
) -> float:
    int_time = _hdr_lookup("INT_TIME", hdr1, hdr0)
    if int_time is not None and _hdr_lookup("NUM_FRM", hdr1, hdr0) is not None:
        with contextlib.suppress(KeyError, TypeError, ValueError):
            val = float(int_time)
            if val > 0.0:
                return float(effective_frame_count(hdr0, hdr1) * val)
    deadc = 0.99
    deadc_raw = _hdr_lookup("DEADC", hdr1, hdr0)
    if deadc_raw is not None:
        with contextlib.suppress(TypeError, ValueError):
            v = float(deadc_raw)
            if 0.0 < v <= 1.0:
                deadc = v
    timedel_raw = _hdr_lookup("TIMEDEL", hdr1, hdr0)
    if timedel_raw is not None:
        with contextlib.suppress(TypeError, ValueError):
            dt_days = float(timedel_raw)
            if dt_days > 0.0:
                return float(dt_days * 86400.0 * deadc)
    return DEFAULT_2MIN_EXPOSURE_SECONDS


def output_for_rawx_col(col_1based: int) -> str:
    """Map a 1-based FITS ``RAWX`` column (``45..2092``) to TESS output ``'A'..'D'``."""
    if 45 <= col_1based <= 556:
        return "A"
    if 557 <= col_1based <= 1068:
        return "B"
    if 1069 <= col_1based <= 1580:
        return "C"
    if 1581 <= col_1based <= 2092:
        return "D"
    raise ValueError(
        f"TPF column {int(col_1based)} falls outside TESS science outputs 45..2092."
    )


def _compute_quality_mask(
    hdu1: fits.BinTableHDU,
    *,
    quality_bitmask: Any = "default",
    target_obj: Any = None,
) -> np.ndarray:
    """Return boolean ``(N_raw,)`` mask of cadences passing ``QUALITY`` bitmask checks."""
    n_raw = len(hdu1.data)
    if target_obj is not None:
        qmask_attr = getattr(target_obj, "quality_mask", None)
        if qmask_attr is not None:
            arr = np.asarray(qmask_attr, dtype=bool)
            if arr.shape == (n_raw,):
                return arr

    if "QUALITY" not in (hdu1.data.names or ()) or quality_bitmask in (None, 0, "none"):
        return np.ones(n_raw, dtype=bool)

    qual = np.asarray(hdu1.data["QUALITY"], dtype=np.int64)
    try:
        return np.asarray(
            lk.utils.TessQualityFlags.create_quality_mask(qual, bitmask=quality_bitmask),
            dtype=bool,
        )
    except Exception:
        return qual == 0


def match_cadenceno(
    tpf_cadenceno: np.ndarray,
    col_cadenceno: np.ndarray,
    *,
    cadence_match: CadenceMatchMode = "cadenceno",
    label: str = "collateral",
) -> tuple[np.ndarray, np.ndarray]:
    """Align TPF cadences to a collateral or ``-blf.fits`` table."""
    tpf_cad = np.asarray(tpf_cadenceno, dtype=np.int64)
    col_cad = np.asarray(col_cadenceno, dtype=np.int64)
    n_tpf, n_col = len(tpf_cad), len(col_cad)
    if n_tpf == 0:
        raise ValueError("TPF contains zero cadences.")
    if n_col == 0:
        raise ValueError(f"{label} contains zero cadences.")

    if cadence_match == "positional":
        if n_col < n_tpf:
            raise ValueError(
                f"Positional cadence pairing failed for {label}: table has {n_col} rows, "
                f"fewer than TPF's {n_tpf} rows."
            )
        return np.ones(n_tpf, dtype=bool), np.arange(n_tpf, dtype=np.int64)

    if cadence_match != "cadenceno":
        raise ValueError(
            f"Invalid cadence_match={cadence_match!r}; expected 'cadenceno' or 'positional'."
        )

    order = np.argsort(col_cad, kind="mergesort")
    sorted_col = col_cad[order]
    pos = np.searchsorted(sorted_col, tpf_cad, side="left")
    in_bounds = (pos >= 0) & (pos < n_col)
    safe_pos = np.where(in_bounds, pos, 0)
    matched = in_bounds & (sorted_col[safe_pos] == tpf_cad)
    if not np.any(matched):
        t_rng = f"{int(tpf_cad.min())}..{int(tpf_cad.max())}"
        c_rng = f"{int(col_cad.min())}..{int(col_cad.max())}"
        raise ValueError(
            f"Zero matching CADENCENO rows between TPF ({t_rng}) and {label} ({c_rng})."
        )
    return matched, np.where(matched, order[safe_pos], -1).astype(np.int64)


def _enforce_missing_cadence_policy(
    tpf_cadenceno: np.ndarray,
    combined_matched: np.ndarray,
    *,
    missing_cadence: MissingCadenceMode,
) -> int:
    if missing_cadence not in ("nan", "error"):
        raise ValueError(
            f"Invalid missing_cadence={missing_cadence!r}; expected 'nan' or 'error'."
        )
    n_tpf, n_matched = len(tpf_cadenceno), int(np.sum(combined_matched))
    if n_matched == 0:
        raise ValueError(
            "Zero TPF cadences have complete collateral CADENCENO coverage across outputs."
        )
    n_missing = n_tpf - n_matched
    if n_missing == 0:
        return 0
    missing_cads = np.asarray(tpf_cadenceno, dtype=np.int64)[~combined_matched]
    msg = (
        f"{n_missing} / {n_tpf} TPF cadences lack matching collateral CADENCENO "
        f"(missing CADENCENO range {int(missing_cads.min())}..{int(missing_cads.max())})"
    )
    if missing_cadence == "error":
        raise ValueError(f"{msg}.")
    warnings.warn(f"{msg}; masking unmatched cadences to NaN.", UserWarning, stacklevel=3)
    return n_missing


# ---------------------------------------------------------------------------
# 1D-black Legendre fitting & fused causal LDE undershoot + linearity
# ---------------------------------------------------------------------------


def _interp_rows_2d(
    r_target: np.ndarray, r_obs: np.ndarray, y_obs: np.ndarray
) -> np.ndarray:
    """Vectorized 1D piecewise-linear interpolation matching ``np.interp`` along axis 1."""
    if len(r_obs) == 1:
        return np.broadcast_to(y_obs[:, :1], (y_obs.shape[0], len(r_target))).copy()
    idx_hi = np.clip(np.searchsorted(r_obs, r_target, side="right"), 1, len(r_obs) - 1)
    idx_lo = idx_hi - 1
    r_lo = r_obs[idx_lo]
    r_hi = r_obs[idx_hi]
    w = np.clip((r_target - r_lo) / (r_hi - r_lo), 0.0, 1.0)
    return y_obs[:, idx_lo] + (y_obs[:, idx_hi] - y_obs[:, idx_lo]) * w[None, :]


def _solve_masked_sci_group(
    y_sci_grp: np.ndarray, m_sci: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Vectorized QR-Legendre AIC solver for cadences sharing partial science mask ``m_sci``."""
    m_cad = y_sci_grp.shape[0]
    r_obs = np.flatnonzero(m_sci).astype(np.float64)
    n_fin = len(r_obs)
    if n_fin < 8:
        return (
            np.full((m_cad, 2048), np.nan, dtype=np.float64),
            np.full((m_cad, 2048), np.nan, dtype=np.float64),
            np.full(m_cad, np.nan, dtype=np.float64),
        )

    span = max(float(r_obs[-1] - r_obs[0]), 1.0)
    u_obs = 2.0 * (r_obs - r_obs[0]) / span - 1.0
    p_max = min(50, max(1, n_fin // 4))
    v_obs = np.polynomial.legendre.legvander(u_obs, p_max - 1)
    q_full, r_full = np.linalg.qr(v_obs, mode="reduced")

    diag_r = np.abs(np.diag(r_full))
    bad_cols = np.flatnonzero(diag_r < 1e-3 * diag_r[0])
    p_ok = max(1, int(bad_cols[0])) if len(bad_cols) > 0 else p_max
    q_obs = q_full[:, :p_ok]
    r_ok = r_full[:p_ok, :p_ok]

    y_obs = y_sci_grp[:, m_sci]
    coeffs = y_obs @ q_obs
    y_perp = y_obs - coeffs @ q_obs.T
    norm_perp_sq = np.sum(y_perp * y_perp, axis=1)

    suffix_excl = np.cumsum((coeffs * coeffs)[:, ::-1], axis=1)[:, ::-1]
    tail_all = np.concatenate(
        [suffix_excl[:, 1:], np.zeros((m_cad, 1), dtype=np.float64)], axis=1
    )
    rss_all = norm_perp_sq[:, None] + tail_all

    k_min = 20 if (n_fin >= 1000 and p_ok > 20) else 0
    ks = np.arange(k_min, p_ok, dtype=np.float64)
    rss_cand = rss_all[:, k_min:p_ok]
    n_f = float(n_fin)
    aics = 2.0 * (ks[None, :] + 1.0) + n_f * np.log(np.maximum(rss_cand / n_f, 1e-30))
    best_rel = np.argmin(aics, axis=1)
    best_k = best_rel + k_min

    coeffs_sel = np.where(np.arange(p_ok)[None, :] <= best_k[:, None], coeffs, 0.0)
    b1d_obs = coeffs_sel @ q_obs.T
    best_rss = rss_cand[np.arange(m_cad), best_rel]
    sigma2_sci = best_rss / np.maximum(n_f - (best_k.astype(np.float64) + 1.0), 1.0)
    cum_lev_obs = np.cumsum(q_obs * q_obs, axis=1)
    err_obs = np.sqrt(np.maximum(sigma2_sci[:, None] * cum_lev_obs[:, best_k].T, 0.0))

    b1d_sci = np.empty((m_cad, 2048), dtype=np.float64)
    err_sci = np.empty((m_cad, 2048), dtype=np.float64)
    b1d_sci[:, m_sci] = b1d_obs
    err_sci[:, m_sci] = err_obs

    unobs_mask = ~m_sci
    if np.any(unobs_mask):
        r_unobs = np.flatnonzero(unobs_mask).astype(np.float64)
        used_poly_gap = False
        if (
            n_fin >= 1000
            and float(r_unobs[0]) > float(r_obs[0])
            and float(r_unobs[-1]) < float(r_obs[-1])
        ):
            u_unobs = 2.0 * (r_unobs - r_obs[0]) / span - 1.0
            v_unobs = np.polynomial.legendre.legvander(u_unobs, p_ok - 1)
            q_unobs = sp_linalg.solve_triangular(
                r_ok.T, v_unobs.T, lower=True, check_finite=False
            ).T
            cum_lev_unobs = np.cumsum(q_unobs * q_unobs, axis=1)
            max_k = int(np.max(best_k))
            if (
                np.all(np.isfinite(cum_lev_unobs[:, max_k]))
                and float(np.max(cum_lev_unobs[:, max_k])) < 10.0
            ):
                b1d_sci[:, unobs_mask] = coeffs_sel @ q_unobs.T
                err_sci[:, unobs_mask] = np.sqrt(
                    np.maximum(sigma2_sci[:, None] * cum_lev_unobs[:, best_k].T, 0.0)
                )
                used_poly_gap = True
        if not used_poly_gap:
            b1d_sci[:, unobs_mask] = _interp_rows_2d(r_unobs, r_obs, b1d_obs)
            err_sci[:, unobs_mask] = _interp_rows_2d(r_unobs, r_obs, err_obs)

    return b1d_sci, err_sci, sigma2_sci


def _solve_masked_ov_group(
    y_ov_grp: np.ndarray,
    m_ov: np.ndarray,
    sigma2_sci_grp: np.ndarray,
    b1d_sci_last: np.ndarray,
    err_sci_last: np.ndarray,
) -> tuple[np.ndarray, np.ndarray]:
    """Vectorized overscan/smear 1D-black solver for cadences sharing mask ``m_ov``."""
    m_cad = y_ov_grp.shape[0]
    n_ov = int(np.sum(m_ov))
    if n_ov >= 6:
        q_ov_m, _ = np.linalg.qr(_LEGENDRE_Q_OV_NP[m_ov], mode="reduced")
        y_m = y_ov_grp[:, m_ov]
        b_m = (y_m @ q_ov_m) @ q_ov_m.T
        res = y_m - b_m
        sigma2_ov = np.sum(res * res, axis=1) / max(float(n_ov - 3), 1.0)
        lev = np.sum(q_ov_m * q_ov_m, axis=1)
        e_m = np.sqrt(np.maximum(sigma2_ov[:, None] * lev[None, :], 0.0))

        b1d_ov = np.empty((m_cad, 30), dtype=np.float64)
        err_ov = np.empty((m_cad, 30), dtype=np.float64)
        b1d_ov[:, m_ov] = b_m
        err_ov[:, m_ov] = e_m
        unobs_mask = ~m_ov
        if np.any(unobs_mask):
            r_obs = np.flatnonzero(m_ov).astype(np.float64)
            r_unobs = np.flatnonzero(unobs_mask).astype(np.float64)
            b1d_ov[:, unobs_mask] = _interp_rows_2d(r_unobs, r_obs, b_m)
            err_ov[:, unobs_mask] = _interp_rows_2d(r_unobs, r_obs, e_m)
        return b1d_ov, err_ov

    if 1 <= n_ov < 6:
        y_m = y_ov_grp[:, m_ov]
        mean_ov = np.mean(y_m, axis=1)
        var_ov = np.var(y_m, axis=1, ddof=1) if n_ov >= 2 else np.zeros(m_cad, dtype=np.float64)
        sci_floor = np.where(np.isfinite(sigma2_sci_grp), np.maximum(sigma2_sci_grp, 0.0), 0.0)
        err_val = np.sqrt(np.maximum(var_ov, sci_floor) / float(n_ov))
        return (
            np.broadcast_to(mean_ov[:, None], (m_cad, 30)).copy(),
            np.broadcast_to(err_val[:, None], (m_cad, 30)).copy(),
        )

    return (
        np.broadcast_to(b1d_sci_last[:, None], (m_cad, 30)).copy(),
        np.broadcast_to(err_sci_last[:, None], (m_cad, 30)).copy(),
    )


def _cswap(a: jax.Array, b: jax.Array) -> tuple[jax.Array, jax.Array]:
    return jnp.minimum(a, b), jnp.maximum(a, b)


def _sort_tuple_3(v: jax.Array, fin: jax.Array) -> tuple[jax.Array, ...]:
    """Exact 3-comparator sorting network along last axis of length 3 (+inf for NaN)."""
    a0, a1, a2 = (jnp.where(fin[..., i], v[..., i], jnp.inf) for i in range(3))
    a0, a1 = _cswap(a0, a1)
    a1, a2 = _cswap(a1, a2)
    a0, a1 = _cswap(a0, a1)
    return (a0, a1, a2)


def _sort_tuple_7(v: jax.Array, fin: jax.Array) -> tuple[jax.Array, ...]:
    """Exact 16-comparator Bose-Nelson sorting network along last axis of length 7."""
    a0, a1, a2, a3, a4, a5, a6 = (jnp.where(fin[..., i], v[..., i], jnp.inf) for i in range(7))
    a1, a2 = _cswap(a1, a2)
    a3, a4 = _cswap(a3, a4)
    a5, a6 = _cswap(a5, a6)
    a0, a2 = _cswap(a0, a2)
    a3, a5 = _cswap(a3, a5)
    a4, a6 = _cswap(a4, a6)
    a0, a1 = _cswap(a0, a1)
    a4, a5 = _cswap(a4, a5)
    a2, a6 = _cswap(a2, a6)
    a0, a4 = _cswap(a0, a4)
    a1, a5 = _cswap(a1, a5)
    a0, a3 = _cswap(a0, a3)
    a2, a5 = _cswap(a2, a5)
    a1, a3 = _cswap(a1, a3)
    a2, a4 = _cswap(a2, a4)
    a2, a3 = _cswap(a2, a3)
    return (a0, a1, a2, a3, a4, a5, a6)


def _sort_tuple_9(v: jax.Array, fin: jax.Array) -> tuple[jax.Array, ...]:
    """Exact 25-comparator sorting network along last axis of length 9."""
    a0, a1, a2, a3, a4, a5, a6, a7, a8 = (
        jnp.where(fin[..., i], v[..., i], jnp.inf) for i in range(9)
    )
    a0, a1 = _cswap(a0, a1)
    a3, a4 = _cswap(a3, a4)
    a6, a7 = _cswap(a6, a7)
    a1, a2 = _cswap(a1, a2)
    a4, a5 = _cswap(a4, a5)
    a7, a8 = _cswap(a7, a8)
    a0, a1 = _cswap(a0, a1)
    a3, a4 = _cswap(a3, a4)
    a6, a7 = _cswap(a6, a7)
    a0, a3 = _cswap(a0, a3)
    a3, a6 = _cswap(a3, a6)
    a0, a3 = _cswap(a0, a3)
    a1, a4 = _cswap(a1, a4)
    a4, a7 = _cswap(a4, a7)
    a1, a4 = _cswap(a1, a4)
    a2, a5 = _cswap(a2, a5)
    a5, a8 = _cswap(a5, a8)
    a2, a5 = _cswap(a2, a5)
    a1, a3 = _cswap(a1, a3)
    a5, a7 = _cswap(a5, a7)
    a2, a6 = _cswap(a2, a6)
    a4, a6 = _cswap(a4, a6)
    a2, a4 = _cswap(a2, a4)
    a2, a3 = _cswap(a2, a3)
    a5, a6 = _cswap(a5, a6)
    return (a0, a1, a2, a3, a4, a5, a6, a7, a8)


def _select_nanmedian_from_sorted(cols: tuple[jax.Array, ...], n_fin: jax.Array) -> jax.Array:
    """Select exact ``nanmedian`` from ascending sorted register tuple ``cols``."""
    out = jnp.full_like(cols[0], jnp.nan)
    for k in range(1, len(cols) + 1):
        lo = (k - 1) // 2
        hi = k // 2
        val = cols[lo] if lo == hi else 0.5 * (cols[lo] + cols[hi])
        out = jnp.where(n_fin == k, val, out)
    return out


def _med_and_mad_from_sorted_3(
    cols: tuple[jax.Array, ...], n_fin: jax.Array
) -> tuple[jax.Array, jax.Array]:
    """Exact nanmedian and raw MAD from ascending sorted 3-tuple (zero second sort)."""
    a0, a1, a2 = cols
    pairs = (
        (a0, jnp.zeros_like(a0)),
        (0.5 * (a0 + a1), 0.5 * (a1 - a0)),
        (a1, jnp.minimum(a1 - a0, a2 - a1)),
    )
    med = jnp.full_like(a0, jnp.nan)
    mad = jnp.full_like(a0, jnp.nan)
    for k, (mk, dk) in enumerate(pairs, start=1):
        cond = n_fin == k
        med = jnp.where(cond, mk, med)
        mad = jnp.where(cond, dk, mad)
    return med, mad


def _med_and_mad_from_sorted_7(
    cols: tuple[jax.Array, ...], n_fin: jax.Array
) -> tuple[jax.Array, jax.Array]:
    """Exact nanmedian and raw MAD from ascending sorted 7-tuple (zero second sort)."""
    a0, a1, a2, a3, a4, a5, a6 = cols
    m4 = 0.5 * (a1 + a2)
    m5 = a2
    m6 = 0.5 * (a2 + a3)
    m7 = a3
    l5_0, l5_1, r5_0, r5_1 = m5 - a1, m5 - a0, a3 - m5, a4 - m5
    l6_1, l6_2, r6_1, r6_2 = m6 - a1, m6 - a0, a4 - m6, a5 - m6
    l7_0, l7_1, l7_2 = m7 - a2, m7 - a1, m7 - a0
    r7_0, r7_1, r7_2 = a4 - m7, a5 - m7, a6 - m7
    pairs = (
        (a0, jnp.zeros_like(a0)),
        (0.5 * (a0 + a1), 0.5 * (a1 - a0)),
        (a1, jnp.minimum(a1 - a0, a2 - a1)),
        (m4, 0.5 * (0.5 * (a2 - a1) + jnp.minimum(m4 - a0, a3 - m4))),
        (m5, jnp.minimum(jnp.minimum(l5_1, r5_1), jnp.maximum(l5_0, r5_0))),
        (
            m6,
            0.5
            * (
                jnp.minimum(l6_1, r6_1)
                + jnp.minimum(jnp.minimum(l6_2, r6_2), jnp.maximum(l6_1, r6_1))
            ),
        ),
        (
            m7,
            jnp.minimum(
                jnp.minimum(l7_2, r7_2),
                jnp.minimum(jnp.maximum(l7_1, r7_0), jnp.maximum(l7_0, r7_1)),
            ),
        ),
    )
    med = jnp.full_like(a0, jnp.nan)
    mad = jnp.full_like(a0, jnp.nan)
    for k, (mk, dk) in enumerate(pairs, start=1):
        cond = n_fin == k
        med = jnp.where(cond, mk, med)
        mad = jnp.where(cond, dk, mad)
    return med, mad


def _med_and_row_mad_axis2(
    v: jax.Array, fin: jax.Array, n_fin: jax.Array
) -> tuple[jax.Array, jax.Array]:
    w = v.shape[2]
    if w == 7:
        med, raw_mad = _med_and_mad_from_sorted_7(_sort_tuple_7(v, fin), n_fin)
        return med, 1.4826 * raw_mad
    if w == 3:
        med, raw_mad = _med_and_mad_from_sorted_3(_sort_tuple_3(v, fin), n_fin)
        return med, 1.4826 * raw_mad
    if w == 9:
        med = _select_nanmedian_from_sorted(_sort_tuple_9(v, fin), n_fin)
        abs_dev = jnp.abs(v - med[..., None])
        return med, 1.4826 * _select_nanmedian_from_sorted(_sort_tuple_9(abs_dev, fin), n_fin)
    med = jnp.nanmedian(v, axis=2)
    return med, 1.4826 * jnp.nanmedian(jnp.abs(v - med[..., None]), axis=2)


def _fit_onedblack_legendre_core(
    v_clean: jax.Array, q_sci: jax.Array, q_ov: jax.Array
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array]:
    """Core 64-bit orthonormal Legendre 1D-black solver for ``(N_c, 2078, W)``."""
    fin = jnp.isfinite(v_clean)
    n_fin = jnp.sum(fin, axis=2)
    med, row_mad = _med_and_row_mad_axis2(v_clean, fin, n_fin)
    abs_dev = jnp.abs(v_clean - med[..., None])
    global_mad = jnp.nanmedian(row_mad, axis=1, keepdims=True)
    row_mad_safe = jnp.where(jnp.isfinite(row_mad), row_mad, 0.0)
    global_mad_safe = jnp.where(jnp.isfinite(global_mad), global_mad, 0.0)
    sigma_row = jnp.maximum(row_mad_safe, jnp.maximum(global_mad_safe, 1e-6))[..., None]

    valid_pix = fin & (abs_dev <= 5.0 * sigma_row)
    use_pix = jnp.where(jnp.any(valid_pix, axis=2, keepdims=True), valid_pix, fin)
    count_pix = jnp.sum(use_pix, axis=2)
    y_all = jnp.where(
        count_pix > 0,
        jnp.sum(jnp.where(use_pix, v_clean, 0.0), axis=2) / jnp.maximum(count_pix, 1),
        jnp.nan,
    )

    y_sci_raw, y_ov_raw = y_all[:, :2048], y_all[:, 2048:2078]
    m_sci, m_ov = jnp.isfinite(y_sci_raw), jnp.isfinite(y_ov_raw)
    n_fin_sci = jnp.sum(m_sci, axis=1)
    cad_valid = n_fin_sci >= 8
    needs_sci_repair = cad_valid & (n_fin_sci < 2048)
    needs_ov_repair = cad_valid & (jnp.sum(m_ov, axis=1) < 30)

    y_sci = jnp.where(m_sci, y_sci_raw, 0.0)
    coeffs = y_sci @ q_sci
    y_perp = y_sci - coeffs @ q_sci.T
    norm_perp_sq = jnp.sum(y_perp * y_perp, axis=1)

    suffix_excl = jnp.cumsum((coeffs * coeffs)[:, ::-1], axis=1)[:, ::-1]
    tail_all = jnp.concatenate(
        [suffix_excl[:, 1:], jnp.zeros((coeffs.shape[0], 1), dtype=coeffs.dtype)], axis=1
    )
    rss_20_49 = norm_perp_sq[:, None] + tail_all[:, 20:50]

    ks = jnp.arange(20, 50, dtype=coeffs.dtype)[None, :]
    n_rows_f = jnp.asarray(2048.0, dtype=coeffs.dtype)
    aics = 2.0 * (ks + 1.0) + n_rows_f * jnp.log(jnp.maximum(rss_20_49 / n_rows_f, 1e-30))
    best_rel = jnp.argmin(aics, axis=1)
    best_k = best_rel + 20

    b1d_sci = jnp.where(jnp.arange(50)[None, :] <= best_k[:, None], coeffs, 0.0) @ q_sci.T
    best_rss = jnp.take_along_axis(rss_20_49, best_rel[:, None], axis=1)[:, 0]
    sigma2_sci = best_rss / jnp.maximum(n_rows_f - (best_k.astype(coeffs.dtype) + 1.0), 1.0)
    lev_sci = jnp.take(jnp.cumsum(q_sci * q_sci, axis=1), best_k, axis=1).T
    err_sci = jnp.sqrt(jnp.maximum(sigma2_sci[:, None] * lev_sci, 0.0))

    y_ov = jnp.where(m_ov, y_ov_raw, 0.0)
    b1d_ov = (y_ov @ q_ov) @ q_ov.T
    res_ov = y_ov - b1d_ov
    sigma2_ov = jnp.sum(res_ov * res_ov, axis=1) / 27.0
    err_ov = jnp.sqrt(jnp.maximum(sigma2_ov[:, None] * jnp.sum(q_ov * q_ov, axis=1)[None, :], 0.0))

    return (
        jnp.where(cad_valid[:, None], jnp.concatenate([b1d_sci, b1d_ov], axis=1), jnp.nan),
        jnp.where(cad_valid[:, None], jnp.concatenate([err_sci, err_ov], axis=1), jnp.nan),
        y_all,
        jnp.where(cad_valid, sigma2_sci, jnp.nan),
        needs_sci_repair,
        needs_ov_repair,
    )


@jax.jit
def _fit_onedblack_legendre_jit(
    v_clean: jax.Array, q_sci: jax.Array, q_ov: jax.Array
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array]:
    """JIT-compiled 64-bit orthonormal Legendre 1D-black solver for ``(N_c, 2078, W)``."""
    return _fit_onedblack_legendre_core(v_clean, q_sci, q_ov)


@jax.jit
def _fit_onedblack_legendre_inner7_jit(
    tv_11col: jax.Array, q_sci: jax.Array, q_ov: jax.Array
) -> tuple[jax.Array, jax.Array, jax.Array, jax.Array, jax.Array, jax.Array]:
    """Zero-copy contiguous 11-column entry point slicing ``3:10`` inside XLA."""
    return _fit_onedblack_legendre_core(tv_11col[:, :, 3:10], q_sci, q_ov)


def _select_tv_clean_columns(tv_padded_adu: np.ndarray) -> np.ndarray | None:
    """Return ``None`` to use zero-copy ``3:10`` in JIT, else selected ``(N_c, 2078, W)`` array."""
    # Fast strided check: if every cadence already has >= 3 finite inner cols on every 32nd row,
    # it is guaranteed to have >= 3 finite inner cols overall without scanning all 2,078 rows.
    sample_inner = np.sum(np.any(np.isfinite(tv_padded_adu[:, ::32, 3:10]), axis=1), axis=1)
    if np.all(sample_inner >= 3):
        return None

    v_wide = tv_padded_adu[:, :, 2:11]
    fin_wide_cols = np.any(np.isfinite(v_wide), axis=1)  # (N_c, 9)
    n_inner_cols = np.sum(fin_wide_cols[:, 1:8], axis=1)
    has_any_wide = np.any(fin_wide_cols, axis=1)
    use_inner_only = n_inner_cols >= 3

    # Fast path 1 (2-min): every non-empty cadence has >= 3 finite cols in 3:10 -> zero-copy 3:10
    if not np.any(has_any_wide) or np.all(use_inner_only[has_any_wide]):
        return None

    # Fast path 2 (20-s): no cadence uses inner-only AND <= 3 cols active across chunk -> W=3
    active_cols = np.flatnonzero(np.any(fin_wide_cols, axis=0))
    if (not np.any(use_inner_only)) and 0 < len(active_cols) <= 3:
        if len(active_cols) == 3:
            return np.ascontiguousarray(v_wide[:, :, active_cols])
        buf = np.full((v_wide.shape[0], v_wide.shape[1], 3), np.nan, dtype=np.float64)
        buf[:, :, : len(active_cols)] = v_wide[:, :, active_cols]
        return buf

    # General mixed-cadence fallback -> W=9, masking cols 2 & 10 on inner-only cadences
    if np.any(use_inner_only):
        out = v_wide.copy()
        out[use_inner_only, :, 0] = np.nan
        out[use_inner_only, :, 8] = np.nan
        return out
    return np.ascontiguousarray(v_wide)


@in_float64
def _fit_onedblack_static_chunk(tv_padded_adu: Any) -> tuple[np.ndarray, np.ndarray]:
    arr_np = np.asarray(tv_padded_adu, dtype=np.float64)
    v_clean_np = _select_tv_clean_columns(arr_np)
    q_sci_j = jnp.asarray(_LEGENDRE_Q_SCI_NP, dtype=jnp.float64)
    q_ov_j = jnp.asarray(_LEGENDRE_Q_OV_NP, dtype=jnp.float64)
    if v_clean_np is None:
        b1d, err, y_all, sigma2_sci, needs_sci, needs_ov = _fit_onedblack_legendre_inner7_jit(
            arr_np, q_sci_j, q_ov_j
        )
    else:
        b1d, err, y_all, sigma2_sci, needs_sci, needs_ov = _fit_onedblack_legendre_jit(
            v_clean_np, q_sci_j, q_ov_j
        )
    b1d_np = np.array(b1d, dtype=np.float64, copy=True)
    err_np = np.array(err, dtype=np.float64, copy=True)
    sci_mask = np.asarray(needs_sci, dtype=bool)
    ov_mask = np.asarray(needs_ov, dtype=bool)

    if np.any(sci_mask) or np.any(ov_mask):
        sigma2_sci_np = np.array(sigma2_sci, dtype=np.float64, copy=True)

        if np.any(sci_mask):
            y_sci_all = np.asarray(y_all[:, :2048], dtype=np.float64)
            m_sci_all = np.isfinite(y_sci_all)
            rem = np.flatnonzero(sci_mask)
            while len(rem) > 0:
                m_base = m_sci_all[rem[0]]
                same = np.all(m_sci_all[rem] == m_base[None, :], axis=1)
                grp = rem[same]
                b_s, e_s, s2_s = _solve_masked_sci_group(y_sci_all[grp], m_base)
                b1d_np[grp, :2048] = b_s
                err_np[grp, :2048] = e_s
                sigma2_sci_np[grp] = s2_s
                rem = rem[~same]

        if np.any(ov_mask):
            y_ov_all = np.asarray(y_all[:, 2048:2078], dtype=np.float64)
            m_ov_all = np.isfinite(y_ov_all)
            rem = np.flatnonzero(ov_mask)
            while len(rem) > 0:
                m_base = m_ov_all[rem[0]]
                same = np.all(m_ov_all[rem] == m_base[None, :], axis=1)
                grp = rem[same]
                b_o, e_o = _solve_masked_ov_group(
                    y_ov_all[grp],
                    m_base,
                    sigma2_sci_np[grp],
                    b1d_np[grp, 2047],
                    err_np[grp, 2047],
                )
                b1d_np[grp, 2048:2078] = b_o
                err_np[grp, 2048:2078] = e_o
                rem = rem[~same]

    return b1d_np, err_np


def fit_onedblack_legendre(tv_debiased_adu: Any) -> tuple[np.ndarray, np.ndarray]:
    """Fit cancellation-free orthonormal Legendre 1D black in locally scoped ``float64``."""
    arr = np.asarray(tv_debiased_adu, dtype=np.float64)
    n_c = arr.shape[0]
    if n_c == 0:
        return np.empty((0, 2078), dtype=np.float64), np.empty((0, 2078), dtype=np.float64)
    if n_c <= _ONEDBLACK_CAD_BUCKETS[-1]:
        bucket_n = _select_bucket(n_c, _ONEDBLACK_CAD_BUCKETS)
        if bucket_n == n_c:
            return _fit_onedblack_static_chunk(arr)
        buf = np.full((bucket_n, 2078, 11), np.nan, dtype=np.float64)
        buf[:n_c] = arr
        b1d, err = _fit_onedblack_static_chunk(buf)
        return b1d[:n_c], err[:n_c]

    b1d_out = np.empty((n_c, 2078), dtype=np.float64)
    err_out = np.empty((n_c, 2078), dtype=np.float64)
    step = _ONEDBLACK_CAD_BUCKETS[-1]
    buf: np.ndarray | None = None
    for t0 in range(0, n_c, step):
        t1 = min(t0 + step, n_c)
        m = t1 - t0
        if m == step:
            b_c, e_c = _fit_onedblack_static_chunk(arr[t0:t1])
        else:
            if buf is None:
                buf = np.empty((step, 2078, 11), dtype=np.float64)
            buf[:m], buf[m:] = arr[t0:t1], np.nan
            b_c, e_c = _fit_onedblack_static_chunk(buf)
        b1d_out[t0:t1], err_out[t0:t1] = b_c[:m], e_c[:m]
    return b1d_out, err_out


def _undershoot_combine(
    prev: tuple[jax.Array, jax.Array], curr: tuple[jax.Array, jax.Array]
) -> tuple[jax.Array, jax.Array]:
    return curr[0] * prev[0], curr[0] * prev[1] + curr[1]


def _invert_lde_undershoot_forward_impl(w_adu: jax.Array, u_coeff: jax.Array) -> jax.Array:
    """Invert causal serial LDE undershoot with steady-state restart after any ``NaN`` pixel."""
    if w_adu.shape[-1] == 0:
        return w_adu
    finite = jnp.isfinite(w_adu)
    w_clean = jnp.where(finite, w_adu, 0.0)
    prev_finite = jnp.concatenate([jnp.zeros_like(finite[..., :1]), finite[..., :-1]], axis=-1)
    is_restart = finite & (~prev_finite)
    is_continue = finite & prev_finite
    a = jnp.where(is_continue, u_coeff, 0.0)
    b = jnp.where(
        is_restart, w_clean / (1.0 - u_coeff), jnp.where(is_continue, w_clean, 0.0)
    )
    x_scan = (
        jax.lax.associative_scan(_undershoot_combine, (a, b), axis=-1)[1]
        if w_adu.shape[-1] > 1
        else b
    )
    return jnp.where(finite, x_scan, jnp.nan)


@jax.jit
def _calibrate_pre_smear_2d_jit(
    w_adu_2d: jax.Array,
    u_coeff: jax.Array,
    n_eff: jax.Array,
    originx: jax.Array,
    scalex: jax.Array,
    offsetx: jax.Array,
    max_domain: jax.Array,
    coeffs_desc: jax.Array,
    deriv_coeffs_desc: jax.Array,
    gain: jax.Array,
) -> tuple[jax.Array, jax.Array, jax.Array]:
    """Fused 2D ``(B, W)`` 64-bit undershoot -> per-frame DN -> clamped linearity & gain."""
    dn_per_frame = _invert_lde_undershoot_forward_impl(w_adu_2d, u_coeff) / n_eff
    sat_mask = jnp.isfinite(dn_per_frame) & (dn_per_frame > max_domain)
    d_clamped = jnp.clip(dn_per_frame, 0.0, max_domain)
    s = offsetx + (d_clamped - originx) * scalex
    poly_val = jnp.polyval(coeffs_desc, s)
    e_per_frame = dn_per_frame * poly_val * gain
    in_domain = (dn_per_frame >= 0.0) & (dn_per_frame <= max_domain)
    local_gain = (
        poly_val + jnp.where(in_domain, d_clamped * jnp.polyval(deriv_coeffs_desc, s) * scalex, 0.0)
    ) * gain
    return e_per_frame, sat_mask, local_gain


def _prepare_poly_coeffs_desc_np(channel: LinearityChannel) -> tuple[np.ndarray, np.ndarray]:
    raw_asc = np.asarray(channel.coeffs, dtype=np.float64)
    pad_len = max(8, len(raw_asc))
    coeffs_asc = np.zeros(pad_len, dtype=np.float64)
    coeffs_asc[: len(raw_asc)] = raw_asc
    deriv_asc = coeffs_asc[1:] * np.arange(1, pad_len, dtype=np.float64)
    return coeffs_asc[::-1].copy(), deriv_asc[::-1].copy()


@in_float64
def _calibrate_pre_smear_static_chunk(
    w_buf_2d: Any,
    *,
    u_coeff: float,
    n_eff: float,
    channel: LinearityChannel,
    coeffs_desc_np: np.ndarray,
    deriv_desc_np: np.ndarray,
    gain: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    e_out, sat_out, g_out = _calibrate_pre_smear_2d_jit(
        w_buf_2d,
        jnp.asarray(u_coeff, dtype=jnp.float64),
        jnp.asarray(n_eff, dtype=jnp.float64),
        jnp.asarray(channel.originx, dtype=jnp.float64),
        jnp.asarray(channel.scalex, dtype=jnp.float64),
        jnp.asarray(channel.offsetx, dtype=jnp.float64),
        jnp.asarray(channel.max_domain, dtype=jnp.float64),
        jnp.asarray(coeffs_desc_np, dtype=jnp.float64),
        jnp.asarray(deriv_desc_np, dtype=jnp.float64),
        jnp.asarray(gain, dtype=jnp.float64),
    )
    return (
        np.asarray(e_out, dtype=np.float64),
        np.asarray(sat_out, dtype=bool),
        np.asarray(g_out, dtype=np.float64),
    )


def calibrate_pre_smear_e_per_frame(
    y_adu: Any,
    *,
    u_coeff: float,
    n_eff: float,
    channel: LinearityChannel,
    gain: float,
    reverse_readout: bool = False,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Run shape-bucketed ``@in_float64`` undershoot + ``/ N_eff`` + clamped linearity & gain."""
    arr = np.asarray(y_adu, dtype=np.float64)
    nx = arr.shape[-1]
    if nx == 0 or arr.size == 0:
        return (
            np.empty_like(arr, dtype=np.float64),
            np.zeros(arr.shape, dtype=bool),
            np.empty_like(arr, dtype=np.float64),
        )
    w_2d = (arr[..., ::-1] if reverse_readout else arr).reshape(-1, nx)
    b_tot = w_2d.shape[0]
    w_bucket = _select_bucket(nx, _PRESMEAR_WIDTH_BUCKETS)
    b_step = (
        512
        if b_tot <= 512
        else (131072 if (8192 < b_tot <= 131072 and w_bucket <= 64) else 8192)
    )
    coeffs_desc_np, deriv_desc_np = _prepare_poly_coeffs_desc_np(channel)

    e_2d = np.empty((b_tot, nx), dtype=np.float64)
    sat_2d = np.empty((b_tot, nx), dtype=bool)
    g_2d = np.empty((b_tot, nx), dtype=np.float64)
    buf = np.full((b_step, w_bucket), np.nan, dtype=np.float64)
    for b0 in range(0, b_tot, b_step):
        b1 = min(b0 + b_step, b_tot)
        m = b1 - b0
        buf[:m, :nx] = w_2d[b0:b1]
        if m < b_step:
            buf[m:, :nx] = np.nan
        ec, sc, gc = _calibrate_pre_smear_static_chunk(
            buf,
            u_coeff=u_coeff,
            n_eff=n_eff,
            channel=channel,
            coeffs_desc_np=coeffs_desc_np,
            deriv_desc_np=deriv_desc_np,
            gain=gain,
        )
        e_2d[b0:b1], sat_2d[b0:b1], g_2d[b0:b1] = ec[:m, :nx], sc[:m, :nx], gc[:m, :nx]

    e_full, sat_full, g_full = (
        e_2d.reshape(arr.shape),
        sat_2d.reshape(arr.shape),
        g_2d.reshape(arr.shape),
    )
    if reverse_readout:
        return e_full[..., ::-1].copy(), sat_full[..., ::-1].copy(), g_full[..., ::-1].copy()
    return e_full, sat_full, g_full


@jax.jit
def _presmear_fin_and_sat_2d_jit(
    w_adu_2d: jax.Array,
    u_coeff: jax.Array,
    n_eff: jax.Array,
    max_domain: jax.Array,
) -> tuple[jax.Array, jax.Array]:
    """Lightweight 64-bit undershoot -> per-frame DN finite & saturation masks."""
    dn_per_frame = _invert_lde_undershoot_forward_impl(w_adu_2d, u_coeff) / n_eff
    fin_mask = jnp.isfinite(dn_per_frame)
    return fin_mask, fin_mask & (dn_per_frame > max_domain)


@in_float64
def _presmear_fin_and_sat_static_chunk(
    w_buf_2d: Any,
    *,
    u_coeff: float,
    n_eff: float,
    max_domain: float,
) -> tuple[np.ndarray, np.ndarray]:
    fin_out, sat_out = _presmear_fin_and_sat_2d_jit(
        w_buf_2d,
        jnp.asarray(u_coeff, dtype=jnp.float64),
        jnp.asarray(n_eff, dtype=jnp.float64),
        jnp.asarray(max_domain, dtype=jnp.float64),
    )
    return np.asarray(fin_out, dtype=bool), np.asarray(sat_out, dtype=bool)


def _presmear_fin_and_sat_masks(
    y_adu: Any,
    *,
    u_coeff: float,
    n_eff: float,
    max_domain: float,
    reverse_readout: bool = False,
) -> tuple[np.ndarray, np.ndarray]:
    """Shape-bucketed ``@in_float64`` finite and saturation masks matching pre-smear calibration."""
    arr = np.asarray(y_adu, dtype=np.float64)
    nx = arr.shape[-1]
    if nx == 0 or arr.size == 0:
        return np.zeros(arr.shape, dtype=bool), np.zeros(arr.shape, dtype=bool)
    w_2d = (arr[..., ::-1] if reverse_readout else arr).reshape(-1, nx)
    b_tot = w_2d.shape[0]
    w_bucket = _select_bucket(nx, _PRESMEAR_WIDTH_BUCKETS)
    b_step = 512 if b_tot <= 512 else 8192
    fin_2d = np.empty((b_tot, nx), dtype=bool)
    sat_2d = np.empty((b_tot, nx), dtype=bool)
    buf = np.full((b_step, w_bucket), np.nan, dtype=np.float64)
    for b0 in range(0, b_tot, b_step):
        b1 = min(b0 + b_step, b_tot)
        m = b1 - b0
        buf[:m, :nx] = w_2d[b0:b1]
        if m < b_step:
            buf[m:, :nx] = np.nan
        fc, sc = _presmear_fin_and_sat_static_chunk(
            buf,
            u_coeff=u_coeff,
            n_eff=n_eff,
            max_domain=max_domain,
        )
        fin_2d[b0:b1], sat_2d[b0:b1] = fc[:m, :nx], sc[:m, :nx]

    fin_full, sat_full = fin_2d.reshape(arr.shape), sat_2d.reshape(arr.shape)
    if reverse_readout:
        return fin_full[..., ::-1].copy(), sat_full[..., ::-1].copy()
    return fin_full, sat_full


def _build_sat_bleed_mask_from_raw_sat(
    raw_sat_2d: np.ndarray, col_outputs: tuple[str, ...]
) -> np.ndarray:
    """Build 2D ``PixelQuality.SAT_BLEED`` mask including downstream undershoot neighbours."""
    ny, nx = raw_sat_2d.shape
    dilated = _dilate_vertical_bool(raw_sat_2d, radius=1)
    downstream = np.zeros((ny, nx), dtype=bool)
    for c in range(nx):
        if not np.any(raw_sat_2d[:, c]):
            continue
        out = col_outputs[c]
        c_down = (c - 1) if OUTPUT_REVERSE_READOUT[out] else (c + 1)
        if 0 <= c_down < nx and col_outputs[c_down] == out:
            downstream[:, c_down] |= raw_sat_2d[:, c]
    return dilated | downstream


# ---------------------------------------------------------------------------
# Collateral streaming calibration & -blf.fits cache helpers
# ---------------------------------------------------------------------------


def _calibrate_tvcol_raw_to_blf(
    tv_col_path: Path,
    blf_dst: Path,
    *,
    output: str,
    black2d_img: np.ndarray,
    sci_hdr0: fits.Header | None = None,
    sci_hdr1: fits.Header | None = None,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    stage_dir: Path | None = None,
) -> Path:
    tv_hdr0, tv_hdr1, tv_time, tv_cad = read_collateral_headers_and_index(tv_col_path)
    n_total = len(tv_cad)
    n_eff_tv = effective_frame_count(
        tv_hdr0, tv_hdr1, fallback_hdr0=sci_hdr0, fallback_hdr1=sci_hdr1
    )
    fxdoff = float(_hdr_lookup("FXDOFF", tv_hdr1, sci_hdr1) or 209700.0)
    meanblc_val = _hdr_lookup(f"MEANBLC{output}", tv_hdr1, sci_hdr1)
    if meanblc_val is None:
        raise KeyError(f"Missing MEANBLC{output} in collateral and science FITS headers.")

    _, _, tx1, tx2 = OUTPUT_BOUNDS_0BASED[output]
    b2d_tv = np.asarray(black2d_img[:, tx1:tx2], dtype=np.float64)
    bias_shift = -fxdoff + n_eff_tv * (float(meanblc_val) - b2d_tv)[np.newaxis, :, :]
    b1d_all = np.full((n_total, 2078), np.nan, dtype=np.float64)
    b1d_err_all = np.full((n_total, 2078), np.nan, dtype=np.float32)

    for t0, t1, _tc, _cc, raw_chunk in iter_collateral_chunks(
        tv_col_path, "TVCOL_RAW", chunk_rows=chunk_rows
    ):
        b1d_c, err_c = fit_onedblack_legendre(raw_chunk + bias_shift)
        b1d_all[t0:t1], b1d_err_all[t0:t1] = b1d_c, err_c.astype(np.float32)

    return write_onedblack_blf(
        blf_dst,
        time=tv_time,
        cadenceno=tv_cad,
        black1d=b1d_all,
        black1d_err=b1d_err_all,
        n_eff=n_eff_tv,
        time_unit=str(tv_hdr1.get("TUNIT1", "BJD - 2457000, days")),
        stage_dir=stage_dir,
    )


def _calibrate_smrow_chunk_e_per_frame(
    sm_raw_chunk: np.ndarray,
    *,
    output: str,
    fxdoff: float,
    meanblc: float,
    gain: float,
    read_noise_e: float,
    n_eff_sm: float,
    n_eff_tv: float,
    b2d_sm: np.ndarray,
    b1d_sm: np.ndarray,
    b1d_err_sm: np.ndarray | None,
    u_coeff: float,
    lin_channel: LinearityChannel,
    crmiten_var_factor: float = 1.0,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    debiased = (
        sm_raw_chunk
        - fxdoff
        + n_eff_sm * (meanblc - b2d_sm)[np.newaxis, :, :]
        - (n_eff_sm / n_eff_tv) * b1d_sm[:, :, np.newaxis]
    )
    sm_e_np, sm_sat_np, sm_gain_np = calibrate_pre_smear_e_per_frame(
        debiased,
        u_coeff=u_coeff,
        n_eff=n_eff_sm,
        channel=lin_channel,
        gain=gain,
        reverse_readout=OUTPUT_REVERSE_READOUT[output],
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        smear_med = np.nanmedian(sm_e_np, axis=1)
        mad_rows = 1.4826 * np.nanmedian(np.abs(sm_e_np - smear_med[:, np.newaxis, :]), axis=1)

    n_valid = np.sum(np.isfinite(sm_e_np), axis=1)
    med_var = _unit_normal_median_variance(n_valid)
    emp_var = med_var * (mad_rows * mad_rows)
    theo_var = med_var * (
        float(crmiten_var_factor)
        * (np.maximum(smear_med, 0.0) + read_noise_e * read_noise_e)
        / n_eff_sm
    )
    if b1d_err_sm is not None:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            mean_g = np.nanmedian(sm_gain_np, axis=1)
            b1d_sm_med = np.nanmean(b1d_err_sm, axis=1)[:, np.newaxis]
        mean_g = np.where(np.isfinite(mean_g), mean_g, gain)
        b1d_var = np.where(np.isfinite(b1d_sm_med), ((mean_g * b1d_sm_med) / n_eff_tv) ** 2, 0.0)
    else:
        b1d_var = 0.0

    gated_var = np.where(emp_var > 2.5 * theo_var, emp_var, theo_var)
    smear_err = np.where(n_valid > 0, np.sqrt(gated_var + b1d_var), np.nan)
    return smear_med, smear_err, np.any(sm_sat_np, axis=1)


def _stream_calibrate_smrow_rows(
    sm_col_path: Path,
    *,
    output: str,
    black2d_img: np.ndarray,
    lin_channel: LinearityChannel,
    u_coeff: float,
    b1d_sm_rows: np.ndarray,
    b1d_err_sm_rows: np.ndarray | None,
    n_eff_tv: float,
    target_matched: np.ndarray,
    target_to_sm_idx: np.ndarray,
    sci_hdr0: fits.Header | None = None,
    sci_hdr1: fits.Header | None = None,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    sm_hdr0, sm_hdr1, _, _ = read_collateral_headers_and_index(sm_col_path)
    n_eff_sm = effective_frame_count(
        sm_hdr0, sm_hdr1, fallback_hdr0=sci_hdr0, fallback_hdr1=sci_hdr1
    )
    crmiten_var_sm = _crmiten_variance_factor(
        sm_hdr0, sm_hdr1, fallback_hdr0=sci_hdr0, fallback_hdr1=sci_hdr1
    )

    def _hf(key: str, default: float | None = None) -> float:
        val = _hdr_lookup(key, sm_hdr1, sci_hdr1)
        if val is not None:
            return float(val)
        if default is not None:
            return default
        raise KeyError(f"Missing {key} in collateral and science FITS headers.")

    fxdoff, meanblc = _hf("FXDOFF", 209700.0), _hf(f"MEANBLC{output}")
    gain, read_noise_e = _hf(f"GAIN{output}"), _hf(f"READNOI{output}", 8.5)
    sx1, sx2, _, _ = OUTPUT_BOUNDS_0BASED[output]
    b2d_sm = np.asarray(black2d_img[2058:2068, sx1:sx2], dtype=np.float64)

    n_target = len(target_matched)
    smear_out = np.full((n_target, 512), np.nan, dtype=np.float64)
    smear_err_out = np.full((n_target, 512), np.nan, dtype=np.float64)
    smear_sat_out = np.zeros((n_target, 512), dtype=bool)
    for t0, t1, _tc, _cc, raw_chunk in iter_collateral_chunks(
        sm_col_path,
        "SMROW_RAW",
        chunk_rows=chunk_rows,
        row_indices=target_to_sm_idx[target_matched],
    ):
        in_chunk = (target_to_sm_idx >= t0) & (target_to_sm_idx < t1) & target_matched
        if not np.any(in_chunk):
            continue
        dst_sel = np.flatnonzero(in_chunk)
        sm_med, sm_err, sm_sat_2d = _calibrate_smrow_chunk_e_per_frame(
            raw_chunk[target_to_sm_idx[dst_sel] - t0],
            output=output,
            fxdoff=fxdoff,
            meanblc=meanblc,
            gain=gain,
            read_noise_e=read_noise_e,
            n_eff_sm=n_eff_sm,
            n_eff_tv=n_eff_tv,
            b2d_sm=b2d_sm,
            b1d_sm=b1d_sm_rows[dst_sel],
            b1d_err_sm=b1d_err_sm_rows[dst_sel] if b1d_err_sm_rows is not None else None,
            u_coeff=u_coeff,
            lin_channel=lin_channel,
            crmiten_var_factor=crmiten_var_sm,
        )
        smear_out[dst_sel], smear_err_out[dst_sel], smear_sat_out[dst_sel] = (
            sm_med,
            sm_err,
            sm_sat_2d,
        )
    return smear_out, smear_err_out, smear_sat_out


def _calibrate_smrow_raw_to_standard_blf(
    sm_col_path: Path,
    tv_blf_path: Path,
    blf_dst: Path,
    *,
    output: str,
    black2d_img: np.ndarray,
    lin_channel: LinearityChannel,
    u_coeff: float,
    sci_hdr0: fits.Header | None = None,
    sci_hdr1: fits.Header | None = None,
    cadence_match: CadenceMatchMode = "cadenceno",
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    stage_dir: Path | None = None,
) -> Path:
    sm_hdr0, sm_hdr1, sm_time, sm_cad = read_collateral_headers_and_index(sm_col_path)
    n_eff_sm = effective_frame_count(
        sm_hdr0, sm_hdr1, fallback_hdr0=sci_hdr0, fallback_hdr1=sci_hdr1
    )
    with fits.open(tv_blf_path, memmap=True) as tv_hdul:
        tv_hdu1 = tv_hdul[1]
        tv_cad = np.asarray(tv_hdu1.data["CADENCENO"], dtype=np.int64)
        tv_b1d_sm = np.asarray(tv_hdu1.data["1DBLACK"][:, 2058:2068], dtype=np.float64)
        tv_err_sm = (
            np.asarray(tv_hdu1.data["1DBLACK_ERR"][:, 2058:2068], dtype=np.float64)
            if "1DBLACK_ERR" in (tv_hdu1.data.names or ())
            else None
        )
        n_eff_tv = float(tv_hdu1.header.get("NEFF", n_eff_sm))

    matched_tv, tv_idx = match_cadenceno(
        sm_cad, tv_cad, cadence_match=cadence_match, label=f"tvcol-blf ({output})"
    )
    safe_tv = np.where(matched_tv, tv_idx, 0)
    b1d_al = np.where(matched_tv[:, None], tv_b1d_sm[safe_tv], np.nan)
    err_al = (
        np.where(matched_tv[:, None], tv_err_sm[safe_tv], np.nan) if tv_err_sm is not None else None
    )
    smear_all, smear_err_all, smear_sat_all = _stream_calibrate_smrow_rows(
        sm_col_path,
        output=output,
        black2d_img=black2d_img,
        lin_channel=lin_channel,
        u_coeff=u_coeff,
        b1d_sm_rows=b1d_al,
        b1d_err_sm_rows=err_al,
        n_eff_tv=n_eff_tv,
        target_matched=matched_tv,
        target_to_sm_idx=np.arange(len(sm_cad), dtype=np.int64),
        sci_hdr0=sci_hdr0,
        sci_hdr1=sci_hdr1,
        chunk_rows=chunk_rows,
    )
    tv_all_matched = bool(
        np.all(matched_tv) and np.array_equal(tv_idx, np.arange(len(sm_cad), dtype=np.int64))
    )
    return write_smear_blf(
        blf_dst,
        time=sm_time,
        cadenceno=sm_cad,
        smear=smear_all,
        smear_err=smear_err_all.astype(np.float32),
        smear_sat=smear_sat_all,
        smear_mode="standard",
        cadence_match=cadence_match,
        source_mask_digest="NONE",
        tv_all_matched=tv_all_matched,
        int_time=float(_hdr_lookup("INT_TIME", sm_hdr1, sci_hdr1) or 1.98),
        time_unit=str(sm_hdr1.get("TUNIT1", "BJD - 2457000, days")),
        stage_dir=stage_dir,
    )


def _cache_version_is_current(hdr: fits.Header, key: str, minimum: int) -> bool:
    """True if integer card ``key`` is present, not a bool, and at least ``minimum``."""
    raw = hdr.get(key, 0)
    if isinstance(raw, bool | np.bool_):
        return False
    try:
        return int(raw) >= minimum
    except (TypeError, ValueError):
        return False


def _smear_cache_matches_cutout(
    hdr: fits.Header,
    smear_mode: str,
    cutout_bounds: tuple[int, int, int, int] | None = None,
    *,
    cadence_match: str = "cadenceno",
    source_mask_digest: str = "NONE",
    bleed_selection: str | None = None,
    strap_buffer_px: int = 2,
) -> bool:
    # Every cache type, standard or alternate, must come from the current algorithm.
    if not _cache_version_is_current(hdr, "BLFVER", BLF_CACHE_VERSION):
        return False
    if "SMEARMOD" in hdr and str(hdr["SMEARMOD"]).strip() != smear_mode:
        return False
    if str(hdr.get("CADMATCH", "")).strip() != str(cadence_match):
        if not (smear_mode == "standard" and hdr.get("TVMATCH") is True):
            return False
    if str(hdr.get("SRCMASK", "")).strip() != str(source_mask_digest):
        return False
    if smear_mode == "standard":
        return "CRVAL1P" not in hdr and "CUTNX" not in hdr
    if smear_mode == "alternate":
        if str(hdr.get("SMEARMOD", "")).strip() != "alternate" or cutout_bounds is None:
            return False
        if not _cache_version_is_current(hdr, "SMEARVER", ALT_SMEAR_CACHE_VERSION):
            return False
        if bleed_selection is not None and str(hdr.get("SMEARSEL", "")).strip() != bleed_selection:
            return False
        raw_strap_buf = hdr.get("STRAPBUF", 2)
        if isinstance(raw_strap_buf, bool | np.bool_):
            return False
        try:
            if int(raw_strap_buf) != int(strap_buffer_px):
                return False
        except (TypeError, ValueError):
            return False
        for key, val in zip(("CRVAL1P", "CUTNX", "CRVAL2P", "CUTNY"), cutout_bounds, strict=True):
            if key not in hdr or int(hdr[key]) != int(val):
                return False
    return True


def _find_valid_tvcol_blf(
    spec: CollateralSpec, *, ddir: str | os.PathLike[str] | None, cache_dir: Path | None
) -> Path | None:
    for cand in find_all_cached_blf(
        spec, kind="tvcol", smear_mode="standard", ddir=ddir, cache_dir=cache_dir
    ):
        with contextlib.suppress(OSError), fits.open(cand, memmap=True) as hdul:
            if (
                len(hdul) >= 2
                and "1DBLACK" in (hdul[1].columns.names or ())
                and _cache_version_is_current(hdul[1].header, "BLFVER", BLF_CACHE_VERSION)
            ):
                return cand
    return None


def _find_valid_smrow_blf(
    spec: CollateralSpec,
    *,
    smear_mode: str,
    ddir: str | os.PathLike[str] | None,
    cache_dir: Path | None,
    cutout_bounds: tuple[int, int, int, int] | None = None,
    require_alt_unres: bool = False,
    required_cadenceno: np.ndarray | None = None,
    cadence_match: CadenceMatchMode = "cadenceno",
    source_mask_digest: str = "NONE",
    bleed_selection: str | None = None,
    strap_buffer_px: int = 2,
) -> Path | None:
    req_cad = (
        np.asarray(required_cadenceno, dtype=np.int64) if required_cadenceno is not None else None
    )
    for cand in find_all_cached_blf(
        spec, kind="smrow", smear_mode=smear_mode, ddir=ddir, cache_dir=cache_dir
    ):
        with contextlib.suppress(OSError), fits.open(cand, memmap=True) as hdul:
            if len(hdul) < 2 or "SMEAR" not in (hdul[1].columns.names or ()):
                continue
            if not _smear_cache_matches_cutout(
                hdul[1].header,
                smear_mode,
                cutout_bounds,
                cadence_match=cadence_match,
                source_mask_digest=source_mask_digest,
                bleed_selection=bleed_selection,
                strap_buffer_px=strap_buffer_px,
            ):
                continue
            if require_alt_unres and ("ALT_UNRES" not in hdul or "ALT_COLS" not in hdul):
                continue
            if req_cad is not None:
                if "CADENCENO" not in (hdul[1].columns.names or ()):
                    continue
                cached_cad = np.asarray(hdul[1].data["CADENCENO"], dtype=np.int64)
                if cadence_match == "positional":
                    if len(cached_cad) < len(req_cad) or not np.array_equal(
                        cached_cad[: len(req_cad)], req_cad
                    ):
                        continue
                elif not np.all(np.isin(req_cad, cached_cad)):
                    continue
            return cand
    return None


def _alt_blf_has_more_cadences(
    path: Path,
    cutout_bounds: tuple[int, int, int, int],
    n_new: int,
    *,
    cadence_match: CadenceMatchMode = "cadenceno",
    source_mask_digest: str = "NONE",
    bleed_selection: str | None = None,
    strap_buffer_px: int = 2,
) -> bool:
    if not path.is_file():
        return False
    with contextlib.suppress(OSError), fits.open(path, memmap=True) as hdul:
        if (
            len(hdul) >= 2
            and "SMEAR" in (hdul[1].columns.names or ())
            and "CADENCENO" in (hdul[1].columns.names or ())
            and "ALT_UNRES" in hdul
            and _smear_cache_matches_cutout(
                hdul[1].header,
                "alternate",
                cutout_bounds,
                cadence_match=cadence_match,
                source_mask_digest=source_mask_digest,
                bleed_selection=bleed_selection,
                strap_buffer_px=strap_buffer_px,
            )
        ):
            return len(hdul[1].data["CADENCENO"]) > n_new
    return False


def build_sector_output_blf_caches(
    *,
    sector: int,
    camera: int,
    ccd: int,
    output: str,
    cadence: CadenceKind = "2min",
    models: StaticModelPaths | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
    ddir: str | os.PathLike[str] | None = None,
    stage_dir: Path | None = None,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    offline: bool = False,
    strict_hpc: bool = False,
    cleanup_staged_raw: bool = True,
    s3_fs: Any = None,
    verbose: bool = False,
) -> tuple[Path, Path]:
    """Build or reuse ``tvcol`` and ``smrow`` ``-blf.fits`` caches for one CCD output."""
    out_upper = output.upper()
    if out_upper not in OUTPUT_ORDER:
        raise ValueError(f"Invalid CCD output {output!r}; expected one of {OUTPUT_ORDER}.")

    resolved_cache = resolve_cache_dir(
        cache_dir, env_var="MUNDEY_CACHE_DIR", strict_hpc=strict_hpc, create=True
    )
    spec = CollateralSpec(sector, camera, ccd, out_upper, cadence=cadence)
    sec_dir = resolved_cache / spec.sector_subdir

    tv_cached = _find_valid_tvcol_blf(spec, ddir=ddir, cache_dir=resolved_cache)
    sm_cached = _find_valid_smrow_blf(
        spec, smear_mode="standard", ddir=ddir, cache_dir=resolved_cache
    )
    if tv_cached is not None and sm_cached is not None:
        return tv_cached, sm_cached

    if models is None:
        models = resolve_static_models(
            camera,
            ccd,
            ddir=ddir,
            cache_dir=resolved_cache,
            offline=offline,
            stage_dir=stage_dir,
            s3_fs=s3_fs,
            verbose=verbose,
        )
    with fits.open(models.black2d_path, memmap=True) as b2d_hdul:
        black2d_img = np.asarray(b2d_hdul[1].data, dtype=np.float64)
    lin_channel = load_linearity_channel(models.linearity_path, camera, ccd, out_upper)
    u_coeff = load_undershoot_coeff(camera, ccd, out_upper)
    stage_root = stage_dir.resolve(strict=False) if stage_dir is not None else None

    if tv_cached is None:
        tv_raw = resolve_collateral_file(
            spec,
            kind="tvcol",
            ddir=ddir,
            cache_dir=resolved_cache,
            offline=offline,
            stage_dir=stage_dir,
            keep_raw_in_stage_only=cleanup_staged_raw,
            s3_fs=s3_fs,
            verbose=verbose,
        )
        tv_dst = collateral_blf_cache_path(sec_dir, spec, kind="tvcol", col_stem=tv_raw.stem)
        tv_cached = _calibrate_tvcol_raw_to_blf(
            tv_raw,
            tv_dst,
            output=out_upper,
            black2d_img=black2d_img,
            chunk_rows=chunk_rows,
            stage_dir=stage_dir,
        )
        if (
            cleanup_staged_raw
            and stage_root is not None
            and tv_raw.resolve(strict=False).parent == stage_root
        ):
            with contextlib.suppress(OSError):
                tv_raw.unlink()

    if sm_cached is None:
        sm_raw = resolve_collateral_file(
            spec,
            kind="smrow",
            ddir=ddir,
            cache_dir=resolved_cache,
            offline=offline,
            stage_dir=stage_dir,
            keep_raw_in_stage_only=cleanup_staged_raw,
            s3_fs=s3_fs,
            verbose=verbose,
        )
        sm_dst = collateral_blf_cache_path(
            sec_dir, spec, kind="smrow", smear_mode="standard", col_stem=sm_raw.stem
        )
        sm_cached = _calibrate_smrow_raw_to_standard_blf(
            sm_raw,
            tv_cached,
            sm_dst,
            output=out_upper,
            black2d_img=black2d_img,
            lin_channel=lin_channel,
            u_coeff=u_coeff,
            chunk_rows=chunk_rows,
            stage_dir=stage_dir,
        )
        if (
            cleanup_staged_raw
            and stage_root is not None
            and sm_raw.resolve(strict=False).parent == stage_root
        ):
            with contextlib.suppress(OSError):
                sm_raw.unlink()

    return tv_cached, sm_cached


def prefetch_collateral(
    *,
    sector: int,
    camera: int,
    ccd: int,
    outputs: tuple[str, ...] = ("A", "B", "C", "D"),
    cadences: tuple[CadenceKind, ...] = ("2min",),
    cache_dir: str | os.PathLike[str] | None = None,
    ddir: str | os.PathLike[str] | None = None,
    stage_dir: str | os.PathLike[str] | None = None,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    offline: bool = False,
    strict_hpc: bool = False,
    cleanup_staged_raw: bool = True,
    s3_fs: Any = None,
    verbose: bool = False,
) -> list[Path]:
    """Prefetch static models and build ``-blf.fits`` caches in ``chunk_rows`` slices."""
    resolved_cache = resolve_cache_dir(
        cache_dir, env_var="MUNDEY_CACHE_DIR", strict_hpc=strict_hpc, create=True
    )
    if stage_dir is not None:
        resolved_stage: Path | None = Path(stage_dir).expanduser()
    elif os.environ.get("JOBFS", "").strip():
        resolved_stage = Path(os.environ["JOBFS"].strip()).expanduser()
    else:
        resolved_stage = None

    models = resolve_static_models(
        camera,
        ccd,
        ddir=ddir,
        cache_dir=resolved_cache,
        offline=offline,
        stage_dir=resolved_stage,
        s3_fs=s3_fs,
        verbose=verbose,
    )
    published: list[Path] = [models.black2d_path, models.flat_path, models.linearity_path]
    normalized_outputs = tuple(o.upper() for o in outputs)
    for out in normalized_outputs:
        if out not in OUTPUT_ORDER:
            raise ValueError(f"Invalid CCD output {out!r}; expected 'A', 'B', 'C', or 'D'.")

    for cad in cadences:
        for out in normalized_outputs:
            tv_blf, sm_blf = build_sector_output_blf_caches(
                sector=sector,
                camera=camera,
                ccd=ccd,
                output=out,
                cadence=cad,
                models=models,
                cache_dir=resolved_cache,
                ddir=ddir,
                stage_dir=resolved_stage,
                chunk_rows=chunk_rows,
                offline=offline,
                strict_hpc=strict_hpc,
                cleanup_staged_raw=cleanup_staged_raw,
                s3_fs=s3_fs,
                verbose=verbose,
            )
            published.extend([tv_blf, sm_blf])
    return published


# ---------------------------------------------------------------------------
# Decomposed chunked TPF recalibration pipeline
# ---------------------------------------------------------------------------


@dataclass
class _OutputSliceParams:
    output: str
    c0: int
    c1: int
    sm_c0: int
    sm_c1: int
    lin_channel: LinearityChannel
    u_coeff: float
    gain_sci: float
    meanblc_sci: float
    readnoi_sci: float
    b2d_sci: np.ndarray
    b1d_sci_rows: np.ndarray
    b1d_err_sci_rows: np.ndarray
    n_eff_tv: float


@dataclass
class _CalibrationContext:
    hdul: fits.HDUList
    sector: int
    camera: int
    ccd: int
    ticid: int | None
    n_tpf: int
    ny: int
    nx: int
    col0_1based: int
    row0_1based: int
    x1_ccd0: int
    y1_ccd0: int
    cutout_bounds: tuple[int, int, int, int]
    cols_1based: np.ndarray
    col_outputs: tuple[str, ...]
    unique_outputs: tuple[str, ...]
    cadence_kind: CadenceKind
    tpf_parts: tuple[str, ...] | None
    resolved_cache: Path | None
    blf_write_base: Path
    warn_fred_on_write: bool
    black2d_img: np.ndarray
    flat_cutout: np.ndarray
    models: StaticModelPaths
    n_eff_sci: float
    crmiten_var_sci: float
    fxdoff_sci: float
    int_time: float
    tpf_time: np.ndarray
    tpf_cad: np.ndarray
    time_unit: str
    raw_null_val: int
    source_mask_2d: np.ndarray
    srcmask_digest: str
    strap_col_mask: np.ndarray
    quality_mask: np.ndarray
    # Per-column static flank-clamp smear pedestal systematic [e-/s], set by the cold alternate
    # pass or restored from ``-alt-`` cache headers; ``None`` until an alternate smear is known.
    smear_ped_rate_cols: np.ndarray | None = None
    # Column-selection policy of the alternate estimator in this run, and the per-column record
    # of the smear actually used (set by the cold pass or restored from the ``-alt-`` caches).
    bleed_selection: BleedSelection = "legacy"
    smear_record: SmearColumnRecord | None = None
    strap_buffer_px: int = 2


def _max_smear_ped(ped_cols: np.ndarray | None) -> float:
    """Largest per-column static flank-clamp pedestal [e-/s]; ``0.0`` when unclamped or unset."""
    if ped_cols is None or ped_cols.size == 0:
        return 0.0
    fin = ped_cols[np.isfinite(ped_cols)]
    return float(np.max(fin)) if fin.size > 0 else 0.0


def _raw_cnts_null_val(hdu1: fits.BinTableHDU) -> int:
    for idx, name in enumerate(hdu1.columns.names or (), start=1):
        if name == "RAW_CNTS":
            tnull_key = f"TNULL{idx}"
            if tnull_key in hdu1.header:
                with contextlib.suppress(TypeError, ValueError):
                    return int(hdu1.header[tnull_key])
            break
    return -1


def _extract_raw_cnts_chunk_f64(
    hdu1: fits.BinTableHDU, t0: int, t1: int, null_val: int
) -> np.ndarray:
    raw_arr = hdu1.data["RAW_CNTS"][t0:t1]
    raw_f64 = np.asarray(raw_arr, dtype=np.float64)
    bad = (raw_f64 < 0.0) | (~np.isfinite(raw_f64))
    if np.issubdtype(raw_arr.dtype, np.integer):
        bad |= (raw_arr == null_val) | (raw_arr == -1)
    if np.any(bad):
        raw_f64 = raw_f64.copy()
        raw_f64[bad] = np.nan
    return raw_f64


def _resolve_cache_paths(
    *,
    sector: int,
    cache_dir: str | os.PathLike[str] | None,
    ddir: str | os.PathLike[str] | None,
    strict_hpc: bool,
) -> tuple[Path | None, Path, bool]:
    warn_fred = False
    if cache_dir is not None:
        resolved = resolve_cache_dir(
            cache_dir, env_var="MUNDEY_CACHE_DIR", strict_hpc=strict_hpc, create=True
        )
    elif ddir is not None:
        ddir_path = Path(ddir).expanduser()
        if _is_fred_path(ddir_path):
            env_vars = ("MUNDEY_CACHE_DIR", "TESS_BRIGHT_CACHE_DIR", "SCRATCH", "XDG_CACHE_HOME")
            if any(os.environ.get(v, "").strip() for v in env_vars):
                resolved = resolve_cache_dir(
                    None, env_var="MUNDEY_CACHE_DIR", strict_hpc=strict_hpc, create=True
                )
            elif strict_hpc:
                resolve_cache_dir(
                    ddir_path, env_var="MUNDEY_CACHE_DIR", strict_hpc=True, create=False
                )
                resolved = None
            else:
                resolved, warn_fred = None, True
        else:
            resolved = None
    else:
        resolved = resolve_cache_dir(
            None, env_var="MUNDEY_CACHE_DIR", strict_hpc=strict_hpc, create=True
        )

    blf_base = (
        (resolved / f"s{sector:04d}")
        if resolved is not None
        else Path(ddir).expanduser()  # type: ignore[arg-type]
    )
    return resolved, blf_base, warn_fred


def _resolve_calibration_context(
    hdul: fits.HDUList,
    *,
    source_path: Path | None,
    cache_dir: str | os.PathLike[str] | None,
    ddir: str | os.PathLike[str] | None,
    offline: bool,
    strict_hpc: bool,
    s3_fs: Any,
    verbose: bool,
    quality_bitmask: Any,
    target_obj: Any,
    strap_buffer_px: int = 2,
) -> _CalibrationContext:
    hdr0, hdu1, hdr2 = hdul[0].header, hdul[1], hdul[2].header
    hdr1 = hdu1.header
    if "RAW_CNTS" not in (hdu1.data.names or ()):
        raise ValueError(
            "TPF HDU[1] lacks a 'RAW_CNTS' column; use mundey.desmear_calibrated_cutout(tpf) "
            "for TessCut / FFI cutouts without collateral data."
        )

    sector, camera, ccd = int(hdr0["SECTOR"]), int(hdr0["CAMERA"]), int(hdr0["CCD"])
    ticid = int(hdr0["TICID"]) if "TICID" in hdr0 else None
    n_tpf, ny, nx = hdu1.data["RAW_CNTS"].shape

    col0_1based, row0_1based = _stamp_ccd_origin_1based(hdr1, hdr2)
    x1_ccd0, y1_ccd0 = col0_1based - 1, row0_1based - 1
    if row0_1based < 1 or y1_ccd0 + ny > 2048:
        raise ValueError(
            f"TPF rows {row0_1based}..{row0_1based + ny - 1} fall outside "
            "TESS imaging rows 1..2048."
        )
    _sync_stamp_ccd_origin(hdr1, hdr2, col0_1based, row0_1based)

    cols_1based = np.arange(col0_1based, col0_1based + nx, dtype=np.int64)
    col_outputs = tuple(output_for_rawx_col(int(c)) for c in cols_1based)
    unique_outputs = tuple(out for out in OUTPUT_ORDER if out in col_outputs)
    cadence_kind = infer_cadence_kind(tpf_path=source_path, hdu0_header=hdr0, hdu1_header=hdr1)
    parts_list = source_path.name.split("-") if source_path is not None else None
    tpf_parts = tuple(parts_list) if (parts_list is not None and len(parts_list) >= 4) else None

    resolved_cache, blf_write_base, warn_fred = _resolve_cache_paths(
        sector=sector, cache_dir=cache_dir, ddir=ddir, strict_hpc=strict_hpc
    )
    models = resolve_static_models(
        camera,
        ccd,
        ddir=ddir,
        cache_dir=resolved_cache,
        offline=offline,
        s3_fs=s3_fs,
        verbose=verbose,
    )
    with fits.open(models.black2d_path, memmap=True) as b2d_hdul:
        black2d_img = np.asarray(b2d_hdul[1].data, dtype=np.float64)
    with fits.open(models.flat_path, memmap=True) as flat_hdul:
        flat_cutout = np.asarray(
            flat_hdul[1].data[y1_ccd0 : y1_ccd0 + ny, x1_ccd0 : x1_ccd0 + nx], dtype=np.float64
        )

    existing_pq = (
        np.asarray(hdul[PIXEL_QUALITY_EXTNAME].data, dtype=np.uint16)
        if PIXEL_QUALITY_EXTNAME in hdul
        else np.zeros((ny, nx), dtype=np.uint16)
    )
    source_mask_2d = (existing_pq & int(PixelQuality.SOURCE_MASK)) != 0
    return _CalibrationContext(
        hdul=hdul,
        sector=sector,
        camera=camera,
        ccd=ccd,
        ticid=ticid,
        n_tpf=n_tpf,
        ny=ny,
        nx=nx,
        col0_1based=col0_1based,
        row0_1based=row0_1based,
        x1_ccd0=x1_ccd0,
        y1_ccd0=y1_ccd0,
        cutout_bounds=(col0_1based, nx, row0_1based, ny),
        cols_1based=cols_1based,
        col_outputs=col_outputs,
        unique_outputs=unique_outputs,
        cadence_kind=cadence_kind,
        tpf_parts=tpf_parts,
        resolved_cache=resolved_cache,
        blf_write_base=blf_write_base,
        warn_fred_on_write=warn_fred,
        black2d_img=black2d_img,
        flat_cutout=flat_cutout,
        models=models,
        n_eff_sci=effective_frame_count(hdr0, hdr1),
        crmiten_var_sci=_crmiten_variance_factor(hdr0, hdr1),
        fxdoff_sci=float(hdr1.get("FXDOFF", 209700.0)),
        int_time=float(hdr1["INT_TIME"]),
        tpf_time=np.asarray(hdu1.data["TIME"], dtype=np.float64),
        tpf_cad=np.asarray(hdu1.data["CADENCENO"], dtype=np.int64),
        time_unit=str(hdr1.get("TUNIT1", "BJD - 2457000, days")),
        raw_null_val=_raw_cnts_null_val(hdu1),
        source_mask_2d=source_mask_2d,
        srcmask_digest=_source_mask_digest(source_mask_2d),
        strap_col_mask=strap_mask_for_rawx_columns(cols_1based, buffer_px=strap_buffer_px),
        quality_mask=_compute_quality_mask(
            hdu1, quality_bitmask=quality_bitmask, target_obj=target_obj
        ),
        strap_buffer_px=strap_buffer_px,
    )


def _output_slice_bounds(ctx: _CalibrationContext, out: str) -> tuple[int, int, int, int]:
    local_cols = np.flatnonzero(np.asarray([o == out for o in ctx.col_outputs], dtype=bool))
    c0_loc, c1_loc = int(local_cols[0]), int(local_cols[-1]) + 1
    sm_c0 = int(ctx.cols_1based[c0_loc] - 1 - OUTPUT_BOUNDS_0BASED[out][0])
    return c0_loc, c1_loc, sm_c0, sm_c0 + (c1_loc - c0_loc)


def _empty_record_arrays(n: int) -> dict[str, np.ndarray]:
    """Blank per-column record arrays keyed by ``ALT_COLS_FIELDS`` name, ``n`` columns long."""
    out: dict[str, np.ndarray] = {}
    for name, fmt, _ in ALT_COLS_FIELDS:
        if fmt == "I":
            out[name] = np.full(n, SMEAR_SRC_NONE, dtype=np.int16)
        elif fmt == "J":
            out[name] = np.full(n, -1, dtype=np.int32)
        else:
            out[name] = np.full(n, np.nan, dtype=np.float32)
    return out


def _record_from_arrays(arrays: dict[str, np.ndarray]) -> SmearColumnRecord:
    """Rebuild a :class:`SmearColumnRecord` from ``ALT_COLS_FIELDS``-keyed arrays."""
    return SmearColumnRecord(
        source=arrays["SMEARSRC"].astype(np.int8),
        used=arrays["SMEAR_USED"],
        collateral=arrays["SMEAR_COLLAT"],
        pedestal=arrays["SMEAR_PED"],
        check=arrays["SMEAR_CHK"],
        check_rms=arrays["SMEAR_CHKRMS"],
        anchor_left=arrays["ANCH_L"],
        anchor_right=arrays["ANCH_R"],
    )


def _record_to_arrays(rec: SmearColumnRecord) -> dict[str, np.ndarray]:
    """Inverse of :func:`_record_from_arrays`."""
    return {
        "SMEARSRC": rec.source.astype(np.int16),
        "SMEAR_USED": rec.used,
        "SMEAR_COLLAT": rec.collateral,
        "SMEAR_PED": rec.pedestal,
        "SMEAR_CHK": rec.check,
        "SMEAR_CHKRMS": rec.check_rms,
        "ANCH_L": rec.anchor_left,
        "ANCH_R": rec.anchor_right,
    }


def _try_load_alt_caches(
    ctx: _CalibrationContext,
    *,
    ddir: str | os.PathLike[str] | None,
    cadence_match: CadenceMatchMode,
) -> tuple[bool, np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    alt_paths: dict[str, Path] = {}
    for out in ctx.unique_outputs:
        spec = CollateralSpec(
            ctx.sector, ctx.camera, ctx.ccd, out, ctx.cadence_kind, ctx.tpf_parts, ctx.ticid
        )
        found = _find_valid_smrow_blf(
            spec,
            smear_mode="alternate",
            ddir=ddir,
            cache_dir=ctx.resolved_cache,
            cutout_bounds=ctx.cutout_bounds,
            require_alt_unres=True,
            required_cadenceno=ctx.tpf_cad,
            cadence_match=cadence_match,
            source_mask_digest=ctx.srcmask_digest,
            bleed_selection=ctx.bleed_selection,
            strap_buffer_px=ctx.strap_buffer_px,
        )
        if found is None:
            empty = np.empty((0, 0), dtype=np.float64)
            return False, empty, empty, np.zeros(ctx.nx, dtype=bool), np.ones(ctx.n_tpf, dtype=bool)
        alt_paths[out] = found

    hdr1 = ctx.hdul[1].header
    sm_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    err_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    unres_cols = np.zeros(ctx.nx, dtype=bool)
    alt_all_matched = np.ones(ctx.n_tpf, dtype=bool)
    rec_arrays = _empty_record_arrays(ctx.nx)

    for out in ctx.unique_outputs:
        c0, c1, sm_c0, sm_c1 = _output_slice_bounds(ctx, out)
        readnoi_sci = float(hdr1.get(f"READNOI{out}", 8.5))
        with fits.open(alt_paths[out], memmap=True) as alt_hdul:
            alt_hdu1 = alt_hdul[1]
            alt_cad = np.asarray(alt_hdu1.data["CADENCENO"], dtype=np.int64)
            alt_matched, alt_idx = match_cadenceno(
                ctx.tpf_cad, alt_cad, cadence_match=cadence_match, label=f"smrow-alt-blf ({out})"
            )
            safe_idx = np.where(alt_matched, alt_idx, 0)
            if "COLMATCH" in (alt_hdu1.data.names or ()):
                alt_matched &= np.asarray(alt_hdu1.data["COLMATCH"], dtype=bool)[safe_idx]
            alt_all_matched &= alt_matched

            alt_sm_512 = np.asarray(alt_hdu1.data["SMEAR"], dtype=np.float64)[safe_idx]
            if "SMEAR_ERR" in (alt_hdu1.data.names or ()):
                alt_err_512 = np.asarray(alt_hdu1.data["SMEAR_ERR"], dtype=np.float64)[safe_idx]
            else:
                alt_err_512 = np.sqrt(
                    float(_unit_normal_median_variance(10))
                    * ctx.crmiten_var_sci
                    * (np.maximum(alt_sm_512, 0.0) + readnoi_sci**2)
                    / ctx.n_eff_sci
                )
            sm_stamp[:, c0:c1] = np.where(alt_matched[:, None], alt_sm_512[:, sm_c0:sm_c1], np.nan)
            err_stamp[:, c0:c1] = np.where(
                alt_matched[:, None], alt_err_512[:, sm_c0:sm_c1], np.nan
            )
            unres_cols[c0:c1] = np.asarray(alt_hdul["ALT_UNRES"].data, dtype=bool)[sm_c0:sm_c1]
            cols_tbl = alt_hdul["ALT_COLS"].data
            for name, _, _ in ALT_COLS_FIELDS:
                rec_arrays[name][c0:c1] = np.asarray(cols_tbl[name])[sm_c0:sm_c1]

    ctx.smear_record = _record_from_arrays(rec_arrays)
    ctx.smear_ped_rate_cols = np.where(
        np.isfinite(rec_arrays["SMEAR_PED"]), rec_arrays["SMEAR_PED"], 0.0
    ).astype(np.float64)
    return True, sm_stamp, err_stamp, unres_cols, alt_all_matched


def _dilate_sat_bleed_3d(
    sat_3d: np.ndarray, col_outputs: tuple[str, ...]
) -> np.ndarray:
    """Dilate 3D per-cadence saturation ``(m, ny, nx)`` by ±1 row and downstream LDE readout."""
    if not np.any(sat_3d):
        return sat_3d
    out = np.array(sat_3d, dtype=bool, copy=True)
    _, ny, nx = sat_3d.shape
    if ny > 1:
        out[:, 1:, :] |= sat_3d[:, :-1, :]
        out[:, :-1, :] |= sat_3d[:, 1:, :]
    for c in range(nx):
        if not np.any(sat_3d[:, :, c]):
            continue
        ch_out = col_outputs[c]
        c_down = (c - 1) if OUTPUT_REVERSE_READOUT[ch_out] else (c + 1)
        if 0 <= c_down < nx and col_outputs[c_down] == ch_out:
            out[:, :, c_down] |= sat_3d[:, :, c]
    return out


def _detect_collat_glare_and_sat_512(
    sm_sat_cad: np.ndarray,
    sm_512: np.ndarray,
    use_sm: np.ndarray,
    sm_c0: int,
    sm_c1: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Identify wide-field off-target collateral glare cadences and stationary ``sm_sat_512``."""
    n_t = sm_512.shape[0]
    cols_512 = np.arange(512)
    left_far = cols_512 < (sm_c0 - 10)
    right_far = cols_512 >= (sm_c1 + 10)
    far_cols = left_far | right_far

    sm_fin_use = np.isfinite(sm_512[use_sm]) if np.any(use_sm) else np.isfinite(sm_512)
    sm_finite_512 = np.any(sm_fin_use, axis=0)
    far_fin = far_cols & sm_finite_512
    n_far_fin = int(np.sum(far_fin))

    out_glare = np.zeros(n_t, dtype=bool)
    if n_far_fin >= 4 and n_t > 0:
        n_far_sat = np.sum(sm_sat_cad[:, far_fin], axis=1)
        quiet_min = int(np.min(n_far_sat[use_sm])) if np.any(use_sm) else int(np.min(n_far_sat))
        quiet_cads = (use_sm if np.any(use_sm) else np.ones(n_t, dtype=bool)) & (
            n_far_sat == quiet_min
        )
        stat_far = np.zeros(512, dtype=bool)
        if np.any(quiet_cads) and quiet_min < (n_far_fin // 2):
            stat_raw = far_fin & np.any(sm_sat_cad[quiet_cads], axis=0)
            stat_far = stat_raw.copy()
            for sh in (1, 2):
                stat_far[sh:] |= stat_raw[:-sh]
                stat_far[:-sh] |= stat_raw[sh:]

        nonstat_far = far_fin & (~stat_far)
        n_ns = int(np.sum(nonstat_far))
        if n_ns >= 4:
            left_ns = left_far & nonstat_far
            right_ns = right_far & nonstat_far
            both_sides = (
                np.any(sm_sat_cad[:, left_ns], axis=1) & np.any(sm_sat_cad[:, right_ns], axis=1)
                if (np.any(left_ns) and np.any(right_ns))
                else np.zeros(n_t, dtype=bool)
            )
            ns_cnt = np.sum(sm_sat_cad[:, nonstat_far], axis=1)
            broad_ns = ns_cnt >= min(8, max(3, (n_ns + 1) // 2))
            out_glare = both_sides | broad_ns

    clean_sm = use_sm & (~out_glare)
    if np.any(clean_sm):
        fin_clean = np.isfinite(sm_512[clean_sm])
        fin_cnt = np.sum(fin_clean, axis=0)
        sat_cnt = np.sum(sm_sat_cad[clean_sm] & fin_clean, axis=0)
        sm_sat_512 = (sat_cnt >= 2) | ((fin_cnt > 0) & (fin_cnt <= 2) & (sat_cnt >= 1))
    else:
        sm_sat_512 = np.zeros(512, dtype=bool)

    return out_glare, sm_sat_512, sm_finite_512


@dataclass(frozen=True)
class _ColPerimeterCounts:
    """Compact ``O(N_t * N_x)`` per-column finite, saturated, and 2D exterior-perimeter counts."""

    n_fin: np.ndarray
    n_sat: np.ndarray
    left_bdy_fin: np.ndarray
    left_bdy_sat: np.ndarray
    left_inward_sat: np.ndarray
    right_bdy_fin: np.ndarray
    right_bdy_sat: np.ndarray
    right_inward_sat: np.ndarray
    bot_bdy_sat: np.ndarray
    top_bdy_sat: np.ndarray


def _col_perimeter_counts(
    fin_3d: np.ndarray, sat_fin_3d: np.ndarray
) -> _ColPerimeterCounts:
    """Compute compact ``(m, nx)`` total and true-2D exterior-perimeter finite/saturated counts."""
    m, ny, nx = fin_3d.shape
    dtype = np.int16 if ny <= 30000 else np.int32
    n_fin = np.sum(fin_3d, axis=1, dtype=np.int64).astype(dtype)
    n_sat = np.sum(sat_fin_3d, axis=1, dtype=np.int64).astype(dtype)
    if nx == 0 or m == 0 or ny == 0:
        z = np.zeros((m, nx), dtype=dtype)
        zb = np.zeros((m, nx), dtype=bool)
        return _ColPerimeterCounts(
            n_fin,
            n_sat,
            z,
            z.copy(),
            z.copy(),
            z.copy(),
            z.copy(),
            z.copy(),
            zb,
            zb.copy(),
        )

    left_bdy_fin = np.empty((m, nx), dtype=dtype)
    left_bdy_sat = np.empty((m, nx), dtype=dtype)
    left_inward_sat = np.zeros((m, nx), dtype=dtype)
    left_bdy_fin[:, 0] = n_fin[:, 0]
    left_bdy_sat[:, 0] = n_sat[:, 0]
    if nx > 1:
        left_inward_sat[:, 0] = np.sum(
            sat_fin_3d[:, :, 1] & fin_3d[:, :, 0], axis=1, dtype=np.int64
        ).astype(dtype)
        left_mask = fin_3d[:, :, 1:] & (~fin_3d[:, :, :-1])
        left_bdy_fin[:, 1:] = np.sum(left_mask, axis=1, dtype=np.int64).astype(dtype)
        left_bdy_sat[:, 1:] = np.sum(
            sat_fin_3d[:, :, 1:] & left_mask, axis=1, dtype=np.int64
        ).astype(dtype)
        if nx > 2:
            left_inward_sat[:, 1:-1] = np.sum(
                sat_fin_3d[:, :, 2:] & left_mask[:, :, :-1], axis=1, dtype=np.int64
            ).astype(dtype)

    right_bdy_fin = np.empty((m, nx), dtype=dtype)
    right_bdy_sat = np.empty((m, nx), dtype=dtype)
    right_inward_sat = np.zeros((m, nx), dtype=dtype)
    right_bdy_fin[:, -1] = n_fin[:, -1]
    right_bdy_sat[:, -1] = n_sat[:, -1]
    if nx > 1:
        right_inward_sat[:, -1] = np.sum(
            sat_fin_3d[:, :, -2] & fin_3d[:, :, -1], axis=1, dtype=np.int64
        ).astype(dtype)
        right_mask = fin_3d[:, :, :-1] & (~fin_3d[:, :, 1:])
        right_bdy_fin[:, :-1] = np.sum(right_mask, axis=1, dtype=np.int64).astype(dtype)
        right_bdy_sat[:, :-1] = np.sum(
            sat_fin_3d[:, :, :-1] & right_mask, axis=1, dtype=np.int64
        ).astype(dtype)
        if nx > 2:
            right_inward_sat[:, 1:-1] = np.sum(
                sat_fin_3d[:, :, :-2] & right_mask[:, :, 1:], axis=1, dtype=np.int64
            ).astype(dtype)

    bot_bdy_sat = sat_fin_3d[:, 0, :].copy()
    top_bdy_sat = sat_fin_3d[:, -1, :].copy()
    if ny > 1:
        bot_bdy_sat |= np.any(sat_fin_3d[:, 1:, :] & (~fin_3d[:, :-1, :]), axis=1)
        top_bdy_sat |= np.any(sat_fin_3d[:, :-1, :] & (~fin_3d[:, 1:, :]), axis=1)

    return _ColPerimeterCounts(
        n_fin=n_fin,
        n_sat=n_sat,
        left_bdy_fin=left_bdy_fin,
        left_bdy_sat=left_bdy_sat,
        left_inward_sat=left_inward_sat,
        right_bdy_fin=right_bdy_fin,
        right_bdy_sat=right_bdy_sat,
        right_inward_sat=right_inward_sat,
        bot_bdy_sat=bot_bdy_sat,
        top_bdy_sat=top_bdy_sat,
    )


def _col_act_and_sheet_sat_from_counts(
    col_n_fin: np.ndarray, col_n_sat: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return per-(cadence, column) active mask and >=75%-height sheet-saturation mask."""
    n_fin = np.asarray(col_n_fin, dtype=np.int64)
    n_sat = np.asarray(col_n_sat, dtype=np.int64)
    col_act = n_fin > 0
    min_rows = np.maximum(1, np.ceil(0.75 * n_fin)).astype(np.int64)
    return col_act, col_act & (n_sat >= min_rows)


def _col_act_and_sheet_sat(
    fin_3d: np.ndarray, sat_fin_3d: np.ndarray
) -> tuple[np.ndarray, np.ndarray]:
    """Return per-(cadence, column) active mask and >=75%-height sheet-saturation mask."""
    n_fin = np.sum(fin_3d, axis=1, dtype=np.int64)
    n_sat = np.sum(sat_fin_3d, axis=1, dtype=np.int64)
    return _col_act_and_sheet_sat_from_counts(n_fin, n_sat)


def _detect_science_wide_glare_pass1(
    col_act_2d: np.ndarray, col_sheet_sat_2d: np.ndarray
) -> np.ndarray:
    """Detect single-frame wide-field stamp glare from boundary-touching sheet saturation."""
    m, nx = col_act_2d.shape
    if m == 0 or nx < 4:
        return np.zeros(m, dtype=bool)
    n_act = np.sum(col_act_2d, axis=1)
    has4 = n_act >= 4
    c_left = np.argmax(col_act_2d, axis=1)
    c_right = (nx - 1) - np.argmax(col_act_2d[:, ::-1], axis=1)
    rows_m = np.arange(m)
    left_sat = col_sheet_sat_2d[rows_m, c_left]
    right_sat = col_sheet_sat_2d[rows_m, c_right]
    both_edges = has4 & ((c_right - c_left) >= 3) & left_sat & right_sat
    half_cols = (
        has4
        & (left_sat | right_sat)
        & (np.sum(col_sheet_sat_2d, axis=1) >= np.maximum(3, (n_act + 1) // 2))
    )
    return both_edges | half_cols


def _refine_wide_glare_cadences(
    counts: _ColPerimeterCounts,
    collat_glare_cad: np.ndarray,
    good_cad: np.ndarray,
) -> np.ndarray:
    """Combine collateral glare, full-height sheet glare, and 2D exterior-perimeter glare ramps."""
    n_fin = np.asarray(counts.n_fin, dtype=np.int64)
    n_sat = np.asarray(counts.n_sat, dtype=np.int64)
    l_fin = np.asarray(counts.left_bdy_fin, dtype=np.int64)
    l_sat = np.asarray(counts.left_bdy_sat, dtype=np.int64)
    l_in_sat = np.asarray(counts.left_inward_sat, dtype=np.int64)
    r_fin = np.asarray(counts.right_bdy_fin, dtype=np.int64)
    r_sat = np.asarray(counts.right_bdy_sat, dtype=np.int64)
    r_in_sat = np.asarray(counts.right_inward_sat, dtype=np.int64)
    bot_sat = np.asarray(counts.bot_bdy_sat, dtype=bool)
    top_sat = np.asarray(counts.top_bdy_sat, dtype=bool)

    n_tpf, nx = n_fin.shape
    col_act, col_sheet_sat = _col_act_and_sheet_sat_from_counts(n_fin, n_sat)
    glare = collat_glare_cad | _detect_science_wide_glare_pass1(col_act, col_sheet_sat)
    if n_tpf == 0 or nx < 4:
        return glare

    n_act = np.sum(col_act, axis=1)
    quiet_cand = good_cad & (~glare) & (n_act > 0)
    if not np.any(quiet_cand):
        return glare

    tot_fin = np.sum(n_fin, axis=1)
    max_tot_fin = int(np.max(tot_fin[quiet_cand]))
    pop_cand = quiet_cand & (tot_fin >= max(1, int(0.5 * max_tot_fin)))
    if not np.any(pop_cand):
        pop_cand = quiet_cand

    max_col_fin = np.max(n_fin[pop_cand], axis=0)
    base_col = np.zeros(nx, dtype=np.int64)
    base_l_bdy = np.zeros(nx, dtype=np.int64)
    base_l_in = np.zeros(nx, dtype=np.int64)
    base_r_bdy = np.zeros(nx, dtype=np.int64)
    base_r_in = np.zeros(nx, dtype=np.int64)
    base_bot_sat = np.zeros(nx, dtype=bool)
    base_top_sat = np.zeros(nx, dtype=bool)
    for c in range(nx):
        if max_col_fin[c] <= 0:
            continue
        c_ok = pop_cand & (n_fin[:, c] >= max(1, int(0.9 * max_col_fin[c])))
        if not np.any(c_ok):
            c_ok = pop_cand & (n_fin[:, c] > 0)
        if np.any(c_ok):
            base_col[c] = int(np.min(n_sat[c_ok, c]))
            base_l_bdy[c] = int(np.min(l_sat[c_ok, c]))
            base_l_in[c] = int(np.min(l_in_sat[c_ok, c]))
            base_r_bdy[c] = int(np.min(r_sat[c_ok, c]))
            base_r_in[c] = int(np.min(r_in_sat[c_ok, c]))
            base_bot_sat[c] = bool(np.all(bot_sat[c_ok, c]))
            base_top_sat[c] = bool(np.all(top_sat[c_ok, c]))

    core_cols = (max_col_fin > 0) & (
        base_col >= np.maximum(1, np.ceil(0.50 * max_col_fin)).astype(np.int64)
    )
    act_cols_idx = np.flatnonzero(max_col_fin >= 3)
    if act_cols_idx.size >= 4:
        c_left = int(act_cols_idx[0])
        c_right = int(act_cols_idx[-1])
        if (c_right - c_left) >= 3:
            b_thr = np.maximum(2, np.minimum(10, np.ceil(0.15 * max_col_fin))).astype(np.int64)
            both_perim_sat = (base_l_bdy[c_left] >= b_thr[c_left]) and (
                base_r_bdy[c_right] >= b_thr[c_right]
            )
            all_act_sat = bool(np.all(base_col[act_cols_idx] >= b_thr[act_cols_idx]))
            same_tb_perim = bool(
                np.all(base_bot_sat[act_cols_idx]) or np.all(base_top_sat[act_cols_idx])
            )
            min_edge = max(min(int(base_l_bdy[c_left]), int(base_r_bdy[c_right])), 1)
            dome_cap = int(np.ceil(1.35 * min_edge))
            n_act_c = act_cols_idx.size
            if n_act_c <= 6:
                shallow_dome = int(np.max(base_col[act_cols_idx])) <= dome_cap
            else:
                shallow_dome = int(np.sum(base_col[act_cols_idx] <= dome_cap)) >= max(
                    n_act_c - 2, int(np.ceil(0.75 * n_act_c))
                )
            if both_perim_sat and all_act_sat and same_tb_perim and shallow_dome:
                core_cols[:] = False
                base_col[:] = 0
                base_l_bdy[:] = 0
                base_l_in[:] = 0
                base_r_bdy[:] = 0
                base_r_in[:] = 0
                base_bot_sat[:] = False
                base_top_sat[:] = False

    dil_core = core_cols.copy()
    dil_core[1:] |= core_cols[:-1]
    dil_core[:-1] |= core_cols[1:]

    noncore_fin = np.maximum(n_fin - base_col[None, :], 0)
    excess_sat = np.maximum(n_sat - base_col[None, :], 0)
    excess_l_sat = np.maximum(l_sat - base_l_bdy[None, :], 0)
    excess_l_in = np.maximum(l_in_sat - base_l_in[None, :], 0)
    excess_r_sat = np.maximum(r_sat - base_r_bdy[None, :], 0)
    excess_r_in = np.maximum(r_in_sat - base_r_in[None, :], 0)
    exc_bot = bot_sat & (~base_bot_sat)[None, :]
    exc_top = top_sat & (~base_top_sat)[None, :]
    noncore_col = col_act & (~dil_core)[None, :]

    has_l_bdy = l_fin >= 3
    has_r_bdy = r_fin >= 3
    # Compare lateral inward neighbours over the exact same 2D lateral-perimeter row mask so
    # T-aperture crossbar rows never create a false deficit against shaft-edge saturation.
    ext_l_ok = has_l_bdy & (excess_l_sat >= excess_l_in)
    ext_r_ok = has_r_bdy & (excess_r_sat >= excess_r_in)
    ext_bdy_sat = np.maximum(
        np.where(ext_l_ok, excess_l_sat, 0),
        np.where(ext_r_ok, excess_r_sat, 0),
    )

    thresh_p15 = np.maximum(2, np.minimum(10, np.ceil(0.15 * noncore_fin))).astype(np.int64)
    nc_col_p15 = noncore_col & (excess_sat >= thresh_p15)
    nc_bdy_p15 = noncore_col & (ext_l_ok | ext_r_ok) & (ext_bdy_sat >= thresh_p15)
    bdy_wedge_3col = (
        (n_act >= 4) & np.any(nc_bdy_p15, axis=1) & (np.sum(nc_col_p15, axis=1) >= 3)
    )

    thresh_p25 = np.maximum(4, np.minimum(16, np.ceil(0.25 * noncore_fin))).astype(np.int64)
    thresh_p15_2c = np.maximum(3, thresh_p15)
    nc_bdy_p25 = noncore_col & (ext_l_ok | ext_r_ok) & (ext_bdy_sat >= thresh_p25)
    nc_col_p15_2c = noncore_col & (excess_sat >= thresh_p15_2c)
    bdy_wedge_2col = (
        (n_act >= 4) & np.any(nc_bdy_p25, axis=1) & (np.sum(nc_col_p15_2c, axis=1) >= 2)
    )

    thresh_l10 = np.maximum(
        2, np.minimum(6, np.ceil(0.10 * np.maximum(l_fin - base_l_bdy[None, :], 0)))
    ).astype(np.int64)
    thresh_r10 = np.maximum(
        2, np.minimum(6, np.ceil(0.10 * np.maximum(r_fin - base_r_bdy[None, :], 0)))
    ).astype(np.int64)
    left_hit = noncore_col & ext_l_ok & (excess_l_sat >= thresh_l10)
    right_hit = noncore_col & ext_r_ok & (excess_r_sat >= thresh_r10)
    has_left = np.any(left_hit, axis=1)
    has_right = np.any(right_hit, axis=1)
    min_left_c = np.argmax(left_hit, axis=1)
    max_right_c = (nx - 1) - np.argmax(right_hit[:, ::-1], axis=1)
    both_bdy_ramp = (n_act >= 4) & has_left & has_right & ((max_right_c - min_left_c) >= 3)

    # Top- or bottom-entering additive horizontal glare sheets (I_glare(y) + I_star(y, x) > I_sat)
    # saturate slightly more rows on inner PSF-wing columns than outer edges while touching the
    # same top or bottom 2D exterior perimeter across both outer non-core edges with shallow slope.
    l_shallow = has_l_bdy & (excess_l_sat >= thresh_l10) & ((4 * excess_l_sat) >= (3 * excess_l_in))
    r_shallow = has_r_bdy & (excess_r_sat >= thresh_r10) & ((4 * excess_r_sat) >= (3 * excess_r_in))
    horiz_tb_glare = np.zeros(n_tpf, dtype=bool)
    for exc_tb in (exc_bot, exc_top):
        l_tb = noncore_col & exc_tb & l_shallow
        r_tb = noncore_col & exc_tb & r_shallow
        has_ltb = np.any(l_tb, axis=1)
        has_rtb = np.any(r_tb, axis=1)
        c_ltb = np.argmax(l_tb, axis=1)
        c_rtb = (nx - 1) - np.argmax(r_tb[:, ::-1], axis=1)
        horiz_tb_glare |= (n_act >= 4) & has_ltb & has_rtb & ((c_rtb - c_ltb) >= 3)

    return glare | bdy_wedge_3col | bdy_wedge_2col | both_bdy_ramp | horiz_tb_glare


# A pixel that saturates on at least this many kept (quality-passing, non-glare) cadences is
# masked on every cadence. Saturation happens on the star's brightest or worst-pointed cadences,
# so masking it only when it happens would remove the pixel exactly when the star is bright and
# bias a fixed-weight light curve. Three is the smallest count that a cosmic ray cannot fake:
# a ray must deposit a near-full-well charge to saturate a pixel, which is rare per pixel and
# cadence (p << 1e-3), so three independent coincidences (~p**3) on one pixel are negligible
# over a sector. The same number is the run length the collateral rule already requires.
MIN_SAT_CADENCES_STATIC_MASK: int = 3


def _recurrent_connected_raw_sat_2d(
    sat_count_2d: np.ndarray, fin_count_2d: np.ndarray
) -> np.ndarray:
    """Build the static 2D stellar bleed core mask (``PixelQuality.SAT_BLEED`` before dilation).

    Seeds are pixels saturated on >= 15% of kept cadences, on at least
    ``MIN_SAT_CADENCES_STATIC_MASK`` kept cadences (intermittent saturation, masked on every
    cadence so the mask never depends on the flux), or on any cadence of a tiny (<= 2 cadence)
    slice. Seeds grow by 1D vertical spill and a >= 5% one-pixel flank. Counts must be taken
    over kept non-glare cadences only, so whole-frame glare never makes pixels permanent.
    """
    min_rec = np.maximum(2, np.ceil(0.15 * fin_count_2d)).astype(np.int64)
    recurrent = (
        (sat_count_2d >= min_rec)
        | (sat_count_2d >= MIN_SAT_CADENCES_STATIC_MASK)
        | ((fin_count_2d > 0) & (fin_count_2d <= 2) & (sat_count_2d >= 1))
    )
    if not np.any(recurrent):
        return recurrent

    # 1D vertical connected-component propagation along CCD columns (axis=0 only)
    # through recurrent bleed-tip excursions (sat_count_2d >= 2), respecting column stops.
    vert_cand = recurrent | (sat_count_2d >= 2)
    ny, nx = vert_cand.shape
    is_break = np.ones((ny, nx), dtype=np.int64)
    if ny > 1:
        is_break[1:] = (vert_cand[1:] != vert_cand[:-1]).astype(np.int64)
    seg_id = np.cumsum(is_break, axis=0) + np.arange(nx, dtype=np.int64)[None, :] * (ny + 2)
    vert_core = vert_cand & np.isin(seg_id, np.unique(seg_id[recurrent]))

    adj = _dilate_vertical_bool(vert_core, radius=1)
    if nx > 1:
        adj[:, 1:] |= vert_core[:, :-1]
        adj[:, :-1] |= vert_core[:, 1:]
    min_adj = np.maximum(1, np.ceil(0.05 * fin_count_2d)).astype(np.int64)
    return vert_core | ((sat_count_2d >= min_adj) & adj)


def _recurrent_sm_sat_cols(
    collat_sm_sat_2d: np.ndarray,
    collat_smear_stamp: np.ndarray,
    clean_good: np.ndarray,
    *,
    raw_sat_2d: np.ndarray | None = None,
    upper_ccd: bool = False,
) -> np.ndarray:
    """Flag collateral smear columns with clustered/persistent stellar bleed on clean cadences."""
    nx = collat_sm_sat_2d.shape[1]
    if not np.any(clean_good):
        return np.zeros(nx, dtype=bool)
    fin_g = np.isfinite(collat_smear_stamp[clean_good])
    sat_g = collat_sm_sat_2d[clean_good] & fin_g
    fin_cnt = np.sum(fin_g, axis=0)
    sat_cnt = np.sum(sat_g, axis=0)
    min_rec = np.maximum(2, np.ceil(0.15 * fin_cnt)).astype(np.int64)
    # Evaluate consecutive runs on the uncompressed original cadence index so glare-separated
    # pairs never look adjacent, and require >= 3 consecutive original-index cadences with a
    # minimum cluster count (or upper-CCD top-row science bleed) to reject 2-cadence blips.
    sat_orig = clean_good[:, None] & collat_sm_sat_2d & np.isfinite(collat_smear_stamp)
    has_run3 = (
        np.any(sat_orig[:-2] & sat_orig[1:-1] & sat_orig[2:], axis=0)
        if sat_orig.shape[0] >= 3
        else np.zeros(nx, dtype=bool)
    )
    min_cluster = np.maximum(4, np.ceil(0.01 * fin_cnt)).astype(np.int64)
    sci_top_bleed = (
        np.asarray(raw_sat_2d[-1, :], dtype=bool)
        if (
            upper_ccd
            and raw_sat_2d is not None
            and raw_sat_2d.ndim == 2
            and raw_sat_2d.shape[0] > 0
            and raw_sat_2d.shape[1] == nx
        )
        else np.zeros(nx, dtype=bool)
    )
    return (
        (sat_cnt >= min_rec)
        | (has_run3 & (sat_cnt >= min_cluster))
        | (sci_top_bleed & has_run3)
        | ((fin_cnt > 0) & (fin_cnt <= 2) & (sat_cnt >= 1))
    )


def _build_transient_sci_mask_chunk(
    sat_fin_c: np.ndarray,
    raw_sat_2d: np.ndarray,
    col_outputs: tuple[str, ...],
    wide_glare_c: np.ndarray,
) -> np.ndarray:
    """Dilate the rare (< MIN_SAT_CADENCES_STATIC_MASK) saturation hits per cadence, plus glare."""
    non_pers = sat_fin_c & (~raw_sat_2d)[None, :, :]
    dilated = _dilate_sat_bleed_3d(non_pers, col_outputs)
    if np.any(wide_glare_c):
        return dilated | wide_glare_c[:, None, None]
    return dilated


@dataclass
class _CollateralData:
    out_params: list[_OutputSliceParams]
    combined_matched: np.ndarray
    collat_smear_stamp: np.ndarray
    collat_smear_err_stamp: np.ndarray
    collat_sm_sat_2d: np.ndarray
    collat_glare_cad: np.ndarray
    per_out_collat_512: dict[str, np.ndarray]
    per_out_collat_err_512: dict[str, np.ndarray]
    off_target_smears: list[np.ndarray]
    off_target_errs: list[np.ndarray]
    max_e_per_frame_list: list[float]


def _load_output_smrow(
    ctx: _CalibrationContext,
    spec: CollateralSpec,
    *,
    out: str,
    eff_smear: Literal["standard", "alternate"],
    tv_blf: Path,
    b1d_all: np.ndarray,
    b1d_err_all: np.ndarray,
    n_eff_tv: float,
    lin_ch: LinearityChannel,
    u_coeff: float,
    readnoi_sci: float,
    max_sm_e: float,
    ddir: str | os.PathLike[str] | None,
    cadence_match: CadenceMatchMode,
    offline: bool,
    chunk_rows: int,
    s3_fs: Any,
    verbose: bool,
    warn_fred_once: Any,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    hdr0, hdr1 = ctx.hdul[0].header, ctx.hdul[1].header
    std_sm_blf = _find_valid_smrow_blf(
        spec,
        smear_mode="standard",
        ddir=ddir,
        cache_dir=ctx.resolved_cache,
        cutout_bounds=ctx.cutout_bounds,
        cadence_match=cadence_match,
        source_mask_digest="NONE",
    )
    if std_sm_blf is None:
        if eff_smear == "standard":
            warn_fred_once()
        sm_raw = resolve_collateral_file(
            spec,
            kind="smrow",
            ddir=ddir,
            cache_dir=ctx.resolved_cache,
            offline=offline,
            s3_fs=s3_fs,
            verbose=verbose,
        )
        if eff_smear == "standard":
            sm_dst = collateral_blf_cache_path(
                ctx.blf_write_base,
                spec,
                kind="smrow",
                smear_mode="standard",
                col_stem=sm_raw.stem if ctx.tpf_parts is None else None,
            )
            std_sm_blf = _calibrate_smrow_raw_to_standard_blf(
                sm_raw,
                tv_blf,
                sm_dst,
                output=out,
                black2d_img=ctx.black2d_img,
                lin_channel=lin_ch,
                u_coeff=u_coeff,
                sci_hdr0=hdr0,
                sci_hdr1=hdr1,
                cadence_match=cadence_match,
                chunk_rows=chunk_rows,
            )
        else:
            _, _, _, sm_cad = read_collateral_headers_and_index(sm_raw)
            sm_matched, sm_idx = match_cadenceno(
                ctx.tpf_cad, sm_cad, cadence_match=cadence_match, label=f"smrow ({out})"
            )
            sm_512, sm_err_512, sm_sat_cad = _stream_calibrate_smrow_rows(
                sm_raw,
                output=out,
                black2d_img=ctx.black2d_img,
                lin_channel=lin_ch,
                u_coeff=u_coeff,
                b1d_sm_rows=b1d_all[:, 2058:2068],
                b1d_err_sm_rows=b1d_err_all[:, 2058:2068],
                n_eff_tv=n_eff_tv,
                target_matched=sm_matched,
                target_to_sm_idx=sm_idx,
                sci_hdr0=hdr0,
                sci_hdr1=hdr1,
                chunk_rows=chunk_rows,
            )
            return sm_matched, sm_512, sm_err_512, sm_sat_cad

    with fits.open(std_sm_blf, memmap=True) as sm_hdul:
        sm_hdu1 = sm_hdul[1]
        sm_cad = np.asarray(sm_hdu1.data["CADENCENO"], dtype=np.int64)
        sm_matched, sm_idx = match_cadenceno(
            ctx.tpf_cad, sm_cad, cadence_match=cadence_match, label=f"smrow ({out})"
        )
        safe_sm = np.where(sm_matched, sm_idx, 0)
        sm_512 = np.asarray(sm_hdu1.data["SMEAR"], dtype=np.float64)[safe_sm]
        if "SMEAR_ERR" in (sm_hdu1.data.names or ()):
            sm_err_512 = np.asarray(sm_hdu1.data["SMEAR_ERR"], dtype=np.float64)[safe_sm]
        else:
            sm_err_512 = np.sqrt(
                float(_unit_normal_median_variance(10))
                * ctx.crmiten_var_sci
                * (np.maximum(sm_512, 0.0) + readnoi_sci**2)
                / ctx.n_eff_sci
            )
        sm_512 = np.where(sm_matched[:, None], sm_512, np.nan)
        sm_err_512 = np.where(sm_matched[:, None], sm_err_512, np.nan)
        if "SMROW_SAT" in sm_hdul:
            sm_sat_cad = np.where(
                sm_matched[:, None],
                np.asarray(sm_hdul["SMROW_SAT"].data, dtype=bool)[safe_sm],
                False,
            )
        else:
            sm_sat_cad = np.isfinite(sm_512) & (sm_512 >= max_sm_e * (1.0 - 1e-12))
    return sm_matched, sm_512, sm_err_512, sm_sat_cad


def _load_output_collateral(
    ctx: _CalibrationContext,
    *,
    eff_smear: Literal["standard", "alternate"],
    all_outputs_have_alt_cache: bool,
    ddir: str | os.PathLike[str] | None,
    cadence_match: CadenceMatchMode,
    offline: bool,
    chunk_rows: int,
    s3_fs: Any,
    verbose: bool,
) -> _CollateralData:
    hdr0, hdr1 = ctx.hdul[0].header, ctx.hdul[1].header
    combined_matched = np.ones(ctx.n_tpf, dtype=bool)
    collat_smear_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    collat_smear_err_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    collat_sm_sat_2d = np.zeros((ctx.n_tpf, ctx.nx), dtype=bool)
    collat_glare_cad = np.zeros(ctx.n_tpf, dtype=bool)

    out_params: list[_OutputSliceParams] = []
    per_out_collat_512: dict[str, np.ndarray] = {}
    per_out_collat_err_512: dict[str, np.ndarray] = {}
    off_target_smears: list[np.ndarray] = []
    off_target_errs: list[np.ndarray] = []
    max_e_per_frame_list: list[float] = []
    warned_fred = False

    def _warn_fred_once() -> None:
        nonlocal warned_fred
        if ctx.warn_fred_on_write and not warned_fred:
            resolve_cache_dir(
                ctx.blf_write_base, env_var="MUNDEY_CACHE_DIR", strict_hpc=False, create=False
            )
            warned_fred = True

    for out in ctx.unique_outputs:
        c0, c1, sm_c0, sm_c1 = _output_slice_bounds(ctx, out)
        spec = CollateralSpec(
            ctx.sector, ctx.camera, ctx.ccd, out, ctx.cadence_kind, ctx.tpf_parts, ctx.ticid
        )
        lin_ch = load_linearity_channel(ctx.models.linearity_path, ctx.camera, ctx.ccd, out)
        u_coeff = load_undershoot_coeff(ctx.camera, ctx.ccd, out)
        gain_sci = float(hdr1[f"GAIN{out}"])
        meanblc_sci = float(hdr1[f"MEANBLC{out}"])
        readnoi_sci = float(hdr1.get(f"READNOI{out}", 8.5))
        max_sm_e = linearity_max_electrons_per_frame(lin_ch, gain_sci)
        max_e_per_frame_list.append(max_sm_e)

        tv_blf = _find_valid_tvcol_blf(spec, ddir=ddir, cache_dir=ctx.resolved_cache)
        if tv_blf is None:
            _warn_fred_once()
            tv_raw = resolve_collateral_file(
                spec,
                kind="tvcol",
                ddir=ddir,
                cache_dir=ctx.resolved_cache,
                offline=offline,
                s3_fs=s3_fs,
                verbose=verbose,
            )
            tv_dst = collateral_blf_cache_path(
                ctx.blf_write_base,
                spec,
                kind="tvcol",
                col_stem=tv_raw.stem if ctx.tpf_parts is None else None,
            )
            tv_blf = _calibrate_tvcol_raw_to_blf(
                tv_raw,
                tv_dst,
                output=out,
                black2d_img=ctx.black2d_img,
                sci_hdr0=hdr0,
                sci_hdr1=hdr1,
                chunk_rows=chunk_rows,
            )

        with fits.open(tv_blf, memmap=True) as tv_hdul:
            tv_hdu1 = tv_hdul[1]
            tv_cad = np.asarray(tv_hdu1.data["CADENCENO"], dtype=np.int64)
            tv_matched, tv_idx = match_cadenceno(
                ctx.tpf_cad, tv_cad, cadence_match=cadence_match, label=f"tvcol ({out})"
            )
            combined_matched &= tv_matched
            safe_tv = np.where(tv_matched, tv_idx, 0)
            b1d_all = np.asarray(tv_hdu1.data["1DBLACK"], dtype=np.float64)[safe_tv]
            b1d_err_all = (
                np.asarray(tv_hdu1.data["1DBLACK_ERR"], dtype=np.float64)[safe_tv]
                if "1DBLACK_ERR" in (tv_hdu1.data.names or ())
                else np.full_like(b1d_all, 0.5)
            )
            n_eff_tv = float(tv_hdu1.header.get("NEFF", ctx.n_eff_sci))

        out_params.append(
            _OutputSliceParams(
                output=out,
                c0=c0,
                c1=c1,
                sm_c0=sm_c0,
                sm_c1=sm_c1,
                lin_channel=lin_ch,
                u_coeff=u_coeff,
                gain_sci=gain_sci,
                meanblc_sci=meanblc_sci,
                readnoi_sci=readnoi_sci,
                b2d_sci=ctx.black2d_img[
                    ctx.y1_ccd0 : ctx.y1_ccd0 + ctx.ny, ctx.x1_ccd0 + c0 : ctx.x1_ccd0 + c1
                ],
                b1d_sci_rows=np.where(
                    tv_matched[:, None], b1d_all[:, ctx.y1_ccd0 : ctx.y1_ccd0 + ctx.ny], np.nan
                ),
                b1d_err_sci_rows=np.where(
                    tv_matched[:, None], b1d_err_all[:, ctx.y1_ccd0 : ctx.y1_ccd0 + ctx.ny], np.nan
                ),
                n_eff_tv=n_eff_tv,
            )
        )
        if all_outputs_have_alt_cache:
            continue

        sm_matched, sm_512, sm_err_512, sm_sat_cad = _load_output_smrow(
            ctx,
            spec,
            out=out,
            eff_smear=eff_smear,
            tv_blf=tv_blf,
            b1d_all=b1d_all,
            b1d_err_all=b1d_err_all,
            n_eff_tv=n_eff_tv,
            lin_ch=lin_ch,
            u_coeff=u_coeff,
            readnoi_sci=readnoi_sci,
            max_sm_e=max_sm_e,
            ddir=ddir,
            cadence_match=cadence_match,
            offline=offline,
            chunk_rows=chunk_rows,
            s3_fs=s3_fs,
            verbose=verbose,
            warn_fred_once=_warn_fred_once,
        )
        combined_matched &= sm_matched
        per_out_collat_512[out], per_out_collat_err_512[out] = sm_512, sm_err_512
        collat_smear_stamp[:, c0:c1] = sm_512[:, sm_c0:sm_c1]
        collat_smear_err_stamp[:, c0:c1] = sm_err_512[:, sm_c0:sm_c1]
        collat_sm_sat_2d[:, c0:c1] = sm_sat_cad[:, sm_c0:sm_c1]

        good_sm = sm_matched & ctx.quality_mask
        use_sm = (
            good_sm
            if np.any(good_sm)
            else (sm_matched if np.any(sm_matched) else np.ones(ctx.n_tpf, dtype=bool))
        )
        out_glare, sm_sat_512, sm_finite_512 = _detect_collat_glare_and_sat_512(
            sm_sat_cad, sm_512, use_sm, sm_c0, sm_c1
        )
        collat_glare_cad |= out_glare
        cols_512 = np.arange(512)
        off_mask = (
            ((cols_512 < sm_c0 - 10) | (cols_512 >= sm_c1 + 10))
            & (~sm_sat_512)
            & sm_finite_512
        )
        n_off = int(np.sum(off_mask))
        if n_off >= 8:
            sm_off_all = sm_512[:, off_mask]
            err_off_all = sm_err_512[:, off_mask]
            sat_off = sm_sat_cad[:, off_mask]
            unsat_off = (~sat_off) & np.isfinite(sm_off_all)
            has_unsat = np.any(unsat_off, axis=1)
            sm_off_use = np.where(
                has_unsat[:, None],
                np.where(unsat_off, sm_off_all, np.nan),
                sm_off_all,
            )
            err_off_use = np.where(
                has_unsat[:, None],
                np.where(unsat_off, err_off_all, np.nan),
                err_off_all,
            )
            n_off_eff = np.where(has_unsat, np.sum(unsat_off, axis=1), n_off)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                off_med = np.nanmedian(sm_off_use, axis=1)
                off_mad = 1.4826 * np.nanmedian(
                    np.abs(sm_off_use - off_med[:, None]), axis=1
                )
                se_theo = np.sqrt(_unit_normal_median_variance(n_off_eff)) * np.nanmedian(
                    err_off_use, axis=1
                )
            off_target_smears.append(off_med)
            safe_se = np.where(np.isfinite(se_theo), se_theo, 0.0)
            off_target_errs.append(np.maximum(off_mad, safe_se))

    return _CollateralData(
        out_params=out_params,
        combined_matched=combined_matched,
        collat_smear_stamp=collat_smear_stamp,
        collat_smear_err_stamp=collat_smear_err_stamp,
        collat_sm_sat_2d=collat_sm_sat_2d,
        collat_glare_cad=collat_glare_cad,
        per_out_collat_512=per_out_collat_512,
        per_out_collat_err_512=per_out_collat_err_512,
        off_target_smears=off_target_smears,
        off_target_errs=off_target_errs,
        max_e_per_frame_list=max_e_per_frame_list,
    )


def _calibrate_presmear_chunk(
    ctx: _CalibrationContext,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    t0: int,
    t1: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    m = t1 - t0
    raw_chunk = _extract_raw_cnts_chunk_f64(ctx.hdul[1], t0, t1, ctx.raw_null_val)
    e_chunk = np.full((m, ctx.ny, ctx.nx), np.nan, dtype=np.float64)
    sig_chunk = np.full((m, ctx.ny, ctx.nx), np.nan, dtype=np.float64)
    sat_chunk = np.zeros((m, ctx.ny, ctx.nx), dtype=bool)
    matched_c = combined_matched[t0:t1]

    for op in out_params:
        sci_debiased = (
            raw_chunk[:, :, op.c0 : op.c1]
            - ctx.fxdoff_sci
            + ctx.n_eff_sci * (op.meanblc_sci - op.b2d_sci)[np.newaxis, :, :]
            - (ctx.n_eff_sci / op.n_eff_tv) * op.b1d_sci_rows[t0:t1, :, np.newaxis]
        )
        e_out, sat_out, g_out = calibrate_pre_smear_e_per_frame(
            sci_debiased,
            u_coeff=op.u_coeff,
            n_eff=ctx.n_eff_sci,
            channel=op.lin_channel,
            gain=op.gain_sci,
            reverse_readout=OUTPUT_REVERSE_READOUT[op.output],
        )
        n_loc = op.c1 - op.c0
        u_mult_pix = np.full(n_loc, 1.0 / (1.0 - op.u_coeff * op.u_coeff), dtype=np.float64)
        u_mult_pix[(n_loc - 1) if OUTPUT_REVERSE_READOUT[op.output] else 0] = 1.0 / (
            (1.0 - op.u_coeff) ** 2
        )
        u_mult_b1d = 1.0 / ((1.0 - op.u_coeff) ** 2)
        shot_read_var = (
            ctx.crmiten_var_sci
            * (np.maximum(e_out, 0.0) + op.readnoi_sci * op.readnoi_sci)
            / ctx.n_eff_sci
        )
        b1d_var = ((g_out * op.b1d_err_sci_rows[t0:t1, :, np.newaxis]) / op.n_eff_tv) ** 2
        b1d_var = np.where(np.isfinite(b1d_var), b1d_var, 0.0)
        sig_out = np.sqrt(u_mult_pix[None, None, :] * shot_read_var + u_mult_b1d * b1d_var)
        e_chunk[:, :, op.c0 : op.c1] = e_out
        sig_chunk[:, :, op.c0 : op.c1] = sig_out
        sat_chunk[:, :, op.c0 : op.c1] = sat_out

    if not np.all(matched_c):
        e_chunk[~matched_c], sig_chunk[~matched_c], sat_chunk[~matched_c] = np.nan, np.nan, False
    return e_chunk, sig_chunk, sat_chunk


def _presmear_fin_and_sat_chunk(
    ctx: _CalibrationContext,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    t0: int,
    t1: int,
) -> tuple[np.ndarray, np.ndarray]:
    """Return ``(fin_chunk, sat_fin_chunk)`` without polynomial/error allocations."""
    m = t1 - t0
    matched_c = combined_matched[t0:t1]
    if not np.any(matched_c):
        empty = np.zeros((m, ctx.ny, ctx.nx), dtype=bool)
        return empty, empty.copy()

    raw_chunk = _extract_raw_cnts_chunk_f64(ctx.hdul[1], t0, t1, ctx.raw_null_val)
    fin_chunk = np.zeros((m, ctx.ny, ctx.nx), dtype=bool)
    sat_chunk = np.zeros((m, ctx.ny, ctx.nx), dtype=bool)
    for op in out_params:
        sci_debiased = (
            raw_chunk[:, :, op.c0 : op.c1]
            - ctx.fxdoff_sci
            + ctx.n_eff_sci * (op.meanblc_sci - op.b2d_sci)[np.newaxis, :, :]
            - (ctx.n_eff_sci / op.n_eff_tv) * op.b1d_sci_rows[t0:t1, :, np.newaxis]
        )
        fc, sc = _presmear_fin_and_sat_masks(
            sci_debiased,
            u_coeff=op.u_coeff,
            n_eff=ctx.n_eff_sci,
            max_domain=op.lin_channel.max_domain,
            reverse_readout=OUTPUT_REVERSE_READOUT[op.output],
        )
        fin_chunk[:, :, op.c0 : op.c1] = fc
        sat_chunk[:, :, op.c0 : op.c1] = sc

    if not np.all(matched_c):
        fin_chunk[~matched_c] = False
        sat_chunk[~matched_c] = False
    return fin_chunk, sat_chunk


def _scan_col_perimeter_counts_chunks(
    ctx: _CalibrationContext,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    chunk_rows: int,
) -> _ColPerimeterCounts:
    """Stream lightweight ``(n_tpf, nx)`` total and 2D exterior-perimeter column counts."""
    dtype = np.int16 if ctx.ny <= 30000 else np.int32
    n_fin = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    n_sat = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    l_fin = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    l_sat = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    l_in = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    r_fin = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    r_sat = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    r_in = np.zeros((ctx.n_tpf, ctx.nx), dtype=dtype)
    b_sat = np.zeros((ctx.n_tpf, ctx.nx), dtype=bool)
    t_sat = np.zeros((ctx.n_tpf, ctx.nx), dtype=bool)
    for t0 in range(0, ctx.n_tpf, chunk_rows):
        t1 = min(t0 + chunk_rows, ctx.n_tpf)
        if not np.any(combined_matched[t0:t1]):
            continue
        fin_c, sat_fin_c = _presmear_fin_and_sat_chunk(
            ctx, out_params, combined_matched, t0, t1
        )
        pc = _col_perimeter_counts(fin_c, sat_fin_c)
        n_fin[t0:t1], n_sat[t0:t1] = pc.n_fin, pc.n_sat
        l_fin[t0:t1], l_sat[t0:t1], l_in[t0:t1] = (
            pc.left_bdy_fin,
            pc.left_bdy_sat,
            pc.left_inward_sat,
        )
        r_fin[t0:t1], r_sat[t0:t1], r_in[t0:t1] = (
            pc.right_bdy_fin,
            pc.right_bdy_sat,
            pc.right_inward_sat,
        )
        b_sat[t0:t1], t_sat[t0:t1] = pc.bot_bdy_sat, pc.top_bdy_sat
    return _ColPerimeterCounts(
        n_fin=n_fin,
        n_sat=n_sat,
        left_bdy_fin=l_fin,
        left_bdy_sat=l_sat,
        left_inward_sat=l_in,
        right_bdy_fin=r_fin,
        right_bdy_sat=r_sat,
        right_inward_sat=r_in,
        bot_bdy_sat=b_sat,
        top_bdy_sat=t_sat,
    )


def _persist_alt_caches(
    ctx: _CalibrationContext,
    *,
    per_out_collat_512: dict[str, np.ndarray],
    per_out_collat_err_512: dict[str, np.ndarray],
    m_hat_stamp: np.ndarray,
    m_err_stamp: np.ndarray,
    unresolved_cols: np.ndarray,
    combined_matched: np.ndarray,
    cadence_match: CadenceMatchMode,
) -> None:
    if ctx.warn_fred_on_write:
        resolve_cache_dir(
            ctx.blf_write_base, env_var="MUNDEY_CACHE_DIR", strict_hpc=False, create=False
        )
    for out in ctx.unique_outputs:
        if out not in per_out_collat_512:
            continue
        c0, c1, sm_c0, sm_c1 = _output_slice_bounds(ctx, out)
        alt_sm_512 = per_out_collat_512[out].copy()
        alt_err_512 = per_out_collat_err_512[out].copy()
        alt_sm_512[:, sm_c0:sm_c1] = m_hat_stamp[:, c0:c1]
        alt_err_512[:, sm_c0:sm_c1] = m_err_stamp[:, c0:c1]
        alt_unres_512 = np.zeros(512, dtype=bool)
        alt_unres_512[sm_c0:sm_c1] = unresolved_cols[c0:c1]
        alt_cols_512 = _empty_record_arrays(512)
        if ctx.smear_record is not None:
            for name, arr in _record_to_arrays(ctx.smear_record).items():
                alt_cols_512[name][sm_c0:sm_c1] = arr[c0:c1]

        spec = CollateralSpec(
            ctx.sector, ctx.camera, ctx.ccd, out, ctx.cadence_kind, ctx.tpf_parts, ctx.ticid
        )
        alt_dst = collateral_blf_cache_path(
            ctx.blf_write_base,
            spec,
            kind="smrow",
            smear_mode="alternate",
            col_stem=(
                f"tess-s{ctx.sector:04d}-smrow-{ctx.camera}-{ctx.ccd}-{out.lower()}-"
                f"{int(ctx.ticid):016d}-{collateral_suffix(ctx.cadence_kind)}"
                if ctx.ticid is not None and ctx.tpf_parts is None
                else None
            ),
        )
        if _alt_blf_has_more_cadences(
            alt_dst,
            ctx.cutout_bounds,
            len(ctx.tpf_cad),
            cadence_match=cadence_match,
            source_mask_digest=ctx.srcmask_digest,
            bleed_selection=ctx.bleed_selection,
            strap_buffer_px=ctx.strap_buffer_px,
        ):
            continue
        try:
            write_smear_blf(
                alt_dst,
                time=ctx.tpf_time,
                cadenceno=ctx.tpf_cad,
                smear=alt_sm_512,
                smear_err=alt_err_512.astype(np.float32),
                unresolved_cols=alt_unres_512,
                col_matched=combined_matched,
                smear_mode="alternate",
                cutout_bounds=ctx.cutout_bounds,
                cadence_match=cadence_match,
                source_mask_digest=ctx.srcmask_digest,
                int_time=ctx.int_time,
                time_unit=ctx.time_unit,
                smear_ped=_max_smear_ped(
                    ctx.smear_ped_rate_cols[c0:c1] if ctx.smear_ped_rate_cols is not None else None
                ),
                bleed_selection=ctx.bleed_selection,
                strap_buffer_px=ctx.strap_buffer_px,
                alt_cols=alt_cols_512,
            )
        except OSError as exc:
            if exc.errno in (errno.EACCES, errno.EPERM, errno.EROFS):
                warnings.warn(
                    f"Skipping alternate smear cache write to read-only path {alt_dst}: {exc}",
                    UserWarning,
                    stacklevel=2,
                )
            else:
                raise


# Standard TESS per-cadence QUALITY bit 13 ("Scattered Light Exclude", value 4096). Glare frames
# are blanked to NaN across the whole stamp, so say why in the same column SPOC uses for it.
# The default lightkurve bitmask leaves this bit alone; "hard" and "hardest" drop the cadences.
SCATTERED_LIGHT_QUALITY_BIT: int = 4096


def flag_glare_cadences(hdu1: fits.BinTableHDU, glare_cad: np.ndarray | None) -> int:
    """OR ``SCATTERED_LIGHT_QUALITY_BIT`` into ``QUALITY`` on glare-blanked cadences.

    Returns the number of cadences flagged. Does nothing if the table has no ``QUALITY`` column.
    """
    if glare_cad is None or not np.any(glare_cad) or "QUALITY" not in (hdu1.data.names or ()):
        return 0
    quality = np.asarray(hdu1.data["QUALITY"])
    quality[glare_cad] |= quality.dtype.type(SCATTERED_LIGHT_QUALITY_BIT)
    hdu1.data["QUALITY"] = quality
    return int(np.sum(glare_cad))


def _write_calibrated_chunk(
    hdu1: fits.BinTableHDU,
    *,
    t0: int,
    t1: int,
    e_chunk: np.ndarray,
    sig_chunk: np.ndarray,
    m_hat_c: np.ndarray,
    cal_smear_err_c: np.ndarray,
    denom_rate: np.ndarray,
    matched_c: np.ndarray,
    transient_mask_c: np.ndarray | None = None,
) -> None:
    cal_flux = (e_chunk - m_hat_c[:, np.newaxis, :]) / denom_rate
    cal_flux_err = np.hypot(sig_chunk / denom_rate, cal_smear_err_c[:, np.newaxis, :])
    if transient_mask_c is not None and np.any(transient_mask_c):
        cal_flux = np.where(transient_mask_c, np.nan, cal_flux)
        cal_flux_err = np.where(transient_mask_c, np.nan, cal_flux_err)
    if not np.all(matched_c):
        cal_flux[~matched_c], cal_flux_err[~matched_c] = np.nan, np.nan
    hdu1.data["FLUX"][t0:t1] = cal_flux.astype(np.float32)
    if "FLUX_ERR" in (hdu1.data.names or ()):
        hdu1.data["FLUX_ERR"][t0:t1] = cal_flux_err.astype(np.float32)


SMEAR_COLS_EXTNAME: str = "SMEAR_COLS"


def write_smear_columns_extension(
    hdul: fits.HDUList, record: SmearColumnRecord, cols_1based: np.ndarray
) -> None:
    """Write (or replace) the ``SMEAR_COLS`` extension: one row per stamp column.

    ``SMEARSRC`` is 0 collateral, 1 alternate (science-frame estimate), 2 unresolved (fallback
    value, also flagged in ``PIXEL_QUALITY``), -1 no data. ``SMEAR_USED`` and ``SMEAR_COLLAT``
    are the sector-median smear used and measured collateral smear [e-/s]; ``SMEAR_PED`` the
    static flank-clamp pedestal RMS [e-/s]; ``SMEAR_CHK`` / ``SMEAR_CHKRMS`` the median and
    scatter of the far-row consistency check (independent estimate minus smear used) [e-/s];
    ``ANCH_L`` / ``ANCH_R`` the nearest anchor CCD columns of an estimated column.
    """
    arrays = _record_to_arrays(record)
    cols = [fits.Column(name="COLUMN", format="J", array=np.asarray(cols_1based, dtype=np.int32))]
    for name, fmt, unit in ALT_COLS_FIELDS:
        cols.append(fits.Column(name=name, format=fmt, unit=unit or None, array=arrays[name]))
    ext = fits.BinTableHDU.from_columns(fits.ColDefs(cols), name=SMEAR_COLS_EXTNAME)
    if SMEAR_COLS_EXTNAME in hdul:
        hdul[SMEAR_COLS_EXTNAME] = ext
    else:
        hdul.append(ext)


def _finalize_calibrated_hdulist(
    ctx: _CalibrationContext,
    *,
    cal_smear_err: np.ndarray,
    pq_out: np.ndarray,
    eff_smear: str,
    cadence_match: CadenceMatchMode,
    n_missing: int,
    target_obj: Any,
    glare_cad: np.ndarray | None = None,
) -> None:
    hdul = ctx.hdul
    flag_glare_cadences(hdul[1], glare_cad)
    col_names = hdul[1].data.names or ()
    if "FLUX_BKG" in col_names:
        hdul[1].data["FLUX_BKG"] = np.float32(0.0)
    if "FLUX_BKG_ERR" in col_names:
        hdul[1].data["FLUX_BKG_ERR"] = np.float32(0.0)

    append_smear_err_column(hdul, cal_smear_err.astype(np.float32))
    write_pixel_quality(hdul, pq_out)
    write_mundey_provenance(
        target_obj if target_obj is not None else hdul,
        bkgsub=False,
        smear_mode=eff_smear,
    )
    hdul[0].header["CADMATCH"] = (cadence_match, "Collateral cadence pairing mode")
    hdul[0].header["CADMISS"] = (int(n_missing), "Unmatched TPF cadences masked to NaN")
    hdul[0].header["STRAPBUF"] = (
        int(ctx.strap_buffer_px),
        "Strap flag buffer, columns each side",
    )
    if eff_smear == "alternate":
        hdul[0].header["SMEARPED"] = (
            round(_max_smear_ped(ctx.smear_ped_rate_cols), 4),
            "Static flank-clamp smear pedestal sys [e-/s]",
        )
        hdul[0].header["SMEARSEL"] = (ctx.bleed_selection, "Columns estimated: legacy|collateral")
        if ctx.smear_record is not None:
            write_smear_columns_extension(hdul, ctx.smear_record, ctx.cols_1based)
    if target_obj is not None:
        meta_dict = getattr(getattr(target_obj, "meta", None), "_dict", None)
        if isinstance(meta_dict, dict):
            meta_dict["CADMATCH"] = cadence_match
            meta_dict["CADMISS"] = int(n_missing)
            meta_dict["STRAPBUF"] = int(ctx.strap_buffer_px)


def _scan_pass1_bloom(
    ctx: _CalibrationContext,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    good_cad: np.ndarray,
    collat_smear_stamp: np.ndarray,
    collat_sm_sat_2d: np.ndarray,
    collat_glare_cad: np.ndarray,
    chunk_rows: int,
) -> tuple[
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    np.ndarray,
    tuple[np.ndarray, np.ndarray, np.ndarray] | None,
]:
    """Stream chunks to identify wide-field glare cadences, ``raw_sat_2d``, & 2D bloom stats."""
    sat_count_2d = np.zeros((ctx.ny, ctx.nx), dtype=np.int64)
    fin_count_2d = np.zeros((ctx.ny, ctx.nx), dtype=np.int64)
    any_fin_all_2d = np.zeros((ctx.ny, ctx.nx), dtype=bool)
    w_sum = np.zeros((ctx.ny, ctx.nx), dtype=np.float64)
    w_num = np.zeros((ctx.ny, ctx.nx), dtype=np.float64)
    n_pix_2d = np.zeros((ctx.ny, ctx.nx), dtype=np.int64)
    min_z_2d = np.full((ctx.ny, ctx.nx), np.inf, dtype=np.float64)
    single_chunk_cache: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None

    if ctx.n_tpf <= chunk_rows:
        e_all, sig_all, sat_all = _calibrate_presmear_chunk(
            ctx, out_params, combined_matched, 0, ctx.n_tpf
        )
        single_chunk_cache = (e_all, sig_all, sat_all)
        fin_all = np.isfinite(e_all)
        sat_fin_all = sat_all & fin_all
        any_fin_all_2d = np.any(fin_all, axis=0)
        wide_glare_cad = _refine_wide_glare_cadences(
            _col_perimeter_counts(fin_all, sat_fin_all), collat_glare_cad, good_cad
        )
        clean_good = good_cad & (~wide_glare_cad)
        if np.any(clean_good):
            fin_g = fin_all[clean_good]
            sat_g = sat_fin_all[clean_good]
            sm_sat_g = collat_sm_sat_2d[clean_good]
            fin_count_2d = np.sum(fin_g, axis=0)
            sat_count_2d = np.sum(sat_g, axis=0)
            sub_g = e_all[clean_good] - collat_smear_stamp[clean_good, None, :]
            sig_g = sig_all[clean_good]
            val_g = np.isfinite(sub_g) & np.isfinite(sig_g) & (~sat_g) & (~sm_sat_g[:, None, :])
            sig_safe = np.maximum(np.where(val_g, sig_g, 1.0), 1e-6)
            wg = np.where(val_g, 1.0 / (sig_safe * sig_safe), 0.0)
            w_sum = np.sum(wg, axis=0)
            w_num = np.sum(np.where(val_g, wg * sub_g, 0.0), axis=0)
            n_pix_2d = np.sum(val_g, axis=0)
            z_g = np.where(val_g, sub_g / sig_safe, np.inf)
            min_z_2d = np.min(z_g, axis=0)
    else:
        perim_counts = _scan_col_perimeter_counts_chunks(
            ctx, out_params, combined_matched, chunk_rows
        )
        wide_glare_cad = _refine_wide_glare_cadences(perim_counts, collat_glare_cad, good_cad)
        clean_good = good_cad & (~wide_glare_cad)
        for t0 in range(0, ctx.n_tpf, chunk_rows):
            t1 = min(t0 + chunk_rows, ctx.n_tpf)
            gc_clean = clean_good[t0:t1]
            if not np.any(gc_clean):
                if not np.all(any_fin_all_2d) and np.any(combined_matched[t0:t1]):
                    fin_c, _ = _presmear_fin_and_sat_chunk(
                        ctx, out_params, combined_matched, t0, t1
                    )
                    any_fin_all_2d |= np.any(fin_c, axis=0)
                continue
            e_c, sig_c, sat_c = _calibrate_presmear_chunk(
                ctx, out_params, combined_matched, t0, t1
            )
            fin_c = np.isfinite(e_c)
            sat_fin_c = sat_c & fin_c
            any_fin_all_2d |= np.any(fin_c, axis=0)

            fin_g = fin_c[gc_clean]
            sat_g = sat_fin_c[gc_clean]
            sm_sat_g = collat_sm_sat_2d[t0:t1][gc_clean]
            fin_count_2d += np.sum(fin_g, axis=0)
            sat_count_2d += np.sum(sat_g, axis=0)
            sub_g = e_c[gc_clean] - collat_smear_stamp[t0:t1][gc_clean, None, :]
            sig_g = sig_c[gc_clean]
            val_g = (
                np.isfinite(sub_g)
                & np.isfinite(sig_g)
                & (~sat_g)
                & (~sm_sat_g[:, None, :])
            )
            sig_safe = np.maximum(np.where(val_g, sig_g, 1.0), 1e-6)
            wg = np.where(val_g, 1.0 / (sig_safe * sig_safe), 0.0)
            w_sum += np.sum(wg, axis=0)
            w_num += np.sum(np.where(val_g, wg * sub_g, 0.0), axis=0)
            n_pix_2d += np.sum(val_g, axis=0)
            z_g = np.where(val_g, sub_g / sig_safe, np.inf)
            min_z_2d = np.minimum(min_z_2d, np.min(z_g, axis=0))

    any_finite_2d = (fin_count_2d > 0) if np.any(fin_count_2d > 0) else any_fin_all_2d
    raw_sat_2d = _recurrent_connected_raw_sat_2d(sat_count_2d, fin_count_2d)
    sat_bleed_2d = _build_sat_bleed_mask_from_raw_sat(raw_sat_2d, ctx.col_outputs)
    collat_sm_sat_cols = _recurrent_sm_sat_cols(
        collat_sm_sat_2d,
        collat_smear_stamp,
        clean_good,
        raw_sat_2d=raw_sat_2d,
        upper_ccd=(ctx.y1_ccd0 + ctx.ny >= 2048),
    )
    clean_rows_2d = _build_clean_rows_2d(
        raw_sat_2d, sat_bleed_2d, ctx.source_mask_2d, finite_mask_2d=any_finite_2d
    )
    col_has_bloom = _eval_bloom_from_stats(w_num, w_sum, n_pix_2d, min_z_2d, clean_rows_2d)
    return (
        raw_sat_2d,
        sat_bleed_2d,
        collat_sm_sat_cols,
        col_has_bloom,
        wide_glare_cad,
        any_finite_2d,
        single_chunk_cache,
    )


def _run_cold_alternate_pass(
    ctx: _CalibrationContext,
    *,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    good_cad: np.ndarray,
    collat_smear_stamp: np.ndarray,
    collat_smear_err_stamp: np.ndarray,
    collat_sm_sat_2d: np.ndarray,
    collat_sm_sat_cols: np.ndarray,
    wide_glare_cad: np.ndarray,
    off_target_smears: list[np.ndarray],
    off_target_errs: list[np.ndarray],
    max_e_per_frame_list: list[float],
    raw_sat_2d: np.ndarray,
    sat_bleed_2d: np.ndarray,
    col_has_bloom: np.ndarray,
    any_finite_2d: np.ndarray,
    single_chunk_cache: tuple[np.ndarray, np.ndarray, np.ndarray] | None,
    denom_rate: np.ndarray,
    smear_rate_denom: np.ndarray,
    chunk_rows: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
    if off_target_smears:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            off_sm_vec: np.ndarray | None = np.nanmean(np.vstack(off_target_smears), axis=0)
            off_err_vec: np.ndarray | None = np.nanmean(np.vstack(off_target_errs), axis=0)
    else:
        off_sm_vec, off_err_vec = None, None

    alt_cfg = AlternateSmearConfig(
        row0_1based=ctx.row0_1based,
        row_smear_weight=_frame_transfer_row_weight(ctx.hdul[0].header, ctx.hdul[1].header),
        saturation_limit=float(np.mean(max_e_per_frame_list)) if max_e_per_frame_list else None,
        bleed_selection=ctx.bleed_selection,
    )
    c_bleed_mask = select_contaminated_columns(
        sci_sat_cols=np.any(raw_sat_2d, axis=0),
        collat_sm_sat_cols=collat_sm_sat_cols,
        bloom_cols=col_has_bloom,
        config=alt_cfg,
    )
    # Static flank-clamp pedestal RMS per column [e-/frame]; chunk-wise sector medians merge by max.
    ped_rms = np.zeros(ctx.nx, dtype=np.float64)
    chunk_ped = np.zeros(ctx.nx, dtype=np.float64)
    # Per-column record inputs: far-row consistency check [e-/frame] and nearest anchor columns.
    check_all = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    anchors_all = np.full((ctx.nx, 2), -1, dtype=np.int64)
    chunk_anchors = np.full((ctx.nx, 2), -1, dtype=np.int64)
    good_clean = good_cad & (~wide_glare_cad)

    if single_chunk_cache is not None:
        e_all, sig_all, sat_all = single_chunk_cache
        trans_all = _build_transient_sci_mask_chunk(
            sat_all & np.isfinite(e_all), raw_sat_2d, ctx.col_outputs, wide_glare_cad
        )
        e_masked = np.where(trans_all, np.nan, e_all) if np.any(trans_all) else e_all
        m_hat_stamp, m_err_stamp, unresolved_cols, _ = _estimate_alternate_smear_stamp(
            sci_pre_smear=e_masked,
            sci_sigma_pre=sig_all,
            flat_2d=ctx.flat_cutout,
            collat_smear_stamp=collat_smear_stamp,
            collat_smear_err_stamp=collat_smear_err_stamp,
            collat_sm_sat_cols=collat_sm_sat_cols,
            off_target_smear=off_sm_vec,
            off_target_smear_err=off_err_vec,
            raw_sat_2d=raw_sat_2d,
            sat_bleed_2d=sat_bleed_2d,
            strap_col_mask=ctx.strap_col_mask,
            source_mask_2d=ctx.source_mask_2d,
            config=alt_cfg,
            good_cad_mask=good_cad & (~wide_glare_cad),
            precomputed_bleed_mask=c_bleed_mask,
            finite_mask_2d=any_finite_2d,
            collat_sm_sat_2d=collat_sm_sat_2d,
            pedestal_rms_out=ped_rms,
            consistency_out=check_all,
            anchors_out=anchors_all,
        )
        ctx.smear_ped_rate_cols = ped_rms / smear_rate_denom[0]
        ctx.smear_record = build_smear_column_record(
            m_used=m_hat_stamp,
            collat=collat_smear_stamp,
            c_bleed_mask=c_bleed_mask,
            unresolved_cols=unresolved_cols,
            cad_fin=np.any(np.isfinite(e_masked), axis=1),
            good_cad=good_clean,
            col_has_fin=any_finite_2d.any(axis=0),
            pedestal_rate=ctx.smear_ped_rate_cols,
            consistency=check_all,
            anchors=anchors_all,
            rate_denom=smear_rate_denom[0],
            cols_1based=ctx.cols_1based,
        )
        if np.any(wide_glare_cad):
            m_hat_stamp[wide_glare_cad, :] = np.nan
            m_err_stamp[wide_glare_cad, :] = np.nan
        cal_smear_err = m_err_stamp / smear_rate_denom
        if not np.all(combined_matched):
            cal_smear_err[~combined_matched] = np.nan
        _write_calibrated_chunk(
            ctx.hdul[1],
            t0=0,
            t1=ctx.n_tpf,
            e_chunk=e_masked,
            sig_chunk=sig_all,
            m_hat_c=m_hat_stamp,
            cal_smear_err_c=cal_smear_err,
            denom_rate=denom_rate,
            matched_c=combined_matched,
            transient_mask_c=trans_all,
        )
        return m_hat_stamp, m_err_stamp, cal_smear_err, unresolved_cols

    m_hat_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    m_err_stamp = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    cal_smear_err = np.full((ctx.n_tpf, ctx.nx), np.nan, dtype=np.float64)
    cad_fin_all = np.zeros((ctx.n_tpf, ctx.nx), dtype=bool)
    max_abs_e = 1.0
    has_any_clean_sector = bool(np.any(good_cad & (~wide_glare_cad)))
    n_clean_fin_col = np.zeros(ctx.nx, dtype=np.int64)
    n_clean_bridged_col = np.zeros(ctx.nx, dtype=np.int64)
    n_any_fin_col = np.zeros(ctx.nx, dtype=np.int64)
    n_any_bridged_col = np.zeros(ctx.nx, dtype=np.int64)
    for t0 in range(0, ctx.n_tpf, chunk_rows):
        t1 = min(t0 + chunk_rows, ctx.n_tpf)
        e_c, sig_c, sat_c = _calibrate_presmear_chunk(ctx, out_params, combined_matched, t0, t1)
        glare_c = wide_glare_cad[t0:t1]
        clean_c = good_cad[t0:t1] & (~glare_c)
        trans_c = _build_transient_sci_mask_chunk(
            sat_c & np.isfinite(e_c), raw_sat_2d, ctx.col_outputs, glare_c
        )
        e_masked_c = np.where(trans_c, np.nan, e_c) if np.any(trans_c) else e_c
        if alt_cfg.saturation_limit is None:
            fin_vals = e_masked_c[np.isfinite(e_masked_c)]
            if fin_vals.size > 0:
                max_abs_e = max(max_abs_e, float(np.max(np.abs(fin_vals))))
        mh_c, me_c, _, _ = _estimate_alternate_smear_stamp(
            sci_pre_smear=e_masked_c,
            sci_sigma_pre=sig_c,
            flat_2d=ctx.flat_cutout,
            collat_smear_stamp=collat_smear_stamp[t0:t1],
            collat_smear_err_stamp=collat_smear_err_stamp[t0:t1],
            collat_sm_sat_cols=collat_sm_sat_cols,
            off_target_smear=off_sm_vec[t0:t1] if off_sm_vec is not None else None,
            off_target_smear_err=off_err_vec[t0:t1] if off_err_vec is not None else None,
            raw_sat_2d=raw_sat_2d,
            sat_bleed_2d=sat_bleed_2d,
            strap_col_mask=ctx.strap_col_mask,
            source_mask_2d=ctx.source_mask_2d,
            config=alt_cfg,
            good_cad_mask=clean_c,
            precomputed_bleed_mask=c_bleed_mask,
            finite_mask_2d=any_finite_2d,
            collat_sm_sat_2d=collat_sm_sat_2d[t0:t1],
            apply_unresolved_fallback=False,
            pedestal_rms_out=chunk_ped,
            consistency_out=check_all[t0:t1],
            anchors_out=chunk_anchors,
        )
        ped_rms = np.maximum(ped_rms, chunk_ped)
        anchors_all = np.where(anchors_all < 0, chunk_anchors, anchors_all)
        if np.any(glare_c):
            mh_c[glare_c, :] = np.nan
            me_c[glare_c, :] = np.nan
        m_hat_stamp[t0:t1], m_err_stamp[t0:t1] = mh_c, me_c
        cad_fin_c = np.any(np.isfinite(e_masked_c), axis=1)
        cad_fin_all[t0:t1] = cad_fin_c
        bridged_c = c_bleed_mask[None, :] & np.isfinite(mh_c)
        if np.any(cad_fin_c):
            n_any_fin_col += np.sum(cad_fin_c, axis=0)
            n_any_bridged_col += np.sum(cad_fin_c & bridged_c, axis=0)
        if np.any(clean_c):
            n_clean_fin_col += np.sum(cad_fin_c[clean_c], axis=0)
            n_clean_bridged_col += np.sum(cad_fin_c[clean_c] & bridged_c[clean_c], axis=0)
        cse_c = me_c / smear_rate_denom
        if not np.all(combined_matched[t0:t1]):
            cse_c[~combined_matched[t0:t1]] = np.nan
        cal_smear_err[t0:t1] = cse_c
        _write_calibrated_chunk(
            ctx.hdul[1],
            t0=t0,
            t1=t1,
            e_chunk=e_masked_c,
            sig_chunk=sig_c,
            m_hat_c=mh_c,
            cal_smear_err_c=cse_c,
            denom_rate=denom_rate,
            matched_c=combined_matched[t0:t1],
            transient_mask_c=trans_c,
        )

    ctx.smear_ped_rate_cols = ped_rms / smear_rate_denom[0]

    # Stamp SMEAR_UNRESOLVED whenever a bleed column is unbridged on > 20% of its clean
    # non-glare finite cadences (5 * bridged < 4 * fin), matching single-chunk runs across
    # all chunk_rows sizes and backfilling unresolved columns uniformly across all chunks.
    unres_per_col = np.where(
        has_any_clean_sector & (n_clean_fin_col > 0),
        (5 * n_clean_bridged_col) < (4 * n_clean_fin_col),
        (n_any_fin_col > 0) & ((5 * n_any_bridged_col) < (4 * n_any_fin_col)),
    )
    unresolved_cols = c_bleed_mask & unres_per_col

    if np.any(unresolved_cols):
        sat_lim = alt_cfg.saturation_limit
        sat_scale = (
            float(sat_lim)
            if (sat_lim is not None and np.isfinite(sat_lim) and sat_lim > 0.0)
            else max_abs_e
        )
        unres_smear_scale = (
            float(TESS_PARALLEL_SHIFTS) * float(alt_cfg.row_smear_weight) * sat_scale
        )
        _populate_unresolved_smear_fallback(
            m_hat=m_hat_stamp,
            m_err=m_err_stamp,
            unresolved_col_mask=unresolved_cols,
            finite_cad_2d=cad_fin_all & (~wide_glare_cad)[:, None],
            off_target_smear=off_sm_vec,
            off_target_smear_err=off_err_vec,
            unres_smear_scale=unres_smear_scale,
        )
        cal_smear_err = m_err_stamp / smear_rate_denom
        if not np.all(combined_matched):
            cal_smear_err[~combined_matched] = np.nan
        if np.any(wide_glare_cad):
            cal_smear_err[wide_glare_cad, :] = np.nan
        for t0 in range(0, ctx.n_tpf, chunk_rows):
            t1 = min(t0 + chunk_rows, ctx.n_tpf)
            e_c, sig_c, sat_c = _calibrate_presmear_chunk(
                ctx, out_params, combined_matched, t0, t1
            )
            glare_c = wide_glare_cad[t0:t1]
            trans_c = _build_transient_sci_mask_chunk(
                sat_c & np.isfinite(e_c), raw_sat_2d, ctx.col_outputs, glare_c
            )
            e_masked_c = np.where(trans_c, np.nan, e_c) if np.any(trans_c) else e_c
            _write_calibrated_chunk(
                ctx.hdul[1],
                t0=t0,
                t1=t1,
                e_chunk=e_masked_c,
                sig_chunk=sig_c,
                m_hat_c=m_hat_stamp[t0:t1],
                cal_smear_err_c=cal_smear_err[t0:t1],
                denom_rate=denom_rate,
                matched_c=combined_matched[t0:t1],
                transient_mask_c=trans_c,
            )

    ctx.smear_record = build_smear_column_record(
        m_used=m_hat_stamp,
        collat=collat_smear_stamp,
        c_bleed_mask=c_bleed_mask,
        unresolved_cols=unresolved_cols,
        cad_fin=cad_fin_all,
        good_cad=good_clean,
        col_has_fin=any_finite_2d.any(axis=0),
        pedestal_rate=ctx.smear_ped_rate_cols,
        consistency=check_all,
        anchors=anchors_all,
        rate_denom=smear_rate_denom[0],
        cols_1based=ctx.cols_1based,
    )
    return m_hat_stamp, m_err_stamp, cal_smear_err, unresolved_cols


def _apply_fixed_smear_chunks(
    ctx: _CalibrationContext,
    out_params: list[_OutputSliceParams],
    combined_matched: np.ndarray,
    m_hat_stamp: np.ndarray,
    m_err_stamp: np.ndarray,
    denom_rate: np.ndarray,
    smear_rate_denom: np.ndarray,
    chunk_rows: int,
    *,
    good_cad: np.ndarray | None = None,
    raw_sat_2d_known: np.ndarray | None = None,
    wide_glare_known: np.ndarray | None = None,
    collat_glare_cad: np.ndarray | None = None,
    collat_sm_sat_2d: np.ndarray | None = None,
    collat_smear_stamp: np.ndarray | None = None,
    collat_sm_sat_cols: np.ndarray | None = None,
    single_chunk_cache: tuple[np.ndarray, np.ndarray, np.ndarray] | None = None,
) -> tuple[np.ndarray, np.ndarray | None, np.ndarray]:
    """Apply a fixed smear; return ``(SMEAR_ERR, raw_sat_2d or None, wide_glare_cad)``."""
    cal_smear_err = m_err_stamp / smear_rate_denom
    if not np.all(combined_matched):
        cal_smear_err[~combined_matched] = np.nan

    if raw_sat_2d_known is not None and wide_glare_known is not None:
        if np.any(wide_glare_known):
            cal_smear_err[wide_glare_known, :] = np.nan
        if collat_sm_sat_2d is not None and collat_sm_sat_cols is not None:
            trans_sm_all = collat_sm_sat_2d & (~collat_sm_sat_cols)[None, :]
            if np.any(trans_sm_all):
                cal_smear_err[trans_sm_all] = np.nan
        else:
            trans_sm_all = None

        for t0 in range(0, ctx.n_tpf, chunk_rows):
            t1 = min(t0 + chunk_rows, ctx.n_tpf)
            if single_chunk_cache is not None:
                e_c, sig_c, sat_c = single_chunk_cache
            else:
                e_c, sig_c, sat_c = _calibrate_presmear_chunk(
                    ctx, out_params, combined_matched, t0, t1
                )
            trans_c = _build_transient_sci_mask_chunk(
                sat_c & np.isfinite(e_c),
                raw_sat_2d_known,
                ctx.col_outputs,
                wide_glare_known[t0:t1],
            )
            if trans_sm_all is not None and np.any(trans_sm_all[t0:t1]):
                trans_c = trans_c | trans_sm_all[t0:t1, None, :]
            _write_calibrated_chunk(
                ctx.hdul[1],
                t0=t0,
                t1=t1,
                e_chunk=e_c,
                sig_chunk=sig_c,
                m_hat_c=m_hat_stamp[t0:t1],
                cal_smear_err_c=cal_smear_err[t0:t1],
                denom_rate=denom_rate,
                matched_c=combined_matched[t0:t1],
                transient_mask_c=trans_c,
            )
        return cal_smear_err, raw_sat_2d_known, wide_glare_known

    eff_good = good_cad if good_cad is not None else combined_matched
    eff_cglare = (
        collat_glare_cad if collat_glare_cad is not None else np.zeros(ctx.n_tpf, dtype=bool)
    )

    if ctx.n_tpf <= chunk_rows:
        if single_chunk_cache is not None:
            e_c, sig_c, sat_c = single_chunk_cache
        else:
            e_c, sig_c, sat_c = _calibrate_presmear_chunk(
                ctx, out_params, combined_matched, 0, ctx.n_tpf
            )
        fin_c = np.isfinite(e_c)
        sat_fin_c = sat_c & fin_c
        wide_glare_cad = _refine_wide_glare_cadences(
            _col_perimeter_counts(fin_c, sat_fin_c), eff_cglare, eff_good
        )
        clean_good = eff_good & (~wide_glare_cad)
        if good_cad is not None and np.any(clean_good):
            raw_sat_2d = _recurrent_connected_raw_sat_2d(
                np.sum(sat_fin_c[clean_good], axis=0),
                np.sum(fin_c[clean_good], axis=0),
            )
        else:
            raw_sat_2d = np.zeros((ctx.ny, ctx.nx), dtype=bool)

        if np.any(wide_glare_cad):
            cal_smear_err[wide_glare_cad, :] = np.nan

        trans_c = _build_transient_sci_mask_chunk(
            sat_fin_c, raw_sat_2d, ctx.col_outputs, wide_glare_cad
        )
        if collat_sm_sat_2d is not None and collat_smear_stamp is not None:
            sm_cols = _recurrent_sm_sat_cols(
                collat_sm_sat_2d,
                collat_smear_stamp,
                clean_good,
                raw_sat_2d=raw_sat_2d,
                upper_ccd=(ctx.y1_ccd0 + ctx.ny >= 2048),
            )
            trans_sm = collat_sm_sat_2d & (~sm_cols)[None, :]
            if np.any(trans_sm):
                cal_smear_err[trans_sm] = np.nan
                trans_c = trans_c | trans_sm[:, None, :]

        _write_calibrated_chunk(
            ctx.hdul[1],
            t0=0,
            t1=ctx.n_tpf,
            e_chunk=e_c,
            sig_chunk=sig_c,
            m_hat_c=m_hat_stamp,
            cal_smear_err_c=cal_smear_err,
            denom_rate=denom_rate,
            matched_c=combined_matched,
            transient_mask_c=trans_c,
        )
        return cal_smear_err, (raw_sat_2d if good_cad is not None else None), wide_glare_cad

    perim_all = _scan_col_perimeter_counts_chunks(ctx, out_params, combined_matched, chunk_rows)
    wide_glare_cad = _refine_wide_glare_cadences(perim_all, eff_cglare, eff_good)
    clean_good = eff_good & (~wide_glare_cad)

    if good_cad is not None and np.any(clean_good):
        sat_count_2d = np.zeros((ctx.ny, ctx.nx), dtype=np.int64)
        fin_count_2d = np.zeros((ctx.ny, ctx.nx), dtype=np.int64)
        for t0 in range(0, ctx.n_tpf, chunk_rows):
            t1 = min(t0 + chunk_rows, ctx.n_tpf)
            gc_clean = clean_good[t0:t1]
            if not np.any(gc_clean):
                continue
            fin_c, sat_fin_c = _presmear_fin_and_sat_chunk(
                ctx, out_params, combined_matched, t0, t1
            )
            fin_count_2d += np.sum(fin_c[gc_clean], axis=0)
            sat_count_2d += np.sum(sat_fin_c[gc_clean], axis=0)
        raw_sat_2d = _recurrent_connected_raw_sat_2d(sat_count_2d, fin_count_2d)
    else:
        raw_sat_2d = np.zeros((ctx.ny, ctx.nx), dtype=bool)

    if np.any(wide_glare_cad):
        cal_smear_err[wide_glare_cad, :] = np.nan

    if collat_sm_sat_2d is not None and collat_smear_stamp is not None:
        sm_cols = _recurrent_sm_sat_cols(
            collat_sm_sat_2d,
            collat_smear_stamp,
            clean_good,
            raw_sat_2d=raw_sat_2d,
            upper_ccd=(ctx.y1_ccd0 + ctx.ny >= 2048),
        )
        trans_sm_all_mc: np.ndarray | None = collat_sm_sat_2d & (~sm_cols)[None, :]
        if np.any(trans_sm_all_mc):
            cal_smear_err[trans_sm_all_mc] = np.nan
    else:
        trans_sm_all_mc = None

    for t0 in range(0, ctx.n_tpf, chunk_rows):
        t1 = min(t0 + chunk_rows, ctx.n_tpf)
        e_c, sig_c, sat_c = _calibrate_presmear_chunk(ctx, out_params, combined_matched, t0, t1)
        trans_c = _build_transient_sci_mask_chunk(
            sat_c & np.isfinite(e_c), raw_sat_2d, ctx.col_outputs, wide_glare_cad[t0:t1]
        )
        if trans_sm_all_mc is not None and np.any(trans_sm_all_mc[t0:t1]):
            trans_c = trans_c | trans_sm_all_mc[t0:t1, None, :]
        _write_calibrated_chunk(
            ctx.hdul[1],
            t0=t0,
            t1=t1,
            e_chunk=e_c,
            sig_chunk=sig_c,
            m_hat_c=m_hat_stamp[t0:t1],
            cal_smear_err_c=cal_smear_err[t0:t1],
            denom_rate=denom_rate,
            matched_c=combined_matched[t0:t1],
            transient_mask_c=trans_c,
        )

    return cal_smear_err, (raw_sat_2d if good_cad is not None else None), wide_glare_cad


def _recalibrate_hdulist_inplace(
    hdul: fits.HDUList,
    *,
    source_path: Path | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
    ddir: str | os.PathLike[str] | None = None,
    smear: SmearMode = "automatic",
    cadence_match: CadenceMatchMode = "cadenceno",
    missing_cadence: MissingCadenceMode = "nan",
    offline: bool = False,
    strict_hpc: bool = False,
    chunk_rows: int = DEFAULT_CHUNK_ROWS,
    s3_fs: Any = None,
    verbose: bool = False,
    quality_bitmask: Any = "default",
    target_obj: Any = None,
    strap_buffer_px: int = 2,
) -> None:
    """Execute the chunked v2.0 calibration pipeline on ``hdul`` in place."""
    if smear not in _SMEAR_MODES:
        raise ValueError(
            f"Invalid smear mode {smear!r}; expected 'automatic', 'standard', 'alternate', "
            "or 'alternate_collateral'."
        )
    if cadence_match not in ("cadenceno", "positional"):
        raise ValueError(
            f"Invalid cadence_match={cadence_match!r}; expected 'cadenceno' or 'positional'."
        )
    if missing_cadence not in ("nan", "error"):
        raise ValueError(
            f"Invalid missing_cadence={missing_cadence!r}; expected 'nan' or 'error'."
        )
    strap_buffer_px = _validate_strap_buffer_px(strap_buffer_px)

    ctx = _resolve_calibration_context(
        hdul,
        source_path=source_path,
        cache_dir=cache_dir,
        ddir=ddir,
        offline=offline,
        strict_hpc=strict_hpc,
        s3_fs=s3_fs,
        verbose=verbose,
        quality_bitmask=quality_bitmask,
        target_obj=target_obj,
        strap_buffer_px=strap_buffer_px,
    )
    defer_auto_smear = (smear == "automatic") and (ctx.y1_ccd0 + ctx.ny < 2048)
    eff_smear: Literal["standard", "alternate"] = (
        ("alternate" if (ctx.y1_ccd0 + ctx.ny >= 2048) else "standard")
        if smear == "automatic"
        else ("alternate" if smear == "alternate_collateral" else smear)  # type: ignore[assignment]
    )
    ctx.bleed_selection = _bleed_selection_for(smear)
    if verbose:
        print(
            f"Recalibrating Sector {ctx.sector} Camera {ctx.camera} CCD {ctx.ccd} "
            f"Outputs {list(ctx.unique_outputs)} "
            f"(smear={smear if defer_auto_smear else eff_smear!r}, cadence={ctx.cadence_kind!r})"
        )

    all_outputs_have_alt_cache = False
    alt_sm_stamp = np.empty((0, 0), dtype=np.float64)
    alt_err_stamp = np.empty((0, 0), dtype=np.float64)
    alt_unres_cols = np.zeros(ctx.nx, dtype=bool)
    alt_matched = np.ones(ctx.n_tpf, dtype=bool)
    if eff_smear == "alternate":
        all_outputs_have_alt_cache, alt_sm_stamp, alt_err_stamp, alt_unres_cols, alt_matched = (
            _try_load_alt_caches(ctx, ddir=ddir, cadence_match=cadence_match)
        )

    collat = _load_output_collateral(
        ctx,
        eff_smear=eff_smear,
        all_outputs_have_alt_cache=all_outputs_have_alt_cache,
        ddir=ddir,
        cadence_match=cadence_match,
        offline=offline,
        chunk_rows=chunk_rows,
        s3_fs=s3_fs,
        verbose=verbose,
    )
    combined_matched = (
        collat.combined_matched & alt_matched
        if all_outputs_have_alt_cache
        else collat.combined_matched
    )

    n_missing = _enforce_missing_cadence_policy(
        ctx.tpf_cad, combined_matched, missing_cadence=missing_cadence
    )
    good_cad = combined_matched & ctx.quality_mask
    if not np.any(good_cad):
        good_cad = combined_matched

    safe_flat = np.where(
        np.isfinite(ctx.flat_cutout) & (ctx.flat_cutout > 0.0), ctx.flat_cutout, np.nan
    )
    denom_rate = safe_flat[np.newaxis, :, :] * ctx.int_time
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        col_mean_flat = np.nanmean(safe_flat, axis=0)
    col_mean_flat = np.where(np.isfinite(col_mean_flat) & (col_mean_flat > 0.0), col_mean_flat, 1.0)
    smear_rate_denom = col_mean_flat[np.newaxis, :] * ctx.int_time

    pq_out = np.zeros((ctx.ny, ctx.nx), dtype=np.uint16)
    pq_out[:, ctx.strap_col_mask] |= np.uint16(PixelQuality.STRAP_COL)
    pq_out[ctx.source_mask_2d] |= np.uint16(PixelQuality.SOURCE_MASK)

    if (eff_smear == "standard" and not defer_auto_smear) or all_outputs_have_alt_cache:
        m_hat_stamp = alt_sm_stamp if all_outputs_have_alt_cache else collat.collat_smear_stamp
        m_err_stamp = alt_err_stamp if all_outputs_have_alt_cache else collat.collat_smear_err_stamp
        warm_cglare = (
            collat.collat_glare_cad
            | (combined_matched & np.all(~np.isfinite(alt_sm_stamp), axis=1))
            if (all_outputs_have_alt_cache and alt_sm_stamp.size > 0)
            else collat.collat_glare_cad
        )
        cal_smear_err, raw_sat_2d, fixed_glare_cad = _apply_fixed_smear_chunks(
            ctx,
            collat.out_params,
            combined_matched,
            m_hat_stamp,
            m_err_stamp,
            denom_rate,
            smear_rate_denom,
            chunk_rows,
            good_cad=good_cad,
            collat_glare_cad=warm_cglare,
            collat_sm_sat_2d=None if all_outputs_have_alt_cache else collat.collat_sm_sat_2d,
            collat_smear_stamp=None if all_outputs_have_alt_cache else collat.collat_smear_stamp,
        )
        assert raw_sat_2d is not None
        pq_out[_build_sat_bleed_mask_from_raw_sat(raw_sat_2d, ctx.col_outputs)] |= np.uint16(
            PixelQuality.SAT_BLEED
        )
        if all_outputs_have_alt_cache:
            pq_out[:, alt_unres_cols] |= np.uint16(PixelQuality.SMEAR_UNRESOLVED)
        _finalize_calibrated_hdulist(
            ctx,
            cal_smear_err=cal_smear_err,
            pq_out=pq_out,
            eff_smear=eff_smear,
            cadence_match=cadence_match,
            n_missing=n_missing,
            target_obj=target_obj,
            glare_cad=fixed_glare_cad,
        )
        return

    (
        raw_sat_2d,
        sat_bleed_2d,
        collat_sm_sat_cols,
        col_has_bloom,
        wide_glare_cad,
        any_finite_2d,
        single_chunk_cache,
    ) = _scan_pass1_bloom(
        ctx,
        collat.out_params,
        combined_matched,
        good_cad,
        collat.collat_smear_stamp,
        collat.collat_sm_sat_2d,
        collat.collat_glare_cad,
        chunk_rows,
    )
    pq_out[sat_bleed_2d] |= np.uint16(PixelQuality.SAT_BLEED)

    # Deferred smear="automatic": NEVER trigger on ordinary science raw_sat_2d!
    if defer_auto_smear and (
        (ctx.y1_ccd0 + ctx.ny >= 2048)
        or bool(np.any(collat_sm_sat_cols))
        or bool(np.any(col_has_bloom))
    ):
        eff_smear = "alternate"
        hit, alt_sm_stamp, alt_err_stamp, alt_unres_cols, alt_matched = _try_load_alt_caches(
            ctx, ddir=ddir, cadence_match=cadence_match
        )
        if hit:
            all_outputs_have_alt_cache = True
            new_combined = combined_matched & alt_matched
            if not np.array_equal(new_combined, combined_matched):
                combined_matched = new_combined
                n_missing = _enforce_missing_cadence_policy(
                    ctx.tpf_cad, combined_matched, missing_cadence=missing_cadence
                )

    if eff_smear == "standard" or all_outputs_have_alt_cache:
        m_hat_stamp = alt_sm_stamp if all_outputs_have_alt_cache else collat.collat_smear_stamp
        m_err_stamp = alt_err_stamp if all_outputs_have_alt_cache else collat.collat_smear_err_stamp
        if all_outputs_have_alt_cache:
            pq_out[:, alt_unres_cols] |= np.uint16(PixelQuality.SMEAR_UNRESOLVED)
        cal_smear_err, _, _ = _apply_fixed_smear_chunks(
            ctx,
            collat.out_params,
            combined_matched,
            m_hat_stamp,
            m_err_stamp,
            denom_rate,
            smear_rate_denom,
            chunk_rows,
            raw_sat_2d_known=raw_sat_2d,
            wide_glare_known=wide_glare_cad,
            collat_sm_sat_2d=None if all_outputs_have_alt_cache else collat.collat_sm_sat_2d,
            collat_sm_sat_cols=None if all_outputs_have_alt_cache else collat_sm_sat_cols,
            single_chunk_cache=single_chunk_cache,
        )
    else:
        m_hat_stamp, m_err_stamp, cal_smear_err, unresolved_cols = _run_cold_alternate_pass(
            ctx,
            out_params=collat.out_params,
            combined_matched=combined_matched,
            good_cad=good_cad,
            collat_smear_stamp=collat.collat_smear_stamp,
            collat_smear_err_stamp=collat.collat_smear_err_stamp,
            collat_sm_sat_2d=collat.collat_sm_sat_2d,
            collat_sm_sat_cols=collat_sm_sat_cols,
            wide_glare_cad=wide_glare_cad,
            off_target_smears=collat.off_target_smears,
            off_target_errs=collat.off_target_errs,
            max_e_per_frame_list=collat.max_e_per_frame_list,
            raw_sat_2d=raw_sat_2d,
            sat_bleed_2d=sat_bleed_2d,
            col_has_bloom=col_has_bloom,
            any_finite_2d=any_finite_2d,
            single_chunk_cache=single_chunk_cache,
            denom_rate=denom_rate,
            smear_rate_denom=smear_rate_denom,
            chunk_rows=chunk_rows,
        )
        pq_out[:, unresolved_cols] |= np.uint16(PixelQuality.SMEAR_UNRESOLVED)
        _persist_alt_caches(
            ctx,
            per_out_collat_512=collat.per_out_collat_512,
            per_out_collat_err_512=collat.per_out_collat_err_512,
            m_hat_stamp=m_hat_stamp,
            m_err_stamp=m_err_stamp,
            unresolved_cols=unresolved_cols,
            combined_matched=combined_matched,
            cadence_match=cadence_match,
        )

    _finalize_calibrated_hdulist(
        ctx,
        cal_smear_err=cal_smear_err,
        pq_out=pq_out,
        eff_smear=eff_smear,
        cadence_match=cadence_match,
        n_missing=n_missing,
        target_obj=target_obj,
        glare_cad=wide_glare_cad,
    )


def _clone_input_tpf(
    tpf: str | os.PathLike[str] | lk.TargetPixelFile,
) -> tuple[fits.HDUList, Path | None, Any]:
    if isinstance(tpf, str | os.PathLike):
        src_path = Path(tpf).expanduser()
        with fits.open(src_path, mode="readonly", memmap=False) as src_hdul:
            return fits.HDUList([h.copy() for h in src_hdul]), src_path, "default"
    if hasattr(tpf, "hdu") and isinstance(tpf.hdu, fits.HDUList):
        hdul = fits.HDUList([h.copy() for h in tpf.hdu])
        raw_path = getattr(tpf, "path", None)
        src_path = (
            Path(raw_path).expanduser()
            if isinstance(raw_path, str | os.PathLike) and os.fspath(raw_path)
            else None
        )
        qmask = getattr(tpf, "quality_bitmask", _MISSING)
        return hdul, src_path, ("default" if qmask is _MISSING else qmask)
    raise TypeError(f"Expected file path or lightkurve.TargetPixelFile, got {type(tpf)!r}.")


def recalibrate_tpf(
    tpf: str | os.PathLike[str] | lk.TargetPixelFile,
    *,
    config: CalibrationConfig | None = None,
    cache_dir: str | os.PathLike[str] | None = None,
    ddir: str | os.PathLike[str] | None = None,
    smear: SmearMode | None = None,
    cadence_match: CadenceMatchMode | None = None,
    missing_cadence: MissingCadenceMode | None = None,
    offline: bool | None = None,
    strict_hpc: bool | None = None,
    chunk_rows: int | None = None,
    verbose: bool | None = None,
    strap_buffer_px: int | None = None,
) -> lk.TargetPixelFile:
    """Recalibrate a TESS Target Pixel File from ``RAW_CNTS`` under ``HALOCVER = 1``.

    Persistent (``>= 15%`` duty-cycle), intermittent (saturated on at least
    ``MIN_SAT_CADENCES_STATIC_MASK`` = 3 non-glare quality-passing cadences), 1D vertically
    core-connected (``sat_count >= 2`` along the same CCD column), and 1-pixel core-shoulder
    (``>= 5%`` duty-cycle) stellar full-well bleed pixels remain finite (clamped to
    ``linearity.xml`` ``max_domain``) and are flagged on every cadence in the 2D
    ``PIXEL_QUALITY`` extension under ``PixelQuality.SAT_BLEED`` (including ``±1``-row vertical
    spill and the 1-pixel same-output downstream serial LDE undershoot neighbour). Saturation
    events on fewer cadences (cosmic rays) are dilated per cadence with the same kernel and
    masked to ``NaN`` in ``FLUX`` and ``FLUX_ERR``; full-height and partial-height 2D
    exterior-perimeter wide-field glare cadences mask ``FLUX``, ``FLUX_ERR``, and ``SMEAR_ERR``
    to ``NaN`` across the entire frame and set the standard TESS scattered-light bit
    (``SCATTERED_LIGHT_QUALITY_BIT`` = 4096) in the per-cadence ``QUALITY`` column.
    Sparse SPOC ``RAW_CNTS == -1`` pixels remain ``NaN`` without poisoning ``smear="alternate"``
    flank bridging, and unanchored bleed columns always stamp ``PixelQuality.SMEAR_UNRESOLVED``.

    ``smear="alternate_collateral"`` runs the alternate estimator only on columns whose collateral
    smear is itself saturated or flagged (plus ``collateral_margin_cols`` neighbours); all other
    columns keep their measured collateral smear exactly. ``smear="automatic"`` uses this same
    collateral-first selection whenever it resolves to the alternate estimator
    (``AUTOMATIC_BLEED_SELECTION``); ``smear="alternate"`` keeps the older, broader selection
    (saturated science pixels, saturated collateral smear, or a bloom detection). Whenever the
    alternate estimator ran, the product carries a ``SMEAR_COLS`` extension with the per-column
    record (see :func:`write_smear_columns_extension`).
    """
    cfg = config if config is not None else CalibrationConfig()
    hdul, src_path, quality_bitmask = _clone_input_tpf(tpf)
    _recalibrate_hdulist_inplace(
        hdul,
        source_path=src_path,
        cache_dir=cache_dir if cache_dir is not None else cfg.cache_dir,
        ddir=ddir if ddir is not None else cfg.ddir,
        smear=smear if smear is not None else cfg.smear,
        cadence_match=cadence_match if cadence_match is not None else cfg.cadence_match,
        missing_cadence=missing_cadence if missing_cadence is not None else cfg.missing_cadence,
        offline=offline if offline is not None else cfg.offline,
        strict_hpc=strict_hpc if strict_hpc is not None else cfg.strict_hpc,
        chunk_rows=chunk_rows if chunk_rows is not None else cfg.chunk_rows,
        verbose=verbose if verbose is not None else cfg.verbose,
        quality_bitmask=quality_bitmask,
        strap_buffer_px=(
            strap_buffer_px if strap_buffer_px is not None else cfg.strap_buffer_px
        ),
    )
    out_tpf = lk.TessTargetPixelFile(hdul, quality_bitmask=quality_bitmask)
    if src_path is not None and hasattr(out_tpf, "path"):
        out_tpf.path = str(src_path)
    return out_tpf


def desmear_calibrated_cutout(
    tpf: str | os.PathLike[str] | lk.TargetPixelFile,
    *,
    saturation_flux_threshold: float = 1.0e5,
    verbose: bool = False,
    strap_buffer_px: int = 2,
) -> lk.TargetPixelFile:
    """Repair collateral-bleed smear corruption on calibrated FFI cutouts (e.g. ``TessCut``).

    Persistent (``>= 15%`` duty-cycle), intermittent (>= ``MIN_SAT_CADENCES_STATIC_MASK`` = 3
    cadences), 1D vertically core-connected (``sat_count >= 2`` along the same CCD column), and
    1-pixel core-shoulder (``>= 5%`` duty-cycle) pixels exceeding ``saturation_flux_threshold``
    on non-glare quality-passing cadences are flagged in ``PIXEL_QUALITY`` under
    ``PixelQuality.SAT_BLEED`` (with ``±1``-row vertical and downstream LDE neighbour
    dilation). Rarer localized saturation events are dilated per cadence and masked to ``NaN``
    in ``FLUX`` and ``FLUX_ERR``, while full-height and partial-height 2D exterior-perimeter
    wide-field glare cadences mask ``FLUX``, ``FLUX_ERR``, and ``SMEAR_ERR`` to ``NaN`` across
    the entire frame and set ``SCATTERED_LIGHT_QUALITY_BIT`` in ``QUALITY``.
    """
    hdul, src_path, quality_bitmask = _clone_input_tpf(tpf)
    strap_buffer_px = _validate_strap_buffer_px(strap_buffer_px)
    hdr0, hdu1, hdr2 = hdul[0].header, hdul[1], hdul[2].header
    hdr1 = hdu1.header

    names = hdu1.data.names or ()
    if "FLUX" not in names:
        raise ValueError("Cutout HDU[1] lacks a 'FLUX' column.")

    flux_in = np.asarray(hdu1.data["FLUX"], dtype=np.float64)
    n_tpf, ny, nx = flux_in.shape
    quality_mask = _compute_quality_mask(hdu1, quality_bitmask=quality_bitmask)

    bkgsub_hdr = hdr0.get("BKGSUB", hdr1.get("BKGSUB", None))
    backapp_hdr = bool(hdr1.get("BACKAPP", hdr0.get("BACKAPP", False)))
    has_bkg_col = "FLUX_BKG" in names
    if has_bkg_col:
        bkg_arr = np.asarray(hdu1.data["FLUX_BKG"], dtype=np.float64)
        bkg_has_finite = bool(np.any(np.isfinite(bkg_arr)))
        bkg_nonzero = bool(np.any(np.isfinite(bkg_arr) & (bkg_arr != 0.0)))
    else:
        bkg_arr = np.zeros_like(flux_in)
        bkg_has_finite, bkg_nonzero = False, False

    bkg_unrestorable = (not has_bkg_col) or (has_bkg_col and not bkg_has_finite)
    should_restore_bkg = bkg_nonzero and (
        (bkgsub_hdr is True) or (bkgsub_hdr is None and backapp_hdr)
    )
    preserve_bkgsub = (
        not should_restore_bkg
        and bkg_unrestorable
        and ((bkgsub_hdr is True) or (bkgsub_hdr is None and backapp_hdr))
    )
    if should_restore_bkg:
        u_in = flux_in + np.where(np.isfinite(bkg_arr), bkg_arr, 0.0)
    else:
        u_in = flux_in.copy()

    if "FLUX_ERR" in names:
        err_in = np.asarray(hdu1.data["FLUX_ERR"], dtype=np.float64)
        if should_restore_bkg and "FLUX_BKG_ERR" in names:
            berr = np.where(
                np.isfinite(hdu1.data["FLUX_BKG_ERR"]),
                np.asarray(hdu1.data["FLUX_BKG_ERR"], dtype=np.float64),
                0.0,
            )
            sigma_in = np.sqrt(np.maximum(err_in * err_in - berr * berr, 1e-6))
        else:
            sigma_in = np.where(np.isfinite(err_in) & (err_in > 0.0), err_in, 1.0)
    else:
        sigma_in = np.sqrt(
            np.maximum(np.abs(u_in), 1.0) / _effective_exposure_seconds(hdr0, hdr1)
        )

    col0_1based, row0_1based = _stamp_ccd_origin_1based(hdr1, hdr2, default=(45, 1))
    _sync_stamp_ccd_origin(hdr1, hdr2, col0_1based, row0_1based)
    cols_1based = np.arange(col0_1based, col0_1based + nx, dtype=np.int64)
    if np.all((cols_1based >= 45) & (cols_1based <= 2092)):
        col_outputs = tuple(output_for_rawx_col(int(c)) for c in cols_1based)
        strap_col_mask = strap_mask_for_rawx_columns(cols_1based, buffer_px=strap_buffer_px)
    else:
        col_outputs = tuple("A" for _ in range(nx))
        strap_col_mask = np.zeros(nx, dtype=bool)

    existing_pq = (
        np.asarray(hdul[PIXEL_QUALITY_EXTNAME].data, dtype=np.uint16)
        if PIXEL_QUALITY_EXTNAME in hdul
        else np.zeros((ny, nx), dtype=np.uint16)
    )
    source_mask_2d = (existing_pq & int(PixelQuality.SOURCE_MASK)) != 0

    good_cad = quality_mask if np.any(quality_mask) else np.ones(n_tpf, dtype=bool)
    fin_all_cut = np.isfinite(u_in)
    sci_sat_3d = fin_all_cut & (u_in > float(saturation_flux_threshold))
    wide_glare_cut = _refine_wide_glare_cadences(
        _col_perimeter_counts(fin_all_cut, sci_sat_3d),
        np.zeros(n_tpf, dtype=bool),
        good_cad,
    )
    clean_good_cut = good_cad & (~wide_glare_cut)
    any_fin_cut = (
        np.any(fin_all_cut[clean_good_cut], axis=0)
        if np.any(clean_good_cut)
        else np.any(fin_all_cut, axis=0)
    )
    if not np.any(any_fin_cut):
        any_fin_cut = np.any(fin_all_cut, axis=0)
    if np.any(clean_good_cut):
        raw_sat_2d = _recurrent_connected_raw_sat_2d(
            np.sum(sci_sat_3d[clean_good_cut], axis=0),
            np.sum(fin_all_cut[clean_good_cut], axis=0),
        ) | ((existing_pq & int(PixelQuality.SAT_BLEED)) != 0)
    else:
        raw_sat_2d = (existing_pq & int(PixelQuality.SAT_BLEED)) != 0
    sat_bleed_2d = _build_sat_bleed_mask_from_raw_sat(raw_sat_2d, col_outputs) | raw_sat_2d
    trans_cut = _build_transient_sci_mask_chunk(
        sci_sat_3d, raw_sat_2d, col_outputs, wide_glare_cut
    )
    u_masked = np.where(trans_cut, np.nan, u_in) if np.any(trans_cut) else u_in
    bloom_cube = (
        (np.where(trans_cut, np.nan, flux_in) if np.any(trans_cut) else flux_in)
        if should_restore_bkg
        else None
    )

    if verbose:
        print(f"Desmearing calibrated cutout of shape {(n_tpf, ny, nx)}")

    cutout_ped_rms = np.zeros(nx, dtype=np.float64)
    delta_m, delta_m_err, unresolved_cols, zero_floor_clamped = _estimate_alternate_smear_stamp(
        sci_pre_smear=u_masked,
        sci_sigma_pre=sigma_in,
        flat_2d=np.ones((ny, nx), dtype=np.float64),
        collat_smear_stamp=None,
        collat_smear_err_stamp=None,
        collat_sm_sat_cols=None,
        off_target_smear=None,
        off_target_smear_err=None,
        raw_sat_2d=raw_sat_2d,
        sat_bleed_2d=sat_bleed_2d,
        strap_col_mask=strap_col_mask,
        source_mask_2d=source_mask_2d,
        config=AlternateSmearConfig(
            row0_1based=row0_1based,
            row_smear_weight=_frame_transfer_row_weight(hdr0, hdr1),
            saturation_limit=float(saturation_flux_threshold),
        ),
        bloom_detect_cube=bloom_cube,
        good_cad_mask=clean_good_cut,
        finite_mask_2d=any_fin_cut,
        pedestal_rms_out=cutout_ped_rms,
    )

    effective_bkgsub = preserve_bkgsub
    if zero_floor_clamped and not preserve_bkgsub:
        warnings.warn(
            "All cutout columns are bloomed with no collateral data or FLUX_BKG reference; "
            "a uniform sky pedestal is degenerate with uniform smear bloom, so the output "
            "floor has been zero-referenced (stamping BKGSUB=True).",
            UserWarning,
            stacklevel=2,
        )
        effective_bkgsub = True

    pq_out = np.zeros((ny, nx), dtype=np.uint16)
    pq_out[:, strap_col_mask] |= np.uint16(PixelQuality.STRAP_COL)
    pq_out[sat_bleed_2d] |= np.uint16(PixelQuality.SAT_BLEED)
    pq_out[:, unresolved_cols] |= np.uint16(PixelQuality.SMEAR_UNRESOLVED)
    pq_out[source_mask_2d] |= np.uint16(PixelQuality.SOURCE_MASK)

    flux_out = u_masked - delta_m[:, np.newaxis, :]
    flux_err_out = np.hypot(sigma_in, delta_m_err[:, np.newaxis, :])
    if np.any(trans_cut):
        flux_out = np.where(trans_cut, np.nan, flux_out)
        flux_err_out = np.where(trans_cut, np.nan, flux_err_out)
    if np.any(wide_glare_cut):
        delta_m_err[wide_glare_cut, :] = np.nan
    finite_cad = np.any(np.isfinite(u_in), axis=(1, 2))
    if not np.all(finite_cad):
        flux_out[~finite_cad], flux_err_out[~finite_cad], delta_m_err[~finite_cad] = (
            np.nan,
            np.nan,
            np.nan,
        )

    hdul[1].data["FLUX"] = flux_out.astype(np.float32)
    if "FLUX_ERR" in names:
        hdul[1].data["FLUX_ERR"] = flux_err_out.astype(np.float32)
    if not effective_bkgsub:
        if "FLUX_BKG" in names:
            hdul[1].data["FLUX_BKG"] = np.float32(0.0)
        if "FLUX_BKG_ERR" in names:
            hdul[1].data["FLUX_BKG_ERR"] = np.float32(0.0)

    flag_glare_cadences(hdul[1], wide_glare_cut)
    append_smear_err_column(hdul, delta_m_err.astype(np.float32))
    write_pixel_quality(hdul, pq_out)
    write_mundey_provenance(hdul, bkgsub=effective_bkgsub, smear_mode="cutout")
    hdul[0].header["CADMATCH"] = ("none", "Collateral cadence pairing mode")
    hdul[0].header["CADMISS"] = (0, "Unmatched TPF cadences masked to NaN")
    hdul[0].header["STRAPBUF"] = (
        int(strap_buffer_px),
        "Strap flag buffer, columns each side",
    )
    hdul[0].header["SMEARPED"] = (
        round(_max_smear_ped(cutout_ped_rms), 4),
        "Static flank-clamp smear pedestal sys [e-/s]",
    )

    out_tpf = lk.TessTargetPixelFile(hdul, quality_bitmask=quality_bitmask)
    if src_path is not None and hasattr(out_tpf, "path"):
        out_tpf.path = str(src_path)
    return out_tpf
