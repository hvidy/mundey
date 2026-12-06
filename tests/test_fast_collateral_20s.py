"""Unit, regression, and performance tests for 20-second sparse PIXELLIST collateral."""

from __future__ import annotations

import time
from pathlib import Path

import jax
import numpy as np
import pytest
from astropy.io import fits

from conftest import (
    _get_cached_black2d,
    _true_1dblack_profile,
    build_synthetic_tess_tpf,
)
from mundey.archive import iter_collateral_chunks
from mundey.calibration import (
    OUTPUT_BOUNDS_0BASED,
    fit_onedblack_legendre,
    prefetch_collateral,
    recalibrate_tpf,
)

_TVCS_1BASED = {"A": 2093, "B": 2104, "C": 2115, "D": 2126}
_SCCS_1BASED = {"A": 45, "B": 557, "C": 1069, "D": 1581}
_FAST_SMEAR_ROWS_1BASED = np.array([2061, 2065, 2068], dtype=np.int64)


def _rewrite_collateral_as_sparse_20s_pixellist(
    col_dir: Path,
    *,
    sector: int,
    camera: int,
    ccd: int,
    output: str,
    sci_rows_1based: np.ndarray,
    sm_cols_1based: np.ndarray,
    tv_col_offsets: tuple[int, ...] = (2, 6, 10),
    sm_rows_1based: np.ndarray = _FAST_SMEAR_ROWS_1BASED,
    tv_noise_sigma: float = 0.0,
    seed: int = 99,
) -> tuple[Path, Path]:
    """Convert dense synthetic ``-a_fast-col.fits`` files into SPOC 1D + ``PIXELLIST`` format."""
    out_u = output.upper()
    out_l = out_u.lower()
    tv_matches = sorted(
        col_dir.glob(f"*-s{sector:04d}-tvcol-{camera}-{ccd}-{out_l}-*-a_fast-col.fits")
    )
    sm_matches = sorted(
        col_dir.glob(f"*-s{sector:04d}-smrow-{camera}-{ccd}-{out_l}-*-a_fast-col.fits")
    )
    assert len(tv_matches) == 1 and len(sm_matches) == 1
    tv_path, sm_path = tv_matches[0], sm_matches[0]

    # Re-synthesize clean TVCOL values on cols [2, 6, 10] without the 2-min col 0..2/10 ramp
    # (SPOC 20-s selects [2, 6, 10] specifically for 1D-black fitting after 2D-black subtraction).
    rng = np.random.default_rng(seed)
    with fits.open(tv_path) as hdul:
        hdr0 = hdul[0].header.copy()
        hdr1 = hdul[1].header.copy()
        tv_time = np.asarray(hdul[1].data["TIME"], dtype=np.float64)
        tv_cad = np.asarray(hdul[1].data["CADENCENO"], dtype=np.int32)
        tv_dense_orig = np.asarray(hdul[1].data["TVCOL_RAW"], dtype=np.int32)

    # Use col 6 from the dense fixture as the clean baseline for [2, 6, 10] (preserving exact
    # injected 1D-black + 2D-black + FXDOFF - N_eff * MEANBLC) adjusted for per-col 2D black!
    meanblc_all = {"A": 6812, "B": 6724, "C": 6753, "D": 6433}
    black2d_full, _ = _get_cached_black2d(meanblc_all)
    n_eff = float(hdr1["NUM_FRM"])
    fxdoff = float(hdr1["FXDOFF"])
    meanblc = float(hdr1[f"MEANBLC{out_u}"])
    _, _, tx1, tx2 = OUTPUT_BOUNDS_0BASED[out_u]
    b2d_tv = black2d_full[:, tx1:tx2]
    all_rows_0 = np.arange(2078, dtype=int)
    b1d_true = _true_1dblack_profile(out_u, all_rows_0)[None, :, None]
    tv_clean_full = np.broadcast_to(
        b1d_true + n_eff * (b2d_tv[None, :, :] - meanblc) + fxdoff,
        tv_dense_orig.shape,
    ).copy()
    if tv_noise_sigma > 0.0:
        tv_clean_full += rng.normal(0.0, tv_noise_sigma, size=tv_dense_orig.shape)
    tv_clean_int = np.round(tv_clean_full).astype(np.int32)

    tv_rows_all = np.concatenate([sci_rows_1based, sm_rows_1based])
    tv_cols_1b = np.array([_TVCS_1BASED[out_u] + off for off in tv_col_offsets], dtype=np.int64)
    p_row_tv = np.repeat(tv_rows_all, len(tv_cols_1b))
    p_col_tv = np.tile(tv_cols_1b, len(tv_rows_all))
    n_pix_tv = len(p_row_tv)
    r_idx_tv = p_row_tv - 1
    c_idx_tv = p_col_tv - _TVCS_1BASED[out_u]
    tv_sparse = tv_clean_int[:, r_idx_tv, c_idx_tv]

    hdr0["CCD_OUT"] = out_u
    tv_hdu1 = fits.BinTableHDU.from_columns(
        fits.ColDefs(
            [
                fits.Column(name="TIME", format="D", unit="BJD - 2457000, days", array=tv_time),
                fits.Column(name="CADENCENO", format="J", array=tv_cad),
                fits.Column(
                    name="TVCOL_RAW",
                    format=f"{n_pix_tv}J",
                    null=-1,
                    dim=f"({n_pix_tv})",
                    array=tv_sparse,
                ),
            ]
        ),
        name=f"TVCOL_{camera}_{ccd}_{out_u}",
    )
    hdr_keys = (
        "NUM_FRM",
        "INT_TIME",
        "FXDOFF",
        f"MEANBLC{out_u}",
        f"GAIN{out_u}",
        f"READNOI{out_u}",
    )
    for key in hdr_keys:
        if key in hdr1:
            tv_hdu1.header[key] = hdr1[key]
    tv_hdu1.header["CCD_OUT"] = out_u
    tv_hdu1.header[f"TVCS{out_u}"] = _TVCS_1BASED[out_u]
    tv_hdu1.header[f"SCCS{out_u}"] = _SCCS_1BASED[out_u]
    tv_hdu1.header["SMROWS"] = 2059
    tv_hdu1.header["BFROWS"] = 2049

    tv_pix_hdu = fits.BinTableHDU.from_columns(
        fits.ColDefs(
            [
                fits.Column(name="PIXELCOL", format="I", array=p_col_tv.astype(np.int16)),
                fits.Column(name="PIXELROW", format="I", array=p_row_tv.astype(np.int16)),
            ]
        ),
        name=f"TVCOLPIXELLIST_{camera}_{ccd}_{out_u}",
    )
    fits.HDUList([fits.PrimaryHDU(header=hdr0), tv_hdu1, tv_pix_hdu]).writeto(
        tv_path, overwrite=True
    )

    # Rewrite SMROW as sparse 1D + SMROWPIXELLIST (preserving exact synthetic smear physics)
    with fits.open(sm_path) as hdul:
        sm_hdr0 = hdul[0].header.copy()
        sm_hdr1 = hdul[1].header.copy()
        sm_time = np.asarray(hdul[1].data["TIME"], dtype=np.float64)
        sm_cad = np.asarray(hdul[1].data["CADENCENO"], dtype=np.int32)
        sm_dense = np.asarray(hdul[1].data["SMROW_RAW"], dtype=np.int32)

    p_row_sm = np.repeat(sm_rows_1based, len(sm_cols_1based))
    p_col_sm = np.tile(sm_cols_1based, len(sm_rows_1based))
    n_pix_sm = len(p_row_sm)
    r_idx_sm = p_row_sm - 2059
    c_idx_sm = p_col_sm - _SCCS_1BASED[out_u]
    sm_sparse = sm_dense[:, r_idx_sm, c_idx_sm]

    sm_hdr0["CCD_OUT"] = out_u
    sm_hdu1 = fits.BinTableHDU.from_columns(
        fits.ColDefs(
            [
                fits.Column(name="TIME", format="D", unit="BJD - 2457000, days", array=sm_time),
                fits.Column(name="CADENCENO", format="J", array=sm_cad),
                fits.Column(
                    name="SMROW_RAW",
                    format=f"{n_pix_sm}J",
                    null=-1,
                    dim=f"({n_pix_sm})",
                    array=sm_sparse,
                ),
            ]
        ),
        name=f"SMROW_{camera}_{ccd}_{out_u}",
    )
    for key in hdr_keys:
        if key in sm_hdr1:
            sm_hdu1.header[key] = sm_hdr1[key]
    sm_hdu1.header["CCD_OUT"] = out_u
    sm_hdu1.header[f"TVCS{out_u}"] = _TVCS_1BASED[out_u]
    sm_hdu1.header[f"SCCS{out_u}"] = _SCCS_1BASED[out_u]
    sm_hdu1.header["SMROWS"] = 2059
    sm_hdu1.header["BFROWS"] = 2049

    sm_pix_hdu = fits.BinTableHDU.from_columns(
        fits.ColDefs(
            [
                fits.Column(name="PIXELCOL", format="I", array=p_col_sm.astype(np.int16)),
                fits.Column(name="PIXELROW", format="I", array=p_row_sm.astype(np.int16)),
            ]
        ),
        name=f"SMROWPIXELLIST_{camera}_{ccd}_{out_u}",
    )
    fits.HDUList([fits.PrimaryHDU(header=sm_hdr0), sm_hdu1, sm_pix_hdu]).writeto(
        sm_path, overwrite=True
    )
    return tv_path, sm_path


# ---------------------------------------------------------------------------
# 1. Sparse PIXELLIST scatter tests in iter_collateral_chunks
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("output", ["A", "B", "C", "D"])
def test_iter_collateral_chunks_scatters_sparse_pixellist_all_outputs(
    tmp_path: Path, output: str
) -> None:
    """iter_collateral_chunks scatters 1D PIXELLIST TVCOL/SMROW across outputs A..D."""
    n_cad = 14
    tv_cols = np.array([_TVCS_1BASED[output] + off for off in (2, 6, 10)], dtype=np.int16)
    tv_rows = np.array([14, 15, 16, 100, 101, 2061, 2065, 2068], dtype=np.int16)
    p_row_tv = np.repeat(tv_rows, len(tv_cols))
    p_col_tv = np.tile(tv_cols, len(tv_rows))
    n_pix_tv = len(p_row_tv)
    vals_tv = (np.arange(n_cad * n_pix_tv, dtype=np.int32).reshape(n_cad, n_pix_tv) + 500)
    vals_tv[3, 5] = -1  # TNULL sentinel

    tv_path = tmp_path / f"tv_{output}.fits"
    hdu1_tv = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="TIME", format="D", array=np.arange(n_cad, dtype=np.float64)),
            fits.Column(
                name="CADENCENO", format="J", array=2000 + np.arange(n_cad, dtype=np.int32)
            ),
            fits.Column(
                name="TVCOL_RAW",
                format=f"{n_pix_tv}J",
                null=-1,
                dim=f"({n_pix_tv})",
                array=vals_tv,
            ),
        ],
        name=f"TVCOL_1_1_{output}",
    )
    # Omit CCD_OUT on B and omit HDU name suffix on D to exercise all 3 output-inference paths!
    if output in ("A", "C"):
        hdu1_tv.header["CCD_OUT"] = output
    if output == "D":
        hdu1_tv.name = "COLLATERAL"
    pix_tv = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="PIXELCOL", format="I", array=p_col_tv),
            fits.Column(name="PIXELROW", format="I", array=p_row_tv),
        ],
        name="PIXLIST_FALLBACK" if output == "D" else f"TVCOLPIXELLIST_1_1_{output}",
    )
    fits.HDUList([fits.PrimaryHDU(), hdu1_tv, pix_tv]).writeto(tv_path, overwrite=True)

    chunks = list(iter_collateral_chunks(tv_path, "TVCOL_RAW", chunk_rows=6))
    assert [(c[0], c[1]) for c in chunks] == [(0, 6), (6, 12), (12, 14)]
    dense_tv = np.concatenate([c[4] for c in chunks], axis=0)
    assert dense_tv.shape == (n_cad, 2078, 11)
    assert dense_tv.dtype == np.float64
    assert np.isnan(dense_tv[3, int(p_row_tv[5] - 1), int(p_col_tv[5] - _TVCS_1BASED[output])])
    # Untelemetered pixels must be NaN
    assert np.all(np.isnan(dense_tv[:, :, 0]))
    assert np.all(np.isnan(dense_tv[:, 0, :]))
    # Telemetered non-sentinel pixels match exactly
    r_idx = p_row_tv - 1
    c_idx = p_col_tv - _TVCS_1BASED[output]
    expected = vals_tv.astype(np.float64)
    expected[3, 5] = np.nan
    np.testing.assert_allclose(dense_tv[:, r_idx, c_idx], expected, equal_nan=True)

    # Also test SMROW_RAW sparse scatter for this output
    sm_cols = np.arange(_SCCS_1BASED[output] + 10, _SCCS_1BASED[output] + 25, dtype=np.int16)
    p_row_sm = np.repeat(_FAST_SMEAR_ROWS_1BASED.astype(np.int16), len(sm_cols))
    p_col_sm = np.tile(sm_cols, len(_FAST_SMEAR_ROWS_1BASED))
    n_pix_sm = len(p_row_sm)
    vals_sm = np.arange(n_cad * n_pix_sm, dtype=np.int32).reshape(n_cad, n_pix_sm) + 1200

    sm_path = tmp_path / f"sm_{output}.fits"
    hdu1_sm = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="TIME", format="D", array=np.arange(n_cad, dtype=np.float64)),
            fits.Column(
                name="CADENCENO", format="J", array=2000 + np.arange(n_cad, dtype=np.int32)
            ),
            fits.Column(
                name="SMROW_RAW",
                format=f"{n_pix_sm}J",
                null=-1,
                dim=f"({n_pix_sm})",
                array=vals_sm,
            ),
        ],
        name=f"SMROW_1_1_{output}",
    )
    pix_sm = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="PIXELCOL", format="I", array=p_col_sm),
            fits.Column(name="PIXELROW", format="I", array=p_row_sm),
        ],
        name=f"SMROWPIXELLIST_1_1_{output}",
    )
    fits.HDUList([fits.PrimaryHDU(), hdu1_sm, pix_sm]).writeto(sm_path, overwrite=True)

    sm_chunks = list(
        iter_collateral_chunks(sm_path, "SMROW_RAW", chunk_rows=6, row_indices=np.array([7, 13]))
    )
    assert [(c[0], c[1]) for c in sm_chunks] == [(6, 12), (12, 14)]
    dense_sm = np.concatenate([c[4] for c in sm_chunks], axis=0)
    assert dense_sm.shape == (8, 10, 512)
    r_sm = p_row_sm - 2059
    c_sm = p_col_sm - _SCCS_1BASED[output]
    np.testing.assert_allclose(dense_sm[:, r_sm, c_sm], vals_sm[6:].astype(np.float64))
    assert np.all(np.isnan(dense_sm[:, 0, :]))


def test_iter_collateral_chunks_sparse_errors_on_missing_or_oob_pixellist(tmp_path: Path) -> None:
    """Sparse 1D collateral must raise ValueError when PIXELLIST is missing or out of bounds."""
    n_cad, n_pix = 4, 6
    hdu1 = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="TIME", format="D", array=np.arange(n_cad, dtype=np.float64)),
            fits.Column(name="CADENCENO", format="J", array=np.arange(n_cad, dtype=np.int32)),
            fits.Column(
                name="TVCOL_RAW",
                format=f"{n_pix}J",
                null=-1,
                dim=f"({n_pix})",
                array=np.full((n_cad, n_pix), 100, dtype=np.int32),
            ),
        ],
        name="TVCOL_1_1_C",
    )
    no_pix_path = tmp_path / "no_pixellist.fits"
    fits.HDUList([fits.PrimaryHDU(), hdu1]).writeto(no_pix_path, overwrite=True)
    with pytest.raises(ValueError, match="PIXELLIST"):
        list(iter_collateral_chunks(no_pix_path, "TVCOL_RAW"))

    oob_pix = fits.BinTableHDU.from_columns(
        [
            fits.Column(name="PIXELCOL", format="I", array=np.full(n_pix, 2117, dtype=np.int16)),
            fits.Column(
                name="PIXELROW",
                format="I",
                array=np.array([1, 2, 3, 4, 5, 3000], dtype=np.int16),
            ),
        ],
        name="TVCOLPIXELLIST_1_1_C",
    )
    oob_path = tmp_path / "oob_pixellist.fits"
    fits.HDUList([fits.PrimaryHDU(), hdu1, oob_pix]).writeto(oob_path, overwrite=True)
    with pytest.raises(ValueError, match="outside target shape"):
        list(iter_collateral_chunks(oob_path, "TVCOL_RAW"))


# ---------------------------------------------------------------------------
# 2. Vectorized masked 1D-black Legendre solver tests (Defects 2a-2d + perf)
# ---------------------------------------------------------------------------


def test_onedblack_column_selection_preserves_2min_and_uses_all_3_cols_on_20s() -> None:
    """Defect 2a: dense 2-min keeps cols 3:10; 20-s [2, 6, 10] uses all 3 columns & rejects CRs."""
    rng = np.random.default_rng(20260)
    rows = np.arange(2078, dtype=np.float64)
    true_prof = 120.0 + 12.0 * (rows / 2078.0 - 0.5) - 4.0 * ((rows / 2078.0 - 0.5) ** 2)

    # Dense 2-min with huge settling ramps in col 2 and col 10 -> must remain bit-for-bit invariant!
    tv_2min = np.broadcast_to(true_prof[None, :, None], (4, 2078, 11)).copy()
    tv_2min += rng.normal(0.0, 0.4, size=tv_2min.shape)
    tv_2min_corrupt = tv_2min.copy()
    tv_2min_corrupt[:, :, 2] += 500.0
    tv_2min_corrupt[:, :, 10] -= 350.0
    b1, e1 = fit_onedblack_legendre(tv_2min)
    b2, e2 = fit_onedblack_legendre(tv_2min_corrupt)
    np.testing.assert_array_equal(b1, b2)
    np.testing.assert_array_equal(e1, e2)

    # Sparse 20-s on cols [2, 6, 10] with 300 observed science rows + 3 smear rows
    sci_rows = np.concatenate([np.arange(100, 250), np.arange(1200, 1350)])
    ov_rows = np.array([2060, 2064, 2067])
    obs_rows = np.concatenate([sci_rows, ov_rows])

    n_mc = 48
    tv_3col = np.full((n_mc, 2078, 11), np.nan, dtype=np.float64)
    tv_1col = np.full((n_mc, 2078, 11), np.nan, dtype=np.float64)
    noise_3 = rng.normal(0.0, 3.0, size=(n_mc, len(obs_rows), 3))
    for k, col in enumerate((2, 6, 10)):
        tv_3col[:, obs_rows, col] = true_prof[None, obs_rows] + noise_3[:, :, k]
    tv_1col[:, obs_rows, 6] = tv_3col[:, obs_rows, 6]

    # Inject a 500 ADU cosmic ray in col 6 on cadence 0 row 150 -> 3-col must reject it!
    tv_3col[0, 150, 6] += 500.0

    b_3col, _ = fit_onedblack_legendre(tv_3col)
    b_1col, _ = fit_onedblack_legendre(tv_1col)

    rms_3 = float(np.sqrt(np.mean((b_3col[1:, sci_rows] - true_prof[None, sci_rows]) ** 2)))
    rms_1 = float(np.sqrt(np.mean((b_1col[1:, sci_rows] - true_prof[None, sci_rows]) ** 2)))
    # Using 3 columns instead of 1 improves RMS by ~sqrt(3) = 1.73x
    assert rms_1 / rms_3 > 1.45
    # CR on col 6 row 150 must be cleanly rejected in 3-col mode (not pulled by +167 ADU!)
    assert abs(float(b_3col[0, 150] - true_prof[150])) < 2.0


def test_onedblack_compact_15row_sparse_gaps_and_ov_regimes() -> None:
    """Defects 2c & 2d: n_fin=8/15 succeeds without Runge blowup; n_ov=3/1/0 behave physically."""
    rng = np.random.default_rng(777)
    rows = np.arange(2078, dtype=np.float64)
    x_n = rows[:2048] / 2048.0 - 0.5
    true_sci = 50.0 + 18.0 * x_n - 6.0 * (x_n**2)
    true_ov_offset = 78.5  # Deliberately +20 ADU distinct from true_sci[-1]

    # 1. Compact single 15-row stamp (n_fin=15 < 64) + 3 smear rows [2060, 2064, 2067]
    r_compact = np.arange(1700, 1715)
    ov_3 = np.array([2060, 2064, 2067])
    tv_compact = np.full((6, 2078, 11), np.nan, dtype=np.float64)
    for col in (2, 6, 10):
        tv_compact[:, r_compact, col] = true_sci[None, r_compact] + rng.normal(
            0.0, 0.5, size=(6, len(r_compact))
        )
        # Coincidentally identical smear rows on cadence 0 -> err_ov must be floored by sigma2_sci!
        tv_compact[0, ov_3, col] = true_ov_offset
        tv_compact[1:, ov_3, col] = true_ov_offset + rng.normal(0.0, 0.5, size=(5, 3))

    b_c, e_c = fit_onedblack_legendre(tv_compact)
    assert np.all(np.isfinite(b_c))
    assert np.all(np.isfinite(e_c))
    assert float(np.max(np.abs(b_c[:, r_compact] - true_sci[None, r_compact]))) < 1.0
    # Unobserved rows are bounded by piecewise-linear clamping (zero Runge blowup!)
    assert float(np.min(b_c[:, :2048])) >= float(np.min(b_c[:, r_compact])) - 1e-12
    assert float(np.max(b_c[:, :2048])) <= float(np.max(b_c[:, r_compact])) + 1e-12
    # n_ov=3 uses direct mean (~78.5), NOT b1d_sci[-1] (~57.5)
    assert float(np.max(np.abs(b_c[:, 2058:2068] - true_ov_offset))) < 1.0
    # Accidental 3-point coincidence on cadence 0 must still report non-zero sci-floor uncertainty
    assert float(e_c[0, 2060]) > 0.05

    # 2. Boundary: n_fin=8 succeeds; n_fin=7 returns all NaN
    tv_edge = np.full((2, 2078, 11), np.nan, dtype=np.float64)
    for col in (2, 6, 10):
        tv_edge[0, 500:508, col] = true_sci[500:508]
        tv_edge[0, 2064, col] = true_ov_offset  # n_ov = 1
        tv_edge[1, 500:507, col] = true_sci[500:507]
    b_e, e_e = fit_onedblack_legendre(tv_edge)
    assert np.all(np.isfinite(b_e[0]))
    assert abs(float(b_e[0, 2064] - true_ov_offset)) < 1e-10
    assert np.all(np.isnan(b_e[1])) and np.all(np.isnan(e_e[1]))

    # 3. n_ov=0 falls back to last finite science 1D-black value
    tv_no_ov = np.full((2, 2078, 11), np.nan, dtype=np.float64)
    for col in (2, 6, 10):
        tv_no_ov[:, r_compact, col] = true_sci[None, r_compact]
    b_no_ov, _ = fit_onedblack_legendre(tv_no_ov)
    np.testing.assert_allclose(
        b_no_ov[:, 2048:2078],
        np.broadcast_to(b_no_ov[:, 2047:2048], (2, 30)),
        atol=1e-12,
    )

    # 4. Widely separated sparse 20-s blocks: zero Runge blowup across 1500-row gap
    r_blocks = np.concatenate([np.arange(20, 45), np.arange(1800, 1830)])
    tv_gap = np.full((3, 2078, 11), np.nan, dtype=np.float64)
    for col in (2, 6, 10):
        tv_gap[:, r_blocks, col] = true_sci[None, r_blocks] + rng.normal(
            0.0, 0.6, size=(3, len(r_blocks))
        )
        tv_gap[:, ov_3, col] = true_ov_offset
    b_g, e_g = fit_onedblack_legendre(tv_gap)
    assert np.all(np.isfinite(b_g)) and np.all(np.isfinite(e_g))
    assert float(np.max(np.abs(b_g[:, :2048] - true_sci[None, :]))) < 6.0


def test_onedblack_4096_cadences_bfrows_tnull_performance_regression() -> None:
    """Defect 2b perf regression: 4,096 cadences with BFROWS=NaN (n_ov=13) avoid Python loop."""
    rng = np.random.default_rng(4096)
    rows = np.arange(2078, dtype=np.float64)
    x_sci = (rows[:2048] - 1023.5) / 1023.5
    true_sci = 80.0 + 14.0 * x_sci - 5.0 * (x_sci**2)
    x_ov = np.linspace(-1.0, 1.0, 30)
    true_ov = 82.0 + 1.5 * x_ov + 0.4 * (x_ov**2)
    prof = np.concatenate([true_sci, true_ov])

    n_cad = 4096
    base = np.broadcast_to(prof[None, :, None], (n_cad, 2078, 11)).copy()
    base += rng.normal(0.0, 0.5, size=(n_cad, 2078, 1)).astype(np.float64)
    # Real 2-min s_col.fits pattern: BFROWS 2048:2058 = NaN, trailing 7 rows = NaN -> n_ov = 13
    base[:, 2048:2058, :] = np.nan
    base[:, 2071:2078, :] = np.nan

    # Warm-up call (compiles static bucket once)
    b_warm, e_warm = fit_onedblack_legendre(base)
    assert np.all(np.isfinite(b_warm)) and np.all(np.isfinite(e_warm))

    # Timed call (vectorized ov QR takes ~10 ms; old per-cadence Python loop took > 15 s!)
    t0 = time.perf_counter()
    b_out, e_out = fit_onedblack_legendre(base)
    elapsed_bfrows = time.perf_counter() - t0
    assert elapsed_bfrows < 3.0, (
        f"4096-cadence BFROWS=NaN fit took {elapsed_bfrows:.3f}s (expected < 3.0s)"
    )

    # Science rows (0:2048) must match exact dense n_ov=30 fit bit-for-bit, and the
    # masked overscan repair overhead relative to dense n_ov=30 must be < 0.5 s!
    sub_dense_ov = base[:16].copy()
    sub_dense_ov[:, 2048:2078, :] = true_ov[None, :, None]
    b_dense_sub, e_dense_sub = fit_onedblack_legendre(sub_dense_ov)
    np.testing.assert_array_equal(b_out[:16, :2048], b_dense_sub[:, :2048])
    np.testing.assert_array_equal(e_out[:16, :2048], e_dense_sub[:, :2048])

    # In-place fill ov to measure dense baseline without duplicating a 750 MB array
    base[:, 2048:2078, :] = true_ov[None, :, None]
    t1 = time.perf_counter()
    fit_onedblack_legendre(base)
    elapsed_dense = time.perf_counter() - t1
    repair_overhead = elapsed_bfrows - elapsed_dense
    assert repair_overhead < 0.5, (
        f"4096-cadence BFROWS=NaN repair overhead {repair_overhead:.3f}s >= 0.5s"
    )

    # Observed overscan rows (2058:2071) recover quadratic overscan profile accurately
    assert float(np.max(np.abs(np.mean(b_out[:, 2058:2071], axis=0) - true_ov[10:23]))) < 0.1
    assert not jax.config.jax_enable_x64


def test_onedblack_mixed_predominant_and_rare_masks_vectorized() -> None:
    """Mixed sparse masks group predominant cadences together and repair rare masks accurately."""
    rng = np.random.default_rng(1357)
    rows = np.arange(2078, dtype=np.float64)
    x_n = rows[:2048] / 2048.0 - 0.5
    true_sci = 40.0 + 10.0 * x_n - 3.0 * (x_n**2)
    true_ov = 46.0

    r_base = np.concatenate([np.arange(50, 120), np.arange(1500, 1580)])
    ov_3 = np.array([2060, 2064, 2067])
    n_cad = 40
    tv = np.full((n_cad, 2078, 11), np.nan, dtype=np.float64)
    for col in (2, 6, 10):
        tv[:, r_base, col] = true_sci[None, r_base] + rng.normal(
            0.0, 0.3, size=(n_cad, len(r_base))
        )
        tv[:, ov_3, col] = true_ov + rng.normal(0.0, 0.3, size=(n_cad, 3))
    # Inject rare differing NaN masks on cadences 0 and 17 (including 1 missing smear row!)
    tv[0, 60:70, :] = np.nan
    tv[17, 1520:1530, :] = np.nan
    tv[17, 2064, :] = np.nan  # n_ov = 2 on cadence 17

    b1d, err = fit_onedblack_legendre(tv)
    assert np.all(np.isfinite(b1d)) and np.all(np.isfinite(err))
    assert float(np.max(np.abs(b1d[:, r_base] - true_sci[None, r_base]))) < 1.0
    assert float(np.max(np.abs(b1d[:, 2058:2068] - true_ov))) < 1.0


# ---------------------------------------------------------------------------
# 3. End-to-end synthetic 20-second PIXELLIST prefetch + recalibrate_tpf
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("output", "col0_1based", "row0_1based", "ny", "extra_row_block"),
    [
        ("A", 200, 1500, 20, True),
        ("B", 700, 1700, 15, False),  # Compact n_fin_sci=15 < 64 AND reversed readout!
        ("C", 1200, 1600, 24, True),
        ("D", 1800, 1400, 15, False),  # Compact n_fin_sci=15 < 64 AND reversed readout!
    ],
)
def test_20s_sparse_pixellist_prefetch_and_recalibrate_all_outputs(
    tmp_path: Path,
    output: str,
    col0_1based: int,
    row0_1based: int,
    ny: int,
    extra_row_block: bool,
) -> None:
    """prefetch_collateral & recalibrate_tpf recover sky+smear to < 0.5 e-/s on 20-s PIXELLIST."""
    nx = 10
    work_dir = tmp_path / f"fast20s_{output}"
    cache_dir = tmp_path / f"cache_{output}"
    bundle = build_synthetic_tess_tpf(
        work_dir,
        col0_1based=col0_1based,
        row0_1based=row0_1based,
        nx=nx,
        ny=ny,
        n_cadences=16,
        camera=1,
        ccd=1,
        sector=96,
        fast_20s=True,
        include_bleed=False,
        noise_sigma=0.0,
        flag_bad_cadence=False,
        seed=300 + ord(output),
    )

    stamp_rows = np.arange(row0_1based, row0_1based + ny, dtype=np.int64)
    if extra_row_block:
        sci_rows = np.concatenate([np.arange(100, 160, dtype=np.int64), stamp_rows])
    else:
        # Single compact 15-row target stamp -> n_fin_sci == 15 < 64!
        sci_rows = stamp_rows
    sm_cols = np.arange(col0_1based, col0_1based + nx, dtype=np.int64)
    if extra_row_block:
        off_cols = np.arange(_SCCS_1BASED[output] + 10, _SCCS_1BASED[output] + 40, dtype=np.int64)
        sm_cols = np.unique(np.concatenate([off_cols, sm_cols]))

    _rewrite_collateral_as_sparse_20s_pixellist(
        bundle.ddir,
        sector=96,
        camera=1,
        ccd=1,
        output=output,
        sci_rows_1based=sci_rows,
        sm_cols_1based=sm_cols,
        tv_noise_sigma=0.0,
        seed=400 + ord(output),
    )

    published = prefetch_collateral(
        sector=96,
        camera=1,
        ccd=1,
        outputs=(output,),
        cadences=("20s",),
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        offline=True,
    )
    assert len(published) == 5  # 3 static models + tvcol-blf + smrow-blf

    tpf_cal = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="standard",
        offline=True,
    )
    flux = np.asarray(tpf_cal.flux.value, dtype=np.float64)
    flux_err = np.asarray(tpf_cal.flux_err.value, dtype=np.float64)
    smear_err = np.asarray(tpf_cal.hdu[1].data["SMEAR_ERR"], dtype=np.float64)

    assert np.all(np.isfinite(flux))
    assert np.all(np.isfinite(flux_err)) and np.all(flux_err > 0.0)
    assert np.all(np.isfinite(smear_err)) and np.all(smear_err > 0.0)

    max_err = float(np.max(np.abs(flux - bundle.injected_flux_cube)))
    assert max_err < 0.5, f"Output {output} (ny={ny}) max flux error {max_err:.4f} e-/s >= 0.5"
    assert not jax.config.jax_enable_x64
