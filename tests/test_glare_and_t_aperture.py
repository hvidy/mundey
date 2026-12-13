"""Regression tests for transient perigee-glare saturation and sparse SPOC apertures."""

from __future__ import annotations

import hashlib
import warnings
from pathlib import Path

import jax
import lightkurve as lk
import numpy as np
from astropy.io import fits

import mundey
from mundey import (
    PixelQuality,
    desmear_calibrated_cutout,
    read_pixel_quality,
    read_smear_err,
    recalibrate_tpf,
)
from mundey.calibration import _dilate_vertical_bool
from mundey.smear import AlternateSmearConfig, _estimate_alternate_smear_stamp

_PRECISION_SHA256 = "1e37ee94960aece66e0b5a89be4cdcb39132c78106465d2d152d114b4ce7a42f"
_CONTRACT_SHA256 = "d0a55e3958b2727f157570d9a6c950bd81b2be89d178af66f433bce5bf404795"


def test_perigee_glare_full_and_subsector_slice_preserve_live_halo_pixels(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """QUALITY=0 full/ramp glare and 60%-glare sub-sector slices preserve SAT_BLEED and NaN-mask."""
    n_cad = 100
    ny, nx = 56, 15
    bundle = tpf_builder(
        tmp_path / "altair_glare",
        col0_1based=210,
        row0_1based=1993,
        nx=nx,
        ny=ny,
        n_cadences=n_cad,
        bleed_in_smrow=True,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.5,
        sky_dark_level=80.0,
        seed=54,
    )
    full_glare_cads = np.array([5, 6, 44, 45, 46, 47, 88, 89], dtype=int)
    # Partial boundary glare ramp cadences (< 50% of stamp columns, entering from left edge 0..3)
    ramp_glare_cads = np.array([4, 48], dtype=int)
    glare_cads = np.sort(np.concatenate([full_glare_cads, ramp_glare_cads]))
    clean_cads = np.setdiff1d(np.arange(n_cad), glare_cads)

    # Identify lower tip of persistent bleed column (col 7) to test <20% tip excursion retention
    bleed_rows_c7 = np.flatnonzero(bundle.bleed_mask[:, 7])
    tip_row = int(bleed_rows_c7[0]) - 1
    assert tip_row >= 2
    tip_cads = np.array([12, 13, 14, 15, 16], dtype=int)  # 5% of cadences (< 20%)

    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        assert np.all(hdul[1].data["QUALITY"] == 0)
        hdul[1].data["RAW_CNTS"][full_glare_cads, :, :] = 15_000_000
        hdul[1].data["RAW_CNTS"][ramp_glare_cads, :, :4] = 15_000_000
        hdul[1].data["RAW_CNTS"][tip_cads, tip_row, 7] = 15_000_000
        hdul.flush()

    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][full_glare_cads, :, :] = 15_000_000
        sh.flush()

    cache_alt = tmp_path / "cache_alt"
    cal_cold = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="automatic",
        offline=True,
    )
    cal_warm_auto = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="automatic",
        chunk_rows=17,
        offline=True,
    )
    cal_warm_explicit = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="alternate",
        chunk_rows=17,
        offline=True,
    )
    cal_chunked = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "cache_chunked",
        smear="automatic",
        chunk_rows=17,
        offline=True,
    )

    assert cal_cold.hdu[0].header["SMEARMOD"] == "alternate"
    pq = read_pixel_quality(cal_cold)

    # Persistent bleed core includes col 7 + the 5%-cadence core-connected tip pixel (tip_row, 7)
    expected_core = bundle.bleed_mask.copy()
    expected_core[tip_row, 7] = True
    expected_sat = _dilate_vertical_bool(expected_core, radius=1)
    expected_sat[:, 8] |= expected_core[:, 7]
    got_sat = (pq & int(PixelQuality.SAT_BLEED)) != 0
    np.testing.assert_array_equal(got_sat, expected_sat)

    assert not np.any((pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    epq_live = int(np.sum(pq == 0))
    assert epq_live > 680

    for cal_i in (cal_cold, cal_warm_auto, cal_warm_explicit, cal_chunked):
        flux_i = cal_i.hdu[1].data["FLUX"]
        ferr_i = cal_i.hdu[1].data["FLUX_ERR"]
        serr_i = read_smear_err(cal_i, apply_quality_mask=False)
        assert serr_i is not None
        assert np.all(np.isnan(flux_i[glare_cads]))
        assert np.all(np.isnan(ferr_i[glare_cads]))
        assert np.all(np.isnan(serr_i[glare_cads]))
        assert np.all(np.isfinite(flux_i[clean_cads]))
        assert np.all(np.isfinite(ferr_i[clean_cads]))
        assert np.all(np.isfinite(serr_i[clean_cads]))
        np.testing.assert_array_equal(read_pixel_quality(cal_i), pq)

    flux = cal_cold.hdu[1].data["FLUX"]
    np.testing.assert_allclose(
        cal_warm_explicit.hdu[1].data["FLUX"], flux, rtol=1e-5, atol=1e-4, equal_nan=True
    )
    np.testing.assert_allclose(
        cal_chunked.hdu[1].data["FLUX"], flux, rtol=1e-2, atol=2.0, equal_nan=True
    )

    truth = bundle.true_star_cube + bundle.true_sky_cube
    unsat_clean = (~got_sat)[None, :, :] & (bundle.cr_cube[clean_cads] == 0.0)
    med_abs_err = float(
        np.median(np.abs(flux[clean_cads][unsat_clean] - truth[clean_cads][unsat_clean]))
    )
    assert med_abs_err < 3.0

    # Sub-sector perigee slice where 6 of 10 cadences (60% >> 20%) are QUALITY=0 glare!
    tpf_sub = lk.read(bundle.tpf_path)[42:52]
    cal_sub = recalibrate_tpf(
        tpf_sub,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "cache_sub",
        smear="automatic",
        offline=True,
    )
    pq_sub = read_pixel_quality(cal_sub)
    assert int(np.sum(pq_sub == 0)) > 680
    # Cadences 44..48 -> indices 2..6 in [42:52] (5 glare cadences); 0,1,7,8,9 are clean
    sub_glare = np.array([2, 3, 4, 5, 6], dtype=int)
    sub_clean = np.array([0, 1, 7, 8, 9], dtype=int)
    assert np.all(np.isnan(cal_sub.hdu[1].data["FLUX"][sub_glare]))
    assert np.all(np.isnan(read_smear_err(cal_sub, apply_quality_mask=False)[sub_glare]))
    assert np.all(np.isfinite(cal_sub.hdu[1].data["FLUX"][sub_clean]))
    assert jax.config.jax_enable_x64 is False


def test_sub20_percent_4col_stellar_smrow_bloom_and_transient_unbridged_smrow_sat(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """8% 4-col upper-register smrow bloom bridges cleanly; 1-cadence unbridged smrow sat NaNs."""
    n_cad = 100
    ny, nx = 44, 15
    col0_1based = 210
    bundle = tpf_builder(
        tmp_path / "sub20_smrow_bloom",
        col0_1based=col0_1based,
        row0_1based=1800,
        nx=nx,
        ny=ny,
        n_cadences=n_cad,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.2,
        sky_dark_level=75.0,
        seed=77,
    )
    bloom_cads = np.array([10, 11, 12, 13, 50, 51, 52, 53], dtype=int)  # 8% < 20%
    trans_sm_cad = 25
    trans_sm_col = 2  # Unbridged outer halo column

    sm_c0 = col0_1based - 1 - 44
    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        # 4-column upper-register stellar bleed on 8% of cadences (clean off-target smrow)
        sh[1].data["SMROW_RAW"][bloom_cads, :, sm_c0 + 6 : sm_c0 + 10] = 15_000_000
        # 1-cadence isolated collateral smear saturation on unbridged col 2
        sh[1].data["SMROW_RAW"][trans_sm_cad, :, sm_c0 + trans_sm_col] = 15_000_000
        sh.flush()

    cache_dir = tmp_path / "cache_smbloom"
    cal_cold = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="automatic",
        offline=True,
    )
    cal_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )

    assert cal_cold.hdu[0].header["SMEARMOD"] == "alternate"
    pq = read_pixel_quality(cal_cold)
    assert not np.any((pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)

    truth = bundle.true_star_cube + bundle.true_sky_cube
    sat_2d = (pq & int(PixelQuality.SAT_BLEED)) != 0
    for cal_i in (cal_cold, cal_warm):
        flux_i = cal_i.hdu[1].data["FLUX"]
        ferr_i = cal_i.hdu[1].data["FLUX_ERR"]
        serr_i = read_smear_err(cal_i, apply_quality_mask=False)
        assert serr_i is not None
        # Unbridged col 2 is NaN on trans_sm_cad across FLUX, FLUX_ERR, and SMEAR_ERR
        assert np.all(np.isnan(flux_i[trans_sm_cad, :, trans_sm_col]))
        assert np.all(np.isnan(ferr_i[trans_sm_cad, :, trans_sm_col]))
        assert np.isnan(serr_i[trans_sm_cad, trans_sm_col])
        # Adjacent columns remain finite on trans_sm_cad
        assert np.all(np.isfinite(flux_i[trans_sm_cad, :, trans_sm_col + 1]))
        assert np.all(np.isfinite(flux_i[trans_sm_cad, :, 6:10]))

        # All 4 smrow-blooming columns (6..9) are bridged cleanly on bloom_cads (no trenches)
        for c_b in (6, 8, 9):
            clean_r = (~sat_2d[:, c_b]) & np.all(bundle.cr_cube[bloom_cads, :, c_b] == 0.0, axis=0)
            assert np.any(clean_r)
            err_cb = np.abs(
                flux_i[bloom_cads][:, clean_r, c_b] - truth[bloom_cads][:, clean_r, c_b]
            )
            assert float(np.median(err_cb)) < 3.5


def test_interior_localized_transient_sat_lde_dilation_both_readouts(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Interior transient spike masks ±1 row + downstream LDE pixel on Output A and Output B."""
    n_cad = 40
    ny, nx = 22, 15
    glare_cads = np.array([4, 5, 28, 29], dtype=int)
    partial_cad = 15
    r_spk, c_spk = 10, 3  # Far from central persistent bleed column nx // 2 = 7

    for label, col0_1based, c_down in (("outA_fwd", 210, 4), ("outB_rev", 675, 2)):
        bundle = tpf_builder(
            tmp_path / f"fomalhaut_{label}",
            col0_1based=col0_1based,
            row0_1based=500,
            nx=nx,
            ny=ny,
            n_cadences=n_cad,
            bleed_in_smrow=False,
            include_bleed=True,
            flag_bad_cadence=False,
            noise_sigma=0.8,
            sky_dark_level=60.0,
            thermal_step_cadence=partial_cad,
            thermal_step_smear_e=1500.0,
            seed=96,
        )
        with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
            hdul[1].data["RAW_CNTS"][glare_cads, :, :] = 15_000_000
            hdul[1].data["RAW_CNTS"][partial_cad, r_spk, c_spk] = 15_000_000
            hdul.flush()

        sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
        with fits.open(sm_path, mode="update", memmap=False) as sh:
            sh[1].data["SMROW_RAW"][glare_cads, :, :] = 15_000_000
            sh.flush()

        cal_auto = recalibrate_tpf(
            bundle.tpf_path,
            ddir=bundle.ddir,
            cache_dir=tmp_path / f"c_auto_{label}",
            smear="automatic",
            offline=True,
        )
        cal_std_ch = recalibrate_tpf(
            bundle.tpf_path,
            ddir=bundle.ddir,
            cache_dir=tmp_path / f"c_std_ch_{label}",
            smear="standard",
            chunk_rows=9,
            offline=True,
        )
        cal_alt = recalibrate_tpf(
            bundle.tpf_path,
            ddir=bundle.ddir,
            cache_dir=tmp_path / f"c_alt_{label}",
            smear="alternate",
            chunk_rows=9,
            offline=True,
        )

        assert cal_auto.hdu[0].header["SMEARMOD"] == "standard"
        pq_std = read_pixel_quality(cal_auto)
        assert int(np.sum(pq_std == 0)) > 240
        # Transient spike pixel & its neighbours must NOT be in static 2D SAT_BLEED
        assert (pq_std[r_spk, c_spk] & int(PixelQuality.SAT_BLEED)) == 0
        assert (pq_std[r_spk, c_down] & int(PixelQuality.SAT_BLEED)) == 0
        np.testing.assert_array_equal(read_pixel_quality(cal_std_ch), pq_std)

        expected_nan_2d = np.zeros((ny, nx), dtype=bool)
        expected_nan_2d[r_spk - 1 : r_spk + 2, c_spk] = True
        expected_nan_2d[r_spk, c_down] = True

        np.testing.assert_allclose(
            cal_std_ch.hdu[1].data["FLUX"],
            cal_auto.hdu[1].data["FLUX"],
            rtol=1e-6,
            equal_nan=True,
        )

        truth = bundle.true_star_cube + bundle.true_sky_cube
        sat_2d = (pq_std & int(PixelQuality.SAT_BLEED)) != 0
        normal_cads = np.setdiff1d(np.arange(n_cad), np.append(glare_cads, partial_cad))

        for _mode_name, cal_m in (("std", cal_std_ch), ("alt", cal_alt)):
            flux_m = cal_m.hdu[1].data["FLUX"]
            ferr_m = cal_m.hdu[1].data["FLUX_ERR"]
            serr_m = read_smear_err(cal_m, apply_quality_mask=False)
            assert serr_m is not None
            assert np.all(np.isnan(flux_m[glare_cads]))
            assert np.all(np.isnan(ferr_m[glare_cads]))
            assert np.all(np.isnan(serr_m[glare_cads]))
            assert np.all(np.isfinite(flux_m[normal_cads]))
            assert np.all(np.isfinite(serr_m[normal_cads]))
            assert np.all(np.isfinite(serr_m[partial_cad]))

            # Exact 4-pixel NaN footprint on partial_cad: {(9,3), (10,3), (11,3), (10, c_down)}
            np.testing.assert_array_equal(np.isnan(flux_m[partial_cad]), expected_nan_2d)
            np.testing.assert_array_equal(np.isnan(ferr_m[partial_cad]), expected_nan_2d)

            # Quantitative check on remaining row-10 pixels on partial_cad in both modes
            row_chk = (
                (~expected_nan_2d[r_spk])
                & (~sat_2d[r_spk])
                & (bundle.cr_cube[partial_cad, r_spk] == 0.0)
            )
            row_diff = flux_m[partial_cad, r_spk, row_chk] - truth[partial_cad, r_spk, row_chk]
            assert float(np.max(np.abs(row_diff))) < 6.0

        # Also verify FFI cutout desmear_calibrated_cutout glare + LDE transient safety
        desm = desmear_calibrated_cutout(cal_auto)
        assert int(np.sum(read_pixel_quality(desm) == 0)) > 200
        desm_serr = read_smear_err(desm, apply_quality_mask=False)
        assert desm_serr is not None
        assert np.all(np.isnan(desm_serr[glare_cads]))


def test_t_shaped_sparse_spoc_aperture_and_single_cadence_fluke_corner(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Pollux-like T-shaped RAW_CNTS==-1 corners and 1-cadence fluke finite wings bridge cleanly."""
    ny, nx = 60, 21
    t_corner = np.zeros((ny, nx), dtype=bool)
    t_corner[:22, :6] = True
    t_corner[37:, :6] = True
    t_corner[:22, 15:] = True
    t_corner[37:, 15:] = True
    active_2d = ~t_corner

    for label, bloom_cols in (("partial_shaft", slice(8, 13)), ("full_shaft", slice(6, 15))):
        bundle = tpf_builder(
            tmp_path / f"pollux_{label}",
            col0_1based=210,
            row0_1based=1989,
            nx=nx,
            ny=ny,
            n_cadences=24,
            bleed_in_smrow=True,
            include_bleed=False,
            flag_bad_cadence=False,
            noise_sigma=1.0,
            sky_dark_level=70.0,
            seed=20,
        )
        bleed_2d = np.zeros((ny, nx), dtype=bool)
        bleed_2d[15:46, 10] = True

        with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
            raw = hdul[1].data["RAW_CNTS"].copy()
            raw[:, bleed_2d] = 15_000_000
            raw[:, t_corner] = -1
            # Single-cadence sentinel RAW_CNTS == -1 in nearest T-wing flank anchor (col 5)
            raw[3, 28, 5] = -1
            if label == "full_shaft":
                # 1-cadence fluke finite T-corner on cadence 0 must NOT fool majority-cadence rule
                raw[0, :22, :6] = hdul[1].data["RAW_CNTS"][0, :22, :6]
                raw[0, 37:, 15:] = hdul[1].data["RAW_CNTS"][0, 37:, 15:]
            hdul[1].data["RAW_CNTS"] = raw
            hdul.flush()

        sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
        sm_c0 = 210 - 1 - 44
        with fits.open(sm_path, mode="update", memmap=False) as sh:
            sh[1].data["SMROW_RAW"][
                :, :, sm_c0 + bloom_cols.start : sm_c0 + bloom_cols.stop
            ] = 15_000_000
            sh.flush()

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always", RuntimeWarning)
            cal = recalibrate_tpf(
                bundle.tpf_path,
                ddir=bundle.ddir,
                cache_dir=tmp_path / f"cache_{label}",
                smear="alternate",
                offline=True,
            )
        rt_warns = [w for w in caught if issubclass(w.category, RuntimeWarning)]
        assert not rt_warns

        pq = read_pixel_quality(cal)
        assert not np.any((pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
        epq_live = int(np.sum((pq == 0) & active_2d))
        assert epq_live > 500

        flux = cal.hdu[1].data["FLUX"]
        ferr = cal.hdu[1].data["FLUX_ERR"]
        serr = read_smear_err(cal, apply_quality_mask=False)
        assert serr is not None

        expected_fin = np.broadcast_to(active_2d, flux.shape).copy()
        expected_fin[3, 28, 5] = False
        if label == "full_shaft":
            expected_fin[0, :22, :6] = True
            expected_fin[0, 37:, 15:] = True
        assert np.array_equal(np.isfinite(flux), expected_fin)
        assert np.array_equal(np.isfinite(ferr), expected_fin)
        assert np.all(np.isfinite(serr))

        truth = bundle.true_star_cube + bundle.true_sky_cube
        sat_mask = (pq & int(PixelQuality.SAT_BLEED)) != 0
        check_3d = (
            np.broadcast_to(active_2d, flux.shape)
            & expected_fin
            & (~sat_mask[None, :, :])
            & (bundle.cr_cube == 0.0)
        )
        col10_clean_shaft = check_3d[:, :, 10]
        assert np.any(col10_clean_shaft)
        col10_err = np.abs(flux[:, :, 10][col10_clean_shaft] - truth[:, :, 10][col10_clean_shaft])
        assert float(np.median(col10_err)) < 6.0
        assert float(np.median(np.abs(flux[check_3d] - truth[check_3d]))) < 2.5


def test_three_stage_stepped_aperture_cascade_and_correlated_variance() -> None:
    """3-stage stepped sparse aperture resolves in 3 passes without shrinking shared variance."""
    rng = np.random.default_rng(2026)
    n_t, ny, nx = 32, 60, 15
    active_2d = np.zeros((ny, nx), dtype=bool)
    # Tier 0 (cols 0,1 and 13,14): rows 26..33 (8 rows)
    active_2d[26:34, [0, 1, 13, 14]] = True
    # Tier 1 (cols 2,3 and 11,12): rows 16..43 (overlaps Tier 0 on 26..33)
    active_2d[16:44, [2, 3, 11, 12]] = True
    # Tier 2 (cols 4,5 and 9,10): rows 6..23 & 36..53 (disjoint from Tier 0; overlaps Tier 1)
    active_2d[6:24, [4, 5, 9, 10]] = True
    active_2d[36:54, [4, 5, 9, 10]] = True
    # Tier 3 (cols 6,7,8): full height 0..59, with central bleed on col 7 rows 15..44
    # Clean rows on col 7 are 0..13 and 46..59, overlapping ONLY Tier 2 (requires 3 passes!)
    active_2d[:, 6:9] = True

    raw_sat_2d = np.zeros((ny, nx), dtype=bool)
    raw_sat_2d[15:45, 7] = True
    sat_bleed_2d = _dilate_vertical_bool(raw_sat_2d, radius=1)
    sat_bleed_2d[:, 8] |= raw_sat_2d[:, 7]

    yy, xx = np.mgrid[0:ny, 0:nx]
    star_2d = 1200.0 / (1.0 + ((xx - 7.0) ** 2 + (yy - 29.5) ** 2) / 9.0) ** 2.2
    true_sky = 85.0
    true_smear = np.linspace(120.0, 160.0, n_t)[:, None] + 3.0 * np.arange(nx)[None, :]

    # Case A: All columns bloomed with shared off_target_smear_err = 50.0 ([MUND-ADV-6])
    sci_sigma = np.broadcast_to(
        np.where(active_2d[None, :, :], 1.5, np.nan), (n_t, ny, nx)
    ).copy()
    sci_pre = (
        star_2d[None, :, :]
        + true_sky
        + true_smear[:, None, :]
        + rng.normal(0.0, 1.5, size=(n_t, ny, nx))
    )
    sci_pre = np.where(active_2d[None, :, :], sci_pre, np.nan)
    sci_pre[:, raw_sat_2d] = 2.0e5

    # All columns bloomed -> Tier-0 unsaturated edge cols anchored to off_target_smear
    off_sm = np.mean(true_smear, axis=1)
    off_err = np.full(n_t, 50.0, dtype=np.float64)
    m_hat, m_err, unres, _ = _estimate_alternate_smear_stamp(
        sci_pre_smear=sci_pre,
        sci_sigma_pre=sci_sigma,
        flat_2d=np.ones((ny, nx), dtype=np.float64),
        collat_smear_stamp=None,
        collat_smear_err_stamp=None,
        collat_sm_sat_cols=np.ones(nx, dtype=bool),
        off_target_smear=off_sm,
        off_target_smear_err=off_err,
        raw_sat_2d=raw_sat_2d,
        sat_bleed_2d=sat_bleed_2d,
        strap_col_mask=np.zeros(nx, dtype=bool),
        source_mask_2d=np.zeros((ny, nx), dtype=bool),
        config=AlternateSmearConfig(
            flank_width=2, min_clean_rows=5, row0_1based=1989, row_smear_weight=0.0
        ),
    )
    assert not np.any(unres)
    assert np.all(np.isfinite(m_hat))
    # Shared off_target_smear_err = 50.0 must NOT shrink across 3 cascade stages!
    assert np.all(m_err[:, 7] >= 50.0)

    # Case B: Tier 0 unbloomed collateral anchors with col_smear_err = 18.0 -> Monte Carlo check
    n_mc = 400
    col_err_base = np.full((n_mc, nx), 18.0, dtype=np.float64)
    col_Noise = rng.normal(0.0, 18.0, size=(n_mc, nx))
    base_smear = np.full((n_mc, nx), 140.0, dtype=np.float64)
    collat_mc = base_smear + col_Noise
    collat_mc[:, 2:13] = 2.0e5  # Tiers 1, 2, 3 bloomed -> requires 3 cascade passes from Tier 0!

    sci_mc = (
        star_2d[None, :, :]
        + true_sky
        + base_smear[:, None, :]
        + rng.normal(0.0, 1.5, size=(n_mc, ny, nx))
    )
    sci_mc = np.where(active_2d[None, :, :], sci_mc, np.nan)
    sci_mc[:, raw_sat_2d] = 2.0e5
    sig_mc = np.broadcast_to(
        np.where(active_2d[None, :, :], 1.5, np.nan), (n_mc, ny, nx)
    ).copy()

    mh_mc, me_mc, unres_mc, _ = _estimate_alternate_smear_stamp(
        sci_pre_smear=sci_mc,
        sci_sigma_pre=sig_mc,
        flat_2d=np.ones((ny, nx), dtype=np.float64),
        collat_smear_stamp=collat_mc,
        collat_smear_err_stamp=col_err_base,
        collat_sm_sat_cols=np.array([c in range(2, 13) for c in range(nx)], dtype=bool),
        off_target_smear=None,
        off_target_smear_err=None,
        raw_sat_2d=raw_sat_2d,
        sat_bleed_2d=sat_bleed_2d,
        strap_col_mask=np.zeros(nx, dtype=bool),
        source_mask_2d=np.zeros((ny, nx), dtype=bool),
        config=AlternateSmearConfig(flank_width=2, min_clean_rows=5, row0_1based=1989),
    )
    assert not np.any(unres_mc)
    emp_std_c7 = float(np.std(mh_mc[:, 7] - base_smear[:, 7], ddof=1))
    rep_err_c7 = float(np.median(me_mc[:, 7]))
    # Symmetric 4-column base average (cols 0, 1, 13, 14) has std ~ 18 / sqrt(4) = 9.0
    assert 0.85 <= (rep_err_c7 / emp_std_c7) <= 1.20


def test_all_bloomed_with_unallocated_column_boundary_nans_and_contracts(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """All-bloomed stamp with unallocated col 0 & boundary NaNs resolves; contract hashes hold."""
    n_cad, ny, nx = 16, 48, 12
    bundle = tpf_builder(
        tmp_path / "all_bloom_unalloc",
        col0_1based=210,
        row0_1based=1993,
        nx=nx,
        ny=ny,
        n_cadences=n_cad,
        bleed_in_smrow=True,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=65.0,
        star_scale=25.0,
        seed=333,
    )
    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        raw = hdul[1].data["RAW_CNTS"].copy()
        raw[:, :, 0] = -1  # Entire non-strap column 0 unallocated
        # Mask 2 of 3 upper boundary rows on even orbit-2 cadences (zero-fill median -> 0)
        raw[8::2, ny - 2 :, 1] = -1
        raw[9::2, :2, 11] = -1
        hdul[1].data["RAW_CNTS"] = raw
        hdul.flush()

    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    sm_c0 = 210 - 1 - 44
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        # Bloom every active column 1..11 while leaving off-target collateral clean
        sh[1].data["SMROW_RAW"][:, :, sm_c0 + 1 : sm_c0 + nx] = 15_000_000
        sh.flush()

    cal = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c_allbloom",
        smear="automatic",
        offline=True,
    )
    pq = read_pixel_quality(cal)
    assert np.all((pq[:, 0] & int(PixelQuality.SAT_BLEED)) == 0)
    assert not np.any((pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    assert np.all(np.isnan(cal.hdu[1].data["FLUX"][:, :, 0]))
    serr = read_smear_err(cal, apply_quality_mask=False)
    assert serr is not None
    assert np.all(np.isfinite(serr[:, 1:]))
    # Row 45 is brighter than row 46 (closer to cy=36.7); zero-fill bug collapsed serr to ~0.014
    assert float(np.median(serr[8::2, 1])) >= float(np.median(serr[9::2, 1])) > 0.018

    # Also test collateral-free all-bloomed cutout path with unallocated col 0
    cut_hdul = fits.open(bundle.tpf_path, memmap=False)
    # Simulate negative bloom streak across all active columns 1..11 on calibrated FLUX
    flux_cut = np.asarray(cut_hdul[1].data["FLUX"], dtype=np.float64)
    flux_cut[:, :, 0] = np.nan
    flux_cut[:, :, 1:] -= 250.0
    cut_hdul[1].data["FLUX"] = flux_cut.astype(np.float32)
    cut_path = tmp_path / "synthetic_cutout.fits"
    cut_hdul.writeto(cut_path, overwrite=True)
    cut_hdul.close()

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", UserWarning)
        desm = desmear_calibrated_cutout(cut_path)
    pq_desm = read_pixel_quality(desm)
    assert not np.any((pq_desm & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)

    assert jax.config.jax_enable_x64 is False
    pkg_dir = Path(mundey.__file__).resolve().parent
    prec_sha = hashlib.sha256((pkg_dir / "_precision.py").read_bytes()).hexdigest()
    cont_sha = hashlib.sha256((pkg_dir / "_contract.py").read_bytes()).hexdigest()
    assert prec_sha == _PRECISION_SHA256
    assert cont_sha == _CONTRACT_SHA256
