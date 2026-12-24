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
from mundey.archive import ALT_SMEAR_CACHE_VERSION
from mundey.calibration import _dilate_vertical_bool
from mundey.smear import AlternateSmearConfig, _estimate_alternate_smear_stamp

_PRECISION_SHA256 = "1e37ee94960aece66e0b5a89be4cdcb39132c78106465d2d152d114b4ce7a42f"
_CONTRACT_SHA256 = "787cb310235d8e9c1ad4a96f9c916e62f82fbcebaf4372ee0a4c574d746b2dea"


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
        smear="alternate_collateral",  # what "automatic" selects by default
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
    """8% 4-col upper-register smrow bloom bridges cleanly; non-consecutive CR smrow hits NaN."""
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
    trans_sm_cads = np.array([25, 50, 75], dtype=int)  # 3 isolated non-consecutive CR hits
    trans_sm_col = 2  # Unbridged outer halo column

    sm_c0 = col0_1based - 1 - 44
    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        # 4-column upper-register stellar bleed on 8% of cadences (clean off-target smrow)
        sh[1].data["SMROW_RAW"][bloom_cads, :, sm_c0 + 6 : sm_c0 + 10] = 15_000_000
        # 3 isolated non-consecutive single-cadence collateral smear spikes on unbridged col 2
        sh[1].data["SMROW_RAW"][trans_sm_cads, :, sm_c0 + trans_sm_col] = 15_000_000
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
    non_trans_cads = np.setdiff1d(np.arange(n_cad), trans_sm_cads)
    for cal_i in (cal_cold, cal_warm):
        flux_i = cal_i.hdu[1].data["FLUX"]
        ferr_i = cal_i.hdu[1].data["FLUX_ERR"]
        serr_i = read_smear_err(cal_i, apply_quality_mask=False)
        assert serr_i is not None
        # Unbridged col 2 is NaN on trans_sm_cads across FLUX, FLUX_ERR, and SMEAR_ERR,
        # and remains finite on all other 97 cadences (not promoted to permanent smrow sat)
        assert np.all(np.isnan(flux_i[trans_sm_cads, :, trans_sm_col]))
        assert np.all(np.isnan(ferr_i[trans_sm_cads, :, trans_sm_col]))
        assert np.all(np.isnan(serr_i[trans_sm_cads, trans_sm_col]))
        assert np.all(np.isfinite(flux_i[non_trans_cads, :, trans_sm_col]))
        # Adjacent columns remain finite on trans_sm_cads
        assert np.all(np.isfinite(flux_i[trans_sm_cads, :, trans_sm_col + 1]))
        assert np.all(np.isfinite(flux_i[trans_sm_cads, :, 6:10]))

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


def test_sweeping_partial_height_diagonal_glare_ramps_and_sirius_s06(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """<75%-height sweeping perigee-glare ramps NaN-mask frames & preserve epq_live >> 0."""
    # Part 1: Antares/Altair/Fomalhaut 100-cadence geometry where smrow stays unsaturated
    # while <75%-height diagonal glare sweeps every stamp pixel >= 3 times (3%..12% duty).
    n_cad, ny, nx = 100, 64, 11
    bundle = tpf_builder(
        tmp_path / "antares_partial_glare",
        col0_1based=210,
        row0_1based=100,  # far below smrow (row 2059), smrow stays completely unsaturated!
        nx=nx,
        ny=ny,
        n_cadences=n_cad,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=80.0,
        seed=91,
    )
    bleed_rows = np.flatnonzero(bundle.bleed_mask[:, 5])
    tip_row = int(bleed_rows[0]) - 1
    assert tip_row >= 3

    # 12 partial-height (<75% height) glare ramp cadences:
    # - 2 left-diagonal (<55% height, cols 0..3)
    # - 2 right-diagonal (<55% height, cols 7..10)
    # - 3 bottom-60% full-width partial sheets (rows 0..37)
    # - 3 top-60% full-width partial sheets (rows 26..63) -> 100% of pixels hit >= 3 times!
    # - 2 opposite-boundary 12.5%-height horizontal bands (rows 0..7 across cols 0 & 10)
    left_diag = np.array([10, 60], dtype=int)
    bot_sheet = np.array([11, 12, 61], dtype=int)
    top_sheet = np.array([13, 14, 62], dtype=int)
    right_diag = np.array([15, 63], dtype=int)
    opp_edge = np.array([16, 64], dtype=int)
    glare_cads = np.sort(
        np.concatenate([left_diag, bot_sheet, top_sheet, right_diag, opp_edge])
    )
    # Persistent >=5% core-connected tip excursion (5/88 = 5.7% >= 5% -> retained in SAT_BLEED)
    pers_tip_cads = np.arange(30, 35, dtype=int)
    # Intermittent core-adjacent pixel (3/88 = 3.4% < 5%): saturates on 3 kept cadences, so it is
    # masked on every cadence through the static SAT_BLEED bit (changed in v2.0.2, was per-cadence).
    sub5_adj_cads = np.array([40, 41, 80], dtype=int)
    sub5_row, sub5_col = int(bleed_rows[len(bleed_rows) // 2]), 4  # laterally adjacent to col 5

    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        raw = hdul[1].data["RAW_CNTS"].copy()
        for c in range(4):
            raw[left_diag, : 36 - 5 * c, c] = 15_000_000
            raw[right_diag, ny - (36 - 5 * c) :, nx - 1 - c] = 15_000_000
        raw[bot_sheet, :38, :] = 15_000_000  # 59% < 75%
        raw[top_sheet, 26:, :] = 15_000_000  # 59% < 75%
        raw[opp_edge, :8, 0] = 15_000_000    # 12.5% >= min(6, ceil(0.10*64))=6 on both edges
        raw[opp_edge, :8, nx - 1] = 15_000_000
        raw[pers_tip_cads, tip_row, 5] = 15_000_000
        raw[sub5_adj_cads, sub5_row, sub5_col] = 15_000_000
        hdul[1].data["RAW_CNTS"] = raw
        hdul.flush()

    cal_std_ch = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c_std_ch",
        smear="standard",
        chunk_rows=23,
        offline=True,
    )
    cache_alt = tmp_path / "c_alt"
    cal_alt_cold = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="alternate",
        chunk_rows=23,
        offline=True,
    )
    cal_alt_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="alternate",
        chunk_rows=19,
        offline=True,
    )

    expected_core = bundle.bleed_mask.copy()
    expected_core[tip_row, 5] = True
    expected_core[sub5_row, sub5_col] = True  # intermittent pixel: static mask on all cadences
    expected_sat = _dilate_vertical_bool(expected_core, radius=1)
    expected_sat[:, 6] |= expected_core[:, 5]
    expected_sat[:, sub5_col + 1] |= expected_core[:, sub5_col]

    clean_cads = np.setdiff1d(np.arange(n_cad), np.concatenate([glare_cads, sub5_adj_cads]))
    for cal_i in (cal_std_ch, cal_alt_cold, cal_alt_warm):
        pq_i = read_pixel_quality(cal_i)
        got_sat_i = (pq_i & int(PixelQuality.SAT_BLEED)) != 0
        np.testing.assert_array_equal(got_sat_i, expected_sat)
        # The intermittent core-adjacent pixel (sub5_row, 4) is in the static SAT_BLEED mask
        assert got_sat_i[sub5_row, sub5_col]
        assert int(np.sum(pq_i == 0)) > 580

        flux_i = cal_i.hdu[1].data["FLUX"]
        ferr_i = cal_i.hdu[1].data["FLUX_ERR"]
        serr_i = read_smear_err(cal_i, apply_quality_mask=False)
        assert serr_i is not None
        assert np.all(np.isnan(flux_i[glare_cads]))
        assert np.all(np.isnan(ferr_i[glare_cads]))
        assert np.all(np.isnan(serr_i[glare_cads]))
        assert np.all(np.isfinite(flux_i[clean_cads]))
        assert np.all(np.isfinite(serr_i[clean_cads]))
        # ... so it is no longer blanked per cadence: no flux-correlated dropout on sub5_adj_cads
        assert np.all(np.isfinite(flux_i[sub5_adj_cads, sub5_row - 1 : sub5_row + 2, sub5_col]))
        assert np.all(np.isfinite(flux_i[sub5_adj_cads, 0, 0]))

    # Verify desmear_calibrated_cutout handles the same partial-height glare ramps consistently
    with fits.open(bundle.tpf_path) as src:
        h0, h1, h2 = src[0].copy(), src[1].copy(), src[2].copy()
        syn_flux = (bundle.true_star_cube + bundle.true_sky_cube).astype(np.float32)
        syn_flux[:, bundle.bleed_mask] = np.float32(2.5e5)
        syn_flux[bot_sheet, :38, :] = np.float32(2.5e5)
        syn_flux[top_sheet, 26:, :] = np.float32(2.5e5)
        syn_flux[left_diag, :34, :4] = np.float32(2.5e5)
        h1.data["FLUX"] = syn_flux
        cut_tpf = lk.TessTargetPixelFile(fits.HDUList([h0, h1, h2]))
    desm_cut = desmear_calibrated_cutout(cut_tpf)
    assert int(np.sum(read_pixel_quality(desm_cut) == 0)) > 580
    cut_glare = np.concatenate([bot_sheet, top_sheet, left_diag])
    assert np.all(np.isnan(desm_cut.hdu[1].data["FLUX"][cut_glare]))
    assert np.all(np.isnan(read_smear_err(desm_cut, apply_quality_mask=False)[cut_glare]))

    # Part 2: Pollux-like T-shaped sparse aperture with partial-height glare entering the shaft
    ny_t, nx_t = 60, 21
    t_corner = np.zeros((ny_t, nx_t), dtype=bool)
    t_corner[:22, :6] = True
    t_corner[37:, :6] = True
    t_corner[:22, 15:] = True
    t_corner[37:, 15:] = True
    b_t = tpf_builder(
        tmp_path / "pollux_shaft_glare",
        col0_1based=210,
        row0_1based=1989,
        nx=nx_t,
        ny=ny_t,
        n_cadences=24,
        bleed_in_smrow=True,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=70.0,
        seed=202,
    )
    with fits.open(b_t.tpf_path, mode="update", memmap=False) as hdul:
        raw_t = hdul[1].data["RAW_CNTS"].copy()
        raw_t[:, 15:46, 10] = 15_000_000
        # 25-row partial glare entering top of T-shaft (cols 6..9, rows 35..59) OVERLAPPING
        # crossbar rows 35..36 (where wing cols 0..5 are finite on 35..36 and -1 on 37..59)!
        raw_t[[5, 6], 35:, 6:10] = 15_000_000
        raw_t[:, t_corner] = -1
        hdul[1].data["RAW_CNTS"] = raw_t
        hdul.flush()
    cal_t = recalibrate_tpf(
        b_t.tpf_path,
        ddir=b_t.ddir,
        cache_dir=tmp_path / "c_t_glare",
        smear="alternate",
        offline=True,
    )
    assert np.all(np.isnan(cal_t.hdu[1].data["FLUX"][[5, 6]]))
    assert np.all(np.isnan(read_smear_err(cal_t, apply_quality_mask=False)[[5, 6]]))
    assert int(np.sum((read_pixel_quality(cal_t) == 0) & (~t_corner))) > 500

    # Part 3: Bundled Sirius S06 RAW_CNTS slice with 6/32 additive smooth vertical glare ramps
    # (I_glare(y) + I_star(y, x) > I_sat saturating more rows on inner PSF-wing cols than edges!)
    nb_dir = Path(__file__).resolve().parent.parent / "notebooks"
    sirius_tpf = nb_dir / "tess2018349182459-s0006-0000000322899250-0126-s_tp.fits"
    sirius_sub = lk.read(str(sirius_tpf))[:32]
    sirius_sub.path = str(sirius_tpf)
    raw_s = sirius_sub.hdu[1].data["RAW_CNTS"].astype(np.int64, copy=True)
    ny_s = raw_s.shape[1]
    y_idx = np.arange(ny_s, dtype=np.float64)
    bot_ramp_adu = np.round(2.85e6 * np.exp(-y_idx / (0.65 * float(ny_s)))).astype(np.int64)
    top_ramp_adu = bot_ramp_adu[::-1]
    s_bot = np.array([4, 5, 6], dtype=int)
    s_top = np.array([20, 21, 22], dtype=int)
    raw_s[s_bot] = np.minimum(raw_s[s_bot] + bot_ramp_adu[None, :, None], 18_000_000)
    raw_s[s_top] = np.minimum(raw_s[s_top] + top_ramp_adu[None, :, None], 18_000_000)
    sirius_sub.hdu[1].data["RAW_CNTS"] = raw_s.astype(sirius_sub.hdu[1].data["RAW_CNTS"].dtype)

    cal_sir = recalibrate_tpf(
        sirius_sub,
        ddir=nb_dir,
        cache_dir=tmp_path / "c_sirius_glare",
        smear="automatic",
        offline=True,
    )
    pq_sir = read_pixel_quality(cal_sir)
    assert int(np.sum(pq_sir == 0)) > 9000
    assert not np.any((pq_sir & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    sir_glare = np.concatenate([s_bot, s_top])
    assert np.all(np.isnan(cal_sir.hdu[1].data["FLUX"][sir_glare]))
    assert np.all(np.isnan(read_smear_err(cal_sir, apply_quality_mask=False)[sir_glare]))


def test_unanchored_bleed_column_with_off_target_smear_flags_smear_unresolved(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Unanchored bleed column with off_target_smear populates m_hat AND sets SMEAR_UNRESOLVED."""
    ny, nx = 60, 15
    # T-shaped aperture where ONLY central bleed column 7 extends into bottom tip rows 0..14;
    # all other columns 0..6 and 8..14 have RAW_CNTS == -1 on rows 0..19, while col 7 is
    # saturated across rows 16..59 -> col 7 has 12 clean rows (0..11) with ZERO flank anchors!
    unalloc = np.zeros((ny, nx), dtype=bool)
    unalloc[:20, :7] = True
    unalloc[:20, 8:] = True

    bundle = tpf_builder(
        tmp_path / "almach_unanchored",
        col0_1based=210,
        row0_1based=1989,
        nx=nx,
        ny=ny,
        n_cadences=16,
        bleed_in_smrow=True,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=80.0,
        seed=85,
    )
    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        raw = hdul[1].data["RAW_CNTS"].copy()
        raw[:, 16:, 7] = 15_000_000
        raw[:, unalloc] = -1
        hdul[1].data["RAW_CNTS"] = raw
        hdul.flush()

    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    sm_c0 = 210 - 1 - 44
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][:, :, sm_c0 + 6 : sm_c0 + 9] = 15_000_000
        sh.flush()

    cache_dir = tmp_path / "c_almach"
    cal_cold = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    cal_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )

    for cal_i in (cal_cold, cal_warm):
        pq = read_pixel_quality(cal_i)
        unres = (pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0
        # Unanchored col 7 MUST carry PixelQuality.SMEAR_UNRESOLVED, while cols 6 & 8 resolve!
        assert np.all(unres[:, 7])
        assert not np.any(unres[:, :7])
        assert not np.any(unres[:, 8:])

        # Best-effort visual FLUX on unbleached tip rows 0..10 of col 7 remains finite & desmeared
        flux_tip = cal_i.hdu[1].data["FLUX"][:, :10, 7]
        truth_tip = (bundle.true_star_cube + bundle.true_sky_cube)[:, :10, 7]
        assert np.all(np.isfinite(flux_tip))
        assert float(np.median(np.abs(flux_tip - truth_tip))) < 15.0

        serr = read_smear_err(cal_i, apply_quality_mask=False)
        assert serr is not None
        assert float(np.median(serr[:, 7])) > 500.0
        assert float(np.median(serr[:, 6])) < 5.0


def test_alt_blf_smearver_v2_rejects_stale_cache_and_preserves_standard_blf(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Stale -alt- BLF without the current SMEARVER is ignored & overwritten; current hits."""
    bundle = tpf_builder(
        tmp_path / "smearver_src",
        col0_1based=210,
        row0_1based=1993,
        nx=10,
        ny=56,
        n_cadences=12,
        bleed_in_smrow=True,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.5,
        sky_dark_level=90.0,
        seed=2022,
    )
    cache_dir = tmp_path / "cache_ver"
    recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="standard",
        offline=True,
    )
    cal_ref = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )

    alt_blf = next((cache_dir / "s0020").glob("*-alt-s_col-blf.fits"))
    std_blf = next(
        p for p in (cache_dir / "s0020").glob("*-smrow-*-blf.fits") if "-alt-" not in p.name
    )
    with fits.open(alt_blf) as ah:
        assert int(ah[1].header["SMEARVER"]) == ALT_SMEAR_CACHE_VERSION
        assert float(ah[1].header["SMEARPED"]) >= 0.0
    assert float(cal_ref.hdu[0].header["SMEARPED"]) >= 0.0
    with fits.open(std_blf) as sh:
        assert "SMEARVER" not in sh[1].header

    # 1. Downgrade -alt- cache to pre-v2 (delete SMEARVER & poison SMEAR + ALT_UNRES); even a
    # sub-slice [0:8] (n_new=8 < 12 cached rows) must reject AND overwrite the stale pre-v2 BLF!
    with fits.open(alt_blf, mode="update", memmap=False) as ah:
        del ah[1].header["SMEARVER"]
        ah[1].data["SMEAR"][:] = 99_999.0
        ah["ALT_UNRES"].data[:] = 1
        ah.flush()

    tpf_slice = lk.read(bundle.tpf_path)[:8]
    tpf_slice.path = str(bundle.tpf_path)
    cal_rebuilt_slice = recalibrate_tpf(
        tpf_slice,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    assert not np.any(
        (read_pixel_quality(cal_rebuilt_slice) & int(PixelQuality.SMEAR_UNRESOLVED)) != 0
    )
    np.testing.assert_allclose(
        cal_rebuilt_slice.flux.value, cal_ref.flux.value[:8], rtol=1e-3, atol=0.5
    )
    with fits.open(alt_blf) as ah:
        assert int(ah[1].header["SMEARVER"]) == ALT_SMEAR_CACHE_VERSION
        assert len(ah[1].data["CADENCENO"]) == 8

    # Also check the previous SMEARVER is rejected and rebuilt on the full TPF
    with fits.open(alt_blf, mode="update", memmap=False) as ah:
        ah[1].header["SMEARVER"] = ALT_SMEAR_CACHE_VERSION - 1
        ah[1].data["SMEAR"][:] = 77_777.0
        ah.flush()

    cal_rebuilt_v2 = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    np.testing.assert_allclose(cal_rebuilt_v2.flux.value, cal_ref.flux.value, rtol=1e-5)
    with fits.open(alt_blf) as ah:
        assert int(ah[1].header["SMEARVER"]) == ALT_SMEAR_CACHE_VERSION

    # Also check SMEARVER == 1 is rejected and rebuilt on full 12-cadence TPF
    with fits.open(alt_blf, mode="update", memmap=False) as ah:
        ah[1].header["SMEARVER"] = 1
        ah[1].data["SMEAR"][:] = 88_888.0
        ah.flush()

    cal_rebuilt_full = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    np.testing.assert_allclose(cal_rebuilt_full.flux.value, cal_ref.flux.value, rtol=1e-5)
    with fits.open(alt_blf) as ah:
        assert int(ah[1].header["SMEARVER"]) == ALT_SMEAR_CACHE_VERSION
        assert len(ah[1].data["CADENCENO"]) == 12

    # 2. Remove raw _col.fits so ONLY -blf.fits caches remain: both standard BLF (no SMEARVER)
    # and the current-SMEARVER -alt- BLF must hit cleanly offline!
    for raw_col in bundle.ddir.glob("*-s_col.fits"):
        raw_col.unlink()

    cal_std_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="standard",
        offline=True,
    )
    assert np.all(np.isfinite(cal_std_warm.flux.value))

    cal_alt_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    np.testing.assert_allclose(cal_alt_warm.flux.value, cal_ref.flux.value, rtol=1e-5)


def test_variable_star_90pct_glare_slice_t_crossbar_and_vertical_bleed_taper(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """3x variable star & T-crossbar never blank; 9/10 glare slice NaNs; 6-row bleed taper holds."""
    # 1. Compact 16 x 9 stamp of a 3x eclipsing/pulsating bright star with zero exterior boundary
    # saturation: interior saturated bleed grows from (3, 7, 3) rows in eclipse (25% of cadences)
    # to (9, 14, 11) rows out of eclipse (+21 pixels > 20% of stamp!) across cols 3..5.
    n_var, ny_v, nx_v = 40, 16, 9
    b_var = tpf_builder(
        tmp_path / "var_star_compact",
        col0_1based=210,
        row0_1based=900,
        nx=nx_v,
        ny=ny_v,
        n_cadences=n_var,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=60.0,
        seed=301,
    )
    eclipse_cads = np.arange(0, 10, dtype=int)   # 25% eclipse minimum
    bright_cads = np.arange(10, 40, dtype=int)   # 75% out-of-eclipse maximum
    with fits.open(b_var.tpf_path, mode="update", memmap=False) as hdul:
        raw_v = hdul[1].data["RAW_CNTS"].copy()
        # Scale unsaturated PSF wings by 3x out of eclipse
        raw_v[bright_cads] = (
            209700
            + np.maximum(raw_v[bright_cads].astype(np.int64) - 209700, 0) * 3
        ).astype(raw_v.dtype)
        # Eclipse minimum bleed: cols (3, 4, 5) have (3, 7, 3) saturated rows
        raw_v[eclipse_cads, 7:10, 3] = 15_000_000
        raw_v[eclipse_cads, 5:12, 4] = 15_000_000
        raw_v[eclipse_cads, 7:10, 5] = 15_000_000
        # Out-of-eclipse bleed: cols (3, 4, 5) expand to (9, 14, 11) saturated rows (+21 px!)
        raw_v[bright_cads, 4:13, 3] = 15_000_000
        raw_v[bright_cads, 1:15, 4] = 15_000_000
        raw_v[bright_cads, 3:14, 5] = 15_000_000
        hdul[1].data["RAW_CNTS"] = raw_v
        hdul.flush()

    cal_var = recalibrate_tpf(
        b_var.tpf_path,
        ddir=b_var.ddir,
        cache_dir=tmp_path / "c_var",
        smear="automatic",
        offline=True,
    )
    # Zero cadences blanked to NaN on either recalibrate_tpf or desmear_calibrated_cutout!
    assert np.all(np.isfinite(cal_var.hdu[1].data["FLUX"]))
    assert np.all(np.isfinite(read_smear_err(cal_var, apply_quality_mask=False)))
    desm_var = desmear_calibrated_cutout(cal_var)
    assert np.all(np.isfinite(desm_var.hdu[1].data["FLUX"]))
    assert float(np.median(cal_var.hdu[1].data["FLUX"][bright_cads, 0, 1])) > 1.5 * float(
        np.median(cal_var.hdu[1].data["FLUX"][eclipse_cads, 0, 1])
    )

    # 2. Sub-sector 10-cadence perigee slice where 9/10 (90% >= 80%) cadences carry 60%-height
    # partial glare while smrow at row 2059 is completely unsaturated!
    b_slice = tpf_builder(
        tmp_path / "slice_90pct_glare",
        col0_1based=210,
        row0_1based=200,
        nx=11,
        ny=50,
        n_cadences=10,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=75.0,
        seed=302,
    )
    with fits.open(b_slice.tpf_path, mode="update", memmap=False) as hdul:
        # Cadences 1..9 (9 of 10 = 90%) have 60%-height (30/50 rows < 75%) partial glare;
        # cadence 0 is the single clean baseline cadence.
        hdul[1].data["RAW_CNTS"][1:, :30, :] = 15_000_000
        hdul.flush()

    cal_90 = recalibrate_tpf(
        b_slice.tpf_path,
        ddir=b_slice.ddir,
        cache_dir=tmp_path / "c_90",
        smear="standard",
        offline=True,
    )
    assert np.all(np.isnan(cal_90.hdu[1].data["FLUX"][1:]))
    assert np.all(np.isnan(read_smear_err(cal_90, apply_quality_mask=False)[1:]))
    assert np.all(np.isfinite(cal_90.hdu[1].data["FLUX"][0]))
    assert int(np.sum(read_pixel_quality(cal_90) == 0)) > 450

    # 3. T-shaped sparse aperture with interior crossbar-waist wing saturation on shaft-edge
    # columns 6 & 14 (where adjacent wing columns 5 & 15 are finite and unsaturated) -> 0 false
    # glare alarms!
    ny_t, nx_t = 60, 21
    t_corner = np.zeros((ny_t, nx_t), dtype=bool)
    t_corner[:22, :6] = True
    t_corner[37:, :6] = True
    t_corner[:22, 15:] = True
    t_corner[37:, 15:] = True
    b_t = tpf_builder(
        tmp_path / "t_crossbar_interior",
        col0_1based=210,
        row0_1based=1989,
        nx=nx_t,
        ny=ny_t,
        n_cadences=16,
        bleed_in_smrow=True,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=70.0,
        seed=303,
    )
    with fits.open(b_t.tpf_path, mode="update", memmap=False) as hdul:
        raw_t = hdul[1].data["RAW_CNTS"].copy()
        raw_t[:, 15:46, 10] = 15_000_000
        # On cadences 4..7, inject 6 saturated PSF-wing rows INSIDE the crossbar waist (26..31)
        # on shaft-edge cols 6 and 14 (adjacent cols 5 and 15 are finite on rows 22..36!).
        raw_t[4:8, 26:32, 6] = 15_000_000
        raw_t[4:8, 26:32, 14] = 15_000_000
        raw_t[:, t_corner] = -1
        hdul[1].data["RAW_CNTS"] = raw_t
        hdul.flush()

    cal_tw = recalibrate_tpf(
        b_t.tpf_path,
        ddir=b_t.ddir,
        cache_dir=tmp_path / "c_tw",
        smear="alternate",
        offline=True,
    )
    # Cadences 4..7 must NOT be falsely blanked as wide-field glare!
    assert np.all(np.isfinite(cal_tw.hdu[1].data["FLUX"][:, 28, 0]))
    assert np.all(np.isfinite(read_smear_err(cal_tw, apply_quality_mask=False)))

    # 4. 6-row vertical bleed-tip duty-cycle taper (14%, 11%, 8%, 5%, 3%, 2% along core col 5)
    # must propagate 1D vertically into SAT_BLEED (zero peak-flux NaN dropouts!). A 3-cadence
    # (3%) lateral hit on adjacent halo col 4 now joins SAT_BLEED too (v2.0.2: three kept
    # saturated cadences is intermittent saturation, masked on every cadence), while a
    # 2-cadence spike stays a per-cadence event.
    b_taper = tpf_builder(
        tmp_path / "bleed_tip_taper",
        col0_1based=210,
        row0_1based=300,
        nx=11,
        ny=40,
        n_cadences=100,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=65.0,
        seed=304,
    )
    taper_duties = (14, 11, 8, 5, 3, 2)  # rows 19, 18, 17, 16, 15, 14 below core 20..30
    with fits.open(b_taper.tpf_path, mode="update", memmap=False) as hdul:
        raw_tp = hdul[1].data["RAW_CNTS"].copy()
        raw_tp[:, 20:31, 5] = 15_000_000  # 100% persistent core seed on col 5 rows 20..30
        for offset, n_hit in enumerate(taper_duties, start=1):
            raw_tp[:n_hit, 20 - offset, 5] = 15_000_000
        # Disconnected 2-cadence vertical spike at row 5 of col 5 (separated by unsaturated gap)
        raw_tp[[70, 71], 5, 5] = 15_000_000
        # 3-cadence (3% < 5%) lateral spike on col 4 adjacent to core row 25
        raw_tp[[80, 81, 82], 25, 4] = 15_000_000
        hdul[1].data["RAW_CNTS"] = raw_tp
        hdul.flush()

    cal_tp = recalibrate_tpf(
        b_taper.tpf_path,
        ddir=b_taper.ddir,
        cache_dir=tmp_path / "c_taper",
        smear="standard",
        offline=True,
    )
    pq_tp = read_pixel_quality(cal_tp)
    sat_tp = (pq_tp & int(PixelQuality.SAT_BLEED)) != 0
    # Full 6-row vertical taper (rows 14..19) + 1-row vertical dilation (row 13) + downstream
    # LDE neighbour col 6 (rows 14..30) are all flagged SAT_BLEED, with ZERO NaNs on cads 0..13!
    assert np.all(sat_tp[13:32, 5])
    assert np.all(sat_tp[14:31, 6])
    assert np.all(np.isfinite(cal_tp.hdu[1].data["FLUX"][:14, 14:31, 5]))
    assert np.all(np.isfinite(cal_tp.hdu[1].data["FLUX"][:14, 14:31, 6]))
    # Disconnected 2-cadence row 5 of col 5 is NOT flooded into SAT_BLEED (below the minimum)
    assert not sat_tp[5, 5]
    # The 3-cadence lateral pixel (25, 4) IS in the static mask, so it is finite on every
    # cadence instead of blanked on cadences 80..82.
    assert sat_tp[25, 4]
    assert np.all(np.isfinite(cal_tp.hdu[1].data["FLUX"][[80, 81, 82], 25, 4]))


def test_multichunk_cold_alternate_glare_chunk_keeps_bridged_col_resolved(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """2-chunk TPF (Chunk 0 bridged, Chunk 1 wide-glare + 1 unbridged frame) stays resolved."""
    ny, nx, n_cad = 56, 15, 16
    sm_c0 = 210 - 1 - 44

    for label, final_qual in (("bad_qual_frame", 32), ("flank_sm_sat_frame", 0)):
        bundle = tpf_builder(
            tmp_path / f"mc_b2_{label}",
            col0_1based=210,
            row0_1based=1993,
            nx=nx,
            ny=ny,
            n_cadences=n_cad,
            bleed_in_smrow=True,
            include_bleed=True,
            flag_bad_cadence=False,
            noise_sigma=0.8,
            sky_dark_level=80.0,
            seed=2020,
        )
        with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
            # Chunk 0 (cads 0..7): clean QUALITY==0, col 7 bridges cleanly from flank columns.
            # Chunk 1 (cads 8..15): cads 8..14 are wide-field glare; cad 15 is the single
            # surviving frame in Chunk 1 with unbridged flanks around col 7.
            hdul[1].data["RAW_CNTS"][8:15, :38, :] = 15_000_000
            hdul[1].data["QUALITY"][15] = final_qual
            hdul.flush()

        sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
        with fits.open(sm_path, mode="update", memmap=False) as sh:
            # Transient local flank smrow saturation across stamp cols 0..14 on cadence 15
            # (<1% of 2048-col register -> not wide glare, leaves col 7 unanchored in Chunk 1)
            sh[1].data["SMROW_RAW"][15, :, sm_c0 : sm_c0 + nx] = 15_000_000
            sh.flush()

        cache_dir = tmp_path / f"cache_{label}"
        cal_cold = recalibrate_tpf(
            bundle.tpf_path,
            ddir=bundle.ddir,
            cache_dir=cache_dir,
            smear="alternate",
            chunk_rows=8,
            offline=True,
        )
        cal_warm = recalibrate_tpf(
            bundle.tpf_path,
            ddir=bundle.ddir,
            cache_dir=cache_dir,
            smear="alternate",
            chunk_rows=8,
            offline=True,
        )

        clean_rows_c7 = ~_dilate_vertical_bool(bundle.bleed_mask[:, 7 : 8], radius=2)[:, 0]
        truth_c7 = (bundle.true_star_cube + bundle.true_sky_cube)[:8, clean_rows_c7, 7]
        for cal_i in (cal_cold, cal_warm):
            pq = read_pixel_quality(cal_i)
            unres = (pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0
            assert not np.any(unres)

            flux = cal_i.hdu[1].data["FLUX"]
            ferr = cal_i.hdu[1].data["FLUX_ERR"]
            serr = read_smear_err(cal_i, apply_quality_mask=False)
            assert serr is not None

            # Chunk 0 (cads 0..7) on col 7 is finite, bridged accurately, and has low SMEAR_ERR
            assert np.all(np.isfinite(flux[:8, clean_rows_c7, 7]))
            assert float(np.median(np.abs(flux[:8, clean_rows_c7, 7] - truth_c7))) < 6.0
            assert float(np.median(serr[:8, 7])) < 10.0

            # Chunk 1 (wide-glare cads 8..14 AND unbridged frame 15) is completely NaN
            assert np.all(np.isnan(flux[8:]))
            assert np.all(np.isnan(ferr[8:]))
            assert np.all(np.isnan(serr[8:]))


def test_v210_contract_write_lightcurve_fits_preserves_smearmod_and_version(
    tmp_path: Path,
) -> None:
    """v2.1.1 version metadata and write_lightcurve_fits SMEARMOD round-trip hold."""
    from astropy import units as u
    from astropy.time import Time

    from mundey._contract import write_lightcurve_fits

    assert mundey.__version__ == "2.1.1"

    t_btjd = Time(np.linspace(1816.0, 1817.0, 8), format="btjd", scale="tdb")
    lc = lk.TessLightCurve(
        time=t_btjd,
        flux=np.ones(8, dtype=np.float64) * (u.electron / u.s),
        flux_err=np.full(8, 1e-3, dtype=np.float64) * (u.electron / u.s),
    )
    lc.meta["SMEARMOD"] = "alternate"
    lc.meta["BKGSUB"] = True

    out_fits = write_lightcurve_fits(lc, tmp_path / "lc_smearmod.fits")
    hdr0 = fits.getheader(out_fits, 0)
    assert hdr0["SMEARMOD"] == "alternate"
    assert int(hdr0["HALOCVER"]) == 1
    assert bool(hdr0["BKGSUB"]) is True


def test_edge_clipped_star_radial_variable_star_and_40pct_100pct_glare_slice(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Edge-clipped & radially expanding variable stars stay finite; 40% glare slice NaNs."""
    # 1. Glare-free asymmetrically cropped 40 x 5 stamp where a bright star saturates 3/5 (>=60%)
    # columns at 55% height touching col 0 (n_sat = [22, 22, 22, 0, 0]) while col 4 is clean!
    b_edge = tpf_builder(
        tmp_path / "edge_clipped_5col",
        col0_1based=210,
        row0_1based=400,
        nx=5,
        ny=40,
        n_cadences=20,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=65.0,
        seed=401,
    )
    with fits.open(b_edge.tpf_path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][:, 9:31, :3] = 15_000_000  # 22/40 rows = 55% on cols 0..2
        hdul.flush()

    cal_edge = recalibrate_tpf(
        b_edge.tpf_path,
        ddir=b_edge.ddir,
        cache_dir=tmp_path / "c_edge",
        smear="standard",
        offline=True,
    )
    pq_edge = read_pixel_quality(cal_edge)
    assert np.all(np.isfinite(cal_edge.hdu[1].data["FLUX"]))
    assert np.all((pq_edge[9:31, :3] & int(PixelQuality.SAT_BLEED)) != 0)
    assert np.all((pq_edge[:, 4] & int(PixelQuality.SAT_BLEED)) == 0)
    desm_edge = desmear_calibrated_cutout(cal_edge)
    assert np.all(np.isfinite(desm_edge.hdu[1].data["FLUX"]))

    # 2. Radially expanding pulsating/eclipsing bright star on a 30 x 11 stamp whose minimum
    # light leaves both boundaries unsaturated ([0,0,0,0,5,10,5,0,0,0,0]) and whose maximum
    # light expands inward-peaked saturation all the way to cols 0 and 10
    # ([4, 9, 15, 20, 22, 24, 22, 20, 15, 9, 4])!
    b_rad = tpf_builder(
        tmp_path / "radial_var_star",
        col0_1based=210,
        row0_1based=500,
        nx=11,
        ny=30,
        n_cadences=30,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=60.0,
        seed=402,
    )
    min_cads = np.arange(0, 10, dtype=int)
    max_cads = np.arange(10, 30, dtype=int)
    min_heights = (0, 0, 0, 0, 5, 10, 5, 0, 0, 0, 0)
    max_heights = (4, 9, 15, 20, 22, 24, 22, 20, 15, 9, 4)
    with fits.open(b_rad.tpf_path, mode="update", memmap=False) as hdul:
        raw_r = hdul[1].data["RAW_CNTS"].copy()
        raw_r[max_cads] = (
            209700 + np.maximum(raw_r[max_cads].astype(np.int64) - 209700, 0) * 4
        ).astype(raw_r.dtype)
        for c_i, h_min in enumerate(min_heights):
            if h_min > 0:
                y0 = (30 - h_min) // 2
                raw_r[min_cads, y0 : y0 + h_min, c_i] = 15_000_000
        for c_i, h_max in enumerate(max_heights):
            y0 = (30 - h_max) // 2
            raw_r[max_cads, y0 : y0 + h_max, c_i] = 15_000_000
        hdul[1].data["RAW_CNTS"] = raw_r
        hdul.flush()

    cal_rad = recalibrate_tpf(
        b_rad.tpf_path,
        ddir=b_rad.ddir,
        cache_dir=tmp_path / "c_rad",
        smear="standard",
        offline=True,
    )
    assert np.all(np.isfinite(cal_rad.hdu[1].data["FLUX"]))
    assert np.all(np.isfinite(read_smear_err(cal_rad, apply_quality_mask=False)))
    desm_rad = desmear_calibrated_cutout(cal_rad)
    assert np.all(np.isfinite(desm_rad.hdu[1].data["FLUX"]))

    # 3. Genuine 100%-glared sub-sector slice at 40% height (20/50 rows < 50% across all cols)
    b_100 = tpf_builder(
        tmp_path / "slice_100pct_40h",
        col0_1based=210,
        row0_1based=250,
        nx=11,
        ny=50,
        n_cadences=8,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=70.0,
        seed=403,
    )
    with fits.open(b_100.tpf_path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][:, :20, :] = 15_000_000  # 40% height across 100% of cadences
        hdul.flush()

    cal_100 = recalibrate_tpf(
        b_100.tpf_path,
        ddir=b_100.ddir,
        cache_dir=tmp_path / "c_100",
        smear="standard",
        offline=True,
    )
    assert np.all(np.isnan(cal_100.hdu[1].data["FLUX"]))
    assert np.all(np.isnan(read_smear_err(cal_100, apply_quality_mask=False)))

    # 4. Glare-free centrally peaked 40 x 5 bright-star cutout [15, 15, 30, 18, 10] (outer wing
    # tie 15 == 15!) and two-star 40 x 10 cutout [15, 8, 0, 0, 12, 30, 12, 0, 8, 15] stay finite!
    for label_pk, nx_pk, heights_pk in (
        ("narrow_peak_tie", 5, (15, 15, 30, 18, 10)),
        ("two_star_cutout", 10, (15, 8, 0, 0, 12, 30, 12, 0, 8, 15)),
    ):
        b_pk = tpf_builder(
            tmp_path / label_pk,
            col0_1based=210,
            row0_1based=420,
            nx=nx_pk,
            ny=40,
            n_cadences=16,
            bleed_in_smrow=False,
            include_bleed=False,
            flag_bad_cadence=False,
            noise_sigma=0.8,
            sky_dark_level=65.0,
            seed=412,
        )
        with fits.open(b_pk.tpf_path, mode="update", memmap=False) as hdul:
            raw_pk = hdul[1].data["RAW_CNTS"].copy()
            for c_i, h_i in enumerate(heights_pk):
                if h_i > 0:
                    y0 = (40 - h_i) // 2
                    raw_pk[:, y0 : y0 + h_i, c_i] = 15_000_000
            hdul[1].data["RAW_CNTS"] = raw_pk
            hdul.flush()
        cal_pk = recalibrate_tpf(
            b_pk.tpf_path,
            ddir=b_pk.ddir,
            cache_dir=tmp_path / f"c_{label_pk}",
            smear="standard",
            offline=True,
        )
        assert np.all(np.isfinite(cal_pk.hdu[1].data["FLUX"]))

    # 5. Synthetic bright star + smooth additive vertical glare ramp (raw += glare_ramp(y))
    # where PSF wings make inner columns saturate more rows than col 0 / col 10!
    b_add = tpf_builder(
        tmp_path / "additive_horiz_glare",
        col0_1based=210,
        row0_1based=300,
        nx=11,
        ny=64,
        n_cadences=24,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=75.0,
        star_scale=35.0,
        seed=413,
    )
    add_bot = np.array([5, 6], dtype=int)
    add_top = np.array([15, 16], dtype=int)
    y64 = np.arange(64, dtype=np.float64)
    g_bot = np.round(2.65e6 * np.exp(-y64 / 42.0)).astype(np.int64)
    with fits.open(b_add.tpf_path, mode="update", memmap=False) as hdul:
        raw_a = hdul[1].data["RAW_CNTS"].astype(np.int64, copy=True)
        raw_a[add_bot] = np.minimum(raw_a[add_bot] + g_bot[None, :, None], 18_000_000)
        raw_a[add_top] = np.minimum(raw_a[add_top] + g_bot[::-1][None, :, None], 18_000_000)
        hdul[1].data["RAW_CNTS"] = raw_a.astype(hdul[1].data["RAW_CNTS"].dtype)
        hdul.flush()
    cal_add = recalibrate_tpf(
        b_add.tpf_path,
        ddir=b_add.ddir,
        cache_dir=tmp_path / "c_add_glare",
        smear="standard",
        offline=True,
    )
    add_glare = np.concatenate([add_bot, add_top])
    add_clean = np.setdiff1d(np.arange(24), add_glare)
    assert np.all(np.isnan(cal_add.hdu[1].data["FLUX"][add_glare]))
    assert np.all(np.isfinite(cal_add.hdu[1].data["FLUX"][add_clean]))


def test_nonconsecutive_smrow_cr_hits_respect_ccid80_channel_stops_and_lower_ccd(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Isolated non-consecutive SMROW CR spikes neither flip lower-CCD SMEARMOD nor evict flanks."""
    sm_c0 = 210 - 1 - 44
    cr_cads = np.array([3, 17, 31], dtype=int)  # 3 non-consecutive CR spikes out of 40 (< 15%)

    # 1. Lower-CCD bright star (row0=100, ny=50 -> ends at row 149 << 2048) under smear="automatic"
    # with 3 non-consecutive CR spikes on its core raw_sat_2d column (col 5): must stay "standard"!
    b_low = tpf_builder(
        tmp_path / "low_ccd_cr",
        col0_1based=210,
        row0_1based=100,
        nx=11,
        ny=50,
        n_cadences=40,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=70.0,
        seed=404,
    )
    sm_low = next(b_low.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_low, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][cr_cads, 4, sm_c0 + 5] = 15_000_000
        sh.flush()

    cal_low = recalibrate_tpf(
        b_low.tpf_path,
        ddir=b_low.ddir,
        cache_dir=tmp_path / "c_low_cr",
        smear="automatic",
        offline=True,
    )
    assert cal_low.hdu[0].header["SMEARMOD"] == "standard"
    assert np.all(np.isnan(cal_low.hdu[1].data["FLUX"][cr_cads, :, 5]))
    clean_low = np.setdiff1d(np.arange(40), cr_cads)
    assert np.all(np.isfinite(cal_low.hdu[1].data["FLUX"][clean_low, :, 5]))

    # 2. Upper-CCD bright star (row0=1993, ny=56 -> row 2048) under smear="alternate" with 3
    # non-consecutive CR spikes on clean flank anchor col 6 (±1 adjacent to core bleed col 7):
    # col 6 must NOT be evicted into c_bleed_mask; only cr_cads on col 6 are NaN!
    b_up = tpf_builder(
        tmp_path / "up_ccd_flank_cr",
        col0_1based=210,
        row0_1based=1993,
        nx=15,
        ny=56,
        n_cadences=40,
        bleed_in_smrow=True,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=75.0,
        seed=405,
    )
    # Core bleed is on col 7; inject 3 non-consecutive CR hits on adjacent clean flank col 6,
    # a glare-separated pair [1, 3] (glared cad 2) on col 2, and a 2-cadence blip [10, 11] on col 3!
    assert not np.any(b_up.bleed_mask[:, 6])
    with fits.open(b_up.tpf_path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][2, :38, :] = 15_000_000
        hdul.flush()
    sm_up = next(b_up.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_up, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][cr_cads, 3, sm_c0 + 6] = 15_000_000
        sh[1].data["SMROW_RAW"][[1, 3], 4, sm_c0 + 2] = 15_000_000
        sh[1].data["SMROW_RAW"][[10, 11], 4, sm_c0 + 3] = 15_000_000
        sh.flush()

    cal_up = recalibrate_tpf(
        b_up.tpf_path,
        ddir=b_up.ddir,
        cache_dir=tmp_path / "c_up_cr",
        smear="alternate",
        offline=True,
    )
    assert np.all(np.isnan(cal_up.hdu[1].data["FLUX"][cr_cads, :, 6]))
    assert np.all(np.isnan(read_smear_err(cal_up, apply_quality_mask=False)[cr_cads, 6]))
    clean_up6 = np.setdiff1d(np.arange(40), np.append(cr_cads, 2))
    assert np.all(np.isfinite(cal_up.hdu[1].data["FLUX"][clean_up6, :, 6]))
    clean_up7 = np.setdiff1d(np.arange(40), [2])
    assert np.all(np.isfinite(cal_up.hdu[1].data["FLUX"][clean_up7, :, 7]))
    assert np.all(np.isnan(cal_up.hdu[1].data["FLUX"][[1, 3], :, 2]))
    assert np.all(np.isfinite(cal_up.hdu[1].data["FLUX"][[4, 5, 6], :, 2]))
    assert np.all(np.isnan(cal_up.hdu[1].data["FLUX"][[10, 11], :, 3]))
    assert np.all(np.isfinite(cal_up.hdu[1].data["FLUX"][[12, 13, 14], :, 3]))


def test_multichunk_partial_flank_sat_chunk_invariance_and_per_col_unres_fallback(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """chunk_rows=8 matches chunk_rows=16 on mixed flank-sat chunks; per-col fallback holds."""
    ny, nx = 60, 15
    sm_c0 = 210 - 1 - 44

    # 1. T-shaped stamp where T-shaft spans cols 6..9 on rows 0..21 & 37..59, crossbar spans
    # rows 22..36 across all cols 0..14, and central col 7 bleeds across rows 19..41 (LDE-dilating
    # to col 8 in Output A, leaving col 7 clean rows strictly inside the T-shaft where cols 6 & 9
    # are the shaft flank anchors!).
    t_unalloc = np.zeros((ny, nx), dtype=bool)
    t_unalloc[:22, :6] = True
    t_unalloc[37:, :6] = True
    t_unalloc[:22, 10:] = True
    t_unalloc[37:, 10:] = True

    b_mix = tpf_builder(
        tmp_path / "mc_mixed_chunk",
        col0_1based=210,
        row0_1based=1989,
        nx=nx,
        ny=ny,
        n_cadences=24,
        bleed_in_smrow=False,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.6,
        sky_dark_level=80.0,
        seed=406,
    )
    glare_mix = np.array([12, 14, 15, 16, 17, 18, 20, 21, 22], dtype=int)
    flank_cr_mix = np.array([13, 19], dtype=int)  # 2 / 15 = 13.3% < 15% (min_rec = 3)
    with fits.open(b_mix.tpf_path, mode="update", memmap=False) as hdul:
        raw_m = hdul[1].data["RAW_CNTS"].copy()
        raw_m[:, 19:42, 7] = 15_000_000
        # Chunk 1 (cads 12..23): 9 wide-field glare frames; 2 non-consecutive transient flank
        # smrow saturation frames [13, 19] on shaft cols 6..9 (2/3 > 50% of Chunk 1's
        # active_good cadences [13, 19, 23]!), plus 1 clean anchorable frame [23]!
        raw_m[glare_mix, 22:37, :] = 15_000_000
        raw_m[:, t_unalloc] = -1
        hdul[1].data["RAW_CNTS"] = raw_m
        hdul.flush()

    sm_mix = next(b_mix.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_mix, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][:, :, sm_c0 + 7] = 15_000_000
        # Saturate shaft anchor columns (6, 8, 9) in SMROW_RAW on flank_cr_mix [13, 19]
        sh[1].data["SMROW_RAW"][flank_cr_mix, :, sm_c0 + 6] = 15_000_000
        sh[1].data["SMROW_RAW"][flank_cr_mix, :, sm_c0 + 8 : sm_c0 + 10] = 15_000_000
        sh.flush()

    cal_c24 = recalibrate_tpf(
        b_mix.tpf_path,
        ddir=b_mix.ddir,
        cache_dir=tmp_path / "c_mix24",
        smear="alternate",
        chunk_rows=24,
        offline=True,
    )
    cal_c12 = recalibrate_tpf(
        b_mix.tpf_path,
        ddir=b_mix.ddir,
        cache_dir=tmp_path / "c_mix12",
        smear="alternate",
        chunk_rows=12,
        offline=True,
    )
    np.testing.assert_array_equal(read_pixel_quality(cal_c12), read_pixel_quality(cal_c24))
    assert not np.any((read_pixel_quality(cal_c12) & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    f12 = cal_c12.hdu[1].data["FLUX"]
    f24 = cal_c24.hdu[1].data["FLUX"]
    # Cadence 23 on col 7 clean shaft rows MUST stay finite in chunk_rows=12 matching chunk_rows=24!
    assert np.all(np.isfinite(f12[23, :16, 7]))
    assert np.all(np.isnan(f12[flank_cr_mix, :16, 7]))
    np.testing.assert_array_equal(np.isnan(f12), np.isnan(f24))
    np.testing.assert_allclose(f12, f24, rtol=2e-3, atol=0.5, equal_nan=True)

    # 2. Per-column fallback: unanchored tip col 7 is finite ONLY on QUALITY!=0 cadences
    # (transiently saturated on clean cadences so col_ever_clean_fin[7]==False while
    # col_ever_any_fin[7]==True), whereas cols != 7 have col_ever_clean_fin==True!
    tip_only = np.zeros((ny, nx), dtype=bool)
    tip_only[:20, :6] = True
    tip_only[:20, 8:] = True
    b_pcol = tpf_builder(
        tmp_path / "mc_percol_unres",
        col0_1based=210,
        row0_1based=1989,
        nx=nx,
        ny=ny,
        n_cadences=16,
        bleed_in_smrow=True,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.6,
        sky_dark_level=75.0,
        seed=407,
    )
    with fits.open(b_pcol.tpf_path, mode="update", memmap=False) as hdul:
        raw_p = hdul[1].data["RAW_CNTS"].copy()
        # Make fin_count_2d[:16, 7] == 3 > 2 with sat_count_2d == 1 < 2 (raw_sat_2d False), while
        # ±1-row & downstream LDE dilation in trans_c masks cads 0..2 on col 7 to NaN
        # (col_ever_clean_fin[7] == False) and QUALITY==32 cad 15 stays finite & unanchored!
        raw_p[:, tip_only] = -1
        raw_p[:, 16:, 7] = -1
        raw_p[0, 0:16:2, 7] = 15_000_000
        raw_p[1, 1:16:2, 7] = 15_000_000
        raw_p[2, :16, 6] = 15_000_000
        raw_p[3:15, :16, 7] = -1
        raw_p[15, :20, 6] = -1
        hdul[1].data["RAW_CNTS"] = raw_p
        hdul[1].data["QUALITY"][15] = 32
        hdul.flush()

    sm_pcol = next(b_pcol.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_pcol, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][:, :, sm_c0 + 7] = 15_000_000
        sh.flush()

    cal_p8 = recalibrate_tpf(
        b_pcol.tpf_path,
        ddir=b_pcol.ddir,
        cache_dir=tmp_path / "c_pcol8",
        smear="alternate",
        chunk_rows=8,
        offline=True,
    )
    cal_p16 = recalibrate_tpf(
        b_pcol.tpf_path,
        ddir=b_pcol.ddir,
        cache_dir=tmp_path / "c_pcol16",
        smear="alternate",
        chunk_rows=16,
        offline=True,
    )
    pq_p8 = read_pixel_quality(cal_p8)
    pq_p16 = read_pixel_quality(cal_p16)
    assert np.all((pq_p8[:, 7] & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    np.testing.assert_array_equal(pq_p8, pq_p16)

    # 3. 5-chunk RB1 duty-cycle gate (n_cad=40, chunk_rows=8) & M4 2-cadence / glare-bridged blips:
    # (a) 1 bad chunk out of 5 (20% unresolved <= 20%) keeps SMEAR_UNRESOLVED==False and blanks
    # only Chunk 4; (b) 4 bad chunks out of 5 (80% unresolved > 20%) stamps SMEAR_UNRESOLVED==True!
    for label_rb1, bad_slice, expect_unres in (
        ("1of5_bad_20pct", slice(32, 40), False),
        ("4of5_bad_80pct", slice(8, 40), True),
    ):
        b_5ch = tpf_builder(
            tmp_path / f"mc_5ch_{label_rb1}",
            col0_1based=210,
            row0_1based=1989,
            nx=nx,
            ny=ny,
            n_cadences=40,
            bleed_in_smrow=True,
            include_bleed=False,
            flag_bad_cadence=False,
            noise_sigma=0.6,
            sky_dark_level=75.0,
            seed=508,
        )
        with fits.open(b_5ch.tpf_path, mode="update", memmap=False) as hdul:
            raw_5 = hdul[1].data["RAW_CNTS"].copy()
            raw_5[:, 16:, 7] = 15_000_000
            raw_5[:, tip_only] = -1
            # Remove col 6 tip anchor on bad_slice chunks so col 7 is unanchored in those chunks
            raw_5[bad_slice, :20, 6] = -1
            hdul[1].data["RAW_CNTS"] = raw_5
            hdul.flush()

        sm_5 = next(b_5ch.ddir.glob("*-smrow-*-s_col.fits"))
        with fits.open(sm_5, mode="update", memmap=False) as sh:
            sh[1].data["SMROW_RAW"][:, :, sm_c0 + 7] = 15_000_000
            sh.flush()

        cal_by_ch = {
            ch: recalibrate_tpf(
                b_5ch.tpf_path,
                ddir=b_5ch.ddir,
                cache_dir=tmp_path / f"c_5ch_{label_rb1}_{ch}",
                smear="alternate",
                chunk_rows=ch,
                offline=True,
            )
            for ch in (8, 16, 40)
        }
        cal_ref5 = cal_by_ch[40]
        pq_ref5 = read_pixel_quality(cal_ref5)
        f_ref5 = cal_ref5.hdu[1].data["FLUX"]
        se_ref5 = read_smear_err(cal_ref5, apply_quality_mask=False)
        assert se_ref5 is not None
        for ch_k, cal_5 in cal_by_ch.items():
            pq_5 = read_pixel_quality(cal_5)
            np.testing.assert_array_equal(
                pq_5, pq_ref5, err_msg=f"PQ mismatch at chunk_rows={ch_k}"
            )
            got_unres_7 = bool(np.all((pq_5[:, 7] & int(PixelQuality.SMEAR_UNRESOLVED)) != 0))
            assert got_unres_7 is expect_unres
            f5 = cal_5.hdu[1].data["FLUX"]
            se5 = read_smear_err(cal_5, apply_quality_mask=False)
            assert se5 is not None
            np.testing.assert_array_equal(np.isnan(f5), np.isnan(f_ref5))
            np.testing.assert_allclose(f5, f_ref5, rtol=2e-3, atol=0.5, equal_nan=True)
            np.testing.assert_allclose(se5, se_ref5, rtol=2e-3, atol=0.5, equal_nan=True)
            if not expect_unres:
                # 1/5 bad chunk (32..39) blanked on col 7; clean chunks (0..31) finite!
                assert np.all(np.isnan(f5[32:40, :14, 7]))
                assert np.all(np.isfinite(f5[:32, :14, 7]))
            else:
                # 4/5 bad chunks: SMEAR_UNRESOLVED==True spatially, visual tip FLUX finite on 0..39!
                assert np.all(np.isfinite(f5[:, :12, 7]))
                assert np.all(se5[:, 7] > 500.0)



def _flank_clamp_stamp(
    *, one_sided: bool, bleed_col: int, nx: int, n_t: int = 200, sigma: float = 3.0
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Stamp with a steep static column gradient, one saturated bleed column, Gaussian noise."""
    rng = np.random.default_rng(11)
    ny = 60
    raw_sat = np.zeros((ny, nx), dtype=bool)
    raw_sat[25:36, bleed_col] = True
    xx = np.broadcast_to(np.arange(nx, dtype=np.float64), (ny, nx))
    sci = 300.0 + 40.0 * xx[None] + rng.normal(0.0, sigma, size=(n_t, ny, nx))
    sci[:, raw_sat] = 2.0e5
    if one_sided:
        sci[:, :, bleed_col + 1 :] = np.nan
    return sci, np.full((n_t, ny, nx), sigma), raw_sat


def _alt_smear_with_pedestal(
    sci: np.ndarray, sigma: np.ndarray, raw_sat: np.ndarray
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    nx = raw_sat.shape[1]
    ped = np.zeros(nx, dtype=np.float64)
    m_hat, m_err, unres, _ = _estimate_alternate_smear_stamp(
        sci_pre_smear=sci,
        sci_sigma_pre=sigma,
        flat_2d=np.ones(raw_sat.shape),
        collat_smear_stamp=None,
        collat_smear_err_stamp=None,
        collat_sm_sat_cols=None,
        off_target_smear=None,
        off_target_smear_err=None,
        raw_sat_2d=raw_sat,
        sat_bleed_2d=raw_sat,
        strap_col_mask=np.zeros(nx, dtype=bool),
        source_mask_2d=np.zeros(raw_sat.shape, dtype=bool),
        config=AlternateSmearConfig(flank_width=4, min_clean_rows=5, row0_1based=1989),
        pedestal_rms_out=ped,
    )
    assert not unres[raw_sat.any(axis=0)].any()
    return m_hat, m_err, ped


def test_one_sided_flank_clamp_excludes_static_pedestal_from_smear_err() -> None:
    """One-sided flank-clamped SMEAR_ERR is cadence-to-cadence noise; the pedestal is separate."""
    int_time_denom = 1.98 * 0.99  # e-/frame -> e-/s, as ``smear_rate_denom``

    # One-sided: bleed on the right-hand edge column, steep static spatial gradient (40 e-/col).
    sci, sig, sat = _flank_clamp_stamp(one_sided=True, bleed_col=8, nx=9)
    m_hat, m_err, ped = _alt_smear_with_pedestal(sci, sig, sat)
    emp_std = float(np.std(m_hat[:, 8] / int_time_denom, ddof=1))
    smear_err = float(np.median(m_err[:, 8] / int_time_denom))
    # Previously inflated by the static pedestal (~50 e-/s, ~180x the 0.28 e-/s scatter).
    assert 0.8 <= smear_err / emp_std <= 1.2
    ped_rate = float(ped[8] / int_time_denom)
    assert ped_rate > 10.0 * smear_err
    # The pedestal bounds the real static offset of the one-sided estimate.
    static_offset = abs(float(np.mean(m_hat[:, 8]))) / int_time_denom
    assert 0.5 * static_offset <= ped_rate <= 2.0 * static_offset
    assert np.all(ped[:8] == 0.0)

    # Symmetric two-sided flanks: no clamp, so a zero pedestal and unchanged noise-level error.
    sci2, sig2, sat2 = _flank_clamp_stamp(one_sided=False, bleed_col=5, nx=11)
    m_hat2, m_err2, ped2 = _alt_smear_with_pedestal(sci2, sig2, sat2)
    emp_std2 = float(np.std(m_hat2[:, 5] / int_time_denom, ddof=1))
    assert np.all(ped2 == 0.0)
    assert 0.8 <= float(np.median(m_err2[:, 5] / int_time_denom)) / emp_std2 <= 1.2
