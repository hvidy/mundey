"""Regression tests for transient perigee-glare saturation and T-shaped sparse SPOC apertures."""

from __future__ import annotations

import hashlib
import warnings
from pathlib import Path

import jax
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
from mundey.calibration import _dilate_vertical_bool, _persistent_sat_mask

_PRECISION_SHA256 = "1e37ee94960aece66e0b5a89be4cdcb39132c78106465d2d152d114b4ce7a42f"
_CONTRACT_SHA256 = "d0a55e3958b2727f157570d9a6c950bd81b2be89d178af66f433bce5bf404795"


def test_perigee_glare_unflagged_cadences_preserve_live_halo_pixels(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """8/100 QUALITY=0 perigee-glare cadences must mask glare frames without wiping SAT_BLEED."""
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
    glare_cads = np.array([5, 6, 44, 45, 46, 47, 88, 89], dtype=int)
    clean_cads = np.setdiff1d(np.arange(n_cad), glare_cads)

    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        assert np.all(hdul[1].data["QUALITY"] == 0)
        hdul[1].data["RAW_CNTS"][glare_cads, :, :] = 15_000_000
        hdul.flush()

    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][glare_cads, :, :] = 15_000_000
        sh.flush()

    cache_alt = tmp_path / "cache_alt"
    cal_cold = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="automatic",
        offline=True,
    )
    cal_warm = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_alt,
        smear="automatic",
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

    # Persistent bleed column is nx // 2 = 7; Output A reads left-to-right so downstream LDE is 8
    expected_sat = _dilate_vertical_bool(bundle.bleed_mask, radius=1)
    expected_sat[:, 8] |= bundle.bleed_mask[:, 7]
    got_sat = (pq & int(PixelQuality.SAT_BLEED)) != 0
    np.testing.assert_array_equal(got_sat, expected_sat)

    assert not np.any((pq & int(PixelQuality.SMEAR_UNRESOLVED)) != 0)
    epq_live = int(np.sum(pq == 0))
    assert epq_live > 700

    flux = cal_cold.hdu[1].data["FLUX"]
    ferr = cal_cold.hdu[1].data["FLUX_ERR"]
    # All 8 full-stamp glare cadences are masked to NaN; all 92 non-glare cadences stay finite
    assert np.all(np.isnan(flux[glare_cads]))
    assert np.all(np.isnan(ferr[glare_cads]))
    assert np.all(np.isfinite(flux[clean_cads]))
    assert np.all(np.isfinite(ferr[clean_cads]))

    # Cold, warm-cached, and multi-chunk calibrations agree
    np.testing.assert_array_equal(read_pixel_quality(cal_warm), pq)
    np.testing.assert_array_equal(read_pixel_quality(cal_chunked), pq)
    np.testing.assert_allclose(
        cal_warm.hdu[1].data["FLUX"], flux, rtol=1e-5, atol=1e-4, equal_nan=True
    )
    np.testing.assert_allclose(
        cal_chunked.hdu[1].data["FLUX"], flux, rtol=1e-2, atol=2.0, equal_nan=True
    )

    # Quantitative truth recovery on unsaturated non-CR clean cadences
    truth = bundle.true_star_cube + bundle.true_sky_cube
    unsat_clean = (~got_sat)[None, :, :] & (bundle.cr_cube[clean_cads] == 0.0)
    med_abs_err = float(
        np.median(np.abs(flux[clean_cads][unsat_clean] - truth[clean_cads][unsat_clean]))
    )
    assert med_abs_err < 3.0
    assert jax.config.jax_enable_x64 is False


def test_perigee_glare_sub_row_2048_stays_standard_and_partial_pixel_glare(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Sub-row-2048 stamps without persistent bloom stay 'standard' despite 8% perigee glare."""
    n_cad = 100
    glare_cads = np.array([10, 11, 12, 13, 60, 61, 62, 63], dtype=int)
    partial_cad = 30
    normal_cads = np.setdiff1d(np.arange(n_cad), np.append(glare_cads, partial_cad))

    bundle = tpf_builder(
        tmp_path / "fomalhaut_std_glare",
        col0_1based=675,  # Output B (reverse readout: downstream LDE is col - 1)
        row0_1based=500,
        nx=13,
        ny=20,
        n_cadences=n_cad,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=60.0,
        seed=96,
    )
    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][glare_cads, :, :] = 15_000_000
        # Inject localized transient saturation (< 25% of stamp) at 2 corner pixels on cadence 30
        hdul[1].data["RAW_CNTS"][partial_cad, 0, :2] = 15_000_000
        hdul.flush()

    sm_path = next(bundle.ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(sm_path, mode="update", memmap=False) as sh:
        sh[1].data["SMROW_RAW"][glare_cads, :, :] = 15_000_000
        sh.flush()

    cal_auto = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c_auto",
        smear="automatic",
        offline=True,
    )
    cal_std_ch = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c_std_ch",
        smear="standard",
        chunk_rows=13,
        offline=True,
    )

    assert cal_auto.hdu[0].header["SMEARMOD"] == "standard"
    pq = read_pixel_quality(cal_auto)
    assert int(np.sum(pq == 0)) > 200
    np.testing.assert_array_equal(read_pixel_quality(cal_std_ch), pq)

    flux = cal_auto.hdu[1].data["FLUX"]
    np.testing.assert_allclose(
        cal_std_ch.hdu[1].data["FLUX"], flux, rtol=1e-6, equal_nan=True
    )
    assert np.all(np.isnan(flux[glare_cads]))
    assert np.all(np.isfinite(flux[normal_cads]))
    # On partial_cad, only the 2 transiently saturated pixels are NaN; remaining pixels stay finite
    assert np.all(np.isnan(flux[partial_cad, 0, :2]))
    assert np.all(np.isfinite(flux[partial_cad, 1:, :]))

    # Verify persistence threshold boundary helper and FFI desmear_calibrated_cutout glare safety
    assert bool(_persistent_sat_mask(np.array([1]), np.array([5]))[0]) is True
    assert bool(_persistent_sat_mask(np.array([19]), np.array([100]))[0]) is False
    assert bool(_persistent_sat_mask(np.array([20]), np.array([100]))[0]) is True

    desm = desmear_calibrated_cutout(bundle.tpf_path)
    pq_desm = read_pixel_quality(desm)
    assert int(np.sum(pq_desm == 0)) > 150
    assert jax.config.jax_enable_x64 is False


def test_t_shaped_sparse_spoc_aperture_alternate_smear_no_nan_poison(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Pollux-like T-shaped RAW_CNTS==-1 outer corners must not poison smear='alternate'."""
    ny, nx = 60, 21
    # Outer columns 0..5 and 15..20 have 15 central active rows (22..36) and 45 RAW_CNTS==-1 rows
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
        # Centred bleed shaft on col 10 spanning rows 15..45 (completely covers T-wings 22..36!)
        bleed_2d[15:46, 10] = True

        with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
            raw = hdul[1].data["RAW_CNTS"].copy()
            raw[:, bleed_2d] = 15_000_000
            raw[:, t_corner] = -1
            # Inject an isolated single-cadence sentinel RAW_CNTS == -1 in a T-wing flank anchor
            raw[3, 28, 5] = -1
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

        expected_fin = np.broadcast_to(active_2d, flux.shape).copy()
        expected_fin[3, 28, 5] = False
        assert np.array_equal(np.isfinite(flux), expected_fin)
        assert np.array_equal(np.isfinite(ferr), expected_fin)
        assert np.all(np.isfinite(serr))

        # Quantitative flux recovery across unsaturated shaft pixels (including col 10 clean ends!)
        truth = bundle.true_star_cube + bundle.true_sky_cube
        sat_mask = (pq & int(PixelQuality.SAT_BLEED)) != 0
        check_3d = expected_fin & (~sat_mask[None, :, :]) & (bundle.cr_cube == 0.0)
        col10_clean_shaft = check_3d[:, :, 10]
        assert np.any(col10_clean_shaft)
        col10_err = np.abs(flux[:, :, 10][col10_clean_shaft] - truth[:, :, 10][col10_clean_shaft])
        assert float(np.median(col10_err)) < 6.0
        assert float(np.median(np.abs(flux[check_3d] - truth[check_3d]))) < 2.5


def test_unallocated_all_nan_column_and_immutable_contracts(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """All-NaN bounding-box columns stay unflagged; _precision.py & _contract.py hashes hold."""
    bundle = tpf_builder(
        tmp_path / "unalloc_col",
        col0_1based=210,
        row0_1based=1993,
        nx=12,
        ny=56,
        n_cadences=10,
        bleed_in_smrow=True,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=1.0,
        sky_dark_level=60.0,
        seed=333,
    )
    with fits.open(bundle.tpf_path, mode="update", memmap=False) as hdul:
        raw = hdul[1].data["RAW_CNTS"].copy()
        raw[:, :, 0] = -1  # Entire column 0 unallocated
        hdul[1].data["RAW_CNTS"] = raw
        hdul.flush()

    cal = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c_unalloc",
        smear="automatic",
        offline=True,
    )
    pq = read_pixel_quality(cal)
    assert np.all((pq[:, 0] & int(PixelQuality.SAT_BLEED)) == 0)
    assert np.all((pq[:, 0] & int(PixelQuality.SMEAR_UNRESOLVED)) == 0)
    assert np.all(np.isnan(cal.hdu[1].data["FLUX"][:, :, 0]))
    assert np.all(np.isfinite(cal.hdu[1].data["FLUX"][:, :, 1:]))

    assert jax.config.jax_enable_x64 is False
    pkg_dir = Path(mundey.__file__).resolve().parent
    prec_sha = hashlib.sha256((pkg_dir / "_precision.py").read_bytes()).hexdigest()
    cont_sha = hashlib.sha256((pkg_dir / "_contract.py").read_bytes()).hexdigest()
    assert prec_sha == _PRECISION_SHA256
    assert cont_sha == _CONTRACT_SHA256
