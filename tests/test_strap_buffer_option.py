"""Tests for the configurable CCD strap-column buffer (``strap_buffer_px`` / ``STRAPBUF``)."""

from __future__ import annotations

from pathlib import Path

import lightkurve as lk
import numpy as np
import pytest
from astropy.io import fits

from mundey import (
    CalibrationConfig,
    PixelQuality,
    desmear_calibrated_cutout,
    read_pixel_quality,
    recalibrate_tpf,
)
from mundey.archive import ALT_SMEAR_CACHE_VERSION, BLF_CACHE_VERSION
from mundey.calibration import (
    CCID80_STRAP_COLS_RAWX_1BASED,
    _smear_cache_matches_cutout,
    strap_mask_for_rawx_columns,
)
from mundey.cli import _build_parser


def test_default_is_two() -> None:
    """Default ``CalibrationConfig.strap_buffer_px`` stays 2."""
    assert CalibrationConfig().strap_buffer_px == 2


def test_strap_mask_buffer_widths() -> None:
    """``buffer_px=0`` selects exact physical strap columns; larger buffers are nested supersets."""
    cols = np.arange(45, 2093, dtype=np.int64)
    in_range = (CCID80_STRAP_COLS_RAWX_1BASED >= 45) & (CCID80_STRAP_COLS_RAWX_1BASED <= 2092)
    mask0 = strap_mask_for_rawx_columns(cols, buffer_px=0)
    assert int(mask0.sum()) == int(np.sum(in_range))

    for b in (0, 1, 2):
        mb = strap_mask_for_rawx_columns(cols, buffer_px=b)
        mnext = strap_mask_for_rawx_columns(cols, buffer_px=b + 1)
        assert np.all(mb <= mnext)
        assert int(mb.sum()) < int(mnext.sum())


@pytest.mark.parametrize("bad_value", [-1, 9, 1.5, True])
def test_invalid_values_raise(synthetic_1output_tpf: lk.TessTargetPixelFile, bad_value) -> None:
    """Invalid ``strap_buffer_px`` values raise ``ValueError`` naming the argument."""
    with pytest.raises(ValueError, match="strap_buffer_px"):
        recalibrate_tpf(synthetic_1output_tpf, offline=True, strap_buffer_px=bad_value)
    with pytest.raises(ValueError, match="strap_buffer_px"):
        recalibrate_tpf(
            synthetic_1output_tpf,
            config=CalibrationConfig(strap_buffer_px=bad_value),
            offline=True,
        )
    with pytest.raises(ValueError, match="strap_buffer_px"):
        desmear_calibrated_cutout(synthetic_1output_tpf, strap_buffer_px=bad_value)


def test_default_output_unchanged(tpf_builder, tmp_path: Path) -> None:
    """Omitting ``strap_buffer_px`` matches ``strap_buffer_px=2`` bit-for-bit."""
    bundle = tpf_builder(
        tmp_path / "default_unchanged",
        col0_1based=200,
        row0_1based=1800,
        nx=10,
        ny=14,
        n_cadences=20,
        write_collateral=True,
        seed=101,
    )
    cal_default = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "cache_def",
        offline=True,
    )
    cal_explicit = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "cache_exp",
        offline=True,
        strap_buffer_px=2,
    )
    assert np.array_equal(
        cal_default.hdu[1].data["FLUX"], cal_explicit.hdu[1].data["FLUX"], equal_nan=True
    )
    assert np.array_equal(
        cal_default.hdu[1].data["FLUX_ERR"], cal_explicit.hdu[1].data["FLUX_ERR"], equal_nan=True
    )
    assert np.array_equal(read_pixel_quality(cal_default), read_pixel_quality(cal_explicit))
    assert cal_default.hdu[0].header["STRAPBUF"] == 2
    assert cal_explicit.hdu[0].header["STRAPBUF"] == 2


def _strap_col_indices(tpf: lk.TargetPixelFile) -> set[int]:
    pq = read_pixel_quality(tpf)
    return set(np.flatnonzero(np.any((pq & int(PixelQuality.STRAP_COL)) != 0, axis=0)))


def test_buffer_changes_strap_flag_and_header(tpf_builder, tmp_path: Path) -> None:
    """``strap_buffer_px=0`` flags a strict subset of ``2`` and records ``STRAPBUF``."""
    # Physical strap columns in RAWX 1-based include 121, 122, 125, 126, 129, 130.
    bundle = tpf_builder(
        tmp_path / "strap_stamp",
        col0_1based=118,
        row0_1based=1800,
        nx=16,
        ny=14,
        n_cadences=20,
        write_collateral=True,
        seed=303,
    )
    cal0 = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c0",
        offline=True,
        strap_buffer_px=0,
    )
    cal2 = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c2",
        offline=True,
        strap_buffer_px=2,
    )
    strap_cols0 = _strap_col_indices(cal0)
    strap_cols2 = _strap_col_indices(cal2)
    assert len(strap_cols0) > 0
    assert strap_cols0 < strap_cols2
    assert cal0.hdu[0].header["STRAPBUF"] == 0
    assert cal2.hdu[0].header["STRAPBUF"] == 2

    # Cutout desmearing path honours strap_buffer_px and writes STRAPBUF identically.
    cut0 = desmear_calibrated_cutout(bundle.tpf_path, strap_buffer_px=0)
    cut2 = desmear_calibrated_cutout(bundle.tpf_path, strap_buffer_px=2)
    assert _strap_col_indices(cut0) == strap_cols0
    assert _strap_col_indices(cut2) == strap_cols2
    assert cut0.hdu[0].header["STRAPBUF"] == 0
    assert cut2.hdu[0].header["STRAPBUF"] == 2


def test_alt_cache_persists_strapbuf_and_rebuilds_on_mismatch(
    tpf_builder, tmp_path: Path
) -> None:
    """Persisted ``-alt-`` cache carries ``STRAPBUF`` and is rebuilt if requested width differs."""
    bundle = tpf_builder(
        tmp_path / "alt_cache_stamp",
        col0_1based=118,
        row0_1based=1800,
        nx=16,
        ny=14,
        n_cadences=20,
        write_collateral=True,
        seed=404,
    )
    cache_dir = tmp_path / "alt_cache"
    recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
        strap_buffer_px=2,
    )
    alt_files = list((cache_dir / "s0020").glob("*-alt-*-blf.fits"))
    assert len(alt_files) == 1
    with fits.open(alt_files[0], mode="update", memmap=False) as hdul:
        assert hdul[1].header["STRAPBUF"] == 2
        # Poison the cached SMEAR so reusing it for strap_buffer_px=0 would corrupt FLUX.
        hdul[1].data["SMEAR"][:] = 9.0e8
        hdul.flush()

    cal0 = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
        strap_buffer_px=0,
    )
    assert cal0.hdu[0].header["STRAPBUF"] == 0
    assert float(np.nanmedian(np.abs(cal0.hdu[1].data["FLUX"]))) < 1.0e6
    with fits.open(alt_files[0], memmap=False) as hdul:
        assert hdul[1].header["STRAPBUF"] == 0


def _minimal_alt_header(**extra) -> fits.Header:
    hdr = fits.Header()
    hdr["BLFVER"] = BLF_CACHE_VERSION
    hdr["CADMATCH"] = "cadenceno"
    hdr["SRCMASK"] = "NONE"
    hdr["SMEARMOD"] = "alternate"
    hdr["SMEARVER"] = ALT_SMEAR_CACHE_VERSION
    hdr["CRVAL1P"] = 118
    hdr["CUTNX"] = 16
    hdr["CRVAL2P"] = 1800
    hdr["CUTNY"] = 14
    for key, val in extra.items():
        hdr[key] = val
    return hdr


def test_alt_cache_rejected_on_buffer_mismatch() -> None:
    """Alternate smear caches match only for the same ``STRAPBUF`` (missing card defaults to 2)."""
    bounds = (118, 16, 1800, 14)

    hdr_buf2 = _minimal_alt_header(STRAPBUF=2)
    assert _smear_cache_matches_cutout(hdr_buf2, "alternate", bounds, strap_buffer_px=2)
    assert not _smear_cache_matches_cutout(hdr_buf2, "alternate", bounds, strap_buffer_px=1)

    hdr_missing = _minimal_alt_header()
    assert "STRAPBUF" not in hdr_missing
    assert _smear_cache_matches_cutout(hdr_missing, "alternate", bounds, strap_buffer_px=2)
    assert not _smear_cache_matches_cutout(hdr_missing, "alternate", bounds, strap_buffer_px=1)

    hdr_buf1 = _minimal_alt_header(STRAPBUF=1)
    assert _smear_cache_matches_cutout(hdr_buf1, "alternate", bounds, strap_buffer_px=1)
    assert not _smear_cache_matches_cutout(hdr_buf1, "alternate", bounds, strap_buffer_px=2)

    # Standard-mode caches do not use the strap mask, so STRAPBUF is not gated there.
    hdr_std = fits.Header()
    hdr_std["BLFVER"] = BLF_CACHE_VERSION
    hdr_std["CADMATCH"] = "cadenceno"
    hdr_std["SRCMASK"] = "NONE"
    assert _smear_cache_matches_cutout(hdr_std, "standard", strap_buffer_px=1)


def test_cli_flag_parses() -> None:
    """``mundey calibrate`` parses ``--strap-buffer-px`` with default 2."""
    parser = _build_parser()
    args_custom = parser.parse_args(
        ["calibrate", "in.fits", "-o", "out.fits", "--strap-buffer-px", "1"]
    )
    assert args_custom.strap_buffer_px == 1

    args_default = parser.parse_args(["calibrate", "in.fits", "-o", "out.fits"])
    assert args_default.strap_buffer_px == 2
