"""v2.0.2: intermittent saturation is a static mask, glare is flagged, stale caches rebuild."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pytest
from astropy.io import fits

from mundey import PixelQuality, desmear_calibrated_cutout, read_pixel_quality, recalibrate_tpf
from mundey.archive import ALT_SMEAR_CACHE_VERSION, BLF_CACHE_VERSION
from mundey.calibration import (
    MIN_SAT_CADENCES_STATIC_MASK,
    SCATTERED_LIGHT_QUALITY_BIT,
    _find_valid_tvcol_blf,
    _recurrent_connected_raw_sat_2d,
    _smear_cache_matches_cutout,
)

SAT_ADU = 15_000_000  # far above full well, so the pixel is saturated on that cadence


# --------------------------------------------------------------------------------------------
# Item 1: pixels that saturate intermittently are masked on every cadence
# --------------------------------------------------------------------------------------------


def test_static_mask_rule_counts_intermittent_saturation_but_not_cosmic_rays() -> None:
    """3+ saturated cadences seed the static mask; 1 or 2 (cosmic-ray-like) do not."""
    n_cad = 200  # 15% duty would need 30 cadences, so none of these is "persistent"
    sat = np.zeros((12, 20), dtype=np.int64)
    fin = np.full((12, 20), n_cad, dtype=np.int64)
    sat[5, 2] = MIN_SAT_CADENCES_STATIC_MASK  # fewest cadences that count
    sat[5, 8] = MIN_SAT_CADENCES_STATIC_MASK - 1  # a cosmic ray or two
    sat[5, 14] = 1  # a single cosmic ray
    mask = _recurrent_connected_raw_sat_2d(sat, fin)
    assert mask[5, 2]
    assert not mask[5, 8]
    assert not mask[5, 14]
    assert int(mask.sum()) == 1


def test_static_mask_rule_ignores_tiny_stamps_unchanged() -> None:
    """The one-cadence tiny-slice fallback (<= 2 finite cadences) still works."""
    sat = np.zeros((4, 4), dtype=np.int64)
    fin = np.full((4, 4), 2, dtype=np.int64)
    sat[1, 1] = 1
    assert _recurrent_connected_raw_sat_2d(sat, fin)[1, 1]


def _set_cadences_saturated(path: Path, cadences: np.ndarray, row: int, col: int) -> None:
    with fits.open(path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][cadences, row, col] = SAT_ADU
        hdul.flush()


def _blank_whole_frame(tpf_path: Path, ddir: Path, glare_cads: np.ndarray) -> None:
    """Saturate every pixel (and the collateral smear rows) on ``glare_cads``."""
    with fits.open(tpf_path, mode="update", memmap=False) as hdul:
        hdul[1].data["RAW_CNTS"][glare_cads, :, :] = SAT_ADU
        hdul.flush()
    smrow_path = next(ddir.glob("*-smrow-*-s_col.fits"))
    with fits.open(smrow_path, mode="update", memmap=False) as hdul:
        hdul[1].data["SMROW_RAW"][glare_cads, :, :] = SAT_ADU
        hdul.flush()


def _expected_footprint(shape: tuple[int, int], row: int, col: int, col_down: int) -> np.ndarray:
    """One saturated pixel, dilated by +/-1 row and the downstream serial (LDE) neighbour."""
    out = np.zeros(shape, dtype=bool)
    out[row - 1 : row + 2, col] = True
    out[row, col_down] = True
    return out


@pytest.fixture
def glare_and_intermittent_bundle(tpf_builder, tmp_path: Path):
    """Output-A stamp with 4 glare cadences, in a state before any intermittent saturation."""
    n_cad, ny, nx = 40, 22, 15
    bundle = tpf_builder(
        tmp_path / "stamp",
        col0_1based=210,
        row0_1based=500,
        nx=nx,
        ny=ny,
        n_cadences=n_cad,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=60.0,
        seed=96,
    )
    glare_cads = np.array([4, 5, 28, 29])
    _blank_whole_frame(bundle.tpf_path, bundle.ddir, glare_cads)
    return bundle, glare_cads


@pytest.mark.parametrize(
    ("smear", "chunk_rows"), [("standard", 4096), ("standard", 9), ("alternate", 9)]
)
def test_intermittent_saturation_is_static_mask_and_glare_does_not_count(
    glare_and_intermittent_bundle, tmp_path: Path, smear: str, chunk_rows: int
) -> None:
    """Pixel saturating on 4 kept cadences: static SAT_BLEED, finite flux; CR pixel untouched."""
    bundle, glare_cads = glare_and_intermittent_bundle
    kw = {"ddir": bundle.ddir, "smear": smear, "chunk_rows": chunk_rows, "offline": True}
    shape = (22, 15)

    # Baseline: only glare. Glare saturates every pixel on 4 cadences (>= 3), so if glare
    # counted, the whole stamp would be masked; it must not.
    base = recalibrate_tpf(bundle.tpf_path, cache_dir=tmp_path / "c_base", **kw)
    pq_base = read_pixel_quality(base)
    assert int(np.sum(pq_base == 0)) > 240

    r_int, c_int = 10, 3  # far from the bleed column (nx // 2 == 7); Output A reads out forward
    r_cr, c_cr = 17, 12
    intermittent_cads = np.array([8, 15, 22, 34])  # 4 of 36 kept cadences, 11% < 15%
    cr_cad = np.array([19])
    _set_cadences_saturated(bundle.tpf_path, intermittent_cads, r_int, c_int)
    _set_cadences_saturated(bundle.tpf_path, cr_cad, r_cr, c_cr)

    cal = recalibrate_tpf(bundle.tpf_path, cache_dir=tmp_path / "c_new", **kw)
    pq = read_pixel_quality(cal)
    sat_new = (pq & int(PixelQuality.SAT_BLEED)) != 0
    sat_base = (pq_base & int(PixelQuality.SAT_BLEED)) != 0

    # Exactly the intermittent pixel and its usual dilation are newly masked; the lone
    # cosmic ray adds nothing to the static mask.
    np.testing.assert_array_equal(
        sat_new & ~sat_base, _expected_footprint(shape, r_int, c_int, c_int + 1) & ~sat_base
    )
    assert sat_new[r_int, c_int]
    assert not sat_new[r_cr, c_cr]

    # The mask no longer depends on flux: the pixel is finite on every non-glare cadence
    # (a per-cadence NaN would drop it exactly when the star is brightest).
    flux = cal.hdu[1].data["FLUX"]
    kept = np.setdiff1d(np.arange(flux.shape[0]), glare_cads)
    assert np.all(np.isfinite(flux[kept][:, r_int, c_int]))
    assert np.all(np.isnan(flux[glare_cads]))
    # The cosmic ray is still blanked on its one cadence (per-cadence rule is unchanged).
    assert np.isnan(flux[cr_cad[0], r_cr, c_cr])
    assert np.all(np.isfinite(flux[kept][kept != cr_cad[0]][:, r_cr, c_cr]))


def test_cutout_desmear_uses_the_same_intermittent_rule(tpf_builder, tmp_path: Path) -> None:
    """``desmear_calibrated_cutout`` builds the static mask with the same rule."""
    import lightkurve as lk

    bundle = tpf_builder(
        tmp_path / "cut",
        col0_1based=210,
        row0_1based=500,
        nx=15,
        ny=22,
        n_cadences=40,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=60.0,
        seed=96,
    )
    with fits.open(bundle.tpf_path) as src:
        h0, h1, h2 = src[0].copy(), src[1].copy(), src[2].copy()
    flux = (bundle.true_star_cube + bundle.true_sky_cube).astype(np.float32)
    flux[:, bundle.bleed_mask] = np.float32(2.5e5)
    r, c = 10, 3
    flux[[8, 15, 22, 34], r, c] = np.float32(2.5e5)  # above the saturation threshold
    flux[19, 17, 12] = np.float32(2.5e5)  # single cosmic ray
    h1.data["FLUX"] = flux
    desm = desmear_calibrated_cutout(lk.TessTargetPixelFile(fits.HDUList([h0, h1, h2])))
    sat = (read_pixel_quality(desm) & int(PixelQuality.SAT_BLEED)) != 0
    assert sat[r, c]
    assert not sat[17, 12]
    assert np.all(np.isfinite(desm.hdu[1].data["FLUX"][:, r, c]))


# --------------------------------------------------------------------------------------------
# Item 2: glare-blanked cadences carry the standard TESS scattered-light QUALITY bit
# --------------------------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("smear", "chunk_rows"),
    [("standard", 4096), ("standard", 9), ("automatic", 9), ("alternate", 9)],
)
def test_glare_cadences_get_scattered_light_quality_bit(
    glare_and_intermittent_bundle, tmp_path: Path, smear: str, chunk_rows: int
) -> None:
    """QUALITY has bit 4096 on exactly the glare cadences and the input flags are kept."""
    bundle, glare_cads = glare_and_intermittent_bundle
    with fits.open(bundle.tpf_path) as src:
        quality_in = np.asarray(src[1].data["QUALITY"]).copy()
    assert not np.any(quality_in & SCATTERED_LIGHT_QUALITY_BIT)

    cal = recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=tmp_path / "c",
        smear=smear,
        chunk_rows=chunk_rows,
        offline=True,
    )
    quality = np.asarray(cal.hdu[1].data["QUALITY"])
    flagged = (quality & SCATTERED_LIGHT_QUALITY_BIT) != 0
    np.testing.assert_array_equal(np.flatnonzero(flagged), glare_cads)
    # The flag is added to what SPOC wrote; nothing else changes.
    np.testing.assert_array_equal(quality & ~SCATTERED_LIGHT_QUALITY_BIT, quality_in)
    # Every flagged cadence really is blanked, so the flag tells glare apart from a dropout.
    assert np.all(np.isnan(cal.hdu[1].data["FLUX"][flagged]))


def test_cutout_desmear_flags_glare_cadences(tpf_builder, tmp_path: Path) -> None:
    """The FFI-cutout path stamps the same bit on its glare cadences."""
    import lightkurve as lk

    bundle = tpf_builder(
        tmp_path / "cutglare",
        col0_1based=210,
        row0_1based=500,
        nx=15,
        ny=22,
        n_cadences=40,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.8,
        sky_dark_level=60.0,
        seed=96,
    )
    glare_cads = np.array([4, 5, 28, 29])
    with fits.open(bundle.tpf_path) as src:
        h0, h1, h2 = src[0].copy(), src[1].copy(), src[2].copy()
    flux = (bundle.true_star_cube + bundle.true_sky_cube).astype(np.float32)
    flux[:, bundle.bleed_mask] = np.float32(2.5e5)
    flux[glare_cads] = np.float32(2.5e5)
    h1.data["FLUX"] = flux
    desm = desmear_calibrated_cutout(lk.TessTargetPixelFile(fits.HDUList([h0, h1, h2])))
    flagged = (np.asarray(desm.hdu[1].data["QUALITY"]) & SCATTERED_LIGHT_QUALITY_BIT) != 0
    np.testing.assert_array_equal(np.flatnonzero(flagged), glare_cads)


# --------------------------------------------------------------------------------------------
# Item 3: every cache type rejects a cache from an older algorithm
# --------------------------------------------------------------------------------------------


def _current_header(**extra) -> fits.Header:
    hdr = fits.Header()
    hdr["BLFVER"] = BLF_CACHE_VERSION
    hdr["CADMATCH"] = "cadenceno"
    hdr["SRCMASK"] = "NONE"
    for key, val in extra.items():
        hdr[key] = val
    return hdr


def test_cache_header_version_gate_covers_standard_and_alternate() -> None:
    """``BLFVER`` is checked for the standard cache too; ``SMEARVER`` stays alternate-only."""
    bounds = (45, 15, 1, 22)
    std_kw = {"smear_mode": "standard"}
    alt_kw = {"smear_mode": "alternate", "cutout_bounds": bounds}
    alt_cards = {
        "SMEARMOD": "alternate",
        "SMEARVER": ALT_SMEAR_CACHE_VERSION,
        "CRVAL1P": 45,
        "CUTNX": 15,
        "CRVAL2P": 1,
        "CUTNY": 22,
    }
    assert _smear_cache_matches_cutout(_current_header(), **std_kw)
    assert _smear_cache_matches_cutout(_current_header(**alt_cards), **alt_kw)

    for stale in (BLF_CACHE_VERSION - 1, 0, True, "junk"):
        hdr = _current_header()
        hdr["BLFVER"] = stale
        assert not _smear_cache_matches_cutout(hdr, **std_kw), stale
        hdr_alt = _current_header(**alt_cards)
        hdr_alt["BLFVER"] = stale
        assert not _smear_cache_matches_cutout(hdr_alt, **alt_kw), stale

    no_ver = _current_header()
    del no_ver["BLFVER"]  # a cache written before any version card existed
    assert not _smear_cache_matches_cutout(no_ver, **std_kw)

    stale_alt = _current_header(**{**alt_cards, "SMEARVER": ALT_SMEAR_CACHE_VERSION - 1})
    assert not _smear_cache_matches_cutout(stale_alt, **alt_kw)


def _blf_files(cache_dir: Path) -> tuple[Path, Path]:
    sector_dir = next(cache_dir.glob("s00*"))
    tvcol = next(sector_dir.glob("*tvcol*-blf.fits"))
    smrow = next(p for p in sector_dir.glob("*smrow*-blf.fits") if "-alt-" not in p.name)
    return tvcol, smrow


def test_stale_standard_caches_are_rebuilt_not_reused(tpf_builder, tmp_path: Path) -> None:
    """A tvcol / smrow cache stamped with an old BLFVER and poisoned values is rebuilt."""
    bundle = tpf_builder(
        tmp_path / "stale_src",
        col0_1based=210,
        row0_1based=500,
        nx=10,
        ny=20,
        n_cadences=12,
        bleed_in_smrow=False,
        include_bleed=True,
        flag_bad_cadence=False,
        noise_sigma=0.5,
        sky_dark_level=90.0,
        seed=2022,
    )
    cache_dir = tmp_path / "cache"
    kw = {"ddir": bundle.ddir, "cache_dir": cache_dir, "smear": "standard", "offline": True}
    ref = recalibrate_tpf(bundle.tpf_path, **kw)
    tvcol, smrow = _blf_files(cache_dir)
    for path in (tvcol, smrow):
        with fits.open(path) as hdul:
            assert int(hdul[1].header["BLFVER"]) == BLF_CACHE_VERSION

    assert _find_valid_tvcol_blf_for(bundle, cache_dir) == tvcol  # a current cache is found

    # Age both caches to the previous version and poison them: reuse would change the flux.
    with fits.open(tvcol, mode="update", memmap=False) as hdul:
        hdul[1].header["BLFVER"] = BLF_CACHE_VERSION - 1
        hdul[1].data["1DBLACK"][:] += 500.0
        hdul.flush()
    with fits.open(smrow, mode="update", memmap=False) as hdul:
        hdul[1].header["BLFVER"] = BLF_CACHE_VERSION - 1
        hdul[1].data["SMEAR"][:] += 5_000.0
        hdul.flush()
    assert _find_valid_tvcol_blf_for(bundle, cache_dir) is None

    rebuilt = recalibrate_tpf(bundle.tpf_path, **kw)
    np.testing.assert_allclose(rebuilt.hdu[1].data["FLUX"], ref.hdu[1].data["FLUX"], rtol=1e-5)
    for path in _blf_files(cache_dir):
        with fits.open(path) as hdul:
            assert int(hdul[1].header["BLFVER"]) == BLF_CACHE_VERSION


def _find_valid_tvcol_blf_for(bundle, cache_dir: Path):
    from mundey.archive import CollateralSpec

    with fits.open(bundle.tpf_path) as hdul:
        h0 = hdul[0].header
        sector, camera, ccd = int(h0["SECTOR"]), int(h0["CAMERA"]), int(h0["CCD"])
    spec = CollateralSpec(sector, camera, ccd, "A", "2min", None, None)
    return _find_valid_tvcol_blf(spec, ddir=None, cache_dir=cache_dir)
