"""Collateral-first smear selection (``bleed_selection="collateral"``, SMEARVER 5).

The alternate estimator historically replaced the collateral smear of every column with
saturated science pixels or a bloom detection. These tests use a synthetic stamp with a bright
saturated star, bleed across five columns, pointing jitter, a halo gradient, and a collateral
smear that is corrupted (saturated) in only two of those columns.
"""

from __future__ import annotations

import numpy as np
import pytest

from mundey.smear import (
    SMEAR_SRC_ALTERNATE,
    SMEAR_SRC_COLLATERAL,
    SMEAR_SRC_NONE,
    SMEAR_SRC_UNRESOLVED,
    AlternateSmearConfig,
    _estimate_alternate_smear_stamp,
    select_contaminated_columns,
    smear_source_codes,
)

NX, NY, NT = 16, 120, 80
SAT_COLS = (5, 6, 7, 8, 9)  # saturated science pixels (bleed) in these columns
CORRUPT_COLS = (7, 8)  # collateral smear itself saturated in these
SIGMA = 3.0


def _dilate_rows(mask: np.ndarray, n: int) -> np.ndarray:
    out = mask.copy()
    for k in range(1, n + 1):
        out[k:] |= mask[:-k]
        out[:-k] |= mask[k:]
    return out


def make_stamp(seed: int = 3) -> dict:
    """Synthetic stamp: smear is proportional to column flux; collateral is that plus noise."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:NY, 0:NX]
    t = np.arange(NT)
    jx = 0.06 * np.sin(2 * np.pi * t / 23.0) + 0.02 * rng.normal(size=NT)  # pointing jitter [px]
    jy = 0.05 * np.cos(2 * np.pi * t / 17.0) + 0.02 * rng.normal(size=NT)
    star = np.empty((NT, NY, NX))
    for i in range(NT):
        r2 = (xx - (7.0 + jx[i])) ** 2 + (yy - (60.0 + jy[i])) ** 2
        star[i] = 3.0e5 / (1.0 + r2 / 1.5) ** 1.6  # extended halo: gradient across the stamp
    sky = 140.0
    flat = 1.0 + 0.02 * rng.normal(size=(NY, NX))
    true_smear = (0.02 / 1.98) * (star.sum(axis=1) + sky * NY) / NY
    sci = flat * (star + sky) + true_smear[:, None, :] + SIGMA * rng.normal(size=(NT, NY, NX))
    raw_sat = np.zeros((NY, NX), bool)
    raw_sat[55:66, list(SAT_COLS)] = True
    sci = np.where(raw_sat[None], 2.0e5, sci)
    collat = true_smear + 0.5 * rng.normal(size=(NT, NX))
    sm_sat = np.zeros(NX, bool)
    sm_sat[list(CORRUPT_COLS)] = True
    sm_sat_2d = np.broadcast_to(sm_sat[None, :], (NT, NX)).copy()
    collat = np.where(sm_sat_2d, 4000.0 + 300.0 * rng.normal(size=(NT, NX)), collat)
    return {
        "sci": sci,
        "sigma": np.full((NT, NY, NX), SIGMA),
        "flat": flat,
        "collat": collat,
        "collat_err": np.full((NT, NX), 0.5),
        "sm_sat": sm_sat,
        "sm_sat_2d": sm_sat_2d,
        "raw_sat": raw_sat,
        "sat_bleed": _dilate_rows(raw_sat, 1),
        "truth": true_smear,
    }


def run(d: dict, selection: str | None, **overrides):
    """Run the estimator; ``selection=None`` leaves the config default (the legacy behaviour)."""
    cfg_kw = {"flank_width": 2, "min_clean_rows": 5, "row0_1based": 1, "saturation_limit": 2.0e5}
    if selection is not None:
        cfg_kw["bleed_selection"] = selection
    source = np.full(NX, -9, np.int8)
    check = np.full((NT, NX), np.nan)
    anchors = np.zeros((NX, 2), int)
    args = {
        "sci_pre_smear": d["sci"],
        "sci_sigma_pre": d["sigma"],
        "flat_2d": d["flat"],
        "collat_smear_stamp": d["collat"],
        "collat_smear_err_stamp": d["collat_err"],
        "collat_sm_sat_cols": d["sm_sat"],
        "off_target_smear": None,
        "off_target_smear_err": None,
        "raw_sat_2d": d["raw_sat"],
        "sat_bleed_2d": d["sat_bleed"],
        "strap_col_mask": np.zeros(NX, bool),
        "source_mask_2d": np.zeros((NY, NX), bool),
        "collat_sm_sat_2d": d["sm_sat_2d"],
        "config": AlternateSmearConfig(**cfg_kw),
        "source_out": source,
        "consistency_out": check,
        "anchors_out": anchors,
    }
    args.update(overrides)
    m_hat, m_err, unresolved, _ = _estimate_alternate_smear_stamp(**args)
    return m_hat, m_err, unresolved, source, check, anchors


def test_select_contaminated_columns_legacy_and_collateral() -> None:
    sci = np.zeros(NX, bool)
    sci[[5, 6, 7, 8, 9]] = True
    sm = np.zeros(NX, bool)
    sm[[7, 8]] = True
    bloom = np.zeros(NX, bool)
    bloom[2] = True
    legacy = select_contaminated_columns(
        sci_sat_cols=sci, collat_sm_sat_cols=sm, bloom_cols=bloom, config=AlternateSmearConfig()
    )
    assert np.flatnonzero(legacy).tolist() == [2, 5, 6, 7, 8, 9]
    cfg = AlternateSmearConfig(bleed_selection="collateral", collateral_margin_cols=1)
    sel = select_contaminated_columns(
        sci_sat_cols=sci, collat_sm_sat_cols=sm, bloom_cols=bloom, config=cfg
    )
    assert np.flatnonzero(sel).tolist() == [6, 7, 8, 9]  # bloom and science saturation ignored
    cfg0 = AlternateSmearConfig(bleed_selection="collateral", collateral_margin_cols=0)
    sel0 = select_contaminated_columns(
        sci_sat_cols=sci, collat_sm_sat_cols=sm, bloom_cols=bloom, config=cfg0
    )
    assert np.flatnonzero(sel0).tolist() == [7, 8]
    sm_edge = np.zeros(NX, bool)
    sm_edge[[0, NX - 1]] = True
    edge = select_contaminated_columns(
        sci_sat_cols=sci, collat_sm_sat_cols=sm_edge, bloom_cols=bloom, config=cfg
    )
    assert np.flatnonzero(edge).tolist() == [0, 1, NX - 2, NX - 1]
    with pytest.raises(ValueError, match="bleed_selection"):
        select_contaminated_columns(
            sci_sat_cols=sci,
            collat_sm_sat_cols=sm,
            bloom_cols=bloom,
            config=AlternateSmearConfig(bleed_selection="bogus"),  # type: ignore[arg-type]
        )


def test_collateral_mode_keeps_valid_collateral_and_estimates_only_corrupt_columns() -> None:
    d = make_stamp()
    m_hat, m_err, unresolved, source, _, _ = run(d, "collateral")
    # Corrupt columns 7, 8 and one neighbour column each side (margin) are estimated.
    assert np.flatnonzero(source == SMEAR_SRC_ALTERNATE).tolist() == [6, 7, 8, 9]
    valid = source == SMEAR_SRC_COLLATERAL
    assert valid.sum() == NX - 4
    # Columns 5 (saturated science, valid collateral) and all others keep the collateral exactly.
    assert valid[5]
    np.testing.assert_array_equal(m_hat[:, valid], d["collat"][:, valid])
    assert not unresolved.any()
    # The estimated columns agree with the true smear to within the noise of this stamp.
    est = source == SMEAR_SRC_ALTERNATE
    err = m_hat[:, est] - d["truth"][:, est]
    assert np.all(np.abs(np.median(err, axis=0)) < 0.25)
    assert np.all(np.sqrt(np.mean(err**2, axis=0)) < 0.8)
    # Nowhere near the 4000 e-/frame corrupted collateral.
    assert np.all(np.abs(m_hat[:, est]) < 200.0)


def test_legacy_mode_estimates_every_saturated_column_and_is_the_default() -> None:
    d = make_stamp()
    default = run(d, None)
    legacy = run(d, "legacy")
    for a, b in zip(default[:3], legacy[:3], strict=True):
        np.testing.assert_array_equal(a, b)
    source = legacy[3]
    assert np.flatnonzero(source == SMEAR_SRC_ALTERNATE).tolist() == [5, 6, 7, 8, 9]
    valid = source == SMEAR_SRC_COLLATERAL
    np.testing.assert_array_equal(legacy[0][:, valid], d["collat"][:, valid])


def test_per_column_record_is_written() -> None:
    d = make_stamp()
    *_, source, check, anchors = run(d, "collateral")
    assert set(np.unique(source)) <= {SMEAR_SRC_COLLATERAL, SMEAR_SRC_ALTERNATE}
    # The far-row check exists for ordinary columns and agrees with the smear used to ~noise.
    ok = source == SMEAR_SRC_COLLATERAL
    assert np.all(np.isfinite(np.nanmedian(check[:, ok], axis=0)))
    assert np.all(np.abs(np.nanmedian(check[:, ok], axis=0)) < 0.5)
    # Anchors of the estimated block 6..9 are the nearest clean columns either side: 5 and 10.
    assert anchors[6].tolist() == [5, 10]
    assert anchors[9].tolist() == [5, 10]
    assert anchors[0].tolist() == [-1, -1]  # collateral column: no anchors


def test_holdout_forced_clean_column_recovers_collateral_truth() -> None:
    """Hold-out: flag a clean column as contaminated and compare the estimate with its collateral.

    The truth is the measured collateral (valid there) and the true smear; the estimate on this
    stamp is unbiased to ~0.15 e-/frame with an rms of 0.55 e-/frame (the noise floor: the
    collateral itself has 0.5 e-/frame noise), so the asserted bounds are the measured error.
    """
    for hold in (3, 12):
        d = make_stamp()
        d["sm_sat"][hold] = True
        d["sm_sat_2d"][:, hold] = True  # collateral left intact: only the flag changes
        m_hat, m_err, _, source, _, anchors = run(d, "collateral")
        assert source[hold] == SMEAR_SRC_ALTERNATE
        bias = np.median(m_hat[:, hold] - d["truth"][:, hold])
        rms = np.sqrt(np.mean((m_hat[:, hold] - d["truth"][:, hold]) ** 2))
        assert abs(bias) < 0.2
        assert rms < 0.8
        # Against the (valid, noisy) collateral the difference is a little larger.
        assert np.sqrt(np.mean((m_hat[:, hold] - d["collat"][:, hold]) ** 2)) < 1.0
        # Reported error is the right order: neither under- nor grossly over-stated.
        assert 0.5 * rms < np.median(m_err[:, hold]) < 3.0 * rms
        assert anchors[hold, 0] >= 0 and anchors[hold, 1] >= 0


def test_all_nan_column_gets_nan_and_no_source_flag() -> None:
    d = make_stamp()
    d["sci"][:, :, 7] = np.nan  # a whole contaminated column with no science data
    m_hat, m_err, _, source, _, _ = run(d, "collateral")
    assert source[7] == SMEAR_SRC_NONE
    assert np.all(np.isnan(m_hat[:, 7])) and np.all(np.isnan(m_err[:, 7]))
    # Neighbours are unaffected and still estimated.
    assert source[6] == SMEAR_SRC_ALTERNATE and np.all(np.isfinite(m_hat[:, 6]))


def test_smear_source_codes_flags_columns_the_estimator_could_not_resolve() -> None:
    n_t = 10
    m_used = np.ones((n_t, 4))
    m_used[:, 1] = np.nan  # estimated column, no smear at all
    m_used[:3, 2] = np.nan  # 30% of cadences missing: failed
    m_used[:1, 3] = np.nan  # 10% missing: tolerated
    cad_fin = np.ones((n_t, 4), bool)
    src, failed = smear_source_codes(
        c_bleed_mask=np.array([False, True, True, True]),
        unresolved_col_mask=np.zeros(4, bool),
        m_used=m_used,
        cad_fin=cad_fin,
        col_has_fin=np.ones(4, bool),
    )
    assert src.tolist() == [
        SMEAR_SRC_COLLATERAL,
        SMEAR_SRC_UNRESOLVED,
        SMEAR_SRC_UNRESOLVED,
        SMEAR_SRC_ALTERNATE,
    ]
    assert failed.tolist() == [False, True, True, False]


# ---------------------------------------------------------------------------------------------
# End to end through recalibrate_tpf
# ---------------------------------------------------------------------------------------------


def _calibrate(bundle, cache, smear):
    from mundey import recalibrate_tpf

    return recalibrate_tpf(
        bundle.tpf_path, ddir=bundle.ddir, cache_dir=cache, smear=smear, offline=True
    )


def test_recalibrate_alternate_collateral_writes_record_and_round_trips_cache(
    tpf_builder, tmp_path
) -> None:
    bundle = tpf_builder(
        tmp_path / "tpf",
        col0_1based=675,
        row0_1based=2000,
        nx=15,
        ny=15,
        n_cadences=12,
        include_bleed=True,
        bleed_in_smrow=False,
        flag_bad_cadence=False,
        noise_sigma=2.0,
        sky_dark_level=50.0,
        seed=4004,
    )
    cold = _calibrate(bundle, tmp_path / "cache", "alternate_collateral")
    hdr = cold.hdu[0].header
    assert hdr["SMEARMOD"] == "alternate"  # contract value unchanged
    assert hdr["SMEARSEL"] == "collateral"
    rec = cold.hdu["SMEAR_COLS"].data
    assert len(rec) == 15
    assert list(rec["COLUMN"]) == list(range(675, 690))
    assert set(np.unique(rec["SMEARSRC"])) <= {0, 1, 2, -1}
    # The synthetic collateral smear is not saturated, so every column keeps the collateral.
    assert np.all(rec["SMEARSRC"] == SMEAR_SRC_COLLATERAL)
    ok = np.isfinite(rec["SMEAR_USED"])
    np.testing.assert_allclose(rec["SMEAR_USED"][ok], rec["SMEAR_COLLAT"][ok], rtol=1e-5)

    # Warm start from the cache reproduces the record and the flux.
    warm = _calibrate(bundle, tmp_path / "cache", "alternate_collateral")
    np.testing.assert_array_equal(warm.hdu["SMEAR_COLS"].data["SMEARSRC"], rec["SMEARSRC"])
    np.testing.assert_allclose(
        warm.hdu["SMEAR_COLS"].data["SMEAR_USED"], rec["SMEAR_USED"], equal_nan=True
    )
    np.testing.assert_allclose(
        warm.hdu["PIXELS"].data["FLUX"], cold.hdu["PIXELS"].data["FLUX"], equal_nan=True
    )

    # The legacy alternate mode shares no cache with the collateral mode.
    legacy = _calibrate(bundle, tmp_path / "cache", "alternate")
    assert legacy.hdu[0].header["SMEARSEL"] == "legacy"


def test_automatic_mode_defaults_to_collateral_first_selection() -> None:
    from mundey import calibration

    assert calibration.AUTOMATIC_BLEED_SELECTION == "collateral"
    assert calibration._bleed_selection_for("automatic") == "collateral"
    assert calibration._bleed_selection_for("alternate_collateral") == "collateral"
    assert calibration._bleed_selection_for("alternate") == "legacy"  # still selectable by name


def test_recalibrate_automatic_uses_collateral_selection_and_alternate_keeps_legacy(
    tpf_builder, tmp_path
) -> None:
    bundle = tpf_builder(
        tmp_path / "tpf",
        col0_1based=675,
        row0_1based=2034,  # top row is CCD row 2048, so "automatic" resolves to alternate
        nx=15,
        ny=15,
        n_cadences=12,
        include_bleed=True,
        bleed_in_smrow=False,
        flag_bad_cadence=False,
        noise_sigma=2.0,
        sky_dark_level=50.0,
        seed=4004,
    )
    auto = _calibrate(bundle, tmp_path / "c_auto", "automatic")
    assert auto.hdu[0].header["SMEARMOD"] == "alternate"
    assert auto.hdu[0].header["SMEARSEL"] == "collateral"
    legacy = _calibrate(bundle, tmp_path / "c_legacy", "alternate")
    assert legacy.hdu[0].header["SMEARSEL"] == "legacy"
    # Same collateral-first result as asking for it by name.
    named = _calibrate(bundle, tmp_path / "c_named", "alternate_collateral")
    np.testing.assert_array_equal(
        auto.hdu["SMEAR_COLS"].data["SMEARSRC"], named.hdu["SMEAR_COLS"].data["SMEARSRC"]
    )
    np.testing.assert_allclose(
        auto.hdu["PIXELS"].data["FLUX"], named.hdu["PIXELS"].data["FLUX"], equal_nan=True
    )
