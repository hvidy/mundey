"""Tests for mundey.archive (chunked TSCAL/TZERO, S3 mock, --offline) and mundey CLI."""

from __future__ import annotations

import io
from pathlib import Path

import aiohttp
import lightkurve as lk
import numpy as np
import pytest
from astropy.io import fits
from botocore import exceptions as botocore_errors

from mundey import recalibrate_tpf
from mundey.archive import (
    S3_TESS_PUBLIC_ROOT,
    CollateralSpec,
    _download_s3_to_path,
    find_all_cached_blf,
    iter_collateral_chunks,
    resolve_collateral_file,
    resolve_static_models,
)
from mundey.calibration import prefetch_collateral
from mundey.cli import main as cli_main


class FakeS3FileSystem:
    """In-memory mock of anonymous ``s3fs.S3FileSystem`` for deterministic offline CI."""

    def __init__(self, files: dict[str, bytes]) -> None:
        self._files = dict(files)
        self.opened_keys: list[str] = []

    def ls(self, prefix: str) -> list[str]:
        clean = prefix.rstrip("/") + "/"
        return sorted(k for k in self._files if k.startswith(clean))

    def glob(self, pattern: str) -> list[str]:
        import fnmatch

        return sorted(k for k in self._files if fnmatch.fnmatch(k, pattern))

    def open(self, key: str, mode: str = "rb") -> io.BytesIO:
        assert mode == "rb"
        if key not in self._files:
            raise FileNotFoundError(key)
        self.opened_keys.append(key)
        return io.BytesIO(self._files[key])


def test_offline_guard_blocks_before_s3_instantiation(
    monkeypatch: pytest.MonkeyPatch,
    tmp_path: Path,
) -> None:
    """offline=True must raise FileNotFoundError before touching fsspec / network."""

    def _forbid_s3(**_kwargs):
        raise AssertionError("S3 filesystem must NEVER be opened when offline=True")

    monkeypatch.setattr("mundey.archive._open_anon_s3_filesystem", _forbid_s3)

    with pytest.raises(FileNotFoundError, match="offline=True"):
        resolve_static_models(2, 3, cache_dir=tmp_path, offline=True)

    with pytest.raises(FileNotFoundError, match="offline=True"):
        resolve_collateral_file(
            CollateralSpec(sector=6, camera=2, ccd=3, output="B"),
            kind="smrow",
            cache_dir=tmp_path,
            offline=True,
        )


def test_chunked_tscal_tzero_collateral_reader_and_sentinel_masking(tmp_path: Path) -> None:
    """iter_collateral_chunks must stream TSCALn/TZEROn unsigned integer tables in slices."""
    n_rows = 25
    # Unsigned uint16 stored via BZERO/TZERO=32768, TSCAL=1 with sentinel TNULL=-32768
    vals_u16 = (np.arange(n_rows * 4, dtype=np.uint16).reshape(n_rows, 2, 2) + np.uint16(100))
    vals_u16[7, 0, 1] = np.uint16(0)  # raw stored int16 = 0 - 32768 = -32768 == TNULL

    col_time = fits.Column(name="TIME", format="D", array=np.arange(n_rows, dtype=np.float64))
    col_cad = fits.Column(name="CADENCENO", format="J", array=1000 + np.arange(n_rows))
    col_raw = fits.Column(
        name="SMROW_RAW",
        format="4I",
        bscale=1.0,
        bzero=32768,
        null=-32768,
        dim="(2,2)",
        array=vals_u16,
    )
    col_path = tmp_path / "scaled_col.fits"
    tbl = fits.BinTableHDU.from_columns([col_time, col_cad, col_raw])
    fits.HDUList([fits.PrimaryHDU(), tbl]).writeto(col_path, overwrite=True)

    chunks = list(iter_collateral_chunks(col_path, "SMROW_RAW", chunk_rows=10))
    assert [(c[0], c[1]) for c in chunks] == [(0, 10), (10, 20), (20, 25)]

    stacked = np.concatenate([c[4] for c in chunks], axis=0)
    assert stacked.dtype == np.float64
    assert np.isnan(stacked[7, 0, 1])

    mask = np.ones_like(vals_u16, dtype=bool)
    mask[7, 0, 1] = False
    np.testing.assert_allclose(stacked[mask], vals_u16[mask].astype(np.float64))

    # Selective row_indices streaming must skip chunks [0, 10) and [10, 20) completely!
    sub_chunks = list(
        iter_collateral_chunks(
            col_path,
            "SMROW_RAW",
            chunk_rows=10,
            row_indices=np.array([21, 23], dtype=np.int64),
        )
    )
    assert [(c[0], c[1]) for c in sub_chunks] == [(20, 25)]


def test_prefetch_from_mock_s3_stages_jobfs_and_cleans_raw_col(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """prefetch_collateral must fetch from S3, stream chunks, publish -blf, and unlink raw stage."""
    src_dir = tmp_path / "src_gen"
    tpf_builder(
        src_dir,
        col0_1based=200,
        row0_1based=1500,
        nx=8,
        ny=10,
        n_cadences=12,
        sector=6,
        camera=2,
        ccd=3,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.0,
        seed=303,
    )

    # Populate FakeS3FileSystem using real MAST S3 path layout (including 1-s timestamp offset!)
    s3_objects: dict[str, bytes] = {
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018323-2-3-2dblack.fits": (
            src_dir / "tess2018323-2-3-2dblack.fits"
        ).read_bytes(),
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018323-2-3-flat.fits": (
            src_dir / "tess2018323-2-3-flat.fits"
        ).read_bytes(),
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018143203310-41006_100-linearity.xml": (
            src_dir / "tess2018143203310-41006_100-linearity.xml"
        ).read_bytes(),
        (
            f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/"
            "tess2020001000001-s0006-smrow-2-3-a-0165-s_col.fits"
        ): next(src_dir.glob("*-smrow-2-3-a-*-s_col.fits")).read_bytes(),
        (
            f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/"
            "tess2020001000001-s0006-tvcol-2-3-a-0165-s_col.fits"
        ): next(src_dir.glob("*-tvcol-2-3-a-*-s_col.fits")).read_bytes(),
    }
    fake_s3 = FakeS3FileSystem(s3_objects)

    cache_dir = tmp_path / "scratch_cache"
    jobfs_dir = tmp_path / "jobfs"

    published = prefetch_collateral(
        sector=6,
        camera=2,
        ccd=3,
        outputs=("A",),
        cadences=("2min",),
        cache_dir=cache_dir,
        stage_dir=jobfs_dir,
        chunk_rows=5,  # force 3 streaming chunks over 12 cadences
        cleanup_staged_raw=True,
        s3_fs=fake_s3,
    )
    assert len(published) == 5
    for p in published:
        assert p.is_file()

    # Raw staged _col.fits inside $JOBFS were unlinked after -blf.fits publication, and zero .tmp!
    assert list(jobfs_dir.glob("*-s_col.fits")) == []
    assert list(jobfs_dir.glob("*.tmp")) == []
    assert list((cache_dir / "s0006").glob("*.tmp")) == []

    # Subsequent offline recalibrate_tpf succeeds using ONLY the prefetched cache_dir
    out_cal = cli_main(
        [
            "calibrate",
            str(src_dir / "tess2020001000000-s0006-0000000123456789-0165-s_tp.fits"),
            "-o",
            str(tmp_path / "cli_cal_tp.fits"),
            "--cache-dir",
            str(cache_dir),
            "--smear",
            "standard",
            "--offline",
            "--overwrite",
        ]
    )
    assert out_cal == 0
    assert (tmp_path / "cli_cal_tp.fits").is_file()


def test_cli_prefetch_task_id_and_tpf_inference(tpf_builder, tmp_path: Path) -> None:
    """mundey prefetch CLI must support --task-id 0..15 and --tpf inference offline."""
    bundle = tpf_builder(
        tmp_path / "cli_pre",
        col0_1based=200,
        row0_1based=1500,
        nx=6,
        ny=8,
        n_cadences=4,
        sector=9,
        camera=2,  # task_id = (2-1)*4 + (3-1) = 6
        ccd=3,
        include_bleed=False,
        flag_bad_cadence=False,
        noise_sigma=0.0,
        seed=12,
    )
    cache1 = tmp_path / "cache1"
    rc1 = cli_main(
        [
            "prefetch",
            "--sector",
            "9",
            "--task-id",
            "6",
            "--outputs",
            "A",
            "--ddir",
            str(bundle.ddir),
            "--cache-dir",
            str(cache1),
            "--chunk-rows",
            "2",
            "--offline",
        ]
    )
    assert rc1 == 0
    assert len(list((cache1 / "s0009").glob("*-blf.fits"))) == 2

    cache2 = tmp_path / "cache2"
    rc2 = cli_main(
        [
            "prefetch",
            "--tpf",
            str(bundle.tpf_path),
            "--ddir",
            str(bundle.ddir),
            "--cache-dir",
            str(cache2),
            "--offline",
        ]
    )
    assert rc2 == 0
    assert len(list((cache2 / "s0009").glob("*-blf.fits"))) == 2

    # --strict-hpc rejects /fred cache directory via CLI
    with pytest.raises(ValueError, match="under /fred"):
        cli_main(
            [
                "prefetch",
                "--sector",
                "9",
                "--task-id",
                "6",
                "--outputs",
                "A",
                "--cache-dir",
                "/fred/oz440/bad_cache",
                "--strict-hpc",
                "--offline",
            ]
        )


def test_blf_cache_wildcard_excludes_alt_files_and_stamps_e_per_frame_units(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """Standard -blf lookup & prefetch must ignore -alt- caches and stamp e-/frame units."""
    # ticid=322899250 -> '0000000322899250' sorts ASCII-before 4-digit run ID '0165'
    bundle = tpf_builder(
        tmp_path / "alt_vs_std",
        col0_1based=210,
        row0_1based=1993,
        nx=8,
        ny=56,
        n_cadences=6,
        sector=6,
        camera=2,
        ccd=3,
        ticid=322899250,
        bleed_in_smrow=True,
        flag_bad_cadence=False,
        noise_sigma=0.0,
        seed=515,
    )
    cache_dir = tmp_path / "cache"

    # Remove standard smrow -blf if any, and populate ONLY an -alt- cache first:
    # Actually recalibrate_tpf(smear='alternate') builds BOTH standard and -alt-; delete standard!
    recalibrate_tpf(
        bundle.tpf_path,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="alternate",
        offline=True,
    )
    for std_p in (cache_dir / "s0006").glob("*-smrow-*-0165-s_col-blf.fits"):
        std_p.unlink()
    alt_files = list((cache_dir / "s0006").glob("*-alt-s_col-blf.fits"))
    assert len(alt_files) == 1

    # 1. Standard wildcard lookup must NOT match the -alt- cache!
    spec_s6_a = CollateralSpec(sector=6, camera=2, ccd=3, output="A")
    assert (
        find_all_cached_blf(
            spec_s6_a,
            kind="smrow",
            smear_mode="standard",
            cache_dir=cache_dir,
        )
        == []
    )

    # 2. prefetch_collateral must build the missing standard smrow -blf.fits (not skip!)
    prefetch_collateral(
        sector=6,
        camera=2,
        ccd=3,
        outputs=("A",),
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        offline=True,
    )
    std_matches = find_all_cached_blf(
        spec_s6_a,
        kind="smrow",
        smear_mode="standard",
        cache_dir=cache_dir,
    )
    assert std_matches
    std_blf = std_matches[0]
    assert "-alt-" not in std_blf.name

    # 3. Verify TUNIT3/TUNIT4 == 'e-/frame', SMEARMOD == 'standard', and SMROW_SAT extension
    with fits.open(std_blf) as hdul:
        hdr = hdul[1].header
        assert hdr["TUNIT3"] == "e-/frame"
        assert hdr["TUNIT4"] == "e-/frame"
        assert hdr["SMEARMOD"] == "standard"
        assert "CRVAL1P" not in hdr
        assert "SMROW_SAT" in hdul

    # 4. In-memory TPF (tpf.path = None -> wildcard fallback) in smear='standard' offline mode
    # must resolve the standard -blf.fits even though '-0000000322899250-' sorts ahead of '-0165-'!
    for raw_col in bundle.ddir.glob("*-s_col.fits"):
        raw_col.unlink()
    in_mem_tpf = lk.read(bundle.tpf_path)
    in_mem_tpf.path = None
    cal_std = recalibrate_tpf(
        in_mem_tpf,
        ddir=bundle.ddir,
        cache_dir=cache_dir,
        smear="standard",
        offline=True,
    )
    assert np.all(np.isfinite(cal_std.flux.value))


def test_s3_discovery_matches_run_id_and_picks_latest_timestamp_mund_p1(tmp_path: Path) -> None:
    """[MUND-P1] S3 collateral & static-model resolvers must match run ID and pick latest key."""
    # Static models: preferred 2018323 absent -> must pick latest timestamp (2021001 > 2018100)
    s3_files: dict[str, bytes] = {
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018100-2-3-2dblack.fits": b"old-b2d",
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2021001-2-3-2dblack.fits": b"new-b2d",
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018100-2-3-flat.fits": b"old-flat",
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2021001-2-3-flat.fits": b"new-flat",
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2018001000000-41006_100-linearity.xml": b"old-lin",
        f"{S3_TESS_PUBLIC_ROOT}/models/tess2021001000000-41006_100-linearity.xml": b"new-lin",
        # Collateral files with two run IDs (0126 vs 0165) and multiple reprocessing timestamps
        (
            f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/"
            "tess2018349182459-s0006-smrow-2-3-b-0126-s_col.fits"
        ): b"run0126-old",
        (
            f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/"
            "tess2019001000000-s0006-smrow-2-3-b-0126-s_col.fits"
        ): b"run0126-new",
        (
            f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/"
            "tess2020001000000-s0006-smrow-2-3-b-0165-s_col.fits"
        ): b"run0165-latest",
    }
    fake_s3 = FakeS3FileSystem(s3_files)

    models = resolve_static_models(2, 3, cache_dir=tmp_path / "mcache", s3_fs=fake_s3)
    assert models.black2d_path.name == "tess2021001-2-3-2dblack.fits"
    assert models.flat_path.name == "tess2021001-2-3-flat.fits"
    assert models.linearity_path.name == "tess2021001000000-41006_100-linearity.xml"

    # Matching run ID '0126' picks latest timestamp for run '0126' (ignoring '0165')
    tpf_parts_0126 = ("tess2018349182459", "s0006", "0000000322899250", "0126", "s_tp.fits")
    spec_0126 = CollateralSpec(sector=6, camera=2, ccd=3, output="B", tpf_parts=tpf_parts_0126)
    spec_any = CollateralSpec(sector=6, camera=2, ccd=3, output="B")
    col_0126 = resolve_collateral_file(
        spec_0126,
        kind="smrow",
        cache_dir=tmp_path / "ccache1",
        s3_fs=fake_s3,
    )
    assert col_0126.name == "tess2019001000000-s0006-smrow-2-3-b-0126-s_col.fits"
    assert col_0126.read_bytes() == b"run0126-new"

    # Without run ID (or unmatched run ID), picks latest reprocessing timestamp overall ('0165')
    col_latest = resolve_collateral_file(
        spec_any,
        kind="smrow",
        cache_dir=tmp_path / "ccache2",
        s3_fs=fake_s3,
    )
    assert col_latest.name == "tess2020001000000-s0006-smrow-2-3-b-0165-s_col.fits"
    assert col_latest.read_bytes() == b"run0165-latest"

    # Warm local directory with the exact same multi-timestamp / multi-run-ID file set
    # must match cold S3 selection (latest timestamp and matching run ID)!
    local_dir = tmp_path / "local_mirror"
    local_dir.mkdir()
    for s3_k, payload in s3_files.items():
        (local_dir / Path(s3_k).name).write_bytes(payload)

    local_models = resolve_static_models(2, 3, ddir=local_dir, offline=True)
    assert local_models.black2d_path.name == models.black2d_path.name
    assert local_models.flat_path.name == models.flat_path.name
    assert local_models.linearity_path.name == models.linearity_path.name

    local_col_0126 = resolve_collateral_file(
        spec_0126,
        kind="smrow",
        ddir=local_dir,
        offline=True,
    )
    assert local_col_0126.name == col_0126.name

    local_col_latest = resolve_collateral_file(
        spec_any,
        kind="smrow",
        ddir=local_dir,
        offline=True,
    )
    assert local_col_latest.name == col_latest.name


def test_cli_prefetch_honours_1crv5p_build_alt_and_readonly_cache_mund_p2(
    tpf_builder,
    tmp_path: Path,
) -> None:
    """[MUND-P2] prefetch --tpf honours 1CRV5P, supports --build-alt, & readonly cache succeeds."""
    bundle = tpf_builder(
        tmp_path / "ro_src",
        col0_1based=551,
        row0_1based=1993,
        nx=16,  # straddles A (551..556) and B (557..566)
        ny=56,
        n_cadences=6,
        sector=6,
        camera=2,
        ccd=3,
        bleed_in_smrow=True,
        flag_bad_cadence=False,
        noise_sigma=0.0,
        seed=901,
    )
    # Create a Lightkurve cutout restricted strictly to Output B (cols 557..564, including
    # bleed_col = 8 -> RAWX 559) where HDU[2] CRVAL1P stays stale at 551 (Output A)!
    tpf_full = lk.read(bundle.tpf_path)
    sky_b = tpf_full.wcs.pixel_to_world(10, 28)
    tpf_b_cut = tpf_full.cutout(center=sky_b, size=(7, 56))
    assert int(tpf_b_cut.hdu[1].header["1CRV5P"]) >= 557
    cut_path = tmp_path / "tess2020001000000-s0006-0000000123456789-0165-s_tp.fits"
    # Rebuild BinTableHDU cleanly (Lightkurve.cutout() mutates column views/TDIM in-place)
    cut_cols = []
    for c in tpf_b_cut.hdu[1].columns:
        arr = np.array(tpf_b_cut.hdu[1].data[c.name], copy=True)
        fmt_code = c.format[-1]
        if arr.ndim == 3:
            ny_c, nx_c = arr.shape[1], arr.shape[2]
            cut_cols.append(
                fits.Column(
                    name=c.name,
                    format=f"{ny_c * nx_c}{fmt_code}",
                    unit=c.unit,
                    dim=f"({nx_c},{ny_c})",
                    null=c.null,
                    array=arr,
                )
            )
        else:
            cut_cols.append(
                fits.Column(
                    name=c.name,
                    format=fmt_code,
                    unit=c.unit,
                    null=c.null,
                    array=arr,
                )
            )
    cut_hdr1 = tpf_b_cut.hdu[1].header.copy()
    for k in list(cut_hdr1.keys()):
        if k.startswith(("TFORM", "TDIM", "TTYPE", "TUNIT", "TNULL")):
            del cut_hdr1[k]
    cut_hdu1 = fits.BinTableHDU.from_columns(cut_cols, header=cut_hdr1, name="PIXELS")
    fits.HDUList([tpf_b_cut.hdu[0].copy(), cut_hdu1, tpf_b_cut.hdu[2].copy()]).writeto(
        cut_path, overwrite=True
    )

    # Prefetch with --tpf + --build-alt must resolve Output B ONLY (not stale Output A!)
    # and pre-build the -alt-*-blf.fits cache.
    cache_alt = tmp_path / "cache_alt"
    rc = cli_main(
        [
            "prefetch",
            "--tpf",
            str(cut_path),
            "--ddir",
            str(bundle.ddir),
            "--cache-dir",
            str(cache_alt),
            "--build-alt",
            "--offline",
        ]
    )
    assert rc == 0
    s6_files = sorted(p.name for p in (cache_alt / "s0006").glob("*-blf.fits"))
    assert any("-b-" in n and "-alt-" in n for n in s6_files)
    assert not any("-a-" in n for n in s6_files)

    # Read-only cache directory containing only standard prefetched BLFs must warn & succeed
    cache_ro = tmp_path / "cache_ro"
    rc_std = cli_main(
        [
            "prefetch",
            "--tpf",
            str(bundle.tpf_path),
            "--ddir",
            str(bundle.ddir),
            "--cache-dir",
            str(cache_ro),
            "--offline",
        ]
    )
    assert rc_std == 0
    sec_ro = cache_ro / "s0006"
    try:
        sec_ro.chmod(0o555)
        cache_ro.chmod(0o555)
        with pytest.warns(UserWarning, match="read-only"):
            cal_ro = recalibrate_tpf(
                bundle.tpf_path,
                ddir=bundle.ddir,
                cache_dir=cache_ro,
                smear="alternate",
                offline=True,
            )
        assert cal_ro.hdu[0].header["SMEARMOD"] == "alternate"
        assert np.all(np.isfinite(cal_ro.flux.value))
    finally:
        cache_ro.chmod(0o755)
        sec_ro.chmod(0o755)

    # Stage-1 prefetched standard BLF (TVMATCH=True) must remain reusable offline under
    # cadence_match='positional' even when raw _col.fits files are absent!
    raw_free_dir = tmp_path / "models_only"
    raw_free_dir.mkdir()
    for p in bundle.ddir.iterdir():
        if p.name.endswith(("2dblack.fits", "flat.fits", "linearity.xml")):
            (raw_free_dir / p.name).symlink_to(p)
    cal_pos_offline = recalibrate_tpf(
        bundle.tpf_path,
        ddir=raw_free_dir,
        cache_dir=cache_ro,
        smear="standard",
        cadence_match="positional",
        offline=True,
    )
    assert cal_pos_offline.hdu[0].header["CADMATCH"] == "positional"
    assert np.all(np.isfinite(cal_pos_offline.flux.value))


def _prefetch_build_alt(bundle, cache: Path) -> dict[str, bytes]:
    """Run ``mundey prefetch --build-alt`` and return the alternate smear caches it wrote."""
    args = ["--tpf", str(bundle.tpf_path), "--ddir", str(bundle.ddir), "--cache-dir", str(cache)]
    assert cli_main(["prefetch", *args, "--build-alt", "--offline"]) == 0
    return {p.name: p.read_bytes() for p in cache.rglob("*-alt-*blf.fits")}


@pytest.mark.parametrize("row0_1based", [1993, 1900])  # stamp reaches the top CCD row, or not
def test_default_calibration_reuses_prefetch_build_alt_cache(
    tpf_builder, tmp_path: Path, monkeypatch: pytest.MonkeyPatch, row0_1based: int
) -> None:
    bundle = tpf_builder(
        tmp_path / "src",
        row0_1based=row0_1based,
        nx=11,
        ny=56,
        n_cadences=6,
        bleed_in_smrow=True,  # saturated collateral smear: this star needs the alternate smear
        flag_bad_cadence=False,
        seed=902,
    )
    cache = tmp_path / "cache"
    built = _prefetch_build_alt(bundle, cache)
    assert built

    def build_again(*args, **kwargs):
        raise AssertionError("the alternate smear was built again")

    monkeypatch.setattr("mundey.calibration._run_cold_alternate_pass", build_again)
    cal = recalibrate_tpf(bundle.tpf_path, ddir=bundle.ddir, cache_dir=cache, offline=True)
    assert cal.hdu[0].header["SMEARMOD"] == "alternate"
    assert {p.name: p.read_bytes() for p in cache.rglob("*-alt-*blf.fits")} == built


def test_prefetch_build_alt_writes_nothing_for_a_star_that_needs_no_alternate_smear(
    tpf_builder, tmp_path: Path
) -> None:
    bundle = tpf_builder(tmp_path / "src", row0_1based=1900, n_cadences=6, include_bleed=False)
    assert _prefetch_build_alt(bundle, tmp_path / "cache") == {}


class _SizedFakeS3FileSystem(FakeS3FileSystem):
    """Fake with file sizes and ranged reads, as ``s3fs`` has."""

    def cat_ranges(self, keys, starts, ends, on_error="return"):
        self.batches = [*getattr(self, "batches", []), list(zip(starts, ends, strict=True))]
        return [self._files[k][s:e] for k, s, e in zip(keys, starts, ends, strict=True)]

    def open(self, key: str, mode: str = "rb") -> io.BytesIO:
        handle = super().open(key, mode)
        handle.size = len(self._files[key])
        return handle


@pytest.mark.parametrize("live", [False, True])
def test_download_reports_each_new_file(tmp_path, capsys, monkeypatch, live):
    """A download shows a bar in a terminal and one line in a log; a cached file shows nothing."""
    monkeypatch.setattr("mundey.archive._stderr_is_live", lambda: live)
    name = "tess2018349182500-s0006-smrow-2-3-b-0126-s_col.fits"
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECE_BYTES", 1_000_000)
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECES_AT_ONCE", 2)  # three batches
    payload = b"x" * 5_000_000
    fake_s3 = _SizedFakeS3FileSystem(
        {f"{S3_TESS_PUBLIC_ROOT}/ffi/s0006/2018/349/2-3/{name}": payload}
    )
    spec = CollateralSpec(sector=6, camera=2, ccd=3, output="B")

    path = resolve_collateral_file(spec, kind="smrow", cache_dir=tmp_path, s3_fs=fake_s3)
    err = capsys.readouterr().err
    assert path.read_bytes() == payload
    assert "s0006-smrow" in err and "5.00M" in err
    assert ("100%" in err) == live
    assert (f"Downloading {name}" in err) != live

    resolve_collateral_file(spec, kind="smrow", cache_dir=tmp_path, s3_fs=fake_s3)
    assert capsys.readouterr().err == ""


@pytest.mark.parametrize("size", [0, 7, 10, 30, 35, 60, 65])
def test_download_in_pieces_is_byte_identical(tmp_path, monkeypatch, size):
    """Pieces of 10 bytes, three at once: every size comes back whole and in order."""
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECE_BYTES", 10)
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECES_AT_ONCE", 3)
    payload = bytes(range(size))
    fake_s3 = _SizedFakeS3FileSystem({"bucket/file.fits": payload})

    path = _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")

    assert path.read_bytes() == payload
    batches = getattr(fake_s3, "batches", [])
    ranges = [r for batch in batches for r in batch]
    assert all(len(batch) <= 3 for batch in batches)
    assert [start for start, _ in ranges] == list(range(0, size, 10))
    assert [end for _, end in ranges] == [min(s + 10, size) for s in range(0, size, 10)]


def test_download_that_comes_up_short_leaves_no_file(tmp_path):
    """A piece with bytes missing is an error, and neither the file nor its temporary is kept."""
    fake_s3 = _SizedFakeS3FileSystem({"bucket/file.fits": b"x" * 100})
    fake_s3.cat_ranges = lambda keys, starts, ends, on_error="return": [b"x" * 99]

    with pytest.raises(OSError, match="99 of 100 bytes"):
        _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")
    assert list(tmp_path.iterdir()) == []


class _FailingS3FileSystem(_SizedFakeS3FileSystem):
    """Ranged reads raise the listed errors in turn; ``None`` in the list is a success."""

    def __init__(self, outcomes):
        super().__init__({"bucket/file.fits": bytes(range(65))})
        self.outcomes = list(outcomes)
        self.calls = 0

    def cat_ranges(self, keys, starts, ends, on_error="return"):
        self.calls += 1
        outcome = self.outcomes.pop(0) if self.outcomes else None
        if outcome is not None:
            raise outcome
        return super().cat_ranges(keys, starts, ends, on_error)


@pytest.fixture
def waits(monkeypatch):
    """Three batches of 30 bytes, three tries each, and waits that are recorded, not slept."""
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECE_BYTES", 10)
    monkeypatch.setattr("mundey.archive.DOWNLOAD_PIECES_AT_ONCE", 3)
    monkeypatch.setattr("mundey.archive.DOWNLOAD_TRIES", 3)
    slept: list[float] = []
    monkeypatch.setattr("mundey.archive.time.sleep", slept.append)
    return slept


@pytest.mark.parametrize(
    "error",
    [
        botocore_errors.EndpointConnectionError(endpoint_url="https://s3"),
        botocore_errors.ReadTimeoutError(endpoint_url="https://s3"),
        botocore_errors.ConnectionClosedError(endpoint_url="https://s3"),
        botocore_errors.ResponseStreamingError(error="cut off"),
        aiohttp.ClientPayloadError("incomplete"),
        ConnectionResetError(),
        TimeoutError(),
    ],
    ids=lambda error: type(error).__name__,
)
def test_lost_connection_is_waited_out_batch_by_batch(tmp_path, capsys, waits, error):
    """Two failures in each of two batches, with three tries per batch, give the whole file."""
    fake_s3 = _FailingS3FileSystem([error, error, None, error, error])

    path = _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")

    assert path.read_bytes() == bytes(range(65))
    assert [batch[0][0] for batch in fake_s3.batches] == [0, 30, 60]
    assert waits == [30, 30, 30, 30]
    assert capsys.readouterr().err.count("Connection to MAST lost; trying again in 30 s") == 4


def test_connection_that_stays_lost_raises_and_leaves_nothing(tmp_path, waits):
    error = botocore_errors.EndpointConnectionError(endpoint_url="https://s3")
    fake_s3 = _FailingS3FileSystem([None, error, error, error])

    with pytest.raises(botocore_errors.EndpointConnectionError):
        _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")

    assert fake_s3.calls == 4 and waits == [30, 30]
    assert list(tmp_path.iterdir()) == []


@pytest.mark.parametrize("error", [FileNotFoundError("gone"), PermissionError("denied")])
def test_missing_or_refused_file_fails_at_once(tmp_path, waits, error):
    fake_s3 = _FailingS3FileSystem([error])

    with pytest.raises(type(error)):
        _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")

    assert fake_s3.calls == 1 and waits == []
    assert list(tmp_path.iterdir()) == []


def test_ctrl_c_during_the_wait_stops_the_download(tmp_path, monkeypatch, waits):
    def interrupted(seconds):
        raise KeyboardInterrupt

    monkeypatch.setattr("mundey.archive.time.sleep", interrupted)
    fake_s3 = _FailingS3FileSystem([ConnectionResetError()])

    with pytest.raises(KeyboardInterrupt):
        _download_s3_to_path(fake_s3, "bucket/file.fits", tmp_path / "file.fits")

    assert fake_s3.calls == 1
    assert list(tmp_path.iterdir()) == []
