# Technical notes

How `mundey` calibrates a target pixel file. You do not need this page to use it: start with the [README](../README.md). The command-line tool and clusters are covered in [Running on a cluster](hpc.md).

## The smear problem

Bright stars saturate the TESS cameras, and the excess charge bleeds along CCD columns. For very bright stars, and those high in the science frame or the upper buffer rows, this charge can bleed into the upper serial register. The smear correction is then overestimated. This spoils the data for the bright star, and for any star in the same CCD columns.

## The functions

`mundey.recalibrate_tpf` takes a `lightkurve.TargetPixelFile` (or a file path) and returns a new, calibrated one. It runs in 64-bit JAX precision inside the call, without changing the global `jax_enable_x64` setting. The output follows the FITS layout `HALOCVER = 1`, which `tessbkgd` and `halophot` read.

This example, run from the top of the repository, spells out some of the choices. It uses the Sector 6 test files in `notebooks/`, so it downloads nothing:

```python
import lightkurve as lk
import mundey

tpf = lk.read("notebooks/tess2018349182459-s0006-0000000322899250-0126-s_tp.fits")
cal_tpf = mundey.recalibrate_tpf(
    tpf,
    ddir="./notebooks",  # local calibration files; without this they come from MAST
    smear="automatic",
    cadence_match="cadenceno",
    offline=True,
)
cal_tpf.to_fits("sirius_s06_recalibrated_tp.fits", overwrite=True)
fig, axes = mundey.plot_diagnostics(cal_tpf, raw_tpf=tpf)
```

It warns that 8 of the 100 cadences lack collateral data, because the test files are cut down.

## Calibration order

1. Pixels that were not sent down (`RAW_CNTS == -1`) become `NaN`.
2. The 2D black, scaled by the effective number of co-added frames, is subtracted. This is done separately for 2-minute (`CRMITEN=True`) and 20-second (`CRMITEN=False`) data, on all four CCD outputs (`A` to `D`).
3. The 1D black is fitted with orthonormal Legendre polynomials on the clean overclock columns (`cols 3..9`).
4. The serial undershoot of the electronics is inverted, in ADU, with `jax.lax.associative_scan`. This is done before the arguments of `linearity.xml` are clamped to `[0, maxDomain]`.

This order preserves the halo columns just downstream of saturated bleed trails.

## Pairing science and collateral cadences

Cadences in the target pixel file are matched to the collateral data (`smrow`, `tvcol` and the `-blf.fits` caches) by `CADENCENO` (`cadence_match="cadenceno"`). Cadences with no match become `NaN` (`missing_cadence="nan"`) or raise an error (`"error"`). `cadence_match="positional"` reproduces the older behaviour. The pairing mode and the number of missing cadences are written to the primary header (`CADMATCH`, `CADMISS`).

## Smear

`smear="automatic"`, the default, uses the alternate estimator if the stamp reaches CCD row 2048, if the collateral smear is saturated, or if it finds bloom. Otherwise it uses the standard collateral smear.

When `"automatic"` chooses the alternate estimator, it behaves as `smear="alternate_collateral"`. Only columns whose collateral smear is itself saturated or flagged are estimated, plus one column either side. Every other column keeps its measured collateral smear, even where the science pixels saturate.

`smear="alternate"` keeps an older, broader choice of columns: saturated science pixels, saturated collateral smear, or bloom.

The alternate estimator bridges clean, non-strap columns on each side horizontally across the bleeding columns. It estimates each column's smear with an inverse-wing-weighted, MAD-scaled Huber fit (IRLS), so that the curvature of the stellar wings (∝ Δr⁻⁵) does not subtract the star's own pulsations. The sky background is left in (`BKGSUB = False`, `FLUX_BKG = 0`).

The `SMEAR_COLS` extension records, for each column, which source was used, the value, the pedestal, an independent consistency check from distant rows, and the columns used as anchors.

## Uncertainties and pixel flags

`SMEAR_ERR` (cadences × columns, e⁻/s) is stored with the pixels, so it stays aligned when you slice the calibrated file. `FLUX_ERR` includes it.

The `PIXEL_QUALITY` extension holds one set of flags for each pixel: `STRAP_COL`, `SAT_BLEED`, `SMEAR_UNRESOLVED`, `SOURCE_MASK` and `BKG_USED`. `mundey.read_pixel_quality` and `mundey.read_smear_err` read them back.

A pixel that saturates in three or more good cadences, or is part of the saturated core of a column, is flagged `SAT_BLEED` on every cadence and keeps its values, as do its neighbours above and below and the next pixel in the readout direction. Rarer events, such as cosmic rays, are blanked in those cadences only.

Stamps with gaps or T-shaped apertures are bridged without `NaN` spreading into neighbouring pixels.

Flags, saturated columns and some estimates are worked out from all the cadences together. Calibrating part of a file therefore does not give the same numbers as calibrating the whole file.

## Scattered light

Some scattered light from the Earth and Moon is always present. `mundey` leaves it in, to be subtracted with the sky. Where it floods the pixels, `FLUX`, `FLUX_ERR` and `SMEAR_ERR` are blanked for the whole frame, and bit 4096 is set in the `QUALITY` column. The default `lightkurve` bitmask ignores that bit; `"hard"` and `"hardest"` drop those cadences.

## Strap columns

The CCD has metal straps behind some columns. These columns and their neighbours respond more strongly to scattered light, so `mundey` flags each strap column, and two columns on each side, as `STRAP_COL`.

To change the width, pass `strap_buffer_px` (0 to 8, default 2) to `recalibrate_tpf`, `CalibrationConfig` or `desmear_calibrated_cutout`, or use `mundey calibrate --strap-buffer-px N`. The value is written to the primary header (`STRAPBUF`), and smear caches built with a different width are not reused.

## FFI cutouts

`TessCut` and HLSP cutouts from the full-frame images have no raw counts and no collateral files. Use `desmear_calibrated_cutout` instead:

```python
import lightkurve as lk
import mundey

cutout = lk.search_tesscut("Sirius", sector=6).download(cutout_size=(60, 25))
clean_cutout = mundey.desmear_calibrated_cutout(cutout)
```

## Calibration files and caches

`mundey` reads three models for each camera and CCD (2D black, flat and linearity) and two collateral files for each sector, CCD output and cadence (`smrow` and `tvcol`). Anything it does not find locally is downloaded from the public MAST bucket on Amazon S3, which needs the `hpc` extra (`fsspec` and `s3fs`). It then builds `-blf.fits` caches from them.

Existing files are looked for in `ddir` first (if given), then in the cache. New files go to the cache, which is the first of these that is set:

1. `cache_dir=`
2. `$MUNDEY_CACHE_DIR`
3. `$TESS_BRIGHT_CACHE_DIR`
4. `$SCRATCH/.cache/tess_bright`
5. `$XDG_CACHE_HOME/tess_bright`
6. `~/.cache/tess_bright`

One exception: if you give `recalibrate_tpf` a `ddir` but no `cache_dir`, new files are written into `ddir`. On OzSTAR, a `ddir` under `/fred` is passed over in favour of `$SCRATCH`. `mundey prefetch` never writes into `ddir`.

Each cache records the version of the method that built it, and an out-of-date cache is built again.

## The old `mundey_tpf` class

The `mundey_tpf` class still works but is deprecated; use `recalibrate_tpf`.

```python
from mundey import mundey_tpf

tpf = mundey_tpf("notebooks/tess2018349182459-s0006-0000000322899250-0126-s_tp.fits")
tpf.calibrate(ddir="./notebooks", offline=True)
```
