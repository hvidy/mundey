# AGENTS.md

`mundey` recalibrates the raw pixels of TESS stars bright enough to saturate the camera. It is the first of four steps: `mundey` (calibrate) → [`tessbkgd`](https://github.com/hvidy/tessbkgd) (subtract the sky) → [`halophot`](https://github.com/hvidy/halophot) (light curve) → [`sippy`](https://github.com/benjaminpope/sippy) (power spectrum).

## Using it on a star

Install from PyPI, with Python 3.11 or later. On an older Python, `pip` silently installs an old version instead.

```bash
pip install "mundey[hpc,plot]"
```

`[hpc]` is needed on a laptop too. The shortest correct code:

```python
import lightkurve as lk
import mundey

raw = lk.read("your_star_tp.fits")
calibrated = mundey.recalibrate_tpf(raw)
calibrated.to_fits("calibrated_tp.fits", overwrite=True)
fig, axes = mundey.plot_diagnostics(calibrated, raw_tpf=raw)
fig.savefig("mundey_check.png")
```

- If the star saturates, run this first, on a 2-minute or 20-second target pixel file from MAST (it needs the raw counts). Keep the default options.
- If this is the first run for a sector, camera and CCD quarter, tell the user **before** you start: it downloads 5 to 7 GB and can take hours. To do that step alone: `mundey prefetch --tpf your_star_tp.fits`.
- If memory is short, note that a run can need about six times the file size. `raw[:2000]` is only a test: for science, calibrate the whole file.
- If you have a TessCut cutout (no raw counts), use `mundey.desmear_calibrated_cutout(cutout)`.
- Run `tessbkgd` next, in a new Python process (memory of this step is not given back). Read the saved file there with `lightkurve.read`.

### Do not

- Do not subtract the sky here: `tessbkgd` does that.
- Do not silence warnings. Tell the user what they mean in plain words.
- If you try an option that changes the result, report every version you tried, not only the best one. Do not tune options until a signal appears.

### Check before you trust the result

Look at `mundey_check.png` and describe it to the user. Running without an error is not success.

- The dark, over-subtracted columns on the left should be gone in the middle panel.
- The right panel (bottom of each column) should be above zero and similar from column to column.
- `calibrated.hdu[0].header["CADMISS"]`, the number of exposures with no calibration data, should be 0 for a real file.
- Orange dashed lines mark columns whose smear could not be repaired well. Say so if there are any.

## Changing the code

```bash
uv venv --python 3.12
uv pip install -e ".[dev]"
uv run --no-sync ruff check src tests   # about 1 s
uv run --no-sync pytest                 # about 1 minute on GitHub
```

- The design is described in [docs/technical-notes.md](docs/technical-notes.md); cluster use in [docs/hpc.md](docs/hpc.md). A test requires the README to mention `docs/hpc.md`.
- `src/mundey/_contract.py` and `_precision.py` are shared with `halophot` (both files) and `tessbkgd` (`_contract.py`), and pinned by SHA-256 in `tests/test_glare_and_t_aperture.py`. Do not edit them here alone.
- The output FITS layout (`HALOCVER = 1`: `SMEAR_ERR`, `PIXEL_QUALITY`, header keywords) is read by `tessbkgd` and `halophot`. Changing it breaks them.
- Keep 64-bit JAX local (`@in_float64`); tests require that the global `jax_enable_x64` stays unchanged.
- The files in `notebooks/` are test data as well as the tutorial. A run there writes `-blf.fits` caches: do not commit them.
- Do not commit other data or calibration files, or unpublished light curves and results: the repository is public.
- Do not loosen a test's tolerance to make it pass. A pure clean-up must not change any number.
- Pull requests go to `dev`.
