# mundey
[![Licence](http://img.shields.io/badge/license-GPLv3-blue.svg?style=flat)](http://www.gnu.org/licenses/gpl-3.0.html)
[![integration](https://github.com/hvidy/mundey/actions/workflows/tests.yml/badge.svg)](https://github.com/hvidy/mundey/actions/workflows/tests.yml)

Saving Sirius: recalibration of TESS target pixel files for the brightest stars.

A very bright star saturates the TESS camera and spills charge along whole columns. This can spoil the *smear* correction, which removes light collected during readout. `mundey` recalibrates the raw counts and repairs it, for the bright star and for others in its columns.

![Sirius before mundey](images/Sirius-before.png)

Sirius in Sector 6 as delivered (11 columns by 1287 rows, squashed to fit). In the white pixels far too much smear has been subtracted, leaving negative flux.

![Sirius after mundey](images/Sirius-after.png)

The same data after `mundey`: the white areas show faint sky again, and the saturated trails are yellow.

The steps are **`mundey`** (calibrate) → [`tessbkgd`](https://github.com/hvidy/tessbkgd) (subtract the sky) → [`halophot`](https://github.com/hvidy/halophot) (light curve) → [`sippy`](https://github.com/benjaminpope/sippy) (power spectrum; installed as `sippy-astro`).

## Install

With Python 3.11 or 3.12. Use 3.12 if you also want `sippy`, which needs it.

```bash
pip install "mundey[hpc] @ git+https://github.com/hvidy/mundey.git@v2.1.0"
```

You need `[hpc]` on a laptop too, to download calibration files from MAST. Plain `pip install mundey` gets an old, different version.

## Calibrate a star

Use a 2-minute or 20-second target pixel file from MAST, which still holds the raw counts. The example below reads a short piece of the Sirius data and needs no download. Its files come with a clone of the repository (`git clone https://github.com/hvidy/mundey.git`), not with the installed package, so run it inside [`mundey/notebooks/`](notebooks/).

```python
import lightkurve as lk
import matplotlib.pyplot as plt
import mundey

raw = lk.read("tess2018349182459-s0006-0000000322899250-0126-s_tp.fits")
calibrated = mundey.recalibrate_tpf(raw, ddir=".", offline=True)
calibrated.to_fits("sirius_calibrated_tp.fits", overwrite=True)

mundey.plot_diagnostics(calibrated, raw_tpf=raw)
plt.show()
```

The bundled calibration files are trimmed: 8 of the 100 cadences have none, so expect a warning and a `CADMISS` of 8.

For your own star, leave out `ddir="."` and `offline=True`, and `mundey` downloads what it needs. Get `raw` with `lk.search_targetpixelfile("your star", author="SPOC", exptime=120).download()`.

The first such run is slow. It downloads about 5 to 7 GB of calibration files from MAST and shows a progress bar for each file. This can take well over half an hour, and sometimes hours, depending on the connection to MAST. This happens once for each sector, camera and CCD quarter (the columns are read out in four blocks); other stars there reuse the files, from `~/.cache/tess_bright`. To download them beforehand, run `mundey prefetch --tpf FILE` on your target pixel file. `mundey` waits out a short loss of connection by itself, for about 10 minutes. If it still fails, run it again: finished files are kept.

## Check the result

The figure has three panels:

- **Left**, the file as you got it. Dark stripes below the star are over-subtracted columns.
- **Middle**, after `mundey`. The stripes should be gone. Red outlines are saturated pixels. Orange dashed lines are columns whose smear could not be repaired well. Cyan dotted lines are columns with metal straps behind them, which pick up more scattered light. `CADMISS` counts cadences with no calibration data: expect 0 for your own star.
- **Right**, the level at the bottom of each column, mostly sky. It should be above zero and similar from column to column.

Warnings:

- `tpfmodel submodule is not available`: from `lightkurve`; ignore it.
- `TPF cadences lack matching collateral`: those cadences have no calibration data and are left blank.

Some scattered light is always present; `tessbkgd` subtracts it with the sky. `mundey` blanks only the cadences where it floods the pixels.

## Memory and time

Allow up to about six times the size of the target pixel file (`ls -lh` shows it): calibrating full sectors peaked at 18 GB for a 3.2 GB file and 26 GB for a 7.3 GB file. On a 16 GB laptop, run whole files only up to about 2 GB.

A short piece of the file is a good first try: `mundey.recalibrate_tpf(raw[:2000])` needs much less memory. Its numbers are not exactly those of a full run, so do your science on the whole file.

## Options

- `cache_dir="..."` in `recalibrate_tpf`: keep calibration files somewhere with more room.
- `ddir="..."` with `offline=True`: use calibration files you already have in that folder, and never download.
- `mundey.desmear_calibrated_cutout(cutout)`: for TessCut cutouts, which have no raw counts.

## Where next

- [A very bright TESS star](https://github.com/hvidy/halophot/blob/stable/docs/bright-tess-star.md): all the steps, from pixels to light curve.
- [Technical notes](docs/technical-notes.md): how the calibration works.
- [Running on a cluster](docs/hpc.md): the command line, and computers without internet.

## Contributors

Tim White, Benjamin Pope

## License

We invite anyone interested to use and modify this code under a GPL v3 license.

## Jack Mundey

Jack Mundey (1929-2020) was an Australian trade unionist and environmental activist. Rising to prominence as a leader of the New South Wales Builders' Labourers Federation (BLF) during the late 1960s and early 1970s, Mundey saw his role as not only advocating for improvement to the pay and working conditions of his comrades, but to ensure that their labour was used for the good of their society. To this end, and with the support of community groups, the BLF instituted a series of **green bans** on developments that would destroy the natural and built environment of Sydney. This is the original use of the word "green" in reference to environmental politics, a label that was taken up by Petra Kelly, co-founder of the German Green Party, following her visit to Sydney in 1977. Among the areas saved by green bans is The Rocks district of Sydney, which contains numerous historic buildings and was home to a vibrant working-class community.

The Sirius Building is an apartment complex in The Rocks that was built as public housing for local community members as a result of the green bans, and was completed in 1980. In 2015, the NSW state government made a decision to sell the building, driving out the working class and elderly residents, and placing the building at risk of demolition by the new owners. This decision prompted community protest and a new green ban was placed on the site by the CFMEU. While this action has saved the Sirius building from destruction, the sale eventually proceeded and the Sirius will no longer be public housing. It is apparently intolerable to the government that poor people may live in areas of high real estate value.

![Save Our Sirius protest, 17 September 2016. Photo: Tim White](/images/SaveOurSirius-2016-09-17.jpg)
Save Our Sirius protest march outside the Sirius Building, 17 September 2016. Photo: Tim White

While trying to save observations of the star Sirius from an overestimated smear correction obviously pales in importance to trying to save the community of residents in the Sirius Building, we have chosen to name this code `mundey` in memory of Jack Mundey and the NSW BLF.
