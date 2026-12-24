# mundey
[![Licence](http://img.shields.io/badge/license-GPLv3-blue.svg?style=flat)](http://www.gnu.org/licenses/gpl-3.0.html)
[![integration](https://github.com/hvidy/mundey/actions/workflows/tests.yml/badge.svg)](https://github.com/hvidy/mundey/actions/workflows/tests.yml)

Saving Sirius: recalibration of TESS target pixel files for the brightest stars.

A very bright star saturates the TESS camera and spills charge along whole columns. This can spoil the *smear* correction, which removes light collected during readout. `mundey` recalibrates the raw counts and repairs it, for the bright star and for others in its columns.

![A tall, narrow image of Sirius before and after mundey. Before, most columns are negative (blue). After, the sky is faintly positive and the saturated columns are dark red.](images/sirius_before_after.png)

Sirius in Sector 6 (11 columns by 1287 rows, stretched sideways). As delivered, far too much smear has been subtracted and flux is negative (blue). `mundey` repairs it.

The steps are **`mundey`** (calibrate the pixels) → [`tessbkgd`](https://github.com/hvidy/tessbkgd) (subtract the sky) → [`halophot`](https://github.com/hvidy/halophot) (light curve) → [`sippy`](https://github.com/benjaminpope/sippy) (power spectrum; installed as `sippy-astro`). You do not need `mundey` if your star does not saturate and is not in the columns of one that does.

## Install

With Python 3.11 or 3.12. Use 3.12 if you also want `sippy`, which needs it.

```bash
pip install "mundey[hpc,plot] @ git+https://github.com/hvidy/mundey.git@v2.1.0"
```

You need `[hpc]` on a laptop too, to download calibration files from MAST. `[plot]` adds `matplotlib` for the figure. Plain `pip install mundey` gets an old, different version.

## Calibrate your star

> **The first run downloads about 5 to 7 GB** of calibration files from MAST. It can take well over half an hour, and sometimes hours. See [The first run](#the-first-run).

Start from a 2-minute or 20-second *target pixel file* (the small image around your star at each exposure) from MAST, which still holds the raw counts. You can get one with `lk.search_targetpixelfile("your star", author="SPOC", exptime=120).download()`.

```python
import lightkurve as lk
import matplotlib.pyplot as plt
import mundey

raw = lk.read("your_star_tp.fits")
calibrated = mundey.recalibrate_tpf(raw)
calibrated.to_fits("calibrated_tp.fits", overwrite=True)

mundey.plot_diagnostics(calibrated, raw_tpf=raw)
plt.show()
```

## Tutorial

**[Calibrating Sirius in five cells](notebooks/sirius_example.ipynb)**, with a short piece of data that comes with the repository and needs no download. To run it yourself, clone the repository (`git clone https://github.com/hvidy/mundey.git`) and open the notebook in `mundey/notebooks/`.

## Check the result

The figure from `plot_diagnostics` has three panels:

- **Left**, the file as you got it. Dark stripes below the star are over-subtracted columns.
- **Middle**, after `mundey`. The stripes should be gone. Red outlines are saturated pixels. Orange dashed lines are columns whose smear could not be repaired well. Cyan dotted lines are columns with metal straps behind them, which pick up more scattered light. `CADMISS` counts cadences (exposures) with no calibration data: expect 0 for your own star.
- **Right**, the level at the bottom of each column, mostly sky. It should be above zero and similar from column to column.

Warnings you may see:

- `tpfmodel submodule is not available`: from `lightkurve`; ignore it.
- `TPF cadences lack matching collateral`: those cadences have no calibration data and are left blank. The data in the tutorial is cut down, so 8 of its 100 cadences do this.

Some scattered light is always present; `tessbkgd` subtracts it with the sky. `mundey` blanks only the cadences where it floods the pixels.

## The first run

The download happens once for each sector, camera and CCD quarter (the columns are read out in four blocks); a progress bar shows each file. Other stars there reuse the files, from `~/.cache/tess_bright`. To download them beforehand:

```bash
mundey prefetch --tpf your_star_tp.fits
```

`mundey` waits out a short loss of connection by itself, for about 10 minutes. If it still fails, run it again: finished files are kept.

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
- Using an AI assistant? Point it to [AGENTS.md](AGENTS.md).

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
