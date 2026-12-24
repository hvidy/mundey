# Changelog

The main changes in each version. The commit history has the details.

## [2.1.1] - 2026-12-24

You can now install it with `pip install mundey`. The code has not changed, so your results will be the same as with 2.1.0.

## [2.1.0] - 2026-12-23

This version calibrates very bright stars better. New since 2.0.1:

- **Better smear correction in saturated columns.** Smear is the light collected while the image is read out. `mundey` now keeps the measured smear wherever that measurement is good, and estimates it from the neighbouring columns only where it is not. Before, good measurements near a very bright star were replaced too, which added errors that followed the pointing of the spacecraft.
- **Smear errors in saturated columns are no longer far too large.** They counted a pattern along the column that never changes as if it were noise. This changes only the errors, not the smear correction described above.
- **One bad moment no longer removes a pixel.** A pixel now counts as saturated for the whole sector only if it saturates in at least three good cadences. Before, one was enough, so a single cosmic ray could take a good pixel out of the light curve. Rarer events are blanked only in the cadences where they happen.
- **Cadences flooded by scattered light are blanked and flagged,** so that `halophot` leaves them out. These are the ones where light from the Earth or Moon fills the pixels. Ordinary scattered light is left in, for `tessbkgd` to subtract.
- **Downloads show a progress bar.** The first run on a star can download several gigabytes, which are now fetched in several pieces at once. A short loss of connection is waited out.

The first run on each star is slow, because the stored calibration files from 2.0.1 are made again.

## [2.0.1] - 2026-11-20

- Corrected the size of the smear correction.
- `mundey` picks the newest calibration files from MAST.

## [2.0.0] - 2026-11-19

- `mundey` was rewritten. One function, `recalibrate_tpf`, takes a `lightkurve` target pixel file and returns a calibrated one.
