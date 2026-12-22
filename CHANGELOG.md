# Changelog

The main changes in each version. The commit history has the details.

## [2.1.0] - 2026-12-22

This version calibrates very bright stars better. New since 2.0.1:

- **Better smear correction in saturated columns.** Smear is the light collected while the image is read out. `mundey` now keeps the measured smear wherever that measurement is good, and estimates it from the neighbouring columns only where it is not. Before, good measurements near a very bright star were replaced too, which added errors that followed the pointing of the spacecraft.
- **Pixels that saturate now and then are flagged for the whole sector.** Before, they were blanked only in the cadences where they saturated. Those are the cadences where the star is brightest, so the light curve was biased.
- **Cadences flooded by scattered light are blanked and flagged,** so that `halophot` leaves them out. These are the ones where light from the Earth or Moon fills the pixels. Ordinary scattered light is left in, for `tessbkgd` to subtract.
- **Downloads show a progress bar.** The first run on a star can download several gigabytes, which are now fetched in several pieces at once. A short loss of connection is waited out.

The first run on each star is slow, because the stored calibration files from 2.0.1 are made again.

## [2.0.1] - 2026-11-20

- Corrected the size of the smear correction.
- `mundey` picks the newest calibration files from MAST.

## [2.0.0] - 2026-11-19

- `mundey` was rewritten. One function, `recalibrate_tpf`, takes a `lightkurve` target pixel file and returns a calibrated one.
