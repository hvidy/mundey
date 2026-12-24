# Running on a cluster

You need this page if your computer has no internet connection while it calibrates, or if you want to use `mundey` from the command line. Start with the [README](../README.md).

## Command-line tool

`mundey` installs a `mundey` command with two subcommands. `prefetch` downloads the calibration files on a computer with internet. `calibrate` runs the calibration.

```bash
# Stage 1 (with internet): stream the collateral files from MAST in chunks of 4,096 rows
mundey prefetch --sector 6 --camera 2 --ccd 3 --outputs B --cadence 2min --strict-hpc

# Or work out the sector, camera, CCD, outputs and cadence from your files
mundey prefetch --tpf tess...-s_tp.fits --strict-hpc

# Stage 2 (without internet): calibrate
mundey calibrate tess...-s_tp.fits -o recalibrated_tp.fits --offline --strict-hpc --overwrite
```

With `--strict-hpc`, a cache under `/fred` (which limits the number of files) is an error instead of a warning.

## Swinburne Ngarrgu Tindebeek (NT) and OzSTAR

A Slurm array script for the prefetch stage is in [`hpc/mundey_prefetch.sbatch`](../hpc/mundey_prefetch.sbatch). It:

- runs in the Apptainer image `$MYFRED/containers/halo.sif` if it exists, and otherwise uses the installed `mundey`;
- asks for 15 GB of the node's local disk (`--tmp=15G`) and stages files there (`$JOBFS`);
- publishes `-blf.fits` caches to `$SCRATCH/.cache/tess_bright`, without lock files;
- writes its logs to `/aphid/scratch-3month/%u/logs`;
- fixes the number of XLA and BLAS threads;
- archives a `.tar` of each task to `/fred` when it exits.

It prefetches the 2-minute files; add `CADENCE=20s` or `CADENCE=both` to the `--export` list for 20-second data. Change the `--account` line in the script to your own project.

Compute nodes on NT have **no outbound internet**, so the prefetch job must be submitted from a **`trevor`** node. Create the log directory first, so that logs do not use up inodes on `/fred` or your `/home` quota. Change the path to the script if your checkout is outside `$HOME`.

```bash
ssh trevor 'mkdir -p /aphid/scratch-3month/$USER/logs && sbatch --export=ALL,SECTOR=6 hpc/mundey_prefetch.sbatch'
```
