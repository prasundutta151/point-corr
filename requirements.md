# Requirements and Linux setup

The scripts use portable Python libraries and paths and are expected to run on
Linux and macOS. Linux has not yet been tested directly. No GPU, Fourier-transform
package, GUI, or desktop application is required. Plotting uses Matplotlib's
headless `Agg` backend.

## Python and packages

Use **Python 3.11 or newer** for the package versions listed below. The current
environment was tested with Python 3.13.9 and these versions:

| Package | Tested version | Used by |
| --- | --- | --- |
| NumPy | 2.3.5 | Correlation calculations and plotting |
| SciPy | 1.16.3 | KD-tree pair counting and pair-separation binning |
| Astropy | 7.1.1 | Reading FITS and exporting the radio CSV |
| Matplotlib | 3.10.6 | Rendering plots |

Other imports are from Python's standard library. `point_corr_core.py` is a local
module: keep it beside `point-corr` in the `script` directory.

## Install on Linux

From the project root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements.txt
```

On Debian/Ubuntu, if `venv` or pip is unavailable, install the distribution
packages `python3-venv` and `python3-pip` first. Standard supported platforms
normally have prebuilt scientific-package wheels; building from source may
require additional system compilers and libraries.

## Run

```bash
python script/strip_radio.py

python script/point-corr \
  --input data/radio-cat.csv \
  --correlation landy-szalay \
  --class SFG \
  --bintype equal-count \
  --nbin 16 \
  --nreal 256 \
  --jackknife-side 2 \
  --correct-finite

python script/plot-corr \
  --input data/correlation-landy-szalay-SFG-equal-count-nreal256_fincorr.csv \
  --plot plot/correlation-SFG-fincorr.png \
  --xscale log --yscale linear --ymin -0.25 --ymax 2
```

Calculation and plotting paths are relative to the directory where you invoke
the command. `strip_radio.py` instead locates the project from its own path.
Use `--help` on either CLI for all options. Use `--random path/to/random.csv`
to supply a random catalogue matching the actual survey selection; otherwise
the code generates a uniform spherical bounding-box reference catalogue.

## CPU, RAM, and temporary storage

- Parallel execution uses Python's `concurrent.futures.ProcessPoolExecutor`.
  It supports Linux on Intel/AMD x86-64 and ARM systems; it does not depend on
  Apple Silicon, Metal, CUDA, or a GPU. The independent positional realizations
  are distributed across worker processes. This portability follows the APIs
  used; Linux execution has not yet been directly tested for this project.
- For example, append `--nreal 256 --parallel 8` to use up to eight workers.
  Calculation workers use the standard-library multiprocessing backend, so no
  extra parallel-computing package is needed. This is single-machine parallelism,
  not distributed execution across multiple cluster nodes.
- `--parallel` controls worker processes. The automatic default is one worker
  for one realization, otherwise `min(nreal, max(1, os.cpu_count() - 2))`.
  On shared servers, set this explicitly to the CPU allocation for the job.
- `--estimate` runs a bounded timing pilot and reports approximate resource
  requirements without full correlation realizations or output files.
  Equal-count bin construction still examines all selected data pairs.
- Equal-count bins require quadratic storage in the number of selected data
  sources; worker processes also keep reference trees and cached RR histograms.
- Matplotlib needs a writable cache directory. If your home directory is
  read-only, set `MPLCONFIGDIR` to a writable directory, for example:

  ```bash
  export MPLCONFIGDIR="${TMPDIR:-/tmp}/galaxy-correlation-matplotlib"
  mkdir -p "$MPLCONFIGDIR"
  ```

## Scientific scope

`--correct-finite` applies a leading-order, power-law integral-constraint
correction (fixed slope 0.8 by default). It does not reconstruct the survey
mask, correct unknown completeness, or restore missing large-scale modes.
Its error propagation assumes diagonal bin covariance and a fixed model slope.
