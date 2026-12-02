# Galaxy Correlation

Version **0.1.0** · [Version history](VERSION.md) · [HTML documentation](docs/index.html)

Command-line tools for radio-catalogue extraction, source selection, direct
angular two-point correlation measurements, and plotting. This repository
includes the original data and all currently generated data products and figures.

## Install

Python 3.11 or newer is recommended for the pinned dependencies. From the project
root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

See [requirements.md](requirements.md) for tested versions, Linux setup,
headless plotting, and CPU parallelism. Linux Intel/AMD and ARM are expected to
work using standard Python multiprocessing; Linux has not been tested directly.
No GPU, Apple-specific dependency, or Fourier transform is used.

## Run

```bash
python script/strip_radio.py

python script/point-corr --input data/radio-cat.csv \
  --correlation landy-szalay --class SFG --bintype equal-count \
  --nbin 16 --nreal 256 --parallel 8 --jackknife-side 2 \
  --random data/random-shared-full-footprint.csv --correct-finite

python script/plot-corr \
  --input data/correlation-landy-szalay-SFG-equal-count-nreal256_fincorr.csv \
  --plot plot/SFG-normalized.png --norm-by-zero --drop-last \
  --xscale log --yscale linear --ymin -0.25 --ymax 1.5
```

Use `--help` on either CLI. Open `docs/index.html` in any browser for the full
option reference, formulas, assumptions, data schema, and multi-class examples.
The documentation and figures work offline. These are source scripts; this
release does not install a Python module or console commands with `pip install .`.

## Included files

| Location | Contents |
| --- | --- |
| `script/` | Export, calculation, plotting, and release-building scripts |
| `data/` | Original FITS, radio CSV, random catalogues, all calculated CSVs |
| `plot/` | All currently generated figures, including earlier plot variants |
| `docs/` | Offline HTML documentation and stylesheet |
| `requirements.txt` | Pinned pip dependencies |
| `requirements.md` | Installation and platform notes |
| `VERSION.md` | Source release version |

The historical `*_norm-by-var.png` figure uses the earlier per-bin error-variance
normalization. Current `--norm-by-var` is an alias of `--norm-by-zero` and divides
by an extrapolated w(0). The current figure is `*_norm-by-zero.png`.
Existing uncorrected, corrected, and historical products are retained as supplied;
packaging does not recompute or alter them.

Normalized plotting records JSON metadata in `# zero_normalization` comment
headers of input correlation CSVs. Other CSV readers should skip `#` lines.
Automatic calculation filenames omit some configuration settings and can be
reused: choose a different `--output-dir` to preserve alternate runs.

## Scientific scope

Random catalogues supplied here are uniform spherical bounding-box references,
not validated survey masks or completeness models. Finite-area correction uses a
fixed-slope power-law integral-constraint model with diagonal error propagation.
The plotted sigma-squared normalization is a local linear extrapolation of w(0),
not a measured field variance. Scientific interpretation requires validation of
the selection model, covariance, angular range, and extrapolation assumptions.
See the documentation for details.

## Build a release

```bash
python script/build_release.py
```

This creates `dist/galaxy-correlation-0.1.0/` and the matching `.zip`, with a
per-file `CHECKSUMS.sha256` inside the release and an archive checksum beside it.
All data products and outputs are included. Git metadata, caches, virtual
environments, OS metadata, and `dist/` are excluded. Bump `VERSION.md` before
building a new version. Rebuilding the same version replaces that generated
release folder and archive.

The project tree is ready to add to a Git repository. This release operation does
not create a remote repository or upload files. Individual files are small enough
for ordinary Git in this snapshot; Git LFS is not required by this package.
