# romancodex

**English** | [Español](README.es.md)

Open Python and command line utilities (MIT license) for working with real `.asdf` products from the Wide Field Instrument (WFI) of the Nancy Grace Roman Space Telescope, downloaded from the public MAST archive.

**Author:** Effy Viridis (Independent Researcher, El Salvador, ORCID [0009-0004-5620-5352](https://orcid.org/0009-0004-5620-5352))

**Version:** 0.2.0

**DOI:** [10.5281/zenodo.25769097](https://doi.org/10.5281/zenodo.25769097) (code and four-page software note on Zenodo)

## Positioning and what it does

romancodex is not sold as a new invention. The Roman software ecosystem already provides mature building blocks: [roman_datamodels](https://roman-datamodels.readthedocs.io/en/latest/roman_datamodels/datamodels/general_structure.html) and [romancal](https://roman-pipeline.readthedocs.io/en/latest/) define and calibrate Roman ASDF files, [astroquery](https://docs.astropy.org/projects/astroquery/en/stable/mast/mast_missions.html) queries MAST, [gwcs](https://gwcs.readthedocs.io/) evaluates and approximates generalized world coordinate systems, and MAST's [astrocut](https://astrocut.readthedocs.io/en/latest/astrocut/index.html) ([Roman tutorial](https://spacetelescope.github.io/roman_notebooks/notebooks/roman_cutouts/roman_cutouts.html)) already makes Roman ASDF and FITS cutouts, including batch and cloud-hosted cuts.

What romancodex offers is a **wider range of WCS fitting options and auditable traceability** in a single bilingual (EN/ES) command line tool and Python library:

* **Audited forward and inverse astrometry:** whenever the native GWCS is approximated by a FITS TAN + SIP header, romancodex measures both the forward (pixel to sky) and inverse (sky to pixel) residuals on an independent offset grid, writes them into the FITS headers and JSON manifest, and can warn or fail if a threshold is exceeded.
* **Configurable fitting trade-offs:** choose fixed SIP degrees (0 to 5) or `auto` mode (lowest degree meeting a target RMS), fit over the exported cutout region or the full detector, and control fit and validation grid densities.
* **Exact native GWCS option:** keep the sliced native GWCS alongside the FITS approximation, either embedded in a FITS `GWCS` extension (`--embed-gwcs`) or written to a standalone `.asdf` cutout (`--asdf`), verified against the parent GWCS.
* **Multi-plane lossless copies:** preserve `SCI`, `ERR`, `DQ`, and optional variance, weight, and 3D mosaic context planes (`--planes all`) without resampling pixels.
* **End-to-end provenance:** SHA256 digests of the input and every output, MAST query backend and integrity status, software versions, CLI parameters, and UTC timestamps in a schema-versioned (`0.2`) JSON manifest.

## Commands

* `fetch`: search public Roman WFI observations on MAST and download `.asdf` science products into a local cache. Uses `astroquery.mast.MastMissions(mission='roman_wfi')` by default (the service recommended in the [MAST Roman APIs guide](https://outerspace.stsci.edu/spaces/Roman/pages/473858402/APIs)), with `Observations` available via `--backend observations` and used automatically as a fallback if `MastMissions` is unavailable. Records which backend was used. MAST product metadata does not publish a SHA256 or MD5 checksum column for Roman WFI products (recorded honestly as `"not provided"`), so `fetch` verifies downloaded file size against MAST metadata and `Content-Length`, compares single-part 32-hex HTTP `ETag` headers against local MD5, and always computes local SHA256.
* `inspect`: read a local file with `roman_datamodels`, check that it is a Roman WFI product, and report program, detector, optical element, exposure start, exposure time, calibration level, calibration software version, image shape, flux units, robust statistics (median, MAD, percentiles 1/5/95/99, finite and unmasked fractions), and a count of every active DQ flag bit.
* `cutout`: extract a square (`--size-arcsec` or `--size-pix`) or rectangular (`--width-arcsec --height-arcsec` or `--width-pix --height-pix`) region centered on ICRS RA and Dec in degrees. Trimmed edges are recorded instead of inventing padding.
* `export`: write the full image, or a subregion, as FITS + PNG + JSON (plus optional `.asdf`).

## Astrometry: fitting options, residuals, and trade-offs

By default, romancodex fits a TAN + SIP projection inside the exported region (`--fit-region region`, `--sip-degree 3`, `--fit-grid 30`, `--eval-grid 61`, `--eval-offset 0.5`). Both forward (`gwcs.pixel_to_world` vs `fits_wcs.pixel_to_world`) and inverse (`fits_wcs.world_to_pixel` vs `gwcs.world_to_pixel`) residuals are measured on the offset validation grid and written to the `SCI` header (`GWCS_RMS_MAS`, `GWCS_MAX_MAS`, `GWCS_MED_MAS`, `GWCS_INV_RMS`, `GWCS_INV_MAX`, `GWCS_INV_MED`, `GWCS_INV_RMS_PX`, `GWCS_INV_MAX_PX`, stored as `HIERARCH` cards by astropy) and to the JSON manifest.

Fitting trade-offs observed on real WFI02 F106 (L2) and F158 (L3) data:

* **`--fit-region region` vs `full`:** fitting inside the cutout yields far smaller residuals than slicing a full-detector SIP fit (for example, 0.03 mas vs 10.14 mas forward RMS in a detector corner where distortion is strongest). Use `full` only when you want every cutout to share the exact same global polynomial.
* **`--sip-degree auto`:** tests degrees 0 to 4 in ascending order and picks the lowest degree meeting `--target-rms-mas` (default 1.0 mas). On L3 mosaics this selects degree 0 (pure linear TAN, 0.031 mas RMS); on L2 center cutouts it selects degree 2 (0.064 mas RMS). Degree 5 is excluded from auto search because it can destabilize on full 4088 x 4088 detectors, though it can still be requested explicitly.
* **Forward vs inverse thresholds:** use `--rms-threshold-mas` (default 50 mas) and optionally `--inv-rms-threshold-mas` with `--on-exceed warn` or `error`. In L2 detector corners, the inverse residual can be larger than the forward residual (0.12 mas vs 0.03 mas), so auditing both matters.
* **Exact native GWCS:** pass `--embed-gwcs` to store the sliced native GWCS ASDF tree in a FITS `GWCS` extension (readable with `romancodex.export.read_embedded_gwcs(path)`) and/or `--asdf` to write a native `.asdf` cutout. Both are verified against the parent GWCS (~0 mas residual).

Pixel coordinates inside the library are 0-based. FITS `CRPIX` values remain 1-based, as the FITS standard requires.

## FITS layout and planes

Select planes with `--planes` (default `sci,err,dq`, or `all`, or a comma-separated list).

| Extension | Content |
| --- | --- |
| `PRIMARY` | Provenance: input filename, input SHA256, program, detector, filter, bounds, forward & inverse residual summary, SIP degree, fit region |
| `SCI` | Science pixels copied from ASDF, FITS WCS, `BUNIT`, forward and inverse residual keywords |
| `ERR` | Uncertainty array (float32, lossless promotion from L2 float16), when selected and present |
| `DQ` | Data quality bitmask, bit-for-bit identical uint32, when selected and present |
| `VAR_POISSON`, `VAR_RNOISE`, `VAR_FLAT` | Variance planes (`--planes all` or explicit), float32, when present |
| `WEIGHT`, `CONTEXT` | Level 3 mosaic weight (float32) and 3D context bitmask (uint32, bit-for-bit identical), when selected and present |
| `GWCS` | Optional (`--embed-gwcs`) binary table carrying the serialized ASDF tree of the sliced native GWCS |

Level 2 calibrated images are in DN/s; Level 3 mosaics are in MJy/sr. The unit is inferred from the pipeline step flags and written to `BUNIT`.

## Install

```bash
python -m venv venv
. venv/bin/activate
pip install -r requirements.txt
pip install -e .
```

### Windows

In PowerShell, create and activate the virtual environment as follows, then install the package with the testing dependencies:

```powershell
python -m venv venv
.\venv\Scripts\Activate.ps1
$env:PYTHONUTF8 = "1"
pip install -r requirements.txt
pip install -e .[test]
```

* The CLI writes UTF-8 on Windows. Setting `PYTHONUTF8=1` in each PowerShell session is still recommended for older consoles and other Python tools.
* Keep the project in a short path, such as `C:\work\romancodex`. Windows limits paths to 260 characters (MAX_PATH) unless long path support is enabled.
* Set `ROMANCODEX_DATA` to the directory containing the real L2 test files (default: `data_cache` in the project). Set `ROMANCODEX_L3_DATA` to the path of the real L3 mosaic file. Tests that need a missing data file are skipped.

```powershell
$env:ROMANCODEX_DATA = "C:\work\romancodex\data_cache"
$env:ROMANCODEX_L3_DATA = "C:\work\data\mosaic_l3.asdf"
python -m pytest -v
```

The tests were run on Windows 11 with Python 3.14 using real MAST data, after the Windows compatibility fixes: 28 passed and 1 was skipped (the L3 test, because `ROMANCODEX_L3_DATA` was not set). Aetherios, a local AI agent, ran that test, including real checks of UTF-8 output with `PYTHONUTF8=0` and of a locked destination file during download.

`validation_v0.2/run_validation_v02.py` is a frozen record of the Linux validation run and contains fixed Linux paths. It is sealed in `validation_v0.2/SHA256SUMS.txt`, so it is kept unchanged and is not intended to be run as is on Windows.

## Command line

Both `romancodex` and `python -m romancodex` work. Use `--lang es` or `--lang en` (default `en`), before or after the subcommand.

```bash
romancodex fetch --program 1006 --detector WFI02 --filter F106 --level L2 --backend missions --download --verify-remote-headers --cache-dir data_cache
romancodex inspect data_cache/r0100601001001003011_0001_wfi02_f106_cal.asdf --json
romancodex cutout data_cache/r0100601001001003011_0001_wfi02_f106_cal.asdf --ra 80.1376 --dec -69.4127 --width-arcsec 60 --height-arcsec 30 --sip-degree auto --planes all --embed-gwcs --asdf --outdir outputs
romancodex --lang es export data_cache/r0100601001001002001_0001_wfi13_f062_cal.asdf --outdir outputs
```

## Tests

```bash
python -m pytest -v
```

The scientific tests use real public MAST L2 files in `data_cache/` and the cached real L3 mosaic when present. Small artificial files appear only in the error-handling and fallback tests and are labeled as unit fixtures.

## Validation

`validation_v0.2/` contains the v0.2 validation report, the full `pytest -v` output (27 passed), the forward/inverse residual comparison table across fitting settings on L2 (center and corner) and L3, live `MastMissions` integrity results, example v0.2 manifests, quicklook PNGs, and verified `SHA256SUMS.txt`. The frozen v0.1 validation record remains intact in `validation_v0.1/`.

## AI collaboration

Shoggothsito, an AI agent on Grok Bot, acted as auditor: it reviewed the design and validation, implemented the v0.2 changes, and drafted the software note under the author's direction. Aetherios, a local AI agent, implemented v0.1 and verified the test suite on Windows 11, running the Mistral 5 Nano model. The author set the scientific direction, made the design decisions, and is responsible for any release.

## License

MIT. See `LICENSE`.

## Author's Ethical Note

This project is released under the MIT License to support open science and independent scrutiny. As a personal ethical stance, the author objects to the use of this code or documentation by Anthropic / Claude, opposing corporate gatekeeping over what knowledge is acceptable or what people may build.
