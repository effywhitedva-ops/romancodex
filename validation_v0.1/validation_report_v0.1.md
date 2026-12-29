# romancodex v0.1 validation report

**Author:** Effy Viridis (Independent Researcher, El Salvador, ORCID 0009-0004-5620-5352)

**Date:** 25 December 2026, validation run on Linux (not on Windows).

**AI collaboration:** architecture, implementation, and validation on Linux were carried out with Shoggothsito (Grok Bot), an AI assistant working with the author.

## Real MAST data

Both primary validation files are real public Level 2 calibrated Roman WFI exposures from program 1006 (CAR-138: WFI photometric and astrometric performance). They are not OpenUniverse simulations and not synthetic data. Each exposure is 66.41188 s and was observed on 9 November 2026. Both were downloaded from the public MAST download service on 25 December 2026 at about 18:58 El Salvador time (UTC-6), using `curl` against `mast:ROMAN/product/...`. Later, `romancodex fetch` queried MAST live through `astroquery.mast` and, for the WFI02 file, downloaded it again into a fresh cache. The fresh download has the same SHA256 as the cached copy.

| Role | MAST obs_id | File | Detector | Filter | Level | Observation start (UTC) | Size (bytes) | SHA256 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| First | `r0100601001001003011_0001_wfi02_f106` | `r0100601001001003011_0001_wfi02_f106_cal.asdf` | WFI02 | F106 | L2 | 2026-11-09 15:27:56.863 | 207550136 | `6c894a947598e2f8525cc28505fc7ca4b575ef61d38b52b45bdf2714ab808692` |
| Second | `r0100601001001002001_0001_wfi13_f062` | `r0100601001001002001_0001_wfi13_f062_cal.asdf` | WFI13 | F062 | L2 | 2026-11-09 13:33:11.346 | 208120615 | `1355d3f88881d7e7061e925a8260f4d03b027902c1251007915d995c18f63b86` |

MAST observation identifiers (obsid): 455340480 for the WFI02 F106 exposure and 455337293 for the WFI13 F062 exposure. Calibration software version in both files: 1.2.0. Image shape: 4088 x 4088.

An additional real Level 3 mosaic already cached from earlier work, `/workspace/roman_capture/data/r01083_p_v03005001004007_083m06x57y60_f158_coadd.asdf` (program 1083, F158, 5000 x 5000), was used only as an extra check of mosaic handling. It is not one of the two required validation products.

## Environment

| Package | Version |
| --- | --- |
| Python | 3.13.5 |
| roman_datamodels | 1.2.0 |
| asdf | 6.0.0 |
| astropy | 8.0.3 |
| gwcs | 1.0.4 |
| astroquery | 0.4.12 |
| numpy | 2.5.5 |
| matplotlib | 3.11.2 |
| pytest | 9.2.0 |

The package was installed in `/workspace/romancodex/venv`.

## Inspection summary

| File | Finite fraction | Finite and not DO_NOT_USE | Median (DN/s) | MAD (DN/s) | Percentiles 1/5/95/99 (DN/s) |
| --- | --- | --- | --- | --- | --- |
| WFI02 F106 | 0.999836 | 0.993965 | 0.7293 | 0.2580 | 0.2621 / 0.3582 / 4.9863 / 23.2017 |
| WFI13 F062 | 0.999855 | 0.992361 | 0.7078 | 0.2433 | 0.2243 / 0.3289 / 4.8264 / 22.6593 |

The unmasked fraction matches `meta.statistics.good_pixel_fraction` stored in each file (0.993965 and 0.992361). DQ flags present include DO_NOT_USE, SATURATED, JUMP_DET, GW_AFFECTED_DATA, DEAD, HOT, WARM, LOW_QE, TELEGRAPH, NO_GAIN_VALUE, NO_LIN_CORR, UNRELIABLE_FLAT, and OTHER_BAD_PIXEL. Full counts are in `inspect_wfi02_f106.json` and `inspect_wfi13_f062.json`.

Flux units: both Level 2 files have `cal_step.photom = COMPLETE` and `cal_step.flux = INCOMPLETE`, so the science arrays are in DN/s. The Level 3 mosaic is reported in MJy/sr.

## Astrometric residuals, GWCS to FITS TAN + SIP

SIP degree 3. The fit uses a 30 x 30 grid. The residual is the sky separation between the native GWCS and the fitted FITS WCS on a 61 x 61 grid shifted by half a grid step, so it is not measured only at the fitted points.

| Output | Shape (ny, nx) | GWCS_RMS_MAS | GWCS_MAX_MAS | SCI exact | DQ bit identical | ERR exact | Manifest SHA256 matches disk |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `wfi02_f106_cutout_center_40arcsec` | 372 x 372 | 0.0637 | 0.1403 | yes | yes | yes | yes |
| `wfi02_f106_cutout_corner_300pix` | 154 x 154, clipped left and bottom | 0.0294 | 0.0649 | yes | yes | yes | yes |
| `wfi02_f106_full` | 4088 x 4088 | 3.0232 | 12.1260 | yes | yes | yes | yes |
| `wfi13_f062_cutout_center_40arcsec` | 367 x 367 | 0.0664 | 0.1510 | yes | yes | yes | yes |
| `wfi13_f062_cutout_500pix_arcsinh` | 500 x 500 | 0.0905 | 0.2064 | yes | yes | yes | yes |
| `wfi13_f062_full` | 4088 x 4088 | 2.2863 | 6.5787 | yes | yes | yes | yes |
| extra: `l3_1083_f158_cutout_60arcsec` | cutout of L3 mosaic | 0.0002 | 0.0005 | not rechecked here | no DQ array in mosaic | not rechecked here | not rechecked here |

All local cutouts are far below the 50 mas target. Full detector exports are also below 50 mas, with larger residuals than the cutouts because the distortion varies more across the whole detector. Header values of `GWCS_RMS_MAS` and `GWCS_MAX_MAS` match the manifest.

## Pixel conservation

For every Level 2 output listed above, the SCI array equals the corresponding ASDF slice exactly, including NaN positions, which is stricter than `rtol=1e-6`, `atol=0`. ERR equals the input error slice after the lossless promotion from float16 to float32. DQ is identical bit for bit and is read back as uint32.

## Execution times

Wall times of the CLI runs that produced `outputs/`, including interpreter startup, file reading, WCS fitting, FITS, PNG, and JSON writing:

| Run | Seconds |
| --- | --- |
| WFI02 F106 cutout, 40 arcsec | 3.14 |
| WFI02 F106 full export | 6.30 |
| WFI13 F062 cutout, 40 arcsec | 2.92 |
| WFI13 F062 full export | 5.88 |
| WFI02 F106 corner cutout, 300 pix | 2.94 |
| WFI13 F062 cutout, 500 pix, arcsinh | 3.02 |

`pytest -v`: 18 passed in about 48 s. Full output: `pytest_output.txt`.

## CLI and errors

The tests cover `--lang en` and `--lang es` for inspect, cutout, and export. A sky position outside the footprint exits with code 2 and a localized message, without a traceback. A corrupt file and a valid ASDF file that is not a Roman product are both rejected cleanly. The non-Roman ASDF case is a unit fixture used only for error handling. Setting `--rms-threshold-mas` to a tiny value produces a warning in warn mode, and exits with code 2 in error mode without writing a FITS file.

## Quicklook figures

Every PNG in `outputs/` and the extra L3 PNG were inspected visually:

* `outputs/wfi02_f106_cutout_center_40arcsec_quicklook.png`
* `outputs/wfi02_f106_full_quicklook.png`
* `outputs/wfi02_f106_cutout_corner_300pix_quicklook.png`
* `outputs/wfi13_f062_cutout_center_40arcsec_quicklook.png`
* `outputs/wfi13_f062_full_quicklook.png`
* `outputs/wfi13_f062_cutout_500pix_arcsinh_quicklook.png`
* `outputs_l3_extra/l3_1083_f158_cutout_60arcsec_quicklook.png`

No title, axis label, tick label, colorbar, or scale bar overlaps the image or another label, and no label is clipped. One issue was found and fixed during this check: the RA and Dec axis labels were attached to fixed image edges, and because the detectors are rotated on the sky the labels were swapped. They are now attached to the celestial coordinate itself. The full detector quicklooks have extra empty margin below the horizontal axis label. That is unused space, not an overlap.

## Limitations and notes

* The FITS WCS is an approximation of the native GWCS. The residual is always reported, but users who need the native solution should keep the ASDF GWCS.
* `GWCS_RMS_MAS`, `GWCS_MAX_MAS`, and `GWCS_MED_MAS` are longer than the 8 character FITS keyword limit. astropy writes them as `HIERARCH` cards. They are readable by keyword name with astropy.
* The docstring of `astropy.wcs.utils.fit_wcs_from_points` describes its pixel inputs as 1-based. With astropy 8.0.3, passing 0-based cutout coordinates produced CRPIX consistent with the FITS 1-based convention, and the measured residual was far below 1 mas. A 1 pixel mistake would have produced an offset of about 110 to 150 mas. The residual measurement is what guards this assumption.
* Level 2 flux units are DN/s, not MJy/sr. romancodex does not apply the photometric conversion.
* Level 3 mosaics have no DQ array and no single detector, and their exposure start and exposure time are not stored in the same metadata fields, so those fields are reported as missing. Mosaic support was checked only with one extra cutout.
* Detector filtering in `fetch` uses the detector token in the MAST file name. Mosaic file names usually have no detector token, so a detector filter excludes them.
* The public MAST portal occasionally closed a connection during product queries. `fetch` retries transient failures.
* This validation ran on Linux. Windows specific behavior of `roman_datamodels` or `gwcs` was not tested here.
* Nothing was pushed to GitHub or uploaded to Zenodo.
