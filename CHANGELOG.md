# Changelog

All notable changes to romancodex are documented in this file.

## [0.2.0] - 2026-12-27

### Added
* **Native GWCS preservation:** optional sliced native GWCS embedded inside a FITS `GWCS` binary table extension (`--embed-gwcs`, readable via `romancodex.export.read_embedded_gwcs`) and/or written to a standalone native `.asdf` cutout (`--asdf`), verified against the parent GWCS (~0 mas residual).
* **MastMissions backend:** `fetch` now defaults to `astroquery.mast.MastMissions(mission='roman_wfi')` (`--backend missions`), keeping `Observations` via `--backend observations` and as an automatic fallback when `MastMissions` is unavailable, with `backend_used` recorded in output metadata.
* **MAST integrity verification:** `fetch` records honestly that MAST Roman WFI metadata does not provide a checksum column (`"not provided"`), verifies local file size against MAST product size and HTTP `Content-Length`, compares single-part 32-hex HTTP `ETag` headers against local MD5 (`--verify-remote-headers` for cached files), and raises an error on mismatch.
* **Extra planes (`--planes`):** optional lossless preservation of `var_poisson`, `var_rnoise`, `var_flat` (L2/L3) and `weight`, `context` (L3 3D uint32 bit-for-bit identical) via `--planes all` or a comma-separated list.
* **Inverse WCS residuals:** sky-to-pixel residuals (`fits_wcs.world_to_pixel` vs `gwcs.world_to_pixel`) measured in pixels and mas, stored in FITS headers (`GWCS_INV_RMS`, `GWCS_INV_MAX`, `GWCS_INV_MED`, `GWCS_INV_RMS_PX`, `GWCS_INV_MAX_PX`) and JSON manifests, with optional `--inv-rms-threshold-mas`.
* **Wider WCS fitting options:** `--sip-degree auto` (selects lowest degree 0..4 meeting `--target-rms-mas`), `--fit-grid`, `--eval-grid`, `--eval-offset`, and `--fit-region region|full`, all recorded in provenance.
* **Rectangular cutouts:** `--width-arcsec/--height-arcsec` and `--width-pix/--height-pix` alongside square `--size-arcsec/--size-pix`.
* **Provenance manifest v0.2:** schema-versioned (`"manifest_version": "0.2"`) JSON manifest recording `romancodex` and dependency versions, all CLI parameters, fit settings, forward and inverse residuals, native GWCS verification, planes, and SHA256 digests of input and every output.

### Changed
* Updated `README.md` and `README.es.md` with honest positioning crediting `astrocut`, `astroquery`, `gwcs`, and `roman_datamodels`, and documenting fitting trade-offs.
* Quicklook PNG titles now display SIP degree, fit region, and both forward and inverse RMS residuals, with aspect ratio adapted for rectangular cutouts.

### Windows compatibility
* The CLI now writes UTF-8 output on Windows, preserving Spanish accents and other non-ASCII characters even when the default code page is cp1252.
* CLI tests capture subprocess output as UTF-8, independent of the local code page.
* `fetch` retries saving a downloaded file up to three times if Windows or another system denies the replacement, and reports a clear bilingual error while removing the temporary file if all attempts fail.
* Added Windows instructions and links between the English and Spanish README files.

## [0.1.0] - 2026-12-25

* Initial release with `fetch` (via `Observations`), `inspect`, `cutout` (square), and `export` to multi-extension FITS (`SCI`, `ERR`, `DQ`), quicklook PNG, and JSON provenance manifest, validated on real public MAST WFI02 F106 and WFI13 F062 L2 products.
