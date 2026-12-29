# romancodex v0.2 validation report / Reporte de validación

**Author / Autora:** Effy Viridis (Independent Researcher, El Salvador, ORCID 0009-0004-5620-5352)

**Date / Fecha:** 27 December 2026 (America/El_Salvador, UTC-6), validation run on Linux.

**AI collaboration / Colaboración con IA:** architecture, implementation, and validation on Linux were carried out with Shoggothsito (Grok Bot), an AI assistant working with the author.

## Resumen bilingüe / Bilingual summary

**ES:** La v0.2 amplía romancodex con conservación opcional del GWCS nativo recortado (en extensión FITS `GWCS` y/o archivo `.asdf`), búsqueda por defecto con `MastMissions(mission='roman_wfi')` y respaldo automático en `Observations`, verificación de tamaño y cabecera HTTP `ETag` contra MAST (registrando honestamente que MAST no publica columna de checksum en sus metadatos de Roman WFI), planos extra sin pérdida (`VAR_POISSON`, `VAR_RNOISE`, `WEIGHT`, `CONTEXT` 3D), residuales inversos de cielo a píxel, opciones ampliadas de ajuste SIP (incluido modo `auto` y ajuste en región frente a detector completo), recortes rectangulares y manifiesto JSON versionado `0.2`. Las 27 pruebas (`pytest -v`: las 18 de v0.1 más 9 nuevas de v0.2) pasaron sobre datos públicos reales L2 y L3 de MAST.

**EN:** v0.2 extends romancodex with optional sliced native GWCS preservation (FITS `GWCS` extension and/or `.asdf` cutout), default `MastMissions(mission='roman_wfi')` queries with automatic `Observations` fallback, MAST size and HTTP `ETag` verification (honestly recording that MAST metadata publishes no checksum column for Roman WFI), lossless extra planes (`VAR_POISSON`, `VAR_RNOISE`, `WEIGHT`, 3D `CONTEXT`), inverse sky-to-pixel residuals, wider SIP fitting options (including `auto` mode and `region` vs `full` fit domain), rectangular cutouts, and schema-versioned `0.2` provenance manifests. All 27 tests (18 from v0.1 plus 9 new v0.2 tests) passed on real public MAST L2 and L3 products.

## Real MAST data used

| Role | File | Detector | Filter | Level | Shape | SHA256 |
| --- | --- | --- | --- | --- | --- | --- |
| Primary L2 | `r0100601001001003011_0001_wfi02_f106_cal.asdf` | WFI02 | F106 | L2 | 4088 x 4088 | `6c894a947598e2f8525cc28505fc7ca4b575ef61d38b52b45bdf2714ab808692` |
| Primary L2 | `r0100601001001002001_0001_wfi13_f062_cal.asdf` | WFI13 | F062 | L2 | 4088 x 4088 | `1355d3f88881d7e7061e925a8260f4d03b027902c1251007915d995c18f63b86` |
| Real L3 mosaic | `r01083_p_v03005001004007_083m06x57y60_f158_coadd.asdf` | mosaic | F158 | L3 | 5000 x 5000 | real cached MAST coadd (program 1083) |

## Live MastMissions and integrity check

Live query with `fetch(..., backend="missions", verify_remote_headers=True)` for `r0100601001001003011_0001_wfi02_f106_cal.asdf` (full JSON in `fetch_missions_check.json`):

* `backend_used`: `"missions"` (`MastMissions(mission='roman_wfi')`)
* `mast_checksum_metadata`: `"not provided"` (neither `MastMissions` nor `Observations` publishes a SHA256 or MD5 column in Roman WFI product metadata)
* `mast_size_bytes`: `207550136` (`size_match: true` against local file)
* HTTP `ETag`: `"05ece7fe1301787d7ea3ce0cb74b9790"` (32-hex single-part MD5, `http_etag_md5_match: true` against local MD5)
* Integrity status: `"verified_size_and_etag_md5"`

## Forward and inverse residual comparison across fit settings

All residuals were measured on an independent 61 x 61 evaluation grid shifted by 0.5 grid spacing (`n_fit=30, n_eval=61, eval_offset=0.5`).

| Target | Fit setting | Shape | SIP chosen | Forward RMS (mas) | Forward max (mas) | Inverse RMS (mas) | Inverse max (mas) | Inverse RMS (px) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| WFI02 F106 center 40 arcsec | SIP 0 (TAN linear), region | 372 x 372 | 0 | 3.681745 | 10.688791 | 3.703720 | 10.759260 | 0.0344189 |
| WFI02 F106 center 40 arcsec | SIP 2, region | 372 x 372 | 2 | 0.064136 | 0.206661 | 0.061538 | 0.197677 | 0.0005719 |
| WFI02 F106 center 40 arcsec | SIP 3, region (default) | 372 x 372 | 3 | 0.063672 | 0.140264 | 0.061042 | 0.138264 | 0.0005673 |
| WFI02 F106 center 40 arcsec | SIP 3, full detector | 372 x 372 | 3 | 1.865038 | 2.416808 | 1.864283 | 2.431897 | 0.0173249 |
| WFI02 F106 center 40 arcsec | SIP 4, region | 372 x 372 | 4 | 0.063678 | 0.140333 | 0.061048 | 0.138360 | 0.0005673 |
| WFI02 F106 center 40 arcsec | auto (target 1.0 mas), region | 372 x 372 | 2 | 0.064136 | 0.206661 | 0.061538 | 0.197677 | 0.0005719 |
| WFI02 F106 center 40 arcsec | auto (target 0.1 mas), region | 372 x 372 | 2 | 0.064136 | 0.206661 | 0.061538 | 0.197677 | 0.0005719 |
| WFI02 F106 corner 300 pix | SIP 0 (TAN linear), region | 155 x 155 | 0 | 0.719744 | 2.081613 | 0.727641 | 2.204070 | 0.0068076 |
| WFI02 F106 corner 300 pix | SIP 2, region | 155 x 155 | 2 | 0.029707 | 0.059781 | 0.119965 | 0.248661 | 0.0011224 |
| WFI02 F106 corner 300 pix | SIP 3, region (default) | 155 x 155 | 3 | 0.029579 | 0.065371 | 0.119899 | 0.256043 | 0.0011217 |
| WFI02 F106 corner 300 pix | SIP 3, full detector | 155 x 155 | 3 | 10.142511 | 13.874087 | 10.115376 | 13.831526 | 0.0946366 |
| WFI02 F106 corner 300 pix | SIP 4, region | 155 x 155 | 4 | 0.029578 | 0.065226 | 0.119899 | 0.256168 | 0.0011217 |
| WFI02 F106 corner 300 pix | auto (target 1.0 mas), region | 155 x 155 | 0 | 0.719744 | 2.081613 | 0.727641 | 2.204070 | 0.0068076 |
| WFI02 F106 corner 300 pix | auto (target 0.1 mas), region | 155 x 155 | 2 | 0.029707 | 0.059781 | 0.119965 | 0.248661 | 0.0011224 |
| L3 F158 center 60 arcsec | SIP 0 (TAN linear), region | 1091 x 1091 | 0 | 0.031425 | 0.110187 | 0.031426 | 0.110193 | 0.0005715 |
| L3 F158 center 60 arcsec | SIP 2, region | 1091 x 1091 | 2 | 0.000229 | 0.000492 | 0.000229 | 0.000492 | 0.0000042 |
| L3 F158 center 60 arcsec | SIP 3, region (default) | 1091 x 1091 | 3 | 0.000229 | 0.000491 | 0.000229 | 0.000491 | 0.0000042 |
| L3 F158 center 60 arcsec | SIP 3, full detector | 1091 x 1091 | 3 | 0.000229 | 0.000491 | 0.000229 | 0.000491 | 0.0000042 |
| L3 F158 center 60 arcsec | SIP 4, region | 1091 x 1091 | 4 | 0.000229 | 0.000491 | 0.000229 | 0.000491 | 0.0000042 |
| L3 F158 center 60 arcsec | auto (target 1.0 mas), region | 1091 x 1091 | 0 | 0.031425 | 0.110187 | 0.031426 | 0.110193 | 0.0005715 |
| L3 F158 center 60 arcsec | auto (target 0.1 mas), region | 1091 x 1091 | 0 | 0.031425 | 0.110187 | 0.031426 | 0.110193 | 0.0005715 |

## Representative v0.2 outputs and native GWCS verification

| Output | Shape | Extensions written | ASDF written | Native GWCS verify max (mas) | Wall time (s) |
| --- | --- | --- | --- | --- | --- |
| `wfi02_center_40arcsec_v02` | 372 x 372 | PRIMARY, SCI, ERR, DQ, VAR_POISSON, GWCS | yes | 0.000000 | 1.750 |
| `wfi02_rect_60x30arcsec_v02` | 284 x 548 | PRIMARY, SCI, ERR, DQ, VAR_POISSON, GWCS | no | 0.000000 | 1.065 |
| `wfi02_corner_300pix_v02` | 155 x 155 (clipped) | PRIMARY, SCI, ERR, DQ, VAR_POISSON, GWCS | yes | 0.000000 | 0.995 |
| `l3_f158_center_60arcsec_allplanes_v02` | 1091 x 1091 | PRIMARY, SCI, ERR, VAR_POISSON, VAR_RNOISE, WEIGHT, CONTEXT, GWCS | yes | 0.000000 | 2.132 |

## Visual inspection of quicklook PNGs

All four quicklook PNGs in `validation_v0.2/outputs/` were inspected visually:

* `outputs/wfi02_center_40arcsec_v02_quicklook.png`
* `outputs/wfi02_rect_60x30arcsec_v02_quicklook.png`
* `outputs/wfi02_corner_300pix_v02_quicklook.png`
* `outputs/l3_f158_center_60arcsec_allplanes_v02_quicklook.png`

All titles (including SIP degree, fit region, and forward/inverse RMS), RA/Dec axis labels, tick marks, colorbars, and scale bars render cleanly with no overlapping or clipped text, including on the 60 x 30 arcsec rectangular cutout.

## Test suite and checksums

* `pytest -v`: **27 passed** (18 v0.1 tests + 9 v0.2 tests). Full log saved in `pytest_output.txt`.
* `SHA256SUMS.txt`: generated for all validation artifacts and verified with `sha256sum -c SHA256SUMS.txt`.
* Frozen v0.1 snapshot saved at `/workspace/romancodex_v0.1_snapshot`, and `validation_v0.1/` was not modified.
* Validation ran on Linux only; Windows testing and any GitHub/Zenodo publication remain pending the author's explicit approval.
