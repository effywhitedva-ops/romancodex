"""Run romancodex v0.2 validation on real public MAST Roman WFI L2 and L3 products.

Generates:
* validation_v0.2/outputs/: representative v0.2 exports (square, rectangular,
  corner, full, L3 with --planes all --embed-gwcs --asdf).
* validation_v0.2/fit_comparison.json: forward and inverse residuals across
  multiple SIP degrees, fit regions, and auto mode on WFI02 F106 (center and
  corner) and L3 F158.
* validation_v0.2/fetch_missions_check.json: live MastMissions query + remote
  header integrity check on the real WFI02 F106 product.
* validation_v0.2/example_manifest_*.json: representative v0.2 manifests.
"""

from __future__ import annotations

import json
import os
import shutil
import time
from pathlib import Path

from romancodex.asdf_io import open_wfi_model
from romancodex.cutout import extract_cutout
from romancodex.export import export_product
from romancodex.fetch import fetch

ROOT = Path("/workspace/romancodex")
VAL = ROOT / "validation_v0.2"
OUT = VAL / "outputs"
OUT.mkdir(parents=True, exist_ok=True)

WFI02 = ROOT / "data_cache" / "r0100601001001003011_0001_wfi02_f106_cal.asdf"
WFI13 = ROOT / "data_cache" / "r0100601001001002001_0001_wfi13_f062_cal.asdf"
L3_F158 = Path("/workspace/roman_capture/data/r01083_p_v03005001004007_083m06x57y60_f158_coadd.asdf")


def sky_at(path: Path, x: float, y: float) -> tuple[float, float]:
    """Return ICRS (ra, dec) in degrees for a 0-based pixel coordinate."""
    with open_wfi_model(str(path), require_wcs=True) as model:
        c = model.meta.wcs.pixel_to_world(x, y).icrs
    return float(c.ra.deg), float(c.dec.deg)


def main() -> None:
    # 1. Live MastMissions query + remote header integrity check (size + ETag MD5).
    fetch_res = fetch(
        program=1006,
        detector="WFI02",
        optical_element="F106",
        level="L2",
        filename=WFI02.name,
        backend="missions",
        download=True,
        cache_dir=str(WFI02.parent),
        verify_remote_headers=True,
    )
    (VAL / "fetch_missions_check.json").write_text(
        json.dumps(fetch_res, indent=2, ensure_ascii=False, default=str) + "\n",
        encoding="utf-8",
    )

    # 2. Representative v0.2 exports (generating FITS, PNG, JSON, and ASDF).
    ra_c2, dec_c2 = sky_at(WFI02, 2044.0, 2044.0)
    ra_k2, dec_k2 = sky_at(WFI02, 5.0, 5.0)  # corner cutout (clipped left & bottom)
    ra_l3, dec_l3 = sky_at(L3_F158, 2500.0, 2500.0)

    exports = []
    specs = [
        dict(
            label="wfi02_center_40arcsec_v02",
            path=WFI02,
            kwargs=dict(
                ra_deg=ra_c2, dec_deg=dec_c2, size_arcsec=40.0,
                sip_degree="auto", target_rms_mas=1.0, planes="all",
                embed_gwcs=True, write_asdf=True,
            ),
        ),
        dict(
            label="wfi02_rect_60x30arcsec_v02",
            path=WFI02,
            kwargs=dict(
                ra_deg=ra_c2, dec_deg=dec_c2, width_arcsec=60.0, height_arcsec=30.0,
                sip_degree=3, planes="all", embed_gwcs=True, write_asdf=False,
            ),
        ),
        dict(
            label="wfi02_corner_300pix_v02",
            path=WFI02,
            kwargs=dict(
                ra_deg=ra_k2, dec_deg=dec_k2, size_pix=300.0,
                sip_degree=3, fit_region="region", planes="all",
                embed_gwcs=True, write_asdf=True,
            ),
        ),
        dict(
            label="l3_f158_center_60arcsec_allplanes_v02",
            path=L3_F158,
            kwargs=dict(
                ra_deg=ra_l3, dec_deg=dec_l3, size_arcsec=60.0,
                sip_degree="auto", target_rms_mas=1.0, planes="all",
                embed_gwcs=True, write_asdf=True,
            ),
        ),
    ]

    for spec in specs:
        t0 = time.perf_counter()
        res = export_product(str(spec["path"]), str(OUT), prefix=spec["label"], **spec["kwargs"])
        elapsed = round(time.perf_counter() - t0, 3)
        m = res["manifest"]
        exports.append({
            "label": spec["label"],
            "elapsed_s": elapsed,
            "shape": m["region"]["shape"],
            "clipped": m["region"]["clipped"],
            "extensions_written": m["extensions_written"],
            "sip_degree_requested": m["gwcs_to_fits"]["sip_degree_requested"],
            "sip_degree": m["gwcs_to_fits"]["sip_degree"],
            "fit_region": m["gwcs_to_fits"]["fit_region"],
            "fwd_rms_mas": m["gwcs_to_fits"]["gwcs_rms_mas"],
            "fwd_max_mas": m["gwcs_to_fits"]["gwcs_max_mas"],
            "inv_rms_mas": m["gwcs_to_fits"]["gwcs_inv_rms_mas"],
            "inv_max_mas": m["gwcs_to_fits"]["gwcs_inv_max_mas"],
            "inv_rms_px": m["gwcs_to_fits"]["gwcs_inv_rms_px"],
            "native_gwcs_verify_max_mas": m["native_gwcs"]["verify_max_mas"] if m["native_gwcs"] else None,
        })

    # Copy two example manifests to validation_v0.2 root for easy inspection.
    shutil.copy2(OUT / "wfi02_center_40arcsec_v02_provenance.json", VAL / "example_manifest_wfi02_l2_v02.json")
    shutil.copy2(OUT / "l3_f158_center_60arcsec_allplanes_v02_provenance.json", VAL / "example_manifest_l3_f158_v02.json")

    # 3. Systematic fit comparison table: WFI02 center, WFI02 corner, and L3 F158.
    comparison_rows = []
    fit_configs = [
        ("SIP 0 (TAN linear), region", dict(sip_degree=0, fit_region="region", n_fit=30, n_eval=61)),
        ("SIP 2, region", dict(sip_degree=2, fit_region="region", n_fit=30, n_eval=61)),
        ("SIP 3, region (default)", dict(sip_degree=3, fit_region="region", n_fit=30, n_eval=61)),
        ("SIP 3, full detector", dict(sip_degree=3, fit_region="full", n_fit=30, n_eval=61)),
        ("SIP 4, region", dict(sip_degree=4, fit_region="region", n_fit=30, n_eval=61)),
        ("auto (target 1.0 mas), region", dict(sip_degree="auto", target_rms_mas=1.0, fit_region="region", n_fit=30, n_eval=61)),
        ("auto (target 0.1 mas), region", dict(sip_degree="auto", target_rms_mas=0.1, fit_region="region", n_fit=30, n_eval=61)),
    ]

    targets = [
        ("WFI02 F106 center 40 arcsec", WFI02, dict(ra_deg=ra_c2, dec_deg=dec_c2, size_arcsec=40.0)),
        ("WFI02 F106 corner 300 pix", WFI02, dict(ra_deg=ra_k2, dec_deg=dec_k2, size_pix=300.0)),
        ("L3 F158 center 60 arcsec", L3_F158, dict(ra_deg=ra_l3, dec_deg=dec_l3, size_arcsec=60.0)),
    ]

    for tname, tpath, tkwargs in targets:
        with open_wfi_model(str(tpath), require_wcs=True) as model:
            for cname, ckwargs in fit_configs:
                cut = extract_cutout(model, **tkwargs, **ckwargs)
                fit = cut["wcs_fit"]
                comparison_rows.append({
                    "target": tname,
                    "setting": cname,
                    "shape": list(cut["region"].shape),
                    "sip_degree_chosen": fit.sip_degree,
                    "fit_region": fit.fit_region,
                    "fwd_rms_mas": round(fit.rms_mas, 6),
                    "fwd_max_mas": round(fit.max_mas, 6),
                    "inv_rms_mas": round(fit.inv_rms_mas, 6),
                    "inv_max_mas": round(fit.inv_max_mas, 6),
                    "inv_rms_px": round(fit.inv_rms_px, 7),
                })

    (VAL / "fit_comparison.json").write_text(
        json.dumps({"exports": exports, "fit_comparison": comparison_rows}, indent=2) + "\n",
        encoding="utf-8",
    )
    print(json.dumps({"exports": exports, "fit_comparison": comparison_rows}, indent=2))


if __name__ == "__main__":
    main()
