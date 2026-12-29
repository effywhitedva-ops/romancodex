"""Tests for romancodex v0.2 features on real public Roman WFI MAST data.

Scientific tests run on real L2 exposures (WFI02 F106, WFI13 F062) and the
real L3 mosaic (F158). Synthetic fixtures are used only for error handling and
fallback tests and are explicitly labeled as unit fixtures.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import asdf
import astropy.units as u
import numpy as np
import pytest
from astropy.io import fits

from romancodex import __version__
from romancodex.asdf_io import open_wfi_model, sha256_file
from romancodex.errors import ResidualThresholdError, RomancodexError
from romancodex.export import export_product, read_embedded_gwcs
from romancodex.fetch import download_product, fetch, search_products


def _sky_at(path, x: float, y: float) -> tuple[float, float]:
    """Return ICRS (ra_deg, dec_deg) for a 0-based pixel in a real Roman file."""
    with open_wfi_model(str(path), require_wcs=True) as model:
        sky = model.meta.wcs.pixel_to_world(x, y).icrs
    return float(sky.ra.deg), float(sky.dec.deg)


def _cli(args: list[str]):
    """Invoke the romancodex CLI in a subprocess."""
    return subprocess.run(
        [sys.executable, "-m", "romancodex", *args],
        capture_output=True,
        text=True,
        # Use UTF-8 in the child and when decoding, independent of the local
        # Windows code page; copy the environment to keep other settings.
        encoding="utf-8",
        errors="replace",
        env={**os.environ, "PYTHONUTF8": "1"},
        cwd=os.getcwd(),
    )


def test_native_gwcs_embedded_in_fits_and_asdf_l2(real_wfi02_f106, tmp_path):
    """Sliced native GWCS in both FITS 'GWCS' extension and .asdf matches original to ~0 mas."""
    ra, dec = _sky_at(real_wfi02_f106, 2044.0, 2044.0)
    res = export_product(
        str(real_wfi02_f106),
        str(tmp_path),
        ra,
        dec,
        size_pix=200,
        embed_gwcs=True,
        write_asdf=True,
    )
    assert res["asdf"] is not None and os.path.isfile(res["asdf"])
    region = res["manifest"]["region"]
    x0, y0 = region["x0"], region["y0"]
    ny, nx = region["shape"]

    # Check manifest reports ~0 mas verification residual and includes .asdf SHA256.
    native = res["manifest"]["native_gwcs"]
    assert native["embedded_in_fits"] is True
    assert native["asdf_written"] is True
    assert native["verify_max_mas"] < 1e-6
    asdf_name = os.path.basename(res["asdf"])
    assert res["manifest"]["outputs"][asdf_name]["sha256"] == sha256_file(res["asdf"])

    # Compare both embedded FITS GWCS and standalone ASDF GWCS against parent GWCS.
    gx, gy = np.meshgrid(np.linspace(0, nx - 1, 15), np.linspace(0, ny - 1, 15))
    rx, ry = gx.ravel(), gy.ravel()
    with open_wfi_model(str(real_wfi02_f106), require_wcs=True) as model:
        s_orig = model.meta.wcs.pixel_to_world(rx + x0, ry + y0).icrs
        parent_sci = np.asarray(model["data"][y0 : y0 + ny, x0 : x0 + nx], dtype=np.float32)
        parent_dq = np.asarray(model["dq"][y0 : y0 + ny, x0 : x0 + nx])

    w_fits = read_embedded_gwcs(res["fits"])
    sep_fits = s_orig.separation(w_fits.pixel_to_world(rx, ry).icrs).to_value(u.mas)
    assert float(np.max(sep_fits)) < 1e-6

    with asdf.open(res["asdf"]) as af:
        w_asdf = af["meta"]["wcs"]
        sep_asdf = s_orig.separation(w_asdf.pixel_to_world(rx, ry).icrs).to_value(u.mas)
        assert float(np.max(sep_asdf)) < 1e-6
        assert np.array_equal(np.asarray(af["data"]), parent_sci, equal_nan=True)
        assert np.array_equal(np.asarray(af["dq"]), parent_dq)


def test_native_gwcs_and_extra_planes_l3_mosaic(real_l3_f158, tmp_path):
    """L3 mosaic preserves ERR, WEIGHT, CONTEXT (3D bit-identical), variances, and native GWCS."""
    ra, dec = _sky_at(real_l3_f158, 2500.0, 2500.0)
    res = export_product(
        str(real_l3_f158),
        str(tmp_path),
        ra,
        dec,
        size_pix=200,
        planes="all",
        embed_gwcs=True,
        write_asdf=True,
    )
    region = res["manifest"]["region"]
    x0, y0, x1, y1 = region["x0"], region["y0"], region["x1"], region["y1"]

    with fits.open(res["fits"]) as hdul:
        names = [h.name for h in hdul]
        for expected in ("PRIMARY", "SCI", "ERR", "VAR_POISSON", "VAR_RNOISE", "WEIGHT", "CONTEXT", "GWCS"):
            assert expected in names

        with open_wfi_model(str(real_l3_f158), require_wcs=True) as model:
            sl2 = (slice(y0, y1), slice(x0, x1))
            sl3 = (..., slice(y0, y1), slice(x0, x1))
            assert np.array_equal(np.asarray(hdul["ERR"].data), np.asarray(model["err"][sl2], dtype=np.float32), equal_nan=True)
            assert np.array_equal(np.asarray(hdul["WEIGHT"].data), np.asarray(model["weight"][sl2], dtype=np.float32), equal_nan=True)
            assert np.array_equal(np.asarray(hdul["VAR_POISSON"].data), np.asarray(model["var_poisson"][sl2], dtype=np.float32), equal_nan=True)
            assert np.array_equal(np.asarray(hdul["VAR_RNOISE"].data), np.asarray(model["var_rnoise"][sl2], dtype=np.float32), equal_nan=True)
            # CONTEXT is a 3D uint32 bitmask: must be bit-for-bit identical.
            assert np.array_equal(np.asarray(hdul["CONTEXT"].data), np.asarray(model["context"][sl3]))
            s_orig = model.meta.wcs.pixel_to_world(x0 + 50.0, y0 + 75.0).icrs

    w_emb = read_embedded_gwcs(res["fits"])
    assert float(s_orig.separation(w_emb.pixel_to_world(50.0, 75.0).icrs).to_value(u.mas)) < 1e-6


def test_extra_planes_l2_all(real_wfi02_f106, tmp_path):
    """L2 export with --planes all preserves VAR_POISSON losslessly alongside SCI/ERR/DQ."""
    ra, dec = _sky_at(real_wfi02_f106, 2044.0, 2044.0)
    res = export_product(str(real_wfi02_f106), str(tmp_path), ra, dec, size_pix=150, planes="all")
    region = res["manifest"]["region"]
    sl = (slice(region["y0"], region["y1"]), slice(region["x0"], region["x1"]))

    with fits.open(res["fits"]) as hdul:
        assert "VAR_POISSON" in hdul
        with open_wfi_model(str(real_wfi02_f106)) as model:
            expected_vp = np.asarray(model["var_poisson"][sl], dtype=np.float32)
        assert np.array_equal(np.asarray(hdul["VAR_POISSON"].data), expected_vp, equal_nan=True)
    assert "VAR_POISSON" in res["manifest"]["planes"]["written"]


def test_inverse_residual_headers_and_threshold(real_wfi02_f106, tmp_path):
    """Inverse residual is stored in FITS headers & JSON and enforces optional threshold."""
    ra, dec = _sky_at(real_wfi02_f106, 2044.0, 2044.0)
    res = export_product(str(real_wfi02_f106), str(tmp_path / "ok"), ra, dec, size_pix=250)
    fit_d = res["manifest"]["gwcs_to_fits"]
    assert 0.0 <= fit_d["gwcs_inv_rms_mas"] < 5.0
    assert 0.0 <= fit_d["gwcs_inv_rms_px"] < 0.05
    assert fit_d["gwcs_inv_max_mas"] >= fit_d["gwcs_inv_rms_mas"]

    with fits.open(res["fits"]) as hdul:
        hdr = hdul["SCI"].header
        assert np.isclose(hdr["GWCS_INV_RMS"], fit_d["gwcs_inv_rms_mas"])
        assert np.isclose(hdr["GWCS_INV_MAX"], fit_d["gwcs_inv_max_mas"])
        assert np.isclose(hdr["GWCS_INV_RMS_PX"], fit_d["gwcs_inv_rms_px"])

    # Trigger inverse threshold in warn mode and error mode.
    warn_res = export_product(
        str(real_wfi02_f106),
        str(tmp_path / "warn"),
        ra,
        dec,
        size_pix=120,
        inv_threshold_mas=1e-6,
        on_exceed="warn",
    )
    assert warn_res["warning"] is not None
    assert warn_res["manifest"]["gwcs_to_fits"]["exceeds_inv_threshold"] is True

    with pytest.raises(ResidualThresholdError):
        export_product(
            str(real_wfi02_f106),
            str(tmp_path / "err"),
            ra,
            dec,
            size_pix=120,
            inv_threshold_mas=1e-6,
            on_exceed="error",
        )
    assert not list((tmp_path / "err").glob("*.fits"))


def test_fitting_options_auto_and_fit_region_comparison(real_wfi02_f106, tmp_path):
    """Auto SIP mode picks lowest degree meeting target; region fit beats full-detector fit on corner."""
    # Corner cutout where distortion is strongest.
    ra, dec = _sky_at(real_wfi02_f106, 200.0, 200.0)
    res_auto = export_product(
        str(real_wfi02_f106),
        str(tmp_path / "auto"),
        ra,
        dec,
        size_pix=250,
        sip_degree="auto",
        target_rms_mas=1.0,
        n_fit=20,
        n_eval=41,
        eval_offset=0.4,
    )
    fit_auto = res_auto["manifest"]["gwcs_to_fits"]
    assert fit_auto["sip_degree_requested"] == "auto"
    assert fit_auto["gwcs_rms_mas"] <= 1.0
    assert fit_auto["fit_grid"] == 20
    assert fit_auto["eval_grid"] == 41
    assert np.isclose(fit_auto["eval_offset"], 0.4)
    assert isinstance(fit_auto["auto_candidates"], list) and len(fit_auto["auto_candidates"]) >= 1

    res_full = export_product(
        str(real_wfi02_f106),
        str(tmp_path / "full"),
        ra,
        dec,
        size_pix=250,
        sip_degree=3,
        fit_region="full",
    )
    res_reg = export_product(
        str(real_wfi02_f106),
        str(tmp_path / "reg"),
        ra,
        dec,
        size_pix=250,
        sip_degree=3,
        fit_region="region",
    )
    assert res_full["manifest"]["gwcs_to_fits"]["fit_region"] == "full"
    assert res_reg["rms_mas"] < res_full["rms_mas"]


def test_rectangular_cutouts_pix_and_arcsec(real_wfi02_f106, tmp_path):
    """Rectangular cutouts work in both pixel and arcsec units via API and CLI."""
    ra, dec = _sky_at(real_wfi02_f106, 2044.0, 2044.0)
    res_px = export_product(
        str(real_wfi02_f106),
        str(tmp_path / "rect_px"),
        ra,
        dec,
        width_pix=240,
        height_pix=120,
    )
    assert res_px["manifest"]["region"]["shape"] == [120, 240]

    proc = _cli([
        "--lang", "en", "cutout", str(real_wfi02_f106),
        "--ra", str(ra), "--dec", str(dec),
        "--width-arcsec", "40", "--height-arcsec", "20",
        "--embed-gwcs", "--asdf", "--planes", "all",
        "--outdir", str(tmp_path / "rect_arc"),
        "--prefix", "rect_cli",
    ])
    assert proc.returncode == 0, proc.stderr
    with open(tmp_path / "rect_arc" / "rect_cli_provenance.json", encoding="utf-8") as fh:
        manifest = json.load(fh)
    ny, nx = manifest["region"]["shape"]
    assert 1.8 < (nx / ny) < 2.2
    assert manifest["manifest_version"] == "0.2"
    for pkg in ("romancodex", "astropy", "gwcs", "roman_datamodels", "asdf", "numpy", "astroquery"):
        assert manifest["package_versions"][pkg]
    assert manifest["package_versions"]["romancodex"] == __version__


def test_fetch_missions_live_and_remote_header_integrity(real_wfi02_f106):
    """Live MastMissions query returns product size and verifies cached file against MAST ETag/size."""
    products = fetch(
        program=1006,
        detector="WFI02",
        optical_element="F106",
        level="L2",
        filename=real_wfi02_f106.name,
        backend="missions",
        download=True,
        cache_dir=str(real_wfi02_f106.parent),
        verify_remote_headers=True,
    )
    assert len(products) == 1
    p = products[0]
    assert p["backend_used"] == "missions"
    assert p["mast_size_bytes"] == os.path.getsize(real_wfi02_f106)
    assert p["mast_checksum_metadata"] == "not provided"
    integ = p["download"]["integrity"]
    assert integ["size_match"] is True
    assert integ["http_etag_md5_match"] is True
    assert integ["status"] == "verified_size_and_etag_md5"


def test_fetch_missions_fallback_unit(monkeypatch):
    """Unit fixture: when MastMissions fails, search_products falls back to Observations."""
    import romancodex.fetch as fetch_mod

    def _boom(*args, **kwargs):
        raise RuntimeError("simulated MastMissions outage")

    def _fake_obs(*args, **kwargs):
        return [{
            "filename": "r01006_fake_cal.asdf",
            "backend_used": "observations",
            "fallback_reason": kwargs.get("fallback_reason"),
        }]

    monkeypatch.setattr(fetch_mod, "_search_via_missions", _boom)
    monkeypatch.setattr(fetch_mod, "_search_via_observations", _fake_obs)
    out = search_products(program=1006, level="L2", backend="missions")
    assert len(out) == 1
    assert out[0]["backend_used"] == "observations"
    assert "MastMissions unavailable" in out[0]["fallback_reason"]


def test_checksum_mismatch_and_invalid_cli_options_unit(tmp_path):
    """Unit fixtures only: size mismatch raises checksum_mismatch; bad CLI options exit 2 cleanly."""
    fake_asdf = tmp_path / "dummy_cal.asdf"
    fake_asdf.write_bytes(b"#ASDF 1.0.0\n")
    with pytest.raises(RomancodexError) as exc_info:
        download_product(
            "mast:ROMAN/product/dummy_cal.asdf",
            str(tmp_path),
            filename="dummy_cal.asdf",
            expected_size=999999,
        )
    assert exc_info.value.key == "checksum_mismatch"

    # Invalid --planes and --sip-degree through CLI (both languages).
    proc_en = _cli(["--lang", "en", "export", str(fake_asdf), "--planes", "nonexistent"])
    assert proc_en.returncode == 2
    assert "Traceback" not in proc_en.stderr
    proc_es = _cli(["--lang", "es", "export", str(fake_asdf), "--sip-degree", "banana"])
    assert proc_es.returncode == 2
    assert "Traceback" not in proc_es.stderr
