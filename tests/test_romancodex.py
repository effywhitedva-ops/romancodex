"""Tests for romancodex v0.1 on real public Roman WFI data from MAST.

Covered requirements:
* exact SCI flux conservation, including NaN positions;
* bit-for-bit lossless DQ preservation;
* GWCS to FITS TAN-SIP residual computation and threshold behavior;
* SHA256 provenance manifest reproducibility;
* CLI coverage in English and Spanish, and clean errors.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import numpy as np
import pytest
from astropy.io import fits

from romancodex import __version__
from romancodex.asdf_io import open_wfi_model, sha256_file
from romancodex.cutout import extract_cutout
from romancodex.errors import OutsideFootprintError, ResidualThresholdError
from romancodex.export import export_product
from romancodex.inspect_asdf import inspect_file


def _center_sky(path, x=2044.0, y=2044.0):
    """Sky coordinates (ICRS degrees) of a pixel near the detector center."""
    with open_wfi_model(str(path), require_wcs=True) as model:
        sky = model.meta.wcs.pixel_to_world(x, y)
    return float(sky.ra.deg), float(sky.dec.deg)


def _parent_slice(path, region):
    """Read the parent arrays over the exported region, for comparison."""
    sl = (slice(region["y0"], region["y1"]), slice(region["x0"], region["x1"]))
    with open_wfi_model(str(path)) as model:
        data = np.array(model["data"][sl], dtype=np.float32)
        err = np.array(model["err"][sl]) if "err" in model else None
        dq = np.array(model["dq"][sl]) if "dq" in model else None
    return data, err, dq


@pytest.mark.parametrize("which", ["real_wfi02_f106", "real_wfi13_f062"])
def test_inspect_real_metadata(which, request):
    """Inspection reports the program, detector, filter, and DQ breakdown."""
    path = request.getfixturevalue(which)
    summary = inspect_file(str(path))
    assert str(summary["program"]) == "1006"
    assert summary["instrument"] == "WFI"
    assert summary["calibration_level"] == "L2"
    assert summary["shape"] == [4088, 4088]
    assert summary["flux_units"] == "DN/s"
    assert summary["dq"]["available"] is True
    assert len(summary["dq"]["flags_present"]) > 0
    assert 0.0 < summary["statistics"]["finite_fraction"] <= 1.0
    assert summary["sha256"] == sha256_file(str(path))
    if which == "real_wfi02_f106":
        assert summary["detector"] == "WFI02"
        assert summary["optical_element"] == "F106"
    else:
        assert summary["detector"] == "WFI13"
        assert summary["optical_element"] == "F062"


@pytest.mark.parametrize("which", ["real_wfi02_f106", "real_wfi13_f062"])
def test_sci_flux_conservation_and_nan_positions(which, request, tmp_path):
    """SCI pixels in the FITS match the ASDF slice within rtol=1e-6, atol=0, NaNs included."""
    path = request.getfixturevalue(which)
    ra, dec = _center_sky(path)
    result = export_product(str(path), str(tmp_path), ra, dec, size_pix=300)
    region = result["manifest"]["region"]
    data, err, _ = _parent_slice(path, region)
    with fits.open(result["fits"]) as hdul:
        sci = np.asarray(hdul["SCI"].data)
        err_out = np.asarray(hdul["ERR"].data)
    # Same NaN mask, and identical finite values to float32 precision.
    assert np.array_equal(np.isnan(sci), np.isnan(data))
    assert np.allclose(sci, data, rtol=1e-6, atol=0.0, equal_nan=True)
    # Exact equality is expected because values are copied, not resampled.
    assert np.array_equal(sci, data, equal_nan=True)
    assert np.array_equal(err_out, np.asarray(err, dtype=np.float32), equal_nan=True)


def test_full_export_sci_conservation(real_wfi13_f062, tmp_path):
    """Full-image export also preserves every SCI pixel."""
    path = real_wfi13_f062
    result = export_product(str(path), str(tmp_path))
    with open_wfi_model(str(path)) as model:
        data = np.array(model["data"])
    with fits.open(result["fits"]) as hdul:
        sci = np.asarray(hdul["SCI"].data)
        assert hdul["SCI"].header["GWCS_RMS_MAS"] == pytest.approx(result["rms_mas"])
        assert "GWCS_MAX_MAS" in hdul["SCI"].header
    assert sci.shape == data.shape
    assert np.array_equal(np.isnan(sci), np.isnan(data))
    assert np.allclose(sci, data, rtol=1e-6, atol=0.0, equal_nan=True)


@pytest.mark.parametrize("which", ["real_wfi02_f106", "real_wfi13_f062"])
def test_dq_lossless(which, request, tmp_path):
    """DQ is preserved bit for bit, including the unsigned 32-bit interpretation."""
    path = request.getfixturevalue(which)
    ra, dec = _center_sky(path, 1500.0, 2600.0)
    result = export_product(str(path), str(tmp_path), ra, dec, size_pix=250)
    _, _, dq = _parent_slice(path, result["manifest"]["region"])
    with fits.open(result["fits"]) as hdul:
        dq_out = np.asarray(hdul["DQ"].data)
    assert dq_out.dtype == np.dtype("uint32")
    assert dq_out.shape == dq.shape
    assert np.array_equal(dq_out.astype(np.uint32), dq.astype(np.uint32))
    # Bitwise identity: XOR of the two masks is zero everywhere.
    assert np.count_nonzero(np.bitwise_xor(dq_out.astype(np.uint32), dq.astype(np.uint32))) == 0


@pytest.mark.parametrize("which", ["real_wfi02_f106", "real_wfi13_f062"])
def test_gwcs_to_fits_residual_below_target(which, request, tmp_path):
    """Local cutouts reach RMS < 50 mas, and the header stores the same residual."""
    path = request.getfixturevalue(which)
    ra, dec = _center_sky(path)
    result = export_product(str(path), str(tmp_path), ra, dec, size_arcsec=40)
    assert np.isfinite(result["rms_mas"]) and np.isfinite(result["max_mas"])
    assert result["rms_mas"] < 50.0
    assert result["max_mas"] >= result["rms_mas"]
    report = result["manifest"]["gwcs_to_fits"]
    assert report["n_eval_points"] > 100
    assert report["exceeds_threshold"] is False
    with fits.open(result["fits"]) as hdul:
        assert hdul["SCI"].header["CTYPE1"] == "RA---TAN-SIP"
        assert hdul["SCI"].header["GWCS_RMS_MAS"] == pytest.approx(result["rms_mas"])
        assert hdul["SCI"].header["GWCS_MAX_MAS"] == pytest.approx(result["max_mas"])


def test_residual_threshold_warning_and_error(real_wfi02_f106, tmp_path, capsys):
    """An intentionally tiny threshold triggers a warning, or an error in error mode."""
    path = real_wfi02_f106
    ra, dec = _center_sky(path)
    # 1e-6 mas is far below the real fit residual, so the threshold is exceeded.
    warned = export_product(
        str(path), str(tmp_path / "warn"), ra, dec, size_pix=120,
        threshold_mas=1e-6, on_exceed="warn", lang="en",
    )
    assert warned["manifest"]["gwcs_to_fits"]["exceeds_threshold"] is True
    assert warned["warning"] and "WARNING" in warned["warning"]
    assert os.path.isfile(warned["fits"])

    with pytest.raises(ResidualThresholdError):
        export_product(
            str(path), str(tmp_path / "err"), ra, dec, size_pix=120,
            threshold_mas=1e-6, on_exceed="error",
        )
    # Error mode must not leave a FITS product behind.
    assert not list((tmp_path / "err").glob("*.fits"))


def test_provenance_sha256_matches_disk(real_wfi02_f106, real_wfi13_f062, tmp_path):
    """Manifest checksums equal the SHA256 of the input and of each output on disk."""
    for path in (real_wfi02_f106, real_wfi13_f062):
        ra, dec = _center_sky(path)
        result = export_product(str(path), str(tmp_path), ra, dec, size_pix=160)
        with open(result["provenance"], encoding="utf-8") as handle:
            manifest = json.load(handle)
        assert manifest["input"]["sha256"] == sha256_file(str(path))
        outdir = os.path.dirname(result["fits"])
        for name, info in manifest["outputs"].items():
            assert info["sha256"] == sha256_file(os.path.join(outdir, name))
        for pkg in ("roman_datamodels", "asdf", "astropy", "gwcs"):
            assert manifest["package_versions"][pkg]
        assert manifest["romancodex_version"] == __version__
        assert "gwcs_rms_mas" in manifest["gwcs_to_fits"]


def test_cutout_outside_footprint_raises(real_wfi02_f106):
    """A sky position outside the detector is rejected explicitly."""
    with open_wfi_model(str(real_wfi02_f106), require_wcs=True) as model:
        with pytest.raises(OutsideFootprintError):
            extract_cutout(model, 10.0, 10.0, size_pix=50)


def test_edge_cutout_is_clipped(real_wfi02_f106, tmp_path):
    """A cutout centered near a corner is trimmed and the clipping is recorded."""
    path = real_wfi02_f106
    with open_wfi_model(str(path), require_wcs=True) as model:
        sky = model.meta.wcs.pixel_to_world(5.0, 5.0)
    result = export_product(str(path), str(tmp_path), float(sky.ra.deg), float(sky.dec.deg), size_pix=80)
    region = result["manifest"]["region"]
    assert region["clipped"] is True
    assert region["x0"] == 0 and region["y0"] == 0
    data, _, dq = _parent_slice(path, region)
    with fits.open(result["fits"]) as hdul:
        assert np.array_equal(np.asarray(hdul["SCI"].data), data, equal_nan=True)
        assert np.array_equal(np.asarray(hdul["DQ"].data), dq)


def _cli(args, lang_first=True):
    """Run the CLI in a subprocess and capture output."""
    cmd = [sys.executable, "-m", "romancodex", *args]
    # Decode the CLI output as UTF-8 regardless of the local Windows code page,
    # and start the child process in UTF-8 mode while keeping the rest of the
    # environment (for example ROMANCODEX_DATA) unchanged.
    return subprocess.run(
        cmd,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        env={**os.environ, "PYTHONUTF8": "1"},
        cwd=os.getcwd(),
    )


def test_cli_inspect_both_languages(real_wfi02_f106):
    en = _cli(["--lang", "en", "inspect", str(real_wfi02_f106)])
    es = _cli(["inspect", str(real_wfi02_f106), "--lang", "es"])
    assert en.returncode == 0, en.stderr
    assert es.returncode == 0, es.stderr
    assert "romancodex inspection" in en.stdout
    assert "Inspección de romancodex" in es.stdout
    assert "WFI02" in en.stdout and "F106" in es.stdout


def test_cli_cutout_and_export_both_languages(real_wfi13_f062, tmp_path):
    ra, dec = _center_sky(real_wfi13_f062)
    cut = _cli([
        "--lang", "es", "cutout", str(real_wfi13_f062),
        "--ra", str(ra), "--dec", str(dec), "--size-arcsec", "20",
        "--outdir", str(tmp_path / "es"),
    ])
    assert cut.returncode == 0, cut.stderr
    assert "Escrito" in cut.stdout
    assert "Residual GWCS" in cut.stdout

    exp = _cli([
        "export", str(real_wfi13_f062), "--outdir", str(tmp_path / "en"), "--lang", "en",
        "--prefix", "full_en",
    ])
    assert exp.returncode == 0, exp.stderr
    assert "Wrote" in exp.stdout
    assert (tmp_path / "en" / "full_en.fits").is_file()
    assert (tmp_path / "en" / "full_en_quicklook.png").is_file()
    assert (tmp_path / "en" / "full_en_provenance.json").is_file()


def test_cli_outside_footprint_error_languages(real_wfi02_f106, tmp_path):
    for lang, phrase in (("en", "outside the detector footprint"), ("es", "fuera del campo del detector")):
        proc = _cli([
            "--lang", lang, "cutout", str(real_wfi02_f106),
            "--ra", "10", "--dec", "10", "--size-pix", "30",
            "--outdir", str(tmp_path),
        ])
        assert proc.returncode == 2
        assert phrase in proc.stderr
        assert "Traceback" not in proc.stderr


def test_cli_corrupt_and_non_wfi_files(tmp_path):
    """Unit fixtures only: error handling for unreadable and non-Roman inputs."""
    corrupt = tmp_path / "corrupt.asdf"
    corrupt.write_bytes(b"this is not an asdf file")
    proc = _cli(["--lang", "en", "inspect", str(corrupt)])
    assert proc.returncode == 2
    assert "corrupt or unreadable" in proc.stderr
    assert "Traceback" not in proc.stderr

    proc_es = _cli(["--lang", "es", "inspect", str(corrupt)])
    assert proc_es.returncode == 2
    assert "corrupto o ilegible" in proc_es.stderr

    # A valid ASDF file that is not a Roman WFI product (unit fixture).
    import asdf

    other = tmp_path / "other.asdf"
    with asdf.AsdfFile({"hello": "world"}) as af:
        af.write_to(str(other))
    proc = _cli(["inspect", str(other), "--lang", "en"])
    assert proc.returncode == 2
    assert "not a Roman WFI ASDF product" in proc.stderr
    proc = _cli(["inspect", str(other), "--lang", "es"])
    assert proc.returncode == 2
    assert "no es un producto ASDF del WFI de Roman" in proc.stderr


def test_cli_threshold_error_mode(real_wfi02_f106, tmp_path):
    ra, dec = _center_sky(real_wfi02_f106)
    proc = _cli([
        "--lang", "es", "cutout", str(real_wfi02_f106),
        "--ra", str(ra), "--dec", str(dec), "--size-pix", "100",
        "--outdir", str(tmp_path), "--rms-threshold-mas", "1e-6", "--on-exceed", "error",
    ])
    assert proc.returncode == 2
    assert "supera el umbral" in proc.stderr
    assert "Traceback" not in proc.stderr
