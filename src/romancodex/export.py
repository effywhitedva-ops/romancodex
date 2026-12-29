"""Writers for multi-extension FITS, optional ASDF cutout, quicklook PNG, and provenance JSON.

Outputs of one export share a common base name derived from the input file and
the exported region:
* <base>.fits: PRIMARY (provenance), SCI (science + FITS WCS + forward/inverse
  residual keywords), ERR and DQ (when selected and present), optional extra
  planes (VAR_POISSON, VAR_RNOISE, VAR_FLAT, WEIGHT, CONTEXT), and optional
  GWCS extension carrying the serialized native GWCS ASDF tree.
* <base>.asdf (optional, --asdf): native ASDF cutout with sliced GWCS and
  selected planes.
* <base>_quicklook.png: quicklook image with celestial axes and scale bar.
* <base>_provenance.json: schema-versioned (0.2) manifest with checksums,
  software versions, parameters, fit settings, and forward/inverse residuals.

Pixel values are copied, never rescaled. NaN positions in SCI are preserved.
"""

from __future__ import annotations

import datetime as _dt
import io
import json
import os
import platform
import warnings
from importlib import metadata as _metadata
from typing import Any

import numpy as np
from astropy.io import fits as _fits_for_filters

# Long GWCS_* keywords (such as GWCS_RMS_MAS, GWCS_MAX_MAS, GWCS_INV_RMS,
# GWCS_INV_MAX) exceed the 8-character FITS limit, so astropy stores them as
# HIERARCH cards and emits VerifyWarning. That warning is expected and filtered.
warnings.filterwarnings(
    "ignore",
    message="Keyword name 'GWCS_.*' is greater than 8 characters.*",
    category=_fits_for_filters.verify.VerifyWarning,
)
warnings.filterwarnings(
    "ignore",
    message="Card is too long, comment will be truncated.",
    category=_fits_for_filters.verify.VerifyWarning,
)

from . import __version__
from .asdf_io import open_wfi_model, sha256_file
from .cutout import (
    DEFAULT_AUTO_TARGET_RMS_MAS,
    DEFAULT_EVAL_GRID,
    DEFAULT_EVAL_OFFSET,
    DEFAULT_FIT_GRID,
    DEFAULT_FIT_REGION,
    DEFAULT_RMS_THRESHOLD_MAS,
    DEFAULT_SIP_DEGREE,
    check_threshold,
    extract_cutout,
)
from .inspect_asdf import extract_metadata

# Schema version for provenance JSON manifests.
MANIFEST_VERSION = "0.2"

# Packages whose versions are recorded in every provenance manifest, because
# they determine how the ASDF file is read and how the WCS is interpreted.
PROVENANCE_PACKAGES = [
    "roman_datamodels",
    "asdf",
    "astropy",
    "gwcs",
    "numpy",
    "astroquery",
    "matplotlib",
]


def package_versions() -> dict[str, str | None]:
    """Return installed versions of romancodex and the scientific stack."""
    versions: dict[str, str | None] = {"romancodex": __version__}
    for name in PROVENANCE_PACKAGES:
        try:
            versions[name] = _metadata.version(name)
        except _metadata.PackageNotFoundError:
            versions[name] = None
    versions["python"] = platform.python_version()
    return versions


def _header_safe(value: Any) -> Any:
    """Convert a value to something a FITS header can store (str, int, float, bool)."""
    if value is None:
        return "N/A"
    if isinstance(value, (str, int, float, bool)):
        return value
    return str(value)


def read_embedded_gwcs(fits_path: str):
    """Read back the native GWCS object from a romancodex FITS 'GWCS' extension.

    Returns the deserialized gwcs.WCS object. Raises KeyError if the FITS file
    does not contain a 'GWCS' extension.
    """
    import asdf
    from astropy.io import fits

    with fits.open(fits_path) as hdul:
        if "GWCS" not in hdul:
            raise KeyError(f"No 'GWCS' extension in {fits_path}")
        raw = bytes(np.asarray(hdul["GWCS"].data["ASDF_BYTES"], dtype=np.uint8).tobytes())
    buf = io.BytesIO(raw)
    with asdf.open(buf) as af:
        # Copy out of the closed ASDF context so the WCS remains usable.
        import copy
        return copy.deepcopy(af["wcs"])


def write_asdf_cutout(
    path: str,
    cut: dict[str, Any],
    meta_summary: dict[str, Any],
    input_sha256: str,
    params: dict[str, Any],
) -> None:
    """Write a native ASDF cutout preserving the sliced GWCS and selected planes.

    The ASDF tree stores the sliced native GWCS under meta.wcs, the science
    array under data, and any selected ERR, DQ, or extra planes under their
    standard Roman datamodel keys, alongside provenance metadata.
    """
    import asdf

    native = cut["native_gwcs"]
    if native is None:
        raise ValueError("native_gwcs must be computed before calling write_asdf_cutout")

    tree: dict[str, Any] = {
        "romancodex": {
            "version": __version__,
            "manifest_version": MANIFEST_VERSION,
            "author": "Effy Viridis",
            "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
            "source_filename": meta_summary["filename"],
            "source_sha256": input_sha256,
            "parameters": params,
            "native_gwcs_verify_rms_mas": native["verify_rms_mas"],
            "native_gwcs_verify_max_mas": native["verify_max_mas"],
        },
        "meta": {
            "wcs": native["wcs"],
            "summary": meta_summary,
            "region": cut["region"].as_dict(),
            "geometry": cut["geometry"],
        },
        "data": cut["data"],
    }
    if cut["err"] is not None:
        tree["err"] = cut["err"]
    if cut["dq"] is not None:
        tree["dq"] = cut["dq"]
    for info in cut.get("extra_planes", {}).values():
        tree[info["model_key"]] = info["data"]

    af = asdf.AsdfFile(tree)
    af.write_to(path)


def write_fits(
    path: str,
    cut: dict[str, Any],
    meta_summary: dict[str, Any],
    input_sha256: str,
    params: dict[str, Any],
    embed_gwcs: bool = False,
) -> list[str]:
    """Write the multi-extension FITS file and return the list of written HDU names.

    PRIMARY holds provenance metadata and the run parameters. SCI holds the
    science pixels exactly as stored in the ASDF file, the fitted FITS WCS
    (TAN + SIP), the flux unit in BUNIT, and both forward and inverse residual
    keywords. Selected ERR, DQ, and extra planes (VAR_POISSON, VAR_RNOISE,
    VAR_FLAT, WEIGHT, CONTEXT) are written as additional extensions. When
    embed_gwcs=True, a binary table extension named 'GWCS' carries the exact
    serialized ASDF tree of the sliced native GWCS.
    """
    from astropy.io import fits

    region = cut["region"]
    fit = cut["wcs_fit"]
    unit = meta_summary["flux_units"]

    # PRIMARY: provenance.
    primary = fits.PrimaryHDU()
    h = primary.header
    h["ORIGIN"] = ("romancodex", "Software that created this file")
    h["RCXVERS"] = (__version__, "romancodex version")
    h["AUTHOR"] = ("Effy Viridis", "romancodex author")
    h["SRCFILE"] = (_header_safe(meta_summary["filename"]), "Input Roman ASDF file")
    h["SRCSHA"] = (input_sha256, "SHA256 of input ASDF file")
    h["PROGRAM"] = (_header_safe(meta_summary["program"]), "Roman program")
    h["DETECTOR"] = (_header_safe(meta_summary["detector"]), "WFI detector")
    h["FILTER"] = (_header_safe(meta_summary["optical_element"]), "Optical element")
    h["CALLEVEL"] = (_header_safe(meta_summary["calibration_level"]), "Calibration level")
    h["DATE-OBS"] = (_header_safe(meta_summary["exposure_start_time"]), "Exposure start time")
    h["EXPTIME"] = (_header_safe(meta_summary["exposure_time_s"]), "[s] Exposure time")
    h["CAL_VER"] = (_header_safe(meta_summary["cal_software_version"]), "Calibration software version")
    h["X0"] = (region.x0, "First column in parent image (0-based)")
    h["Y0"] = (region.y0, "First row in parent image (0-based)")
    h["X1"] = (region.x1, "End column in parent image (exclusive)")
    h["Y1"] = (region.y1, "End row in parent image (exclusive)")
    h["CLIPPED"] = (bool(region.clipped), "Cutout trimmed at an image edge")
    h["GWCS_RMS"] = (fit.rms_mas, "[mas] Forward RMS residual GWCS vs FITS WCS")
    h["GWCS_MAX"] = (fit.max_mas, "[mas] Forward max residual GWCS vs FITS WCS")
    h["GWCS_INV_RMS"] = (fit.inv_rms_mas, "[mas] Inverse RMS residual FITS vs GWCS")
    h["GWCS_INV_MAX"] = (fit.inv_max_mas, "[mas] Inverse max residual FITS vs GWCS")
    h["SIPDEGR"] = (fit.sip_degree, "SIP polynomial degree of the fit")
    h["FITREG"] = (fit.fit_region, "WCS fit domain (region or full)")
    h["DATE"] = (_dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"), "UTC creation time")
    h.add_comment("GWCS approximated by TAN + SIP. Forward and inverse residuals are in mas.")
    h.add_comment("Pixel bounds X0, Y0, X1, Y1 are 0-based indices in the parent ASDF array.")

    # SCI: science data + FITS WCS + forward and inverse residual cards.
    sci = fits.ImageHDU(data=cut["data"], name="SCI")
    wcs_header = fit.wcs.to_header(relax=True)
    sci.header.update(wcs_header)
    sci.header["BUNIT"] = (unit, "Surface brightness unit of SCI and ERR")
    sci.header["GWCS_RMS_MAS"] = (fit.rms_mas, "[mas] Forward RMS residual GWCS vs FITS WCS")
    sci.header["GWCS_MAX_MAS"] = (fit.max_mas, "[mas] Forward max residual GWCS vs FITS WCS")
    sci.header["GWCS_MED_MAS"] = (fit.median_mas, "[mas] Forward median residual GWCS vs FITS WCS")
    sci.header["GWCS_INV_RMS"] = (fit.inv_rms_mas, "[mas] Inverse RMS residual FITS vs GWCS")
    sci.header["GWCS_INV_MAX"] = (fit.inv_max_mas, "[mas] Inverse max residual FITS vs GWCS")
    sci.header["GWCS_INV_MED"] = (fit.inv_median_mas, "[mas] Inverse median residual FITS vs GWCS")
    sci.header["GWCS_INV_RMS_PX"] = (fit.inv_rms_px, "[pix] Inverse RMS residual FITS vs GWCS")
    sci.header["GWCS_INV_MAX_PX"] = (fit.inv_max_px, "[pix] Inverse max residual FITS vs GWCS")
    sci.header["SIPDEGR"] = (fit.sip_degree, "SIP polynomial degree")
    sci.header["FITREG"] = (fit.fit_region, "WCS fit domain (region or full)")
    sci.header["WCSPROV"] = ("romancodex fit to native GWCS", "Origin of this WCS")

    hdus: list[Any] = [primary, sci]
    ext_names = ["PRIMARY", "SCI"]

    if cut["err"] is not None:
        err = fits.ImageHDU(data=cut["err"], name="ERR")
        err.header.update(wcs_header)
        err.header["BUNIT"] = (unit, "Unit of the uncertainty")
        hdus.append(err)
        ext_names.append("ERR")

    if cut["dq"] is not None:
        dq = np.asarray(cut["dq"])
        if dq.dtype.kind not in ("u", "i"):
            dq = dq.astype(np.uint32)
        dq_hdu = fits.ImageHDU(data=dq, name="DQ")
        dq_hdu.header.update(wcs_header)
        dq_hdu.header.add_comment("Roman WFI pixel data-quality bitmask, copied bit for bit.")
        hdus.append(dq_hdu)
        ext_names.append("DQ")

    # Extra planes (variances, weight, context, etc.).
    for plane_name, info in cut.get("extra_planes", {}).items():
        arr = np.asarray(info["data"])
        extname = info["extname"]
        plane_hdu = fits.ImageHDU(data=arr, name=extname)
        if arr.ndim == 2:
            plane_hdu.header.update(wcs_header)
            if plane_name.startswith("var_"):
                plane_hdu.header["BUNIT"] = (f"({unit})^2", f"Variance unit for {plane_name}")
            elif plane_name == "weight":
                plane_hdu.header.add_comment("Mosaic pixel weight array, copied without resampling.")
        else:
            # 3D bitmasks such as L3 CONTEXT (n_planes, ny, nx): record parent bounds
            # without attaching a 2D WCS to a 3D cube.
            plane_hdu.header["X0"] = (region.x0, "First column in parent image (0-based)")
            plane_hdu.header["Y0"] = (region.y0, "First row in parent image (0-based)")
            plane_hdu.header["X1"] = (region.x1, "End column in parent image (exclusive)")
            plane_hdu.header["Y1"] = (region.y1, "End row in parent image (exclusive)")
            plane_hdu.header.add_comment(f"Roman WFI {plane_name} array, copied bit for bit.")
        hdus.append(plane_hdu)
        ext_names.append(extname)

    # Optional embedded native GWCS ASDF tree in a 'GWCS' binary table extension.
    if embed_gwcs and cut.get("native_gwcs") is not None:
        import asdf

        native = cut["native_gwcs"]
        buf = io.BytesIO()
        asdf.AsdfFile(
            {
                "wcs": native["wcs"],
                "romancodex_version": __version__,
                "source_filename": meta_summary["filename"],
                "source_sha256": input_sha256,
                "region": region.as_dict(),
            }
        ).write_to(buf)
        raw_bytes = np.frombuffer(buf.getvalue(), dtype=np.uint8)
        col = fits.Column(name="ASDF_BYTES", format="B", array=raw_bytes)
        gwcs_hdu = fits.BinTableHDU.from_columns([col], name="GWCS")
        gwcs_hdu.header["GWCS_VRMS"] = (native["verify_rms_mas"], "[mas] Sliced vs parent GWCS verify RMS")
        gwcs_hdu.header["GWCS_VMAX"] = (native["verify_max_mas"], "[mas] Sliced vs parent GWCS verify max")
        gwcs_hdu.header.add_comment("Embedded ASDF tree carrying the exact sliced native GWCS.")
        gwcs_hdu.header.add_comment("Read with romancodex.export.read_embedded_gwcs(path) or asdf.open().")
        hdus.append(gwcs_hdu)
        ext_names.append("GWCS")

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", fits.verify.VerifyWarning)
        fits.HDUList(hdus).writeto(path, overwrite=True, checksum=True)

    return ext_names


def _nice_scale_length(width_arcsec: float) -> float:
    """Choose a round angular scale-bar length close to one fifth of the image width."""
    target = width_arcsec / 5.0
    candidates = np.array([0.1, 0.2, 0.5, 1, 2, 5, 10, 20, 30, 60, 120, 300, 600, 1200, 3600])
    return float(candidates[np.argmin(np.abs(np.log(candidates / max(target, 1e-6))))])


def write_quicklook(
    path: str,
    cut: dict[str, Any],
    meta_summary: dict[str, Any],
    stretch: str = "zscale",
    lang: str = "en",
) -> dict[str, Any]:
    """Write a quicklook PNG with sky coordinates, a colorbar in real units, and a scale bar."""
    import matplotlib

    matplotlib.use("Agg")  # non-interactive backend, safe on servers without a display
    import matplotlib.pyplot as plt
    from astropy.visualization import AsinhStretch, ImageNormalize, ZScaleInterval
    from matplotlib.patches import Rectangle
    import astropy.units as u

    data = np.asarray(cut["data"], dtype=np.float64)
    dq = cut["dq"]
    fit = cut["wcs_fit"]
    unit = meta_summary["flux_units"]

    good = np.isfinite(data)
    if dq is not None:
        good &= (np.asarray(dq).astype(np.uint64) & np.uint64(1)) == 0
    sample = data[good]
    if sample.size == 0:
        sample = data[np.isfinite(data)]

    if stretch == "arcsinh":
        vmin, vmax = (float(v) for v in np.percentile(sample, [1.0, 99.5]))
        norm = ImageNormalize(vmin=vmin, vmax=vmax, stretch=AsinhStretch())
        stretch_label = "arcsinh"
    else:
        vmin, vmax = (float(v) for v in ZScaleInterval().get_limits(sample))
        norm = ImageNormalize(vmin=vmin, vmax=vmax)
        stretch_label = "ZScale"

    cmap = plt.get_cmap("gray").copy()
    cmap = cmap.with_extremes(bad="#3b5b92")  # distinct blue-gray for masked or non-finite pixels

    labels = {
        "en": {"ra": "Right Ascension (ICRS)", "dec": "Declination (ICRS)"},
        "es": {"ra": "Ascensión recta (ICRS)", "dec": "Declinación (ICRS)"},
    }[lang if lang in ("en", "es") else "en"]

    # Adapt figure size gently for rectangular cutouts while leaving generous
    # room for WCS tick labels, title, and colorbar so nothing overlaps.
    ny, nx = data.shape
    aspect = float(np.clip(nx / max(ny, 1), 0.6, 1.7))
    fig_h = 7.4 if aspect >= 1.0 else min(9.2, 7.4 / max(aspect, 0.75))
    fig_w = max(8.2, min(11.0, fig_h * aspect + 1.4))

    fig = plt.figure(figsize=(fig_w, fig_h), layout="constrained")
    ax = fig.add_subplot(1, 1, 1, projection=fit.wcs)
    im = ax.imshow(np.ma.array(data, mask=~good), origin="lower", cmap=cmap, norm=norm, interpolation="nearest")
    ax.coords[0].set_axislabel(labels["ra"])
    ax.coords[1].set_axislabel(labels["dec"])
    ax.coords[0].set_major_formatter("hh:mm:ss")
    ax.coords[1].set_major_formatter("dd:mm:ss")
    ax.coords[0].display_minor_ticks(True)
    ax.coords[1].display_minor_ticks(True)

    # Title: product identity, filename, and both forward and inverse residuals.
    det = meta_summary["detector"] or "mosaic"
    title = (
        f"Roman WFI {det} {meta_summary['optical_element']}  |  program {meta_summary['program']}  "
        f"|  SIP deg {fit.sip_degree} ({fit.fit_region})\n"
        f"{meta_summary['filename']}\n"
        f"Forward RMS {fit.rms_mas:.3f} mas (max {fit.max_mas:.3f})  |  "
        f"Inverse RMS {fit.inv_rms_mas:.3f} mas ({fit.inv_rms_px:.5f} px)"
    )
    ax.set_title(title, fontsize=9.5, pad=12)

    cbar = fig.colorbar(im, ax=ax, pad=0.03, fraction=0.046)
    cbar.set_label(f"Surface brightness ({unit}), {stretch_label} stretch", labelpad=10)

    # Angular scale bar at the lower left.
    geom = cut.get("geometry") or {}
    scale = geom.get("local_pixel_scale_arcsec")
    if not scale:
        cx, cy = (nx - 1) / 2.0, (ny - 1) / 2.0
        c0 = fit.wcs.pixel_to_world(cx, cy)
        c1 = fit.wcs.pixel_to_world(cx + 1.0, cy)
        scale = float(c0.separation(c1).to_value(u.arcsec))
    bar_arcsec = _nice_scale_length(nx * scale)
    bar_pix = bar_arcsec / scale
    x_start = 0.05 * nx
    y_bar = 0.06 * ny
    bar_text = f"{bar_arcsec:g} arcsec" if bar_arcsec < 60 else f"{bar_arcsec / 60:g} arcmin"
    ax.add_patch(
        Rectangle(
            (x_start - 0.015 * nx, y_bar - 0.025 * ny),
            bar_pix + 0.03 * nx,
            0.09 * ny,
            facecolor="white",
            edgecolor="none",
            alpha=0.78,
            zorder=3,
        )
    )
    ax.plot([x_start, x_start + bar_pix], [y_bar, y_bar], color="black", lw=3, zorder=4, solid_capstyle="butt")
    ax.text(
        x_start + bar_pix / 2.0,
        y_bar + 0.018 * ny,
        bar_text,
        color="black",
        ha="center",
        va="bottom",
        fontsize=9,
        zorder=4,
    )

    fig.savefig(path, dpi=130)
    plt.close(fig)
    return {"stretch": stretch_label, "vmin": vmin, "vmax": vmax, "scale_bar_arcsec": bar_arcsec}


def export_product(
    input_path: str,
    outdir: str,
    ra_deg: float | None = None,
    dec_deg: float | None = None,
    size_arcsec: float | None = None,
    size_pix: float | None = None,
    width_arcsec: float | None = None,
    height_arcsec: float | None = None,
    width_pix: float | None = None,
    height_pix: float | None = None,
    sip_degree: int | str = DEFAULT_SIP_DEGREE,
    threshold_mas: float = DEFAULT_RMS_THRESHOLD_MAS,
    inv_threshold_mas: float | None = None,
    on_exceed: str = "warn",
    stretch: str = "zscale",
    lang: str = "en",
    prefix: str | None = None,
    n_fit: int = DEFAULT_FIT_GRID,
    n_eval: int = DEFAULT_EVAL_GRID,
    eval_offset: float = DEFAULT_EVAL_OFFSET,
    fit_region: str = DEFAULT_FIT_REGION,
    target_rms_mas: float = DEFAULT_AUTO_TARGET_RMS_MAS,
    planes: str | list[str] | tuple[str, ...] | None = None,
    embed_gwcs: bool = False,
    write_asdf: bool = False,
    fetch_backend: str | None = None,
) -> dict[str, Any]:
    """Export a full Roman WFI ASDF product or a cutout to FITS, PNG, JSON, and optionally ASDF.

    Returns a dictionary with output paths, forward/inverse residual summaries,
    any threshold warning, and the schema-versioned provenance manifest.
    """
    os.makedirs(outdir, exist_ok=True)
    input_sha = sha256_file(input_path)
    need_native_gwcs = bool(embed_gwcs or write_asdf)

    with open_wfi_model(input_path, require_wcs=True) as model:
        meta_summary = extract_metadata(model, input_path)
        cut = extract_cutout(
            model,
            ra_deg=ra_deg,
            dec_deg=dec_deg,
            size_arcsec=size_arcsec,
            size_pix=size_pix,
            width_arcsec=width_arcsec,
            height_arcsec=height_arcsec,
            width_pix=width_pix,
            height_pix=height_pix,
            sip_degree=sip_degree,
            threshold_mas=threshold_mas,
            inv_threshold_mas=inv_threshold_mas,
            n_fit=n_fit,
            n_eval=n_eval,
            eval_offset=eval_offset,
            fit_region=fit_region,
            target_rms_mas=target_rms_mas,
            planes=planes,
            include_native_gwcs=need_native_gwcs,
        )

    fit = cut["wcs_fit"]
    # Apply threshold policy before writing files so error mode leaves no
    # partial FITS/ASDF outputs on disk.
    warning = check_threshold(fit, on_exceed=on_exceed, lang=lang)

    stem = os.path.splitext(os.path.basename(input_path))[0]
    region = cut["region"]
    if prefix:
        base = prefix
    elif region.requested.get("mode") == "full":
        base = f"{stem}_full"
    else:
        base = f"{stem}_cutout_x{region.x0}_y{region.y0}"

    fits_path = os.path.join(outdir, base + ".fits")
    png_path = os.path.join(outdir, base + "_quicklook.png")
    json_path = os.path.join(outdir, base + "_provenance.json")
    asdf_path = os.path.join(outdir, base + ".asdf") if write_asdf else None

    params = {
        "ra_deg": ra_deg,
        "dec_deg": dec_deg,
        "size_arcsec": size_arcsec,
        "size_pix": size_pix,
        "width_arcsec": width_arcsec,
        "height_arcsec": height_arcsec,
        "width_pix": width_pix,
        "height_pix": height_pix,
        "sip_degree": sip_degree,
        "target_rms_mas": target_rms_mas if str(sip_degree).lower() == "auto" else None,
        "fit_grid": n_fit,
        "eval_grid": n_eval,
        "eval_offset": eval_offset,
        "fit_region": fit_region,
        "rms_threshold_mas": threshold_mas,
        "inv_rms_threshold_mas": inv_threshold_mas,
        "on_exceed": on_exceed,
        "stretch": stretch,
        "planes": planes if planes is not None else "sci,err,dq",
        "embed_gwcs": bool(embed_gwcs),
        "write_asdf": bool(write_asdf),
        "fetch_backend": fetch_backend,
        "lang": lang,
    }
    ext_names = write_fits(fits_path, cut, meta_summary, input_sha, params, embed_gwcs=embed_gwcs)
    png_info = write_quicklook(png_path, cut, meta_summary, stretch=stretch, lang=lang)
    if asdf_path is not None:
        write_asdf_cutout(asdf_path, cut, meta_summary, input_sha, params)

    outputs: dict[str, dict[str, Any]] = {
        os.path.basename(fits_path): {"sha256": sha256_file(fits_path), "size_bytes": os.path.getsize(fits_path)},
        os.path.basename(png_path): {"sha256": sha256_file(png_path), "size_bytes": os.path.getsize(png_path)},
    }
    if asdf_path is not None:
        outputs[os.path.basename(asdf_path)] = {
            "sha256": sha256_file(asdf_path),
            "size_bytes": os.path.getsize(asdf_path),
        }

    native_info = None
    if cut.get("native_gwcs") is not None:
        native_info = {
            "embedded_in_fits": bool(embed_gwcs),
            "asdf_written": bool(write_asdf),
            "verify_rms_mas": cut["native_gwcs"]["verify_rms_mas"],
            "verify_max_mas": cut["native_gwcs"]["verify_max_mas"],
            "n_verify_points": cut["native_gwcs"]["n_verify_points"],
        }

    planes_written = [e for e in ext_names if e not in ("PRIMARY", "GWCS")]

    manifest = {
        "manifest_version": MANIFEST_VERSION,
        "romancodex_version": __version__,
        "created_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "author": "Effy Viridis (Independent Researcher, El Salvador, ORCID 0009-0004-5620-5352)",
        "ai_collaboration": "Architecture, implementation, and validation on Linux with Shoggothsito (Grok Bot).",
        "input": {
            "path": os.path.abspath(input_path),
            "filename": meta_summary["filename"],
            "sha256": input_sha,
            "size_bytes": os.path.getsize(input_path),
        },
        "metadata": meta_summary,
        "parameters": params,
        "region": region.as_dict(),
        "geometry": cut["geometry"],
        "planes": {
            "requested": cut["planes_requested"],
            "available_in_input": cut["planes_available"],
            "written": planes_written,
        },
        "gwcs_to_fits": fit.as_dict(),
        "native_gwcs": native_info,
        "threshold_warning": warning,
        "quicklook": png_info,
        "outputs": outputs,
        "package_versions": package_versions(),
        "platform": {"system": platform.system(), "release": platform.release(), "machine": platform.machine()},
        "extensions_written": ext_names,
    }
    with open(json_path, "w", encoding="utf-8") as handle:
        json.dump(manifest, handle, indent=2, ensure_ascii=False, default=str)
        handle.write("\n")

    return {
        "fits": fits_path,
        "png": png_path,
        "asdf": asdf_path,
        "provenance": json_path,
        "manifest": manifest,
        "warning": warning,
        "rms_mas": fit.rms_mas,
        "max_mas": fit.max_mas,
        "inv_rms_mas": fit.inv_rms_mas,
        "inv_max_mas": fit.inv_max_mas,
        "inv_rms_px": fit.inv_rms_px,
    }
