"""Inspection of Roman WFI ASDF products: metadata, robust statistics, DQ bits.

The inspection never modifies the input file. It reports what the file is
(program, detector, filter, dates, calibration), how the pixel values are
distributed (robust statistics that are not dominated by stars or cosmic ray
residuals), and which data-quality flags are set and in how many pixels.
"""

from __future__ import annotations

import os
from typing import Any

import numpy as np

from .asdf_io import open_wfi_model, sha256_file

# Pixels flagged with DO_NOT_USE (bit 0, value 1) are marked by the pipeline as
# unusable for science. The "unmasked" fraction reported here counts finite
# pixels that do NOT carry this bit. Other flags (for example JUMP_DET) are
# informational and are reported separately in the DQ breakdown.
DO_NOT_USE_BIT = np.uint32(1)


def _plain(value: Any) -> Any:
    """Convert metadata values (including astropy times and quantities) to plain Python types.

    JSON serialization and readable printing both need ordinary strings and
    numbers rather than library-specific objects.
    """
    if value is None:
        return None
    if isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        return value if np.isfinite(value) else None
    if isinstance(value, np.generic):
        return _plain(value.item())
    # astropy Time objects expose an ISO string; use it when available.
    iso = getattr(value, "iso", None)
    if isinstance(iso, str):
        return iso
    return str(value)


def _get(mapping: Any, key: str, default=None):
    """Read a key from a metadata node that may be a dict, a model node, or None."""
    if mapping is None:
        return default
    try:
        value = mapping.get(key, default)
    except AttributeError:
        return default
    return default if value is None else value


def flux_units(meta: Any) -> tuple[str, str]:
    """Infer the surface-brightness unit of the science array and explain why.

    Roman ASDF products do not store a BUNIT keyword. The unit follows from the
    pipeline steps, as documented by romancal:
    * Level 2 calibrated images (cal_step.photom COMPLETE) are in DN/s. The
      photometric conversion to MJy/sr is stored in meta.photometry but is only
      applied by the flux step.
    * The flux step converts DN/s to MJy/sr. Level 3 mosaics are built after
      that step, so they are in MJy/sr.
    Returns (unit, explanation).
    """
    cal_step = _get(meta, "cal_step", {})
    flux_step = str(_get(cal_step, "flux", "")).upper()
    product_type = str(_get(meta, "product_type", "")).lower()
    if flux_step == "COMPLETE" or "coadd" in product_type or "mosaic" in product_type:
        return "MJy/sr", "flux calibration step complete or Level 3 mosaic (romancal convention)"
    photom = str(_get(cal_step, "photom", "")).upper()
    if photom == "COMPLETE":
        return "DN/s", "Level 2 image with photom complete and flux step not applied (romancal convention)"
    return "DN/s", "assumed DN/s: flux calibration step not complete"


def calibration_level(meta: Any) -> str:
    """Map the product type to a calibration level label (L2 or L3).

    MAST uses calib_level 2 for calibrated exposures (product_type l2) and
    calib_level 3 for combined products such as coadds.
    """
    product_type = str(_get(meta, "product_type", "")).lower()
    if product_type.startswith("l2"):
        return "L2"
    if product_type.startswith("l3") or "coadd" in product_type or "mosaic" in product_type:
        return "L3"
    if product_type.startswith("l1"):
        return "L1"
    return product_type or "unknown"


def dq_breakdown(dq: np.ndarray | None) -> dict[str, Any]:
    """Count, for every Roman pixel DQ flag, how many pixels have that bit set.

    DQ values are unsigned 32-bit bitmasks: a pixel can carry several flags at
    once, so the value itself is not a flag index. For each flag defined by
    roman_datamodels.dqflags.pixel we count pixels where (dq & flag) != 0.
    Bits that are set but not defined by the installed roman_datamodels are
    reported as unknown bits so nothing is silently ignored.
    """
    if dq is None:
        return {"available": False, "reason": "this product has no DQ array"}

    from roman_datamodels import dqflags

    dq = np.asarray(dq)
    # Work in uint64 so bitwise operations never overflow or change sign.
    dqu = dq.astype(np.uint64)
    total = int(dqu.size)
    flags = []
    known_mask = np.uint64(0)
    for flag in dqflags.pixel:
        value = int(flag.value)
        if value == 0:
            continue  # GOOD is the absence of flags; counted separately below.
        known_mask |= np.uint64(value)
        count = int(np.count_nonzero(dqu & np.uint64(value)))
        if count:
            flags.append(
                {
                    "name": flag.name,
                    "value": value,
                    "bit": int(value).bit_length() - 1,
                    "pixels": count,
                    "fraction": count / total if total else 0.0,
                }
            )
    good = int(np.count_nonzero(dqu == 0))
    unknown = int(np.count_nonzero(dqu & ~known_mask & np.uint64(0xFFFFFFFF)))
    return {
        "available": True,
        "dtype": str(dq.dtype),
        "total_pixels": total,
        "good_pixels_no_flags": good,
        "good_fraction": good / total if total else 0.0,
        "flags_present": flags,
        "pixels_with_unknown_bits": unknown,
    }


def robust_stats(data: np.ndarray, dq: np.ndarray | None) -> dict[str, Any]:
    """Compute robust statistics of the science array.

    * finite_fraction: pixels that are not NaN or infinite, divided by all pixels.
    * unmasked_fraction: finite pixels without the DO_NOT_USE flag.
    * median and MAD (median absolute deviation) over finite pixels. The MAD is
      a robust scatter estimate: unlike the standard deviation it is not
      inflated by bright stars or outliers.
    * percentiles 1, 5, 95 and 99 over finite pixels, useful to judge the
      background level and the bright tail.
    """
    arr = np.asarray(data, dtype=np.float64)
    total = int(arr.size)
    finite = np.isfinite(arr)
    n_finite = int(np.count_nonzero(finite))
    if dq is not None:
        dqu = np.asarray(dq).astype(np.uint64)
        unmasked = finite & ((dqu & np.uint64(DO_NOT_USE_BIT)) == 0)
    else:
        unmasked = finite
    vals = arr[finite]
    if vals.size:
        median = float(np.median(vals))
        mad = float(np.median(np.abs(vals - median)))
        p1, p5, p95, p99 = (float(v) for v in np.percentile(vals, [1, 5, 95, 99]))
    else:
        median = mad = p1 = p5 = p95 = p99 = None
    return {
        "total_pixels": total,
        "finite_pixels": n_finite,
        "finite_fraction": n_finite / total if total else 0.0,
        "unmasked_pixels": int(np.count_nonzero(unmasked)),
        "unmasked_fraction": float(np.count_nonzero(unmasked)) / total if total else 0.0,
        "unmasked_definition": "finite and DO_NOT_USE (bit 0) not set",
        "median": median,
        "mad": mad,
        "percentiles": {"p01": p1, "p05": p5, "p95": p95, "p99": p99},
    }


def extract_metadata(model, path: str) -> dict[str, Any]:
    """Extract the key metadata fields from an open Roman datamodel.

    Field locations follow the Roman datamodel schema: program number in
    meta.observation.program, detector and optical element in meta.instrument,
    exposure timing in meta.exposure, and the calibration software version in
    meta.calibration_software_version.
    """
    meta = model.meta
    observation = _get(meta, "observation", {})
    instrument = _get(meta, "instrument", {})
    exposure = _get(meta, "exposure", {})
    program_meta = _get(meta, "program", {})
    data = model["data"]
    unit, unit_reason = flux_units(meta)
    return {
        "path": os.path.abspath(path),
        "filename": _plain(_get(meta, "filename", os.path.basename(path))),
        "model_type": _plain(_get(meta, "model_type")),
        "product_type": _plain(_get(meta, "product_type")),
        "calibration_level": calibration_level(meta),
        "telescope": _plain(_get(meta, "telescope")),
        "origin": _plain(_get(meta, "origin")),
        "program": _plain(_get(observation, "program")),
        "program_title": _plain(_get(program_meta, "title")),
        "observation_id": _plain(_get(observation, "observation_id")),
        "visit_id": _plain(_get(observation, "visit_id")),
        "instrument": _plain(_get(instrument, "name")),
        # L3 mosaics combine several detectors, so detector can be None.
        "detector": _plain(_get(instrument, "detector")),
        "optical_element": _plain(_get(instrument, "optical_element")),
        "exposure_start_time": _plain(_get(exposure, "start_time")),
        "exposure_end_time": _plain(_get(exposure, "end_time")),
        "exposure_time_s": _plain(_get(exposure, "exposure_time")),
        "effective_exposure_time_s": _plain(_get(exposure, "effective_exposure_time")),
        "file_date": _plain(_get(meta, "file_date")),
        "calibration_software_name": _plain(_get(meta, "calibration_software_name")),
        "cal_software_version": _plain(_get(meta, "calibration_software_version")),
        "shape": [int(s) for s in data.shape],
        "dtype": str(np.asarray(data).dtype),
        "flux_units": unit,
        "flux_units_reason": unit_reason,
        "has_err": "err" in model,
        "has_dq": "dq" in model,
        "has_wcs": _get(meta, "wcs") is not None,
    }


def inspect_file(path: str, compute_sha256: bool = True) -> dict[str, Any]:
    """Open, validate, and summarize a Roman WFI ASDF file.

    Returns a dictionary with metadata, statistics, and the DQ breakdown,
    suitable for printing or for JSON output.
    """
    with open_wfi_model(path) as model:
        summary = extract_metadata(model, path)
        dq = np.asarray(model["dq"]) if "dq" in model else None
        summary["statistics"] = robust_stats(np.asarray(model["data"]), dq)
        summary["dq"] = dq_breakdown(dq)
    summary["file_size_bytes"] = os.path.getsize(path)
    if compute_sha256:
        # The checksum lets later exports prove which exact input they used.
        summary["sha256"] = sha256_file(path)
    return summary


def format_summary(summary: dict[str, Any], lang: str = "en") -> str:
    """Render an inspection summary as readable text in English or Spanish."""
    labels = {
        "en": {
            "title": "romancodex inspection",
            "file": "File",
            "program": "Program",
            "detector": "Detector",
            "filter": "Optical element",
            "level": "Calibration level",
            "start": "Exposure start",
            "exptime": "Exposure time (s)",
            "calver": "Calibration software version",
            "shape": "Image shape (ny, nx)",
            "units": "Flux units",
            "sha": "SHA256",
            "stats": "Robust statistics",
            "finite": "Finite pixel fraction",
            "unmasked": "Finite and not DO_NOT_USE fraction",
            "median": "Median",
            "mad": "MAD",
            "pct": "Percentiles 1/5/95/99",
            "dq": "DQ flags present (pixels, fraction)",
            "good": "Pixels with no DQ flag",
            "nodq": "No DQ array in this product",
            "none": "none",
        },
        "es": {
            "title": "Inspección de romancodex",
            "file": "Archivo",
            "program": "Programa",
            "detector": "Detector",
            "filter": "Elemento óptico",
            "level": "Nivel de calibración",
            "start": "Inicio de la exposición",
            "exptime": "Tiempo de exposición (s)",
            "calver": "Versión del software de calibración",
            "shape": "Dimensiones de la imagen (ny, nx)",
            "units": "Unidades de flujo",
            "sha": "SHA256",
            "stats": "Estadísticas robustas",
            "finite": "Fracción de píxeles finitos",
            "unmasked": "Fracción finita y sin DO_NOT_USE",
            "median": "Mediana",
            "mad": "MAD",
            "pct": "Percentiles 1/5/95/99",
            "dq": "Banderas DQ presentes (píxeles, fracción)",
            "good": "Píxeles sin ninguna bandera DQ",
            "nodq": "Este producto no tiene arreglo DQ",
            "none": "ninguna",
        },
    }[lang if lang in ("en", "es") else "en"]

    st = summary["statistics"]
    pct = st["percentiles"]
    lines = [
        labels["title"],
        f"  {labels['file']}: {summary['filename']}",
        f"  {labels['program']}: {summary['program']} ({summary['program_title']})",
        f"  {labels['detector']}: {summary['detector']}",
        f"  {labels['filter']}: {summary['optical_element']}",
        f"  {labels['level']}: {summary['calibration_level']} ({summary['product_type']})",
        f"  {labels['start']}: {summary['exposure_start_time']}",
        f"  {labels['exptime']}: {summary['exposure_time_s']}",
        f"  {labels['calver']}: {summary['cal_software_version']}",
        f"  {labels['shape']}: {tuple(summary['shape'])}",
        f"  {labels['units']}: {summary['flux_units']}",
    ]
    if "sha256" in summary:
        lines.append(f"  {labels['sha']}: {summary['sha256']}")
    lines += [
        labels["stats"],
        f"  {labels['finite']}: {st['finite_fraction']:.6f}",
        f"  {labels['unmasked']}: {st['unmasked_fraction']:.6f}",
        f"  {labels['median']}: {st['median']}",
        f"  {labels['mad']}: {st['mad']}",
        f"  {labels['pct']}: {pct['p01']}, {pct['p05']}, {pct['p95']}, {pct['p99']}",
    ]
    dq = summary["dq"]
    if not dq.get("available"):
        lines.append(labels["nodq"])
    else:
        lines.append(f"{labels['good']}: {dq['good_pixels_no_flags']} ({dq['good_fraction']:.6f})")
        lines.append(labels["dq"])
        if not dq["flags_present"]:
            lines.append(f"  {labels['none']}")
        for flag in dq["flags_present"]:
            lines.append(
                f"  {flag['name']} (bit {flag['bit']}, value {flag['value']}): "
                f"{flag['pixels']} ({flag['fraction']:.6f})"
            )
    return "\n".join(lines)
