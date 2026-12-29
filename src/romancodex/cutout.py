"""Calibrated cutouts from Roman WFI ASDF products and GWCS to FITS WCS approximation.

Coordinate conventions used throughout this module
--------------------------------------------------
* Pixel coordinates are 0-based: the center of the first pixel is (0, 0), and
  arrays are indexed as array[y, x]. This is the convention of both the GWCS
  high-level API (pixel_to_world / world_to_pixel) and astropy.wcs pixel_to_world.
* FITS header keywords such as CRPIX are 1-based. astropy converts between the
  two conventions when it writes or reads a header, so this module never adds
  or subtracts 0.5 by hand. (Note: the docstring of
  astropy.wcs.utils.fit_wcs_from_points says its pixel inputs are 1-based, but
  with astropy 8.0.3 the fitted CRPIX equals the input coordinate plus one, and
  evaluating the fit with 0-based pixel_to_world reproduces the input sky
  positions to well below 1 mas. The code therefore passes 0-based cutout
  coordinates and verifies the result by measuring both forward and inverse
  residuals.)
* Sky coordinates are ICRS right ascension and declination in degrees.

Why approximate GWCS with TAN + SIP (and when to keep native GWCS)
------------------------------------------------------------------
Roman L2 files carry a generalized WCS (GWCS) that includes detector
distortion, the differential velocity aberration correction, and the telescope
attitude. Many standard tools (DS9, older photometry codes) read only FITS WCS.
romancodex therefore fits a gnomonic (TAN) projection with Simple Imaging
Polynomial (SIP) distortion to sky positions sampled from the native GWCS.
Because the fit is an approximation, both the forward (pixel-to-sky) and
inverse (sky-to-pixel) residuals are ALWAYS measured on an independent,
offset grid and reported in milliarcseconds (and pixels for the inverse).
Users who need exact astrometry can also preserve the sliced native GWCS in
an ASDF output file and/or embedded inside a FITS GWCS extension.
"""

from __future__ import annotations

import copy
import warnings
from dataclasses import dataclass, field
from typing import Any

import numpy as np

from .errors import OutsideFootprintError, ResidualThresholdError, RomancodexError

# Default threshold on the forward RMS residual of the GWCS to FITS approximation.
# 50 mas is well below half a WFI pixel (about 110 mas).
DEFAULT_RMS_THRESHOLD_MAS = 50.0

# Default SIP polynomial degree. Degree 3 captures the smooth distortion across
# a detector or a cutout; 'auto' mode can select the lowest degree meeting a
# target RMS.
DEFAULT_SIP_DEGREE = 3

# Default grid densities and validation offset.
DEFAULT_FIT_GRID = 30
DEFAULT_EVAL_GRID = 61
DEFAULT_EVAL_OFFSET = 0.5
DEFAULT_FIT_REGION = "region"
DEFAULT_AUTO_TARGET_RMS_MAS = 1.0

# Candidate SIP degrees evaluated by 'auto' mode in ascending order. Degree 5
# is intentionally excluded from auto search because it can become unstable on
# full 4088 x 4088 detectors (users may still request --sip-degree 5 explicitly).
AUTO_SIP_CANDIDATES = (0, 1, 2, 3, 4)

# Supported plane names (lowercase) mapped to (model_key, fits_extname, kind).
# 'kind' is 'float' (lossless promotion from float16 to float32 for FITS) or
# 'uint' (exact bit-for-bit integer bitmask).
KNOWN_PLANES: dict[str, tuple[str, str, str]] = {
    "sci": ("data", "SCI", "float"),
    "err": ("err", "ERR", "float"),
    "dq": ("dq", "DQ", "uint"),
    "var_poisson": ("var_poisson", "VAR_POISSON", "float"),
    "var_rnoise": ("var_rnoise", "VAR_RNOISE", "float"),
    "var_flat": ("var_flat", "VAR_FLAT", "float"),
    "weight": ("weight", "WEIGHT", "float"),
    "context": ("context", "CONTEXT", "uint"),
}

DEFAULT_PLANES = ("sci", "err", "dq")


@dataclass
class CutoutRegion:
    """Pixel bounds of an extracted region in the parent image.

    Bounds are 0-based and half-open: x0 <= x < x1 and y0 <= y < y1, matching
    NumPy slicing. clipped records whether the requested window extended past
    an image edge and had to be trimmed.
    """

    x0: int
    x1: int
    y0: int
    y1: int
    requested: dict[str, Any] = field(default_factory=dict)
    clipped: bool = False
    clipped_edges: list[str] = field(default_factory=list)

    @property
    def shape(self) -> tuple[int, int]:
        """Shape (ny, nx) of the region."""
        return (self.y1 - self.y0, self.x1 - self.x0)

    def as_dict(self) -> dict[str, Any]:
        """Serializable description of the region for manifests and headers."""
        return {
            "x0": self.x0,
            "x1": self.x1,
            "y0": self.y0,
            "y1": self.y1,
            "shape": list(self.shape),
            "clipped": self.clipped,
            "clipped_edges": list(self.clipped_edges),
            "requested": self.requested,
            "pixel_convention": "0-based, half-open bounds [x0, x1) x [y0, y1)",
        }


@dataclass
class WCSFit:
    """Result of approximating the native GWCS with a FITS TAN-SIP WCS."""

    wcs: Any  # astropy.wcs.WCS expressed in cutout pixel coordinates
    rms_mas: float
    max_mas: float
    median_mas: float
    sip_degree: int
    n_fit_points: int
    n_eval_points: int
    threshold_mas: float
    exceeds_threshold: bool
    # v0.2 inverse (sky-to-pixel) residuals in pixels and in mas.
    inv_rms_px: float = 0.0
    inv_max_px: float = 0.0
    inv_median_px: float = 0.0
    inv_rms_mas: float = 0.0
    inv_max_mas: float = 0.0
    inv_median_mas: float = 0.0
    n_inv_eval_points: int = 0
    inv_threshold_mas: float | None = None
    exceeds_inv_threshold: bool = False
    # v0.2 fitting options provenance.
    sip_degree_requested: int | str = DEFAULT_SIP_DEGREE
    fit_grid: int = DEFAULT_FIT_GRID
    eval_grid: int = DEFAULT_EVAL_GRID
    eval_offset: float = DEFAULT_EVAL_OFFSET
    fit_region: str = DEFAULT_FIT_REGION
    target_rms_mas: float | None = None
    auto_candidates: list[dict[str, Any]] | None = None

    def as_dict(self) -> dict[str, Any]:
        """Serializable forward and inverse residual report with fit settings."""
        out: dict[str, Any] = {
            "method": "TAN projection with SIP distortion fitted to native GWCS samples",
            "sip_degree_requested": self.sip_degree_requested,
            "sip_degree": self.sip_degree,
            "fit_region": self.fit_region,
            "fit_grid": self.fit_grid,
            "eval_grid": self.eval_grid,
            "eval_offset": self.eval_offset,
            "gwcs_rms_mas": self.rms_mas,
            "gwcs_max_mas": self.max_mas,
            "gwcs_median_mas": self.median_mas,
            "gwcs_inv_rms_px": self.inv_rms_px,
            "gwcs_inv_max_px": self.inv_max_px,
            "gwcs_inv_median_px": self.inv_median_px,
            "gwcs_inv_rms_mas": self.inv_rms_mas,
            "gwcs_inv_max_mas": self.inv_max_mas,
            "gwcs_inv_median_mas": self.inv_median_mas,
            "n_fit_points": self.n_fit_points,
            "n_eval_points": self.n_eval_points,
            "n_inv_eval_points": self.n_inv_eval_points,
            "rms_threshold_mas": self.threshold_mas,
            "exceeds_threshold": self.exceeds_threshold,
            "inv_rms_threshold_mas": self.inv_threshold_mas,
            "exceeds_inv_threshold": self.exceeds_inv_threshold,
            "residual_definition": (
                "forward: angular separation on the sky between gwcs.pixel_to_world and "
                "fits_wcs.pixel_to_world at the same pixel on an offset validation grid; "
                "inverse: Euclidean pixel separation between fits_wcs.world_to_pixel and "
                "gwcs.world_to_pixel at the same sky positions, converted to mas with "
                "the local GWCS pixel scale"
            ),
        }
        if self.target_rms_mas is not None:
            out["auto_target_rms_mas"] = self.target_rms_mas
        if self.auto_candidates is not None:
            out["auto_candidates"] = self.auto_candidates
        return out


def _as_skycoord(ra_deg: float, dec_deg: float):
    """Build an ICRS SkyCoord after validating the numeric ranges of RA and Dec."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u

    try:
        ra = float(ra_deg)
        dec = float(dec_deg)
    except (TypeError, ValueError):
        raise RomancodexError("bad_coordinate", ra=ra_deg, dec=dec_deg)
    if not (np.isfinite(ra) and np.isfinite(dec)) or not (0.0 <= ra < 360.0) or not (-90.0 <= dec <= 90.0):
        raise RomancodexError("bad_coordinate", ra=ra_deg, dec=dec_deg)
    return SkyCoord(ra * u.deg, dec * u.deg, frame="icrs")


def sky_to_pixel(wcs, ra_deg: float, dec_deg: float, shape: tuple[int, int]) -> tuple[float, float]:
    """Invert the native GWCS and check that (RA, Dec) lands inside the image.

    The inverse GWCS can return NaN for sky positions it cannot map, or pixel
    coordinates outside the detector. Both cases, and pixels outside the GWCS
    bounding box when one is defined, are reported as outside the footprint.
    Pixel centers run from -0.5 to n - 0.5 in the bounding-box convention, so a
    position is inside when -0.5 <= x <= nx - 0.5 (same for y).
    """
    ny, nx = shape
    target = _as_skycoord(ra_deg, dec_deg)
    x, y = wcs.world_to_pixel(target)
    x = float(np.asarray(x))
    y = float(np.asarray(y))

    def _outside() -> OutsideFootprintError:
        return OutsideFootprintError(
            "outside_footprint",
            ra=ra_deg,
            dec=dec_deg,
            x="nan" if not np.isfinite(x) else f"{x:.3f}",
            y="nan" if not np.isfinite(y) else f"{y:.3f}",
            ny=ny,
            nx=nx,
        )

    if not (np.isfinite(x) and np.isfinite(y)):
        raise _outside()
    if not (-0.5 <= x <= nx - 0.5 and -0.5 <= y <= ny - 0.5):
        raise _outside()
    bbox = getattr(wcs, "bounding_box", None)
    if bbox is not None:
        try:
            inside = bbox.contains(x, y) if hasattr(bbox, "contains") else True
            if hasattr(inside, "__len__"):
                inside = bool(np.all(inside))
            if not bool(inside):
                raise _outside()
        except OutsideFootprintError:
            raise
        except Exception:
            # If the bounding box cannot be evaluated, the explicit pixel range
            # check above still applies.
            pass
    return x, y


def pixel_scale_arcsec_xy(wcs, x: float, y: float) -> tuple[float, float]:
    """Measure the local pixel scales (sx, sy) in arcsec/pixel along +x and +y.

    Computing the scales directly from the native GWCS accounts for local
    distortion and slight anisotropy instead of assuming a nominal plate scale.
    """
    import astropy.units as u

    c0 = wcs.pixel_to_world(x, y)
    cx = wcs.pixel_to_world(x + 1.0, y)
    cy = wcs.pixel_to_world(x, y + 1.0)
    sx = float(c0.separation(cx).to_value(u.arcsec))
    sy = float(c0.separation(cy).to_value(u.arcsec))
    return sx, sy


def pixel_scale_arcsec(wcs, x: float, y: float) -> float:
    """Measure the mean local pixel scale in arcsec/pixel at pixel (x, y)."""
    sx, sy = pixel_scale_arcsec_xy(wcs, x, y)
    return float(0.5 * (sx + sy))


def compute_region(
    shape: tuple[int, int],
    center_x: float | None = None,
    center_y: float | None = None,
    size_pix: float | None = None,
    width_pix: float | None = None,
    height_pix: float | None = None,
) -> CutoutRegion:
    """Compute pixel bounds for a square or rectangular window, trimming at edges.

    If center_x is None the whole image is returned. Otherwise either size_pix
    (square window) or both width_pix and height_pix (rectangular window) must
    be positive numbers. If the window crosses an image edge it is clipped and
    the clipped edges are recorded, so the output never contains invented padding.
    """
    ny, nx = shape
    if center_x is None or center_y is None:
        return CutoutRegion(0, nx, 0, ny, requested={"mode": "full"})

    if width_pix is not None or height_pix is not None:
        if width_pix is None or height_pix is None:
            raise RomancodexError(
                "bad_size", reason="rectangular cutouts require both width and height"
            )
        if not (np.isfinite(width_pix) and width_pix > 0 and np.isfinite(height_pix) and height_pix > 0):
            raise RomancodexError(
                "bad_size",
                reason=f"width and height in pixels must be positive (got {width_pix}, {height_pix})",
            )
        w = max(1, int(round(float(width_pix))))
        h = max(1, int(round(float(height_pix))))
        is_square = False
    else:
        if size_pix is None or not np.isfinite(size_pix) or size_pix <= 0:
            raise RomancodexError("bad_size", reason=f"size in pixels must be positive (got {size_pix})")
        w = h = max(1, int(round(float(size_pix))))
        is_square = True

    # Place the window so its central pixel is nearest to the requested center.
    x0_req = int(np.floor(center_x - w / 2.0 + 0.5))
    y0_req = int(np.floor(center_y - h / 2.0 + 0.5))
    x1_req = x0_req + w
    y1_req = y0_req + h

    clipped_edges = []
    if x0_req < 0:
        clipped_edges.append("left")
    if x1_req > nx:
        clipped_edges.append("right")
    if y0_req < 0:
        clipped_edges.append("bottom")
    if y1_req > ny:
        clipped_edges.append("top")

    x0, x1 = max(0, x0_req), min(nx, x1_req)
    y0, y1 = max(0, y0_req), min(ny, y1_req)
    if x1 <= x0 or y1 <= y0:
        raise RomancodexError("empty_cutout")

    req: dict[str, Any] = {
        "mode": "window",
        "center_pixel_xy": [float(center_x), float(center_y)],
        "width_pix": w,
        "height_pix": h,
        "x0": x0_req,
        "x1": x1_req,
        "y0": y0_req,
        "y1": y1_req,
    }
    if is_square:
        req["size_pix"] = w

    return CutoutRegion(
        x0,
        x1,
        y0,
        y1,
        requested=req,
        clipped=bool(clipped_edges),
        clipped_edges=clipped_edges,
    )


def slice_gwcs(gwcs_obj, region: CutoutRegion, n_verify: int = 15) -> dict[str, Any]:
    """Produce a sliced native GWCS for a cutout region and verify exact agreement.

    Prepending Shift(x0) & Shift(y0) to the GWCS input frame maps 0-based
    cutout pixel coordinates directly into the parent detector's pixel frame
    without approximating the distortion model. The bounding box is updated to
    the cutout shape. The sliced GWCS is then checked against the original GWCS
    on a verification grid; the separation should be ~0 mas (floating-point noise).
    """
    import astropy.units as u
    from astropy.modeling.models import Shift

    ny, nx = region.shape
    w_cut = copy.deepcopy(gwcs_obj)
    if region.x0 != 0 or region.y0 != 0:
        shift = Shift(float(region.x0)) & Shift(float(region.y0))
        w_cut.insert_transform(w_cut.input_frame, shift, after=True)
    # Set bounding box in (x, y) order matching Roman's GWCS convention.
    w_cut.bounding_box = ((-0.5, float(nx) - 0.5), (-0.5, float(ny) - 0.5))

    # Verify agreement on a grid covering the cutout.
    vx, vy = _grid(0, 0, nx, ny, min(n_verify, max(2, min(nx, ny))))
    s_orig = gwcs_obj.pixel_to_world(vx + region.x0, vy + region.y0).icrs
    s_cut = w_cut.pixel_to_world(vx, vy).icrs
    sep_mas = np.asarray(s_orig.separation(s_cut).to_value(u.mas), dtype=float)
    sep_mas = sep_mas[np.isfinite(sep_mas)]
    verify_rms = float(np.sqrt(np.mean(sep_mas**2))) if sep_mas.size else float("nan")
    verify_max = float(np.max(sep_mas)) if sep_mas.size else float("nan")

    return {
        "wcs": w_cut,
        "verify_rms_mas": verify_rms,
        "verify_max_mas": verify_max,
        "n_verify_points": int(sep_mas.size),
    }


def _grid(x0: int, y0: int, nx: int, ny: int, n: int, offset: float = 0.0):
    """Build a regular grid of parent-image pixel coordinates covering a region.

    offset shifts the grid by a fraction of the grid spacing so the evaluation
    grid does not coincide with the grid used to fit the SIP polynomials. A
    residual measured only at the fitted points would be optimistic.
    """
    fx = np.linspace(0.0, 1.0, n)
    fy = np.linspace(0.0, 1.0, n)
    if offset:
        step_x = 1.0 / max(n - 1, 1)
        step_y = 1.0 / max(n - 1, 1)
        fx = np.clip(fx + offset * step_x, 0.0, 1.0)
        fy = np.clip(fy + offset * step_y, 0.0, 1.0)
    gx = x0 + fx * max(nx - 1, 0)
    gy = y0 + fy * max(ny - 1, 0)
    X, Y = np.meshgrid(gx, gy)
    return X.ravel(), Y.ravel()


def _parse_sip_degree(sip_degree: int | str) -> int | str:
    """Validate sip_degree ('auto' or integer in 0..5)."""
    if isinstance(sip_degree, str):
        val = sip_degree.strip().lower()
        if val == "auto":
            return "auto"
        try:
            deg = int(val)
        except ValueError:
            raise RomancodexError(
                "bad_fit_option",
                reason=f"sip_degree must be 'auto' or an integer 0..5 (got {sip_degree!r})",
            )
    else:
        deg = int(sip_degree)
    if not (0 <= deg <= 5):
        raise RomancodexError(
            "bad_fit_option",
            reason=f"sip_degree must be between 0 and 5 (got {deg})",
        )
    return deg


def _fit_single_degree(
    gwcs_obj,
    region: CutoutRegion,
    degree: int,
    n_fit: int,
    n_eval: int,
    eval_offset: float,
    fit_region: str,
    full_shape: tuple[int, int] | None,
    threshold_mas: float,
    inv_threshold_mas: float | None,
    sip_degree_requested: int | str,
    target_rms_mas: float | None = None,
) -> WCSFit:
    """Fit a TAN + SIP WCS of a specific degree and measure forward & inverse residuals."""
    import astropy.units as u
    from astropy.wcs.utils import fit_wcs_from_points

    ny, nx = region.shape

    # Determine the pixel domain over which the SIP polynomial is fitted.
    if fit_region == "full" and full_shape is not None and (
        region.x0 != 0 or region.y0 != 0 or ny != full_shape[0] or nx != full_shape[1]
    ):
        fit_ny, fit_nx = full_shape
        fx, fy = _grid(0, 0, fit_nx, fit_ny, n_fit)
        sky = gwcs_obj.pixel_to_world(fx, fy).icrs
        good = np.isfinite(sky.ra.deg) & np.isfinite(sky.dec.deg)
        if np.count_nonzero(good) < 10:
            raise RomancodexError("missing_wcs", path="GWCS returned too few finite sky positions")
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fitted_full = fit_wcs_from_points(
                (fx[good], fy[good]),
                sky[good],
                proj_point="center",
                projection="TAN",
                sip_degree=degree if degree > 0 else None,
            )
            # Slice the full-detector WCS down to the exported cutout coordinates.
            fitted = fitted_full.slice((slice(region.y0, region.y1), slice(region.x0, region.x1)))
    else:
        fx, fy = _grid(region.x0, region.y0, nx, ny, n_fit)
        sky = gwcs_obj.pixel_to_world(fx, fy).icrs
        good = np.isfinite(sky.ra.deg) & np.isfinite(sky.dec.deg)
        if np.count_nonzero(good) < 10:
            raise RomancodexError("missing_wcs", path="GWCS returned too few finite sky positions")
        rel_x = fx[good] - region.x0
        rel_y = fy[good] - region.y0
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            fitted = fit_wcs_from_points(
                (rel_x, rel_y),
                sky[good],
                proj_point="center",
                projection="TAN",
                sip_degree=degree if degree > 0 else None,
            )

    # Independent evaluation grid over the exported cutout, shifted by eval_offset.
    ex, ey = _grid(region.x0, region.y0, nx, ny, n_eval, offset=eval_offset)
    sky_native = gwcs_obj.pixel_to_world(ex, ey).icrs
    sky_fits = fitted.pixel_to_world(ex - region.x0, ey - region.y0).icrs
    sep_mas = np.asarray(sky_native.separation(sky_fits).to_value(u.mas), dtype=float)
    sep_mas = sep_mas[np.isfinite(sep_mas)]
    if sep_mas.size == 0:
        raise RomancodexError("missing_wcs", path="residual grid has no finite separations")

    rms = float(np.sqrt(np.mean(sep_mas**2)))

    # Inverse (sky-to-pixel) residual on the same sky positions: compare
    # fitted.world_to_pixel against gwcs_obj.world_to_pixel (shifted into cutout coords).
    valid_sky = np.isfinite(sky_native.ra.deg) & np.isfinite(sky_native.dec.deg)
    sky_eval = sky_native[valid_sky]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ix_fits, iy_fits = fitted.world_to_pixel(sky_eval)
        ix_gwcs, iy_gwcs = gwcs_obj.world_to_pixel(sky_eval)
    ix_fits = np.asarray(ix_fits, dtype=float)
    iy_fits = np.asarray(iy_fits, dtype=float)
    ix_gwcs = np.asarray(ix_gwcs, dtype=float) - region.x0
    iy_gwcs = np.asarray(iy_gwcs, dtype=float) - region.y0
    inv_ok = np.isfinite(ix_fits) & np.isfinite(iy_fits) & np.isfinite(ix_gwcs) & np.isfinite(iy_gwcs)
    inv_px = np.hypot(ix_fits[inv_ok] - ix_gwcs[inv_ok], iy_fits[inv_ok] - iy_gwcs[inv_ok])

    # Local pixel scale at the region center converts pixel errors to mas.
    cx_mid = region.x0 + 0.5 * max(nx - 1, 0)
    cy_mid = region.y0 + 0.5 * max(ny - 1, 0)
    scale_mas_per_px = pixel_scale_arcsec(gwcs_obj, cx_mid, cy_mid) * 1000.0

    if inv_px.size > 0:
        inv_rms_px = float(np.sqrt(np.mean(inv_px**2)))
        inv_max_px = float(np.max(inv_px))
        inv_med_px = float(np.median(inv_px))
        inv_rms_mas = float(inv_rms_px * scale_mas_per_px)
        inv_max_mas = float(inv_max_px * scale_mas_per_px)
        inv_med_mas = float(inv_med_px * scale_mas_per_px)
    else:
        inv_rms_px = inv_max_px = inv_med_px = float("nan")
        inv_rms_mas = inv_max_mas = inv_med_mas = float("nan")

    exceeds_inv = bool(
        inv_threshold_mas is not None
        and np.isfinite(inv_rms_mas)
        and inv_rms_mas > inv_threshold_mas
    )

    return WCSFit(
        wcs=fitted,
        rms_mas=rms,
        max_mas=float(np.max(sep_mas)),
        median_mas=float(np.median(sep_mas)),
        sip_degree=int(degree),
        n_fit_points=int(np.count_nonzero(good)),
        n_eval_points=int(sep_mas.size),
        threshold_mas=float(threshold_mas),
        exceeds_threshold=bool(rms > threshold_mas),
        inv_rms_px=inv_rms_px,
        inv_max_px=inv_max_px,
        inv_median_px=inv_med_px,
        inv_rms_mas=inv_rms_mas,
        inv_max_mas=inv_max_mas,
        inv_median_mas=inv_med_mas,
        n_inv_eval_points=int(inv_px.size),
        inv_threshold_mas=None if inv_threshold_mas is None else float(inv_threshold_mas),
        exceeds_inv_threshold=exceeds_inv,
        sip_degree_requested=sip_degree_requested,
        fit_grid=int(n_fit),
        eval_grid=int(n_eval),
        eval_offset=float(eval_offset),
        fit_region=fit_region,
        target_rms_mas=target_rms_mas,
    )


def fit_fits_wcs(
    gwcs_obj,
    region: CutoutRegion,
    sip_degree: int | str = DEFAULT_SIP_DEGREE,
    threshold_mas: float = DEFAULT_RMS_THRESHOLD_MAS,
    n_fit: int = DEFAULT_FIT_GRID,
    n_eval: int = DEFAULT_EVAL_GRID,
    eval_offset: float = DEFAULT_EVAL_OFFSET,
    fit_region: str = DEFAULT_FIT_REGION,
    full_shape: tuple[int, int] | None = None,
    inv_threshold_mas: float | None = None,
    target_rms_mas: float = DEFAULT_AUTO_TARGET_RMS_MAS,
) -> WCSFit:
    """Fit a TAN + SIP FITS WCS to the native GWCS over a region and measure residuals.

    Supports both fixed SIP degrees (0..5) and 'auto' mode, which tests
    degrees 0..4 in ascending order and selects the lowest degree whose forward
    RMS residual is <= target_rms_mas (or the lowest-RMS candidate if none
    meets the target). Both forward (pixel-to-sky) and inverse (sky-to-pixel)
    residuals are always evaluated on an independent offset grid.
    """
    parsed_deg = _parse_sip_degree(sip_degree)
    if n_fit < 5:
        raise RomancodexError("bad_fit_option", reason=f"fit_grid must be >= 5 (got {n_fit})")
    if n_eval < 5:
        raise RomancodexError("bad_fit_option", reason=f"eval_grid must be >= 5 (got {n_eval})")
    if not (0.0 <= eval_offset < 1.0):
        raise RomancodexError("bad_fit_option", reason=f"eval_offset must be in [0, 1) (got {eval_offset})")
    if fit_region not in ("region", "full"):
        raise RomancodexError("bad_fit_option", reason=f"fit_region must be 'region' or 'full' (got {fit_region!r})")
    if inv_threshold_mas is not None and (not np.isfinite(inv_threshold_mas) or inv_threshold_mas <= 0):
        raise RomancodexError("bad_fit_option", reason=f"inv_threshold_mas must be positive (got {inv_threshold_mas})")

    if parsed_deg != "auto":
        return _fit_single_degree(
            gwcs_obj,
            region,
            degree=int(parsed_deg),
            n_fit=n_fit,
            n_eval=n_eval,
            eval_offset=eval_offset,
            fit_region=fit_region,
            full_shape=full_shape,
            threshold_mas=threshold_mas,
            inv_threshold_mas=inv_threshold_mas,
            sip_degree_requested=int(parsed_deg),
        )

    # Auto mode: pick the lowest SIP degree meeting target_rms_mas.
    if not np.isfinite(target_rms_mas) or target_rms_mas <= 0:
        raise RomancodexError("bad_fit_option", reason=f"target_rms_mas must be positive (got {target_rms_mas})")

    candidates_log: list[dict[str, Any]] = []
    chosen: WCSFit | None = None
    best: WCSFit | None = None

    for deg in AUTO_SIP_CANDIDATES:
        fit = _fit_single_degree(
            gwcs_obj,
            region,
            degree=deg,
            n_fit=n_fit,
            n_eval=n_eval,
            eval_offset=eval_offset,
            fit_region=fit_region,
            full_shape=full_shape,
            threshold_mas=threshold_mas,
            inv_threshold_mas=inv_threshold_mas,
            sip_degree_requested="auto",
            target_rms_mas=float(target_rms_mas),
        )
        candidates_log.append(
            {
                "sip_degree": deg,
                "gwcs_rms_mas": fit.rms_mas,
                "gwcs_max_mas": fit.max_mas,
                "gwcs_inv_rms_mas": fit.inv_rms_mas,
                "gwcs_inv_rms_px": fit.inv_rms_px,
            }
        )
        if best is None or fit.rms_mas < best.rms_mas:
            best = fit
        if chosen is None and fit.rms_mas <= target_rms_mas:
            chosen = fit
            break

    result = chosen if chosen is not None else best
    assert result is not None
    result.auto_candidates = candidates_log
    return result


def check_threshold(fit: WCSFit, on_exceed: str = "warn", lang: str = "en") -> str | None:
    """Apply the forward and (optional) inverse residual threshold policy.

    on_exceed = "warn" returns a localized warning message when a threshold is
    exceeded; "error" raises ResidualThresholdError. "ignore" disables the
    check without suppressing the reported numbers.
    """
    from .errors import translate

    if on_exceed == "ignore":
        return None

    warnings_out: list[str] = []
    if fit.exceeds_threshold:
        if on_exceed == "error":
            raise ResidualThresholdError(
                "residual_exceeded", rms=fit.rms_mas, threshold=fit.threshold_mas
            )
        warnings_out.append(
            translate("residual_warning", lang, rms=fit.rms_mas, threshold=fit.threshold_mas)
        )

    if fit.exceeds_inv_threshold and fit.inv_threshold_mas is not None:
        if on_exceed == "error":
            raise ResidualThresholdError(
                "inv_residual_exceeded", rms=fit.inv_rms_mas, threshold=fit.inv_threshold_mas
            )
        warnings_out.append(
            translate("inv_residual_warning", lang, rms=fit.inv_rms_mas, threshold=fit.inv_threshold_mas)
        )

    return "\n".join(warnings_out) if warnings_out else None


def parse_planes(planes: str | list[str] | tuple[str, ...] | None, model) -> list[str]:
    """Resolve the requested plane list against what the model actually contains.

    Accepts None or 'default' (-> sci,err,dq), 'all' (-> all known planes plus
    any var_* 2D/3D array present in the model), or a comma-separated string /
    sequence of plane names. 'sci' is always included first because the FITS
    layout and quicklook depend on it.
    """
    # Discover any additional var_* planes present in the model.
    extra_var_keys = [
        k for k in sorted(model.keys())
        if k.startswith("var_") and k not in KNOWN_PLANES and hasattr(model[k], "shape")
    ]
    valid_names = list(KNOWN_PLANES.keys()) + extra_var_keys

    if planes is None or (isinstance(planes, str) and planes.strip().lower() in ("", "default")):
        requested = list(DEFAULT_PLANES)
    elif isinstance(planes, str) and planes.strip().lower() == "all":
        requested = list(valid_names)
    else:
        if isinstance(planes, str):
            raw = [p.strip().lower() for p in planes.split(",") if p.strip()]
        else:
            raw = [str(p).strip().lower() for p in planes if str(p).strip()]
        if "all" in raw:
            requested = list(valid_names)
        else:
            unknown = [p for p in raw if p not in valid_names]
            if unknown:
                raise RomancodexError(
                    "bad_planes",
                    planes=", ".join(unknown),
                    valid=", ".join(valid_names + ["all"]),
                )
            # Always keep 'sci' first and deduplicate while preserving order.
            requested = ["sci"] + [p for p in raw if p != "sci"]
            seen: set[str] = set()
            deduped: list[str] = []
            for p in requested:
                if p not in seen:
                    seen.add(p)
                    deduped.append(p)
            requested = deduped
    return requested


def _slice_plane(arr: np.ndarray, region: CutoutRegion, kind: str) -> np.ndarray:
    """Slice a 2D (ny, nx) or 3D (..., ny, nx) plane without resampling.

    Float16 arrays (such as L2 err and var_poisson) are promoted losslessly to
    float32 because standard FITS BITPIX does not have a 16-bit IEEE float.
    Integer bitmasks (dq, context) keep their exact integer bits.
    """
    from .asdf_io import as_float_array

    sl = (..., slice(region.y0, region.y1), slice(region.x0, region.x1))
    sliced = np.asarray(arr[sl])
    if kind == "uint":
        if sliced.dtype.kind not in ("u", "i"):
            return sliced.astype(np.uint32).copy()
        return sliced.copy()
    return as_float_array(sliced).copy()


def extract_cutout(
    model,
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
    n_fit: int = DEFAULT_FIT_GRID,
    n_eval: int = DEFAULT_EVAL_GRID,
    eval_offset: float = DEFAULT_EVAL_OFFSET,
    fit_region: str = DEFAULT_FIT_REGION,
    target_rms_mas: float = DEFAULT_AUTO_TARGET_RMS_MAS,
    planes: str | list[str] | tuple[str, ...] | None = None,
    include_native_gwcs: bool = False,
) -> dict[str, Any]:
    """Extract a calibrated region (or the full image), fit FITS WCS, and optionally slice GWCS.

    Parameters
    ----------
    model:
        Open Roman datamodel with meta.wcs.
    ra_deg, dec_deg:
        Center of the cutout, ICRS degrees. If both are None, the full image is
        exported.
    size_arcsec, size_pix:
        Side length of a square cutout, in arcseconds or pixels.
    width_arcsec, height_arcsec, width_pix, height_pix:
        Dimensions of a rectangular cutout, in arcseconds or pixels.
    sip_degree:
        Integer 0..5 or 'auto' (picks lowest degree meeting target_rms_mas).
    threshold_mas, inv_threshold_mas:
        Forward and optional inverse RMS residual thresholds in mas.
    n_fit, n_eval, eval_offset, fit_region, target_rms_mas:
        WCS fitting and validation controls.
    planes:
        Planes to preserve ('default' -> sci,err,dq; 'all'; or comma list).
    include_native_gwcs:
        If True, also compute and verify the sliced native GWCS.
    """
    gwcs_obj = model.meta.wcs
    data = np.asarray(model["data"])
    shape = tuple(int(s) for s in data.shape)

    geometry: dict[str, Any] = {}
    if ra_deg is None and dec_deg is None:
        region = compute_region(shape)
    else:
        if ra_deg is None or dec_deg is None:
            raise RomancodexError("partial_region")

        # Validate that exactly one size specification mode was provided.
        has_sq_arc = size_arcsec is not None
        has_sq_pix = size_pix is not None
        has_rect_arc = (width_arcsec is not None) or (height_arcsec is not None)
        has_rect_pix = (width_pix is not None) or (height_pix is not None)
        modes = sum([has_sq_arc, has_sq_pix, has_rect_arc, has_rect_pix])
        if modes != 1:
            raise RomancodexError(
                "bad_size",
                reason="give exactly one of size_arcsec, size_pix, width_arcsec+height_arcsec, or width_pix+height_pix",
            )

        cx, cy = sky_to_pixel(gwcs_obj, ra_deg, dec_deg, shape)
        sx, sy = pixel_scale_arcsec_xy(gwcs_obj, cx, cy)
        scale = 0.5 * (sx + sy)

        if has_sq_arc:
            if not np.isfinite(size_arcsec) or size_arcsec <= 0:
                raise RomancodexError("bad_size", reason=f"size_arcsec must be positive (got {size_arcsec})")
            region = compute_region(shape, cx, cy, size_pix=float(size_arcsec) / scale)
        elif has_sq_pix:
            region = compute_region(shape, cx, cy, size_pix=float(size_pix))
        elif has_rect_arc:
            if width_arcsec is None or height_arcsec is None:
                raise RomancodexError("bad_size", reason="give both width_arcsec and height_arcsec")
            if not (np.isfinite(width_arcsec) and width_arcsec > 0 and np.isfinite(height_arcsec) and height_arcsec > 0):
                raise RomancodexError(
                    "bad_size",
                    reason=f"width_arcsec and height_arcsec must be positive (got {width_arcsec}, {height_arcsec})",
                )
            region = compute_region(
                shape,
                cx,
                cy,
                width_pix=float(width_arcsec) / sx,
                height_pix=float(height_arcsec) / sy,
            )
        else:
            if width_pix is None or height_pix is None:
                raise RomancodexError("bad_size", reason="give both width_pix and height_pix")
            region = compute_region(shape, cx, cy, width_pix=float(width_pix), height_pix=float(height_pix))

        geometry = {
            "center_ra_deg": float(ra_deg),
            "center_dec_deg": float(dec_deg),
            "center_pixel_xy_0based": [cx, cy],
            "local_pixel_scale_arcsec": scale,
            "local_pixel_scale_xy_arcsec": [sx, sy],
            "size_arcsec": None if size_arcsec is None else float(size_arcsec),
            "size_pix": None if size_pix is None else float(size_pix),
            "width_arcsec": None if width_arcsec is None else float(width_arcsec),
            "height_arcsec": None if height_arcsec is None else float(height_arcsec),
            "width_pix": None if width_pix is None else float(width_pix),
            "height_pix": None if height_pix is None else float(height_pix),
        }

    # Resolve requested planes and discover which supported planes exist in input.
    planes_requested = parse_planes(planes, model)
    planes_available = [
        name for name, (mkey, _, _) in KNOWN_PLANES.items() if mkey in model
    ] + [
        k for k in sorted(model.keys())
        if k.startswith("var_") and k not in KNOWN_PLANES and hasattr(model[k], "shape")
    ]

    # Slice core arrays (always SCI; ERR and DQ if requested and present).
    sci_arr = _slice_plane(data, region, "float")
    err_arr = (
        _slice_plane(np.asarray(model["err"]), region, "float")
        if ("err" in planes_requested and "err" in model)
        else None
    )
    dq_arr = (
        _slice_plane(np.asarray(model["dq"]), region, "uint")
        if ("dq" in planes_requested and "dq" in model)
        else None
    )

    # Slice any extra planes requested and present in the input model.
    extra_planes: dict[str, dict[str, Any]] = {}
    for name in planes_requested:
        if name in ("sci", "err", "dq"):
            continue
        if name in KNOWN_PLANES:
            mkey, extname, kind = KNOWN_PLANES[name]
        else:
            mkey, extname, kind = name, name.upper(), "float"
        if mkey in model:
            extra_planes[name] = {
                "model_key": mkey,
                "extname": extname,
                "kind": kind,
                "data": _slice_plane(np.asarray(model[mkey]), region, kind),
            }

    out: dict[str, Any] = {
        "region": region,
        "geometry": geometry,
        "data": sci_arr,
        "err": err_arr,
        "dq": dq_arr,
        "extra_planes": extra_planes,
        "planes_requested": planes_requested,
        "planes_available": planes_available,
    }
    out["wcs_fit"] = fit_fits_wcs(
        gwcs_obj,
        region,
        sip_degree=sip_degree,
        threshold_mas=threshold_mas,
        n_fit=n_fit,
        n_eval=n_eval,
        eval_offset=eval_offset,
        fit_region=fit_region,
        full_shape=shape,
        inv_threshold_mas=inv_threshold_mas,
        target_rms_mas=target_rms_mas,
    )
    if include_native_gwcs:
        out["native_gwcs"] = slice_gwcs(gwcs_obj, region)
    else:
        out["native_gwcs"] = None
    return out
