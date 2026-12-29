"""Shared, validated reader for Roman WFI ASDF datamodels.

Both the inspection and the cutout code need the same safety checks: the file
must exist, parse as ASDF, and describe a Roman WFI product with science data
and, when astrometry is needed, a GWCS solution. Centralizing those checks
keeps error reporting consistent and avoids silently treating an unrelated
ASDF file as Roman data.
"""

from __future__ import annotations

import hashlib
import os
from contextlib import contextmanager

import numpy as np

from .errors import CorruptFileError, NotRomanWFIError, RomancodexError


def sha256_file(path: str, chunk_size: int = 8 * 1024 * 1024) -> str:
    """Compute the SHA256 hex digest of a file by streaming it in chunks.

    Streaming keeps memory flat even for Roman mosaics of several hundred MB.
    The digest is the provenance fingerprint stored in manifests.
    """
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        # Read fixed-size blocks until the end of the file.
        for block in iter(lambda: handle.read(chunk_size), b""):
            digest.update(block)
    return digest.hexdigest()


def md5_and_sha256_file(path: str, chunk_size: int = 8 * 1024 * 1024) -> tuple[str, str]:
    """Compute both MD5 and SHA256 hex digests in a single streaming pass.

    MD5 is used only to compare against MAST HTTP ETag headers when MAST sends
    a single-part 32-hex-character ETag; SHA256 remains the primary provenance
    digest stored in manifests and FITS headers.
    """
    h_md5 = hashlib.md5()
    h_sha = hashlib.sha256()
    with open(path, "rb") as handle:
        while True:
            chunk = handle.read(chunk_size)
            if not chunk:
                break
            h_md5.update(chunk)
            h_sha.update(chunk)
    return h_md5.hexdigest(), h_sha.hexdigest()


def looks_like_asdf(path: str) -> bool:
    """Check the ASDF magic bytes before handing the file to the parser.

    A cheap pre-check gives a clear error for truncated downloads or unrelated
    files, instead of a long parser traceback.
    """
    try:
        with open(path, "rb") as handle:
            return handle.read(5) == b"#ASDF"
    except OSError:
        return False


@contextmanager
def open_wfi_model(path: str, require_wcs: bool = False):
    """Open a Roman WFI ASDF file with roman_datamodels and validate it.

    Parameters
    ----------
    path:
        Local path to the ASDF file.
    require_wcs:
        If True, also require meta.wcs (needed for cutouts and exports).

    Yields
    ------
    datamodel
        An open roman_datamodels model (for example ImageModel for L2
        calibrated exposures or MosaicModel for L3 coadds).

    Raises
    ------
    RomancodexError
        If the file is missing or has no GWCS when one is required.
    CorruptFileError
        If the file is not ASDF or cannot be parsed.
    NotRomanWFIError
        If the file parses but is not a Roman WFI image product.
    """
    if not os.path.isfile(path):
        raise RomancodexError("file_not_found", path=path)
    if not looks_like_asdf(path):
        raise CorruptFileError("corrupt_file", path=path, reason="missing #ASDF header")

    # Import here so that importing romancodex stays light and dependency
    # problems surface only when a file is actually read.
    import roman_datamodels as rdm

    try:
        model = rdm.open(path)
    except Exception as exc:  # parser errors vary (ValueError, OSError, ASDF errors)
        # roman_datamodels raises ValueError("... is not a roman file ...") for a
        # well-formed ASDF file that is not a Roman product. That is a different
        # failure from a corrupt file, so it gets its own message.
        if "not a roman file" in str(exc).lower():
            raise NotRomanWFIError(
                "not_roman_wfi", path=path, reason="ASDF file is not a Roman product"
            ) from exc
        raise CorruptFileError(
            "corrupt_file", path=path, reason=f"{type(exc).__name__}: {exc}"
        ) from exc

    try:
        # roman_datamodels may return a plain tree for files it does not
        # recognize as Roman datamodels; those lack the Roman metadata.
        meta = getattr(model, "meta", None)
        if meta is None:
            raise NotRomanWFIError("not_roman_wfi", path=path, reason="no meta tree")
        telescope = str(meta.get("telescope", "")).upper()
        instrument = meta.get("instrument", {}) or {}
        instrument_name = str(instrument.get("name", "")).upper()
        if telescope != "ROMAN":
            raise NotRomanWFIError(
                "not_roman_wfi", path=path, reason=f"telescope={telescope or 'missing'}"
            )
        if instrument_name != "WFI":
            raise NotRomanWFIError(
                "not_roman_wfi", path=path, reason=f"instrument={instrument_name or 'missing'}"
            )
        if "data" not in model:
            raise NotRomanWFIError("not_roman_wfi", path=path, reason="no science array")
        data = model["data"]
        if getattr(data, "ndim", 0) != 2:
            raise NotRomanWFIError(
                "not_roman_wfi", path=path, reason="science array is not 2-D"
            )
        if require_wcs and meta.get("wcs", None) is None:
            raise RomancodexError("missing_wcs", path=path)
        yield model
    finally:
        # Always release the file handle, even when validation fails.
        close = getattr(model, "close", None)
        if callable(close):
            close()


def as_float_array(array) -> np.ndarray:
    """Return an array as a native-endian floating array without changing values.

    Roman stores the science data as float32 and the error array as float16.
    Promoting float16 to float32 is exact, because every float16 value is
    representable in float32, and float32 is a native FITS type.
    """
    arr = np.asarray(array)
    if arr.dtype.kind != "f" or arr.dtype.itemsize < 4:
        # float16 to float32 is lossless; other unexpected types are promoted too.
        arr = arr.astype(np.float32)
    # Return native byte order so NumPy operations are fast; astropy handles
    # the big-endian byte order required on disk by FITS.
    return np.asarray(arr, dtype=arr.dtype.newbyteorder("="))
