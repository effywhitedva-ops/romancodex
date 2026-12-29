"""Public MAST search and cached download of real Roman WFI ASDF products.

Only public, anonymous MAST services are used (through astroquery.mast), so no
private credentials are needed or read.

Backends
--------
* 'missions' (default in v0.2): uses astroquery.mast.MastMissions(mission='roman_wfi'),
  which is the mission-specific service recommended by MAST for Roman WFI. It
  exposes Roman-native columns (program, detector, optical_element,
  productLevel, calibration_software_version, crds_context_used) and exact
  product byte sizes. If MastMissions is unavailable or raises an error,
  romancodex falls back gracefully to 'observations' and records the backend
  actually used in the returned metadata.
* 'observations': uses astroquery.mast.Observations.query_criteria (the
  v0.1 backend), kept as an explicit option and automatic fallback.

Integrity verification
----------------------
Neither MastMissions nor Observations currently publishes a SHA256 or MD5
checksum column in Roman WFI product metadata. romancodex records that honestly
as "not provided". When downloading over HTTP, MAST sends Content-Length
and an ETag header; for single-part objects that ETag is a 32-character
hexadecimal MD5. romancodex verifies the downloaded byte size against MAST
metadata and Content-Length, compares a 32-hex ETag against the local MD5,
and always computes the local SHA256 digest for provenance.
"""

from __future__ import annotations

import datetime as _dt
import os
import re
import time
from typing import Any

from .asdf_io import looks_like_asdf, md5_and_sha256_file, sha256_file
from .errors import DestinationFileInUseError, RomancodexError

# MAST calibration levels for Roman: 2 = calibrated exposure (_cal.asdf),
# 3 = combined product such as a coadd (_coadd.asdf).
LEVEL_TO_CALIB = {"L2": 2, "L3": 3}

# Science product file suffixes accepted for each level. Auxiliary products
# (segmentation maps, WCS files, previews) are intentionally excluded.
LEVEL_SUFFIX = {"L2": "_cal.asdf", "L3": "_coadd.asdf"}

MAST_DOWNLOAD_URL = "https://mast.stsci.edu/api/v0.1/Download/file?uri="

VALID_BACKENDS = ("missions", "observations")

# Pattern matching a single-part 32-hex-character MD5 ETag (quoted or unquoted).
_MD5_ETAG_RE = re.compile(r'^"?([0-9a-fA-F]{32})"?$')


def normalize_detector(detector: str | None) -> str | None:
    """Normalize detector names such as "wfi2", "WFI02" or "2" to "WFI02".

    Roman detector names in MAST observation IDs are written as wfi01..wfi18.
    """
    if detector is None:
        return None
    text = str(detector).strip().upper()
    match = re.fullmatch(r"(?:WFI)?\s*0*(\d{1,2})", text)
    if not match:
        raise RomancodexError("bad_detector", detector=detector)
    number = int(match.group(1))
    if not 1 <= number <= 18:
        raise RomancodexError("bad_detector", detector=detector)
    return f"WFI{number:02d}"


def normalize_level(level: str | None) -> str | None:
    """Normalize calibration level labels ("2", "l2", "L2") to "L2" or "L3"."""
    if level is None:
        return None
    text = str(level).strip().upper()
    if text in ("2", "L2"):
        return "L2"
    if text in ("3", "L3"):
        return "L3"
    raise RomancodexError("bad_level", level=level)


def normalize_backend(backend: str | None) -> str:
    """Validate and normalize the MAST query backend name."""
    name = "missions" if backend is None else str(backend).strip().lower()
    if name not in VALID_BACKENDS:
        raise RomancodexError("bad_backend", backend=backend)
    return name


def _retry(func, attempts: int = 4, delay: float = 3.0):
    """Run a MAST request, retrying transient connection failures.

    The public MAST portal occasionally closes a connection without a response.
    Retrying a few times with a short pause makes batch validation reproducible
    without hiding persistent failures, which are re-raised as RomancodexError.
    """
    last = None
    for attempt in range(attempts):
        try:
            return func()
        except DestinationFileInUseError:
            # Local file locks are not network failures and were already
            # retried. Propagate the clear error without downloading again.
            raise
        except Exception as exc:  # network errors of several types
            last = exc
            if attempt < attempts - 1:
                time.sleep(delay * (attempt + 1))
    raise RomancodexError("mast_error", reason=f"{type(last).__name__}: {last}") from last


def _mjd_to_iso(mjd) -> str | None:
    """Convert a Modified Julian Date (MAST t_min) to an ISO UTC date-time string."""
    if mjd is None:
        return None
    try:
        value = float(mjd)
    except (TypeError, ValueError):
        return None
    if value != value:  # NaN
        return None
    # MJD zero is 1858-11-17 00:00:00 UTC.
    epoch = _dt.datetime(1858, 11, 17, tzinfo=_dt.timezone.utc)
    return (epoch + _dt.timedelta(days=value)).replace(tzinfo=None).isoformat(timespec="seconds")


def _clean_cell(value) -> Any:
    """Convert masked or NumPy scalar table cells to plain Python values."""
    if value is None:
        return None
    if hasattr(value, "mask") and bool(getattr(value, "mask", False)):
        return None
    text = str(value)
    if text in ("", "--", "None"):
        return None
    return value


def _derive_fileset_name(filename: str) -> str:
    """Strip the product suffix (_cal.asdf or _coadd.asdf) to get a MastMissions fileSetName."""
    for suffix in ("_cal.asdf", "_coadd.asdf", ".asdf"):
        if filename.endswith(suffix):
            return filename[: -len(suffix)]
    return filename


def _search_via_missions(
    program: str | int | None,
    detector: str | None,
    optical_element: str | None,
    level: str | None,
    limit: int | None,
    filename: str | None,
) -> list[dict[str, Any]]:
    """Query public Roman WFI science products using MastMissions(mission='roman_wfi').

    MastMissions returns dataset rows first, then get_product_list resolves the
    individual ASDF files and their byte sizes. To avoid fetching product lists
    for thousands of datasets when a small limit is requested, datasets are
    resolved in small batches until enough matching science products are found.
    """
    from astroquery.mast import MastMissions

    mm = MastMissions(mission="roman_wfi")
    criteria: dict[str, Any] = {}
    if program is not None:
        criteria["program"] = int(program) if str(program).isdigit() else str(program)
    if detector is not None:
        criteria["detector"] = detector
    if optical_element is not None:
        criteria["optical_element"] = str(optical_element).upper()
    if level is not None:
        criteria["productLevel"] = str(LEVEL_TO_CALIB[level])
    if filename is not None:
        criteria["fileSetName"] = _derive_fileset_name(filename)

    datasets = _retry(lambda: mm.query_criteria(**criteria))
    if len(datasets) == 0:
        return []

    # Index dataset-level metadata by fileSetName so each product inherits
    # program, detector, filter, exposure time, and start time cleanly.
    ds_meta: dict[str, dict[str, Any]] = {}
    for row in datasets:
        fsn = str(row["fileSetName"])
        ds_meta[fsn] = {
            "ArchiveFileID": _clean_cell(row["ArchiveFileID"]) if "ArchiveFileID" in datasets.colnames else None,
            "program": _clean_cell(row["program"]) if "program" in datasets.colnames else None,
            "detector": _clean_cell(row["detector"]) if "detector" in datasets.colnames else None,
            "optical_element": _clean_cell(row["optical_element"]) if "optical_element" in datasets.colnames else None,
            "exposure_start_time": _clean_cell(row["exposure_start_time"]) if "exposure_start_time" in datasets.colnames else None,
            "exposure_time": _clean_cell(row["exposure_time"]) if "exposure_time" in datasets.colnames else None,
            "cal_ver": _clean_cell(row["calibration_software_version"]) if "calibration_software_version" in datasets.colnames else None,
        }

    # Resolve product lists in batches so small limits stay fast.
    results: list[dict[str, Any]] = []
    seen_files: set[str] = set()
    batch_size = max(10, min(50, (limit * 2) if limit else 50))

    for start in range(0, len(datasets), batch_size):
        chunk = datasets[start : start + batch_size]
        prods = _retry(lambda c=chunk: mm.get_product_list(c))
        for prod in prods:
            access = str(_clean_cell(prod["access"]) or "").upper()
            if access != "PUBLIC":
                continue
            fname = str(_clean_cell(prod["filename"]) or "")
            if not fname.endswith(".asdf") or fname in seen_files:
                continue
            if filename is not None and fname != filename:
                continue
            if level is not None and not fname.endswith(LEVEL_SUFFIX[level]):
                continue
            if level is None and not (
                fname.endswith(LEVEL_SUFFIX["L2"]) or fname.endswith(LEVEL_SUFFIX["L3"])
            ):
                continue

            row_level = "L2" if fname.endswith(LEVEL_SUFFIX["L2"]) else "L3"
            det_match = re.search(r"_wfi(\d{2})_", fname.lower())
            row_detector = f"WFI{det_match.group(1)}" if det_match else None
            if detector is not None and row_detector != detector:
                continue

            ds_key = str(_clean_cell(prod["dataset"]) or _derive_fileset_name(fname))
            meta = ds_meta.get(ds_key, {})

            # Prefer jdaviz_uri (mast:ROMAN/product/...) which works directly
            # with the MAST Download/file?uri= endpoint.
            uri = _clean_cell(prod["jdaviz_uri"]) if "jdaviz_uri" in prods.colnames else None
            if uri is None:
                uri = f"mast:ROMAN/product/{fname}"

            size_val = _clean_cell(prod["size"]) if "size" in prods.colnames else None
            size_int = int(size_val) if size_val is not None else None

            start_utc = meta.get("exposure_start_time")
            if start_utc is not None:
                start_utc = str(start_utc).split(".")[0]  # normalize to ISO seconds

            exp_val = meta.get("exposure_time")
            exp_float = float(exp_val) if exp_val is not None else None

            seen_files.add(fname)
            results.append(
                {
                    "obs_id": ds_key,
                    "obsid": None if meta.get("ArchiveFileID") is None else str(meta["ArchiveFileID"]),
                    "program": None if meta.get("program") is None else str(meta["program"]),
                    "detector": row_detector or (None if meta.get("detector") is None else str(meta["detector"])),
                    "optical_element": None if meta.get("optical_element") is None else str(meta["optical_element"]),
                    "calibration_level": row_level,
                    "observation_start_utc": start_utc,
                    "exposure_time_s": exp_float,
                    "data_rights": access,
                    "data_uri": str(uri),
                    "filename": fname,
                    "instrument_name": str(_clean_cell(prod["instrument_name"]) or "WFI"),
                    "mast_size_bytes": size_int,
                    "mast_checksum_metadata": "not provided",
                    "cal_software_version": None if meta.get("cal_ver") is None else str(meta["cal_ver"]),
                    "backend_used": "missions",
                }
            )
            if limit is not None and len(results) >= limit:
                break
        if limit is not None and len(results) >= limit:
            break

    results.sort(key=lambda item: item["filename"])
    return results[:limit] if limit is not None else results


def _search_via_observations(
    program: str | int | None,
    detector: str | None,
    optical_element: str | None,
    level: str | None,
    limit: int | None,
    filename: str | None,
    fallback_reason: str | None = None,
) -> list[dict[str, Any]]:
    """Query public Roman WFI science products using astroquery.mast.Observations."""
    from astroquery.mast import Observations

    # Build the MAST criteria. obs_collection selects Roman; only public data
    # are requested so the search never depends on authorized access.
    criteria: dict[str, Any] = {"obs_collection": "ROMAN", "dataRights": "PUBLIC"}
    if program is not None:
        criteria["proposal_id"] = str(program)
    if optical_element is not None:
        criteria["filters"] = str(optical_element).upper()
    if level is not None:
        criteria["calib_level"] = LEVEL_TO_CALIB[level]

    table = _retry(lambda: Observations.query_criteria(**criteria))

    results: list[dict[str, Any]] = []
    for row in table:
        obs_id = str(row["obs_id"])
        data_url = row["dataURL"]
        if data_url is None or str(data_url) in ("", "--"):
            continue
        fname = str(data_url).rsplit("/", 1)[-1]
        if filename is not None and fname != filename:
            continue
        calib = int(row["calib_level"]) if row["calib_level"] is not None else None
        row_level = {2: "L2", 3: "L3", 1: "L1"}.get(calib, str(calib))
        # Keep only science ASDF products of the requested level.
        if not fname.endswith(".asdf"):
            continue
        if level is not None and not fname.endswith(LEVEL_SUFFIX[level]):
            continue
        if level is None and not (
            fname.endswith(LEVEL_SUFFIX["L2"]) or fname.endswith(LEVEL_SUFFIX["L3"])
        ):
            continue
        # Detector is encoded in the file name as "_wfiNN_".
        det_match = re.search(r"_wfi(\d{2})_", fname.lower())
        row_detector = f"WFI{det_match.group(1)}" if det_match else None
        if detector is not None and row_detector != detector:
            continue
        entry: dict[str, Any] = {
            "obs_id": obs_id,
            "obsid": str(row["obsid"]),
            "program": None if row["proposal_id"] is None else str(row["proposal_id"]),
            "detector": row_detector,
            "optical_element": None if row["filters"] is None else str(row["filters"]),
            "calibration_level": row_level,
            "observation_start_utc": _mjd_to_iso(row["t_min"]),
            "exposure_time_s": None if row["t_exptime"] is None else float(row["t_exptime"]),
            "data_rights": None if row["dataRights"] is None else str(row["dataRights"]),
            "data_uri": str(data_url),
            "filename": fname,
            "instrument_name": None if row["instrument_name"] is None else str(row["instrument_name"]),
            "mast_size_bytes": None,
            "mast_checksum_metadata": "not provided",
            "backend_used": "observations",
        }
        if fallback_reason is not None:
            entry["fallback_reason"] = fallback_reason
        results.append(entry)

    # Sort deterministically by filename so repeated queries return the same
    # order.
    results.sort(key=lambda item: item["filename"])
    if limit is not None:
        results = results[:limit]
    return results


def search_products(
    program: str | int | None = None,
    detector: str | None = None,
    optical_element: str | None = None,
    level: str | None = None,
    limit: int | None = None,
    backend: str = "missions",
    filename: str | None = None,
) -> list[dict[str, Any]]:
    """Search public Roman WFI observations on MAST and return matching products.

    Parameters
    ----------
    program:
        Roman program (proposal) identifier, for example 1006.
    detector:
        WFI detector, WFI01 to WFI18.
    optical_element:
        Filter or other optical element, for example F106 or F158.
    level:
        Calibration level, L2 or L3.
    limit:
        Maximum number of products to return (after filtering).
    backend:
        'missions' (default, uses MastMissions(mission='roman_wfi') with
        graceful fallback to Observations if unavailable) or 'observations'.
    filename:
        Optional exact product filename to match.

    Returns
    -------
    list of dict
        One entry per product including backend_used, mast_size_bytes,
        and mast_checksum_metadata.
    """
    detector = normalize_detector(detector)
    level = normalize_level(level)
    backend = normalize_backend(backend)

    if backend == "observations":
        return _search_via_observations(program, detector, optical_element, level, limit, filename)

    # Default backend: MastMissions, falling back gracefully to Observations
    # if MastMissions is unavailable or fails for the query.
    try:
        results = _search_via_missions(program, detector, optical_element, level, limit, filename)
        if results:
            return results
        # If MastMissions returned empty for a valid query, check Observations
        # as a fallback in case the mission table lags behind the portal.
        fallback_results = _search_via_observations(
            program,
            detector,
            optical_element,
            level,
            limit,
            filename,
            fallback_reason="MastMissions returned no matching products; checked Observations",
        )
        return fallback_results
    except Exception as exc:
        reason = f"MastMissions unavailable ({type(exc).__name__}: {exc}); fell back to Observations"
        return _search_via_observations(
            program,
            detector,
            optical_element,
            level,
            limit,
            filename,
            fallback_reason=reason,
        )


def _replace_download(tmp_path: str, path: str, attempts: int = 3, delay: float = 0.2) -> None:
    """Move a completed download into the cache, retrying brief file locks.

    Windows raises PermissionError when another program (a viewer, antivirus
    scanner or indexer) has the destination open. Such locks are often short,
    so a few quick retries usually succeed. If every attempt fails, remove the
    temporary file, leave the existing destination untouched and raise a clear
    error.
    """
    for attempt in range(1, attempts + 1):
        try:
            # os.replace swaps the file in one step when the system allows it.
            os.replace(tmp_path, path)
            return
        except PermissionError as exc:
            if attempt < attempts:
                # Wait a little before trying the rename again; the downloaded
                # bytes stay in tmp_path, so no new download is needed.
                time.sleep(delay)
                continue
            # Final failure: discard the temporary download.
            try:
                os.remove(tmp_path)
            except FileNotFoundError:
                # Already removed; nothing else to clean up.
                pass
            except OSError:
                # Do not hide the main error if cleanup also fails. A leftover
                # .part file is never treated as a cached product and is
                # overwritten by the next download of the same file.
                pass
            raise DestinationFileInUseError(
                "destination_in_use",
                path=path,
                reason=str(exc),
            ) from exc


def _parse_md5_etag(etag: str | None) -> str | None:
    """Extract a 32-hex MD5 string from an HTTP ETag, or return None if opaque/multipart."""
    if not etag:
        return None
    m = _MD5_ETAG_RE.match(etag.strip())
    return m.group(1).lower() if m else None


def download_product(
    data_uri: str,
    cache_dir: str,
    filename: str | None = None,
    expected_size: int | None = None,
    verify_remote_headers: bool = False,
) -> dict[str, Any]:
    """Download one MAST product into cache_dir, reusing a valid cached copy.

    On a fresh download (or when verify_remote_headers=True for a cached file),
    the local byte size is checked against MAST metadata and Content-Length,
    and any single-part 32-hex HTTP ETag is compared against the local MD5.
    A genuine mismatch raises RomancodexError('checksum_mismatch').
    """
    import urllib.parse
    import urllib.request

    os.makedirs(cache_dir, exist_ok=True)
    if not filename:
        filename = data_uri.rsplit("/", 1)[-1]
    path = os.path.join(cache_dir, filename)
    cached = os.path.isfile(path) and looks_like_asdf(path)

    http_headers: dict[str, str] = {}
    url = MAST_DOWNLOAD_URL + urllib.parse.quote(data_uri, safe="")

    if not cached:
        tmp_path = path + ".part"

        def _do_download():
            # Download to a temporary name and rename only after success, so an
            # interrupted download is never mistaken for a cached product.
            with urllib.request.urlopen(url, timeout=300) as response, open(tmp_path, "wb") as out:
                # Capture integrity-relevant response headers while streaming.
                for hdr in ("Content-Length", "ETag", "Content-MD5", "x-amz-checksum-sha256"):
                    val = response.headers.get(hdr)
                    if val is not None:
                        http_headers[hdr] = val
                while True:
                    block = response.read(8 * 1024 * 1024)
                    if not block:
                        break
                    out.write(block)
            # The temporary file is closed here, which Windows requires before
            # renaming it. Retry briefly if the destination is locked.
            _replace_download(tmp_path, path)

        _retry(_do_download)
        if not looks_like_asdf(path):
            raise RomancodexError("download_invalid", path=path)
    elif verify_remote_headers:
        # Optional lightweight HEAD request to compare a cached copy against
        # remote Content-Length and ETag without re-downloading ~200 MB.
        def _do_head():
            req = urllib.request.Request(url, method="HEAD")
            with urllib.request.urlopen(req, timeout=30) as response:
                for hdr in ("Content-Length", "ETag", "Content-MD5", "x-amz-checksum-sha256"):
                    val = response.headers.get(hdr)
                    if val is not None:
                        http_headers[hdr] = val

        try:
            _retry(_do_head, attempts=2, delay=1.0)
        except RomancodexError:
            pass

    local_size = os.path.getsize(path)
    local_md5, local_sha256 = md5_and_sha256_file(path)

    # Determine expected size from MastMissions metadata or HTTP Content-Length.
    remote_len = None
    if "Content-Length" in http_headers:
        try:
            remote_len = int(http_headers["Content-Length"])
        except ValueError:
            remote_len = None
    mast_expected_size = expected_size if expected_size is not None else remote_len
    size_match = None if mast_expected_size is None else (local_size == mast_expected_size)

    raw_etag = http_headers.get("ETag")
    etag_md5 = _parse_md5_etag(raw_etag)
    etag_md5_match = None if etag_md5 is None else (local_md5 == etag_md5)

    # Fail loudly on a genuine size or ETag-MD5 mismatch.
    if size_match is False:
        raise RomancodexError(
            "checksum_mismatch",
            path=path,
            reason=f"size {local_size} bytes != MAST expected {mast_expected_size} bytes",
        )
    if etag_md5_match is False:
        raise RomancodexError(
            "checksum_mismatch",
            path=path,
            reason=f"local MD5 {local_md5} != MAST HTTP ETag {etag_md5}",
        )

    if etag_md5_match is True and size_match is True:
        integrity_status = "verified_size_and_etag_md5"
    elif etag_md5_match is True:
        integrity_status = "verified_etag_md5"
    elif size_match is True:
        integrity_status = "verified_size_only"
    elif cached and not verify_remote_headers:
        integrity_status = "cached_not_rechecked"
    else:
        integrity_status = "not_provided"

    integrity = {
        "local_sha256": local_sha256,
        "local_md5": local_md5,
        "mast_metadata_checksum": "not provided",
        "mast_sha256": http_headers.get("x-amz-checksum-sha256", "not provided"),
        "mast_expected_size_bytes": mast_expected_size,
        "size_match": size_match,
        "http_etag": raw_etag if raw_etag is not None else ("not checked (cached)" if cached and not verify_remote_headers else "not provided"),
        "http_etag_md5_match": etag_md5_match,
        "status": integrity_status,
    }

    return {
        "filename": filename,
        "path": os.path.abspath(path),
        "from_cache": bool(cached),
        "size_bytes": local_size,
        "sha256": local_sha256,
        "retrieved_utc": _dt.datetime.now(_dt.timezone.utc).isoformat(timespec="seconds"),
        "data_uri": data_uri,
        "integrity": integrity,
    }


def fetch(
    program=None,
    detector=None,
    optical_element=None,
    level=None,
    limit: int | None = 10,
    download: bool = False,
    cache_dir: str = "mast_cache",
    filename: str | None = None,
    backend: str = "missions",
    verify_remote_headers: bool = False,
) -> list[dict[str, Any]]:
    """Search MAST and optionally download the matching products.

    If a file name is given, only the product with that exact file name is
    kept. This makes a download reproducible from the file name alone.
    """
    # When a specific file is requested, do not truncate the search before
    # finding it.
    search_limit = None if filename else limit
    products = search_products(
        program,
        detector,
        optical_element,
        level,
        search_limit,
        backend=backend,
        filename=filename,
    )
    if filename:
        products = [p for p in products if p["filename"] == filename]
        if limit is not None:
            products = products[:limit]
    if download:
        for product in products:
            product["download"] = download_product(
                product["data_uri"],
                cache_dir,
                product["filename"],
                expected_size=product.get("mast_size_bytes"),
                verify_remote_headers=verify_remote_headers,
            )
    return products
