"""Shared fixtures for the romancodex test suite.

The scientific tests run on real public Roman WFI ASDF files downloaded from
MAST into data_cache/ (plus the cached real Level 3 mosaic when present).
They are skipped, not replaced by synthetic data, if the files are absent.
Small artificial files are used only for error-handling tests (corrupt input,
non-WFI input, checksum mismatch) and are labeled as unit fixtures.
"""

from __future__ import annotations

import os
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
CACHE = Path(os.environ.get("ROMANCODEX_DATA", ROOT / "data_cache"))

# Real public MAST products used for validation.
FILE_WFI02_F106 = CACHE / "r0100601001001003011_0001_wfi02_f106_cal.asdf"
FILE_WFI13_F062 = CACHE / "r0100601001001002001_0001_wfi13_f062_cal.asdf"
FILE_L3_F158 = Path(
    os.environ.get(
        "ROMANCODEX_L3_DATA",
        "/workspace/roman_capture/data/r01083_p_v03005001004007_083m06x57y60_f158_coadd.asdf",
    )
)


def _require(path: Path) -> Path:
    if not path.is_file():
        pytest.skip(f"real MAST file not available: {path}")
    return path


@pytest.fixture(scope="session")
def real_wfi02_f106() -> Path:
    """Program 1006, detector WFI02, filter F106, L2, observed 2026-11-09."""
    return _require(FILE_WFI02_F106)


@pytest.fixture(scope="session")
def real_wfi13_f062() -> Path:
    """Program 1006, detector WFI13, filter F062, L2, observed 2026-11-09."""
    return _require(FILE_WFI13_F062)


@pytest.fixture(scope="session")
def real_l3_f158() -> Path:
    """Program 1083, filter F158, Level 3 coadd mosaic."""
    return _require(FILE_L3_F158)


@pytest.fixture(scope="session")
def real_files(real_wfi02_f106, real_wfi13_f062):
    """Both primary real Level 2 validation files."""
    return [real_wfi02_f106, real_wfi13_f062]
