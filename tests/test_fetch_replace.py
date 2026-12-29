"""Unit tests for saving downloaded products when the destination is locked.

All files here are small artificial unit fixtures; no network access or real
MAST data is needed.
"""

from __future__ import annotations

import io
import os
import urllib.request

import pytest

from romancodex import fetch as fetch_mod
from romancodex.errors import RomancodexError


class _FakeResponse(io.BytesIO):
    """Unit fixture mimicking an HTTP response with an ASDF header."""

    def __init__(self, data: bytes):
        # BytesIO supports reading blocks and use as a context manager.
        super().__init__(data)
        # No remote integrity headers are needed for these local rename tests.
        self.headers = {}


@pytest.fixture
def fake_download(monkeypatch, tmp_path):
    """Prepare a fake download and replace retry pauses with recorded waits."""
    content = b"#ASDF 1.0.0\nunit fixture\n"
    downloads = []  # Count network requests to ensure retries do not redownload.
    waits = []  # Record requested pauses so the tests run instantly.

    def _urlopen(url, timeout=300):
        # Return a fresh response for every request.
        downloads.append(url)
        return _FakeResponse(content)

    # Patch the standard library call that download_product imports locally.
    monkeypatch.setattr(urllib.request, "urlopen", _urlopen)
    # Both retry loops in fetch.py use this module's time reference.
    monkeypatch.setattr(fetch_mod.time, "sleep", lambda seconds: waits.append(seconds))

    # An existing invalid destination forces download_product to fetch again,
    # and lets the failure test verify that the old file is preserved.
    destination = tmp_path / "locked_cal.asdf"
    destination.write_bytes(b"previous content")
    return {
        "content": content,
        "downloads": downloads,
        "waits": waits,
        "destination": destination,
        "temporary": tmp_path / "locked_cal.asdf.part",
    }


def test_download_replace_succeeds_after_transient_permission_errors(monkeypatch, tmp_path, fake_download):
    """Unit fixture: two PermissionErrors followed by a successful replacement."""
    real_replace = os.replace  # Keep the real function to complete the third attempt.
    calls = []

    def _replace(src, dst):
        # Simulate a short Windows lock on the first two attempts.
        calls.append((src, dst))
        if len(calls) <= 2:
            raise PermissionError(13, "Access denied")
        return real_replace(src, dst)

    monkeypatch.setattr(fetch_mod.os, "replace", _replace)
    result = fetch_mod.download_product("mast:ROMAN/product/locked_cal.asdf", str(tmp_path))

    # The third attempt saves the new content and removes the temporary name.
    assert len(calls) == 3
    assert fake_download["destination"].read_bytes() == fake_download["content"]
    assert not fake_download["temporary"].exists()
    assert result["from_cache"] is False
    # Only the rename is retried: one download and two short pauses.
    assert len(fake_download["downloads"]) == 1
    assert len(fake_download["waits"]) == 2


def test_download_replace_persistent_permission_error(monkeypatch, tmp_path, fake_download):
    """Unit fixture: a permanently locked destination gives a clear error."""
    calls = []

    def _replace(src, dst):
        # Simulate another program keeping the destination open throughout.
        calls.append((src, dst))
        raise PermissionError(13, "Access denied")

    monkeypatch.setattr(fetch_mod.os, "replace", _replace)
    with pytest.raises(RomancodexError) as exc_info:
        fetch_mod.download_product("mast:ROMAN/product/locked_cal.asdf", str(tmp_path))

    err = exc_info.value
    # The user sees the file-lock explanation in both supported languages,
    # not a generic MAST network error.
    assert err.key == "destination_in_use"
    assert "destination file is in use by another program" in str(err)
    assert "está en uso por otro programa" in err.localized("es")
    assert str(fake_download["destination"]) in str(err)
    assert isinstance(err.__cause__, PermissionError)

    # Stop after three attempts without downloading the product again.
    assert len(calls) == 3
    assert len(fake_download["downloads"]) == 1
    assert len(fake_download["waits"]) == 2
    # The temporary download is removed and the previous destination remains.
    assert not fake_download["temporary"].exists()
    assert fake_download["destination"].read_bytes() == b"previous content"
