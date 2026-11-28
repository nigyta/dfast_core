# coding: UTF8
"""Pinned reference sources shared by dfast_file_downloader.py and the update check."""
from dfc.utils.reference_sources import NCBIFAM_RELEASE, PLASMIDFINDER_EXTRA_DATABASES, figshare_file_id


def test_pins_and_figshare_ids():
    assert NCBIFAM_RELEASE == "20.0"
    assert [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [
        "PseudomonasRepDB_v1.1.fsa", "WHRepDB_v1.1.fsa", "AcinetobacterPlasmidTyping_v3.fsa"]
    assert [d["figshare_article"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [26778175, 31883887, 30426412]
    assert figshare_file_id("https://ndownloader.figshare.com/files/69670398") == 69670398


# ---- DFAST protein references: the DFAST server first, the GitHub mirror when it is unreachable ----

import hashlib
import os
import urllib.error

import pytest

from dfc.utils import reference_sources
from dfc.utils.reference_sources import DFAST_MIRROR_URL, DFAST_SERVER_URL, fetch_dfast_reference

DATA = b"## [version=1.2.1] [dbname=DFAST-default]\n"
SUMS = "{}  DFAST-default.ref.gz\n".format(hashlib.sha256(DATA).hexdigest()).encode()


def _fake_download(available):
    """_download stand-in: url -> bytes for URLs in `available`, URLError for the others; records the URLs."""
    calls = []

    def download(url, path, timeout=60):
        calls.append(url)
        if url not in available:
            raise urllib.error.URLError("unreachable")
        with open(path, "wb") as f:
            f.write(available[url])
    return download, calls


def test_server_is_used_when_reachable(tmp_path, monkeypatch):
    download, calls = _fake_download({DFAST_SERVER_URL + "DFAST-default.ref.gz": DATA})
    monkeypatch.setattr(reference_sources, "_download", download)
    path = fetch_dfast_reference("DFAST-default.ref.gz", str(tmp_path))
    assert open(path, "rb").read() == DATA
    assert calls == [DFAST_SERVER_URL + "DFAST-default.ref.gz"]


def test_mirror_is_used_when_the_server_is_down(tmp_path, monkeypatch):
    download, calls = _fake_download({DFAST_MIRROR_URL + "DFAST-default.ref.gz": DATA,
                                      DFAST_MIRROR_URL + "SHA256SUMS": SUMS})
    monkeypatch.setattr(reference_sources, "_download", download)
    path = fetch_dfast_reference("DFAST-default.ref.gz", str(tmp_path))
    assert open(path, "rb").read() == DATA
    assert calls[0] == DFAST_SERVER_URL + "DFAST-default.ref.gz"
    assert DFAST_MIRROR_URL + "DFAST-default.ref.gz" in calls
    assert sorted(os.listdir(str(tmp_path))) == ["DFAST-default.ref.gz"]   # no checksum or partial file left


def test_mirror_file_with_a_wrong_checksum_is_rejected(tmp_path, monkeypatch):
    download, calls = _fake_download({DFAST_MIRROR_URL + "DFAST-default.ref.gz": b"broken",
                                      DFAST_MIRROR_URL + "SHA256SUMS": SUMS})
    monkeypatch.setattr(reference_sources, "_download", download)
    with pytest.raises(ValueError, match="checksum"):
        fetch_dfast_reference("DFAST-default.ref.gz", str(tmp_path))
    assert os.listdir(str(tmp_path)) == []


def test_both_unreachable_raises(tmp_path, monkeypatch):
    download, calls = _fake_download({})
    monkeypatch.setattr(reference_sources, "_download", download)
    with pytest.raises(OSError):
        fetch_dfast_reference("DFAST-default.ref.gz", str(tmp_path))
    assert os.listdir(str(tmp_path)) == []
