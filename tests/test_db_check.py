# coding: UTF8
"""Reference DB update check (dfc/utils/db_check.py). The network helpers are monkeypatched; no test uses the network."""
import os
import urllib.error

import pytest

from dfc.utils import db_check
from dfc.utils.db_check import (CHECKERS, NEW_RELEASE, NOT_INSTALLED, OUTDATED, UNKNOWN, UNREACHABLE, UP_TO_DATE,
                                DbStatus, check_all, check_card, check_cdd, check_ncbifam, check_rfam, format_table,
                                needs_attention, parse_version)


def _write(root, relpath, text=""):
    path = os.path.join(str(root), relpath)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as f:
        f.write(text)


def _no_network(*args, **kwargs):
    raise AssertionError("the network must not be queried")


def test_parse_version_handles_text_and_numeric_order():
    assert parse_version("cdd version 3.21") == (3, 21)
    assert parse_version("v1.1.2") == (1, 1, 2)
    assert parse_version("2026-10-04 (latest)") == (2026,)
    assert parse_version("no digits") is None
    assert parse_version("9.0") < parse_version("20.0")


def test_cdd_outdated(tmp_path, monkeypatch):
    _write(tmp_path, "cdd/rpsbproc_data/cdd.info", "cdd version 3.21\n62456 models\n")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: "cdd version 3.22\n71136 models\n")
    status = check_cdd(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("cdd version 3.21", "cdd version 3.22", OUTDATED)
    assert status.command == "dfast_file_downloader.py --cdd Cog"


def test_cdd_up_to_date(tmp_path, monkeypatch):
    _write(tmp_path, "cdd/rpsbproc_data/cdd.info", "cdd version 3.22\n")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: "cdd version 3.22\n")
    assert check_cdd(str(tmp_path)).status == UP_TO_DATE


LISTING = '<a href="/">..</a><a href="9.0/">9.0/</a><a href="20.0/">20.0/</a><a href="21.0/">21.0/</a>'


def test_ncbifam_new_release(tmp_path, monkeypatch):
    _write(tmp_path, "hmm/NCBIfam_20.0.LIB")
    _write(tmp_path, "hmm/NCBIfam_20.0_TIGR.LIB")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: LISTING)
    status = check_ncbifam(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("20.0", "21.0", NEW_RELEASE)
    assert "needs a DFAST update" in status.note


def test_ncbifam_older_than_pinned_is_outdated(tmp_path, monkeypatch):
    _write(tmp_path, "hmm/NCBIfam_19.0.LIB")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: LISTING)
    assert check_ncbifam(str(tmp_path)).status == OUTDATED


def test_ncbifam_pinned_and_latest_is_up_to_date(tmp_path, monkeypatch):
    _write(tmp_path, "hmm/NCBIfam_20.0.LIB")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: LISTING.replace("21.0", "8.0"))
    assert check_ncbifam(str(tmp_path)).status == UP_TO_DATE


def test_rfam_barrnap_only_is_not_installed(tmp_path, monkeypatch):
    _write(tmp_path, "rrna/barrnap_0.9_bac.hmm")
    monkeypatch.setattr(db_check, "fetch_text", _no_network)
    assert check_rfam(str(tmp_path)).status == NOT_INSTALLED


def test_rfam_current_release(tmp_path, monkeypatch):
    _write(tmp_path, "rrna/Rfam_15.1_bac.hmm")
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: "Rfam README\n\nRelease 15.1\n")
    status = check_rfam(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("15.1", "15.1", UP_TO_DATE)
    assert status.command == "dfast_file_downloader.py --rrna rfam"


def test_card_outdated_takes_the_highest_version(tmp_path, monkeypatch):
    _write(tmp_path, "card/CARD.version", "4.0.1")
    page = "broadstreet-v3.2.9.tar.bz2 broadstreet-v4.0.2.tar.bz2 broadstreet-v4.0.1.tar.bz2"
    monkeypatch.setattr(db_check, "fetch_text", lambda url, **kw: page)
    status = check_card(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("4.0.1", "4.0.2", OUTDATED)
    assert status.command == "dfast_file_downloader.py --modules amr"


def test_card_unreachable_keeps_local(tmp_path, monkeypatch):
    _write(tmp_path, "card/CARD.version", "4.0.2\n")

    def fail(url, **kw):
        raise urllib.error.URLError("timed out")
    monkeypatch.setattr(db_check, "fetch_text", fail)
    status = check_card(str(tmp_path))
    assert (status.local, status.status) == ("4.0.2", UNREACHABLE)
    assert "timed out" in status.note


def test_check_all_on_empty_root_is_not_installed_without_network(tmp_path, monkeypatch):
    for helper in ("fetch_text", "fetch_json", "http_last_modified", "git_remote_head", "git_remote_tags", "github_tags"):
        monkeypatch.setattr(db_check, helper, _no_network)
    statuses = check_all(str(tmp_path))
    assert len(statuses) == len(CHECKERS)
    assert {s.status for s in statuses} == {NOT_INSTALLED}
    assert not needs_attention(statuses)


def test_check_all_survives_a_crashing_checker(tmp_path, monkeypatch):
    def crash(db_root):
        raise RuntimeError("boom")
    crash.db_name = "Crashing DB"
    monkeypatch.setattr(db_check, "CHECKERS", [crash] + list(db_check.CHECKERS))
    statuses = check_all(str(tmp_path))
    assert len(statuses) == len(db_check.CHECKERS)
    assert (statuses[0].name, statuses[0].status) == ("Crashing DB", UNKNOWN)
    assert "boom" in statuses[0].note


def test_needs_attention_and_table():
    up = DbStatus("CARD", "4.0.2", "4.0.2", UP_TO_DATE, "dfast_file_downloader.py --modules amr")
    old = DbStatus("CDD", "cdd version 3.21", "cdd version 3.22", OUTDATED, "dfast_file_downloader.py --cdd Cog")
    new = DbStatus("Rfam", "15.1", "16.0", NEW_RELEASE, "dfast_file_downloader.py --rrna rfam", "needs a DFAST update")
    off = DbStatus("VFDB", "2026-10-04", None, UNREACHABLE, "dfast_file_downloader.py --modules vf")
    assert not needs_attention([up, off])
    assert needs_attention([up, old])
    assert needs_attention([new])
    table = format_table("/data/db", [up, old, new, off])
    for text in ("/data/db", "CARD", "CDD", "Rfam", "VFDB", OUTDATED, NEW_RELEASE, UNREACHABLE,
                 "dfast_file_downloader.py --cdd Cog", "needs a DFAST update"):
        assert text in table
