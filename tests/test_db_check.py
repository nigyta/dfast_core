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


# ---- Task 3: VFDB, PlasmidFinder, MobileElementFinder, DefenseFinder models ----

import datetime
import urllib.error as _urlerror

from dfc.utils.db_check import (check_casfinder, check_defensefinder, check_mefinder, check_plasmidfinder_db,
                                check_plasmidfinder_extra, check_vfdb, git_local_head, vfdb_source_version)
from dfc.utils.reference_sources import PLASMIDFINDER_EXTRA_DATABASES, figshare_file_id


def test_vfdb_source_date_newer_is_outdated(tmp_path, monkeypatch):
    _write(tmp_path, "vfdb/VFDB.version", "2026-10-04 (latest)")
    monkeypatch.setattr(db_check, "http_last_modified", lambda url, **kw: datetime.date(2026, 11, 10))
    status = check_vfdb(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("2026-10-04 (latest)", "2026-11-10", OUTDATED)
    assert status.command == "dfast_file_downloader.py --modules vf"


def test_vfdb_source_date_older_is_up_to_date(tmp_path, monkeypatch):
    _write(tmp_path, "vfdb/VFDB.version", "2026-10-04 (latest)")
    monkeypatch.setattr(db_check, "http_last_modified", lambda url, **kw: datetime.date(2026, 9, 1))
    assert check_vfdb(str(tmp_path)).status == UP_TO_DATE


def test_vfdb_source_newer_by_less_than_30_days_is_up_to_date(tmp_path, monkeypatch):
    # VFDB has no versions; the file date can move often, so small differences must not mail every week
    _write(tmp_path, "vfdb/VFDB.version", "2026-10-04 (latest)")
    monkeypatch.setattr(db_check, "http_last_modified", lambda url, **kw: datetime.date(2026, 11, 2))
    status = check_vfdb(str(tmp_path))
    assert status.status == UP_TO_DATE
    assert "2026-11-02" in status.latest


def test_vfdb_no_source_date_is_unknown(tmp_path, monkeypatch):
    _write(tmp_path, "vfdb/VFDB.version", "2026-10-04 (latest)")
    monkeypatch.setattr(db_check, "http_last_modified", lambda url, **kw: None)
    assert check_vfdb(str(tmp_path)).status == UNKNOWN


def test_vfdb_source_version_label(monkeypatch):
    monkeypatch.setattr(db_check, "http_last_modified", lambda url, **kw: datetime.date(2026, 11, 1))
    assert vfdb_source_version() == "2026-11-01 (source date)"

    def fail(url, **kw):
        raise _urlerror.URLError("down")
    monkeypatch.setattr(db_check, "http_last_modified", fail)
    assert vfdb_source_version() is None


def test_plasmidfinder_db_commit_differs(tmp_path, monkeypatch):
    os.makedirs(os.path.join(str(tmp_path), "plasmidfinder_db", ".git"))
    monkeypatch.setattr(db_check, "git_local_head", lambda path: "07648fddc4c6cf0330c9fc041dd6f52b4a69f8d6")
    monkeypatch.setattr(db_check, "git_remote_head", lambda url, **kw: "abcdef0123456789abcdef0123456789abcdef01")
    status = check_plasmidfinder_db(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("07648fd", "abcdef0", OUTDATED)
    assert status.command == "dfast_file_downloader.py --modules plasmid"


def test_git_local_head_ignores_ownership(tmp_path, monkeypatch):
    calls = []

    def fake_git(args, timeout=30):
        calls.append(args)
        return "07648fddc4c6\n"
    monkeypatch.setattr(db_check, "_git", fake_git)
    assert git_local_head(str(tmp_path)) == "07648fddc4c6"
    assert calls[0][:2] == ["-c", "safe.directory=*"]


def _pf_root(tmp_path, filenames):
    os.makedirs(os.path.join(str(tmp_path), "plasmidfinder_db"), exist_ok=True)
    for name in filenames:
        _write(tmp_path, "plasmidfinder_db/" + name, ">x\nACGT\n")


def _figshare(article_files):
    """fetch_json stand-in: article id -> list of current file ids."""
    def fetch(url, **kw):
        article = int(url.rstrip("/").rsplit("/", 1)[1])
        return {"files": [{"id": i} for i in article_files[article]]}
    return fetch


PINNED = {d["figshare_article"]: [figshare_file_id(d["url"])] for d in PLASMIDFINDER_EXTRA_DATABASES}


def test_plasmidfinder_extra_missing_pinned_file_is_outdated(tmp_path, monkeypatch):
    _pf_root(tmp_path, ["PseudomonasRepDB_v1.0.fsa", "WHRepDB_v1.1.fsa", "AcinetobacterPlasmidTyping_v3.fsa"])
    monkeypatch.setattr(db_check, "fetch_json", _figshare(PINNED))
    status = check_plasmidfinder_extra(str(tmp_path))
    assert status.status == OUTDATED
    assert "PseudomonasRepDB_v1.1.fsa" in status.note


def test_plasmidfinder_extra_new_figshare_file_is_new_release(tmp_path, monkeypatch):
    _pf_root(tmp_path, [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES])
    newer = dict(PINNED)
    newer[31883887] = [99999999]
    monkeypatch.setattr(db_check, "fetch_json", _figshare(newer))
    status = check_plasmidfinder_extra(str(tmp_path))
    assert status.status == NEW_RELEASE
    assert "WHRepDB" in status.note and "needs a DFAST update" in status.note


def test_plasmidfinder_extra_current(tmp_path, monkeypatch):
    _pf_root(tmp_path, [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES])
    monkeypatch.setattr(db_check, "fetch_json", _figshare(PINNED))
    assert check_plasmidfinder_extra(str(tmp_path)).status == UP_TO_DATE


def test_mefinder_without_version_file_is_unknown(tmp_path, monkeypatch):
    _write(tmp_path, "mefinder_db/mge_records.nin")
    monkeypatch.setattr(db_check, "git_remote_tags", lambda url, **kw: ["v1.0.3", "v1.1.2"])
    status = check_mefinder(str(tmp_path))
    assert (status.local, status.latest, status.status) == (None, "1.1.2", UNKNOWN)


def test_mefinder_outdated(tmp_path, monkeypatch):
    _write(tmp_path, "mefinder_db/mge_records.nin")
    _write(tmp_path, "mefinder_db/mefinder.version", "1.0.3\n")
    monkeypatch.setattr(db_check, "git_remote_tags", lambda url, **kw: ["v1.0.3", "v1.1.2"])
    status = check_mefinder(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("1.0.3", "1.1.2", OUTDATED)
    assert status.command == "upgrade MobileElementFinder, then dfast_file_downloader.py --modules mge"


def _models(tmp_path, folder, version):
    _write(tmp_path, "defense_finder_models/{}/metadata.yml".format(folder),
           "---\nmaintainer:\n  name: x\nvers: {}\n".format(version))


def test_defensefinder_up_to_date(tmp_path, monkeypatch):
    _models(tmp_path, "defense-finder-models", "3.1.0")
    monkeypatch.setattr(db_check, "github_tags", lambda repo, **kw: ["3.1.0", "3.0.0", "2.0.2"])
    status = check_defensefinder(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("3.1.0", "3.1.0", UP_TO_DATE)
    assert status.command == "dfast_file_downloader.py --modules defense"


def test_defensefinder_github_403_is_unreachable(tmp_path, monkeypatch):
    _models(tmp_path, "defense-finder-models", "3.1.0")

    def rate_limited(repo, **kw):
        raise _urlerror.HTTPError("https://api.github.com", 403, "rate limit exceeded", {}, None)
    monkeypatch.setattr(db_check, "github_tags", rate_limited)
    status = check_defensefinder(str(tmp_path))
    assert (status.local, status.status) == ("3.1.0", UNREACHABLE)


def test_casfinder_newer_on_github_than_the_defensefinder_pin_is_up_to_date(tmp_path, monkeypatch):
    # defense-finder 3.0.0 installs CasFinder==3.1.0, so 3.1.1 on GitHub cannot be installed with --modules defense
    _models(tmp_path, "CasFinder", "3.1.0")
    monkeypatch.setattr(db_check, "defensefinder_casfinder_pin", lambda: "3.1.0")
    monkeypatch.setattr(db_check, "github_tags", _no_network)
    status = check_casfinder(str(tmp_path))
    assert (status.local, status.latest, status.status) == ("3.1.0", "3.1.0", UP_TO_DATE)
    assert "defense-finder" in status.note


def test_casfinder_older_than_the_pin_is_outdated(tmp_path, monkeypatch):
    _models(tmp_path, "CasFinder", "3.0.0")
    monkeypatch.setattr(db_check, "defensefinder_casfinder_pin", lambda: "3.1.0")
    assert check_casfinder(str(tmp_path)).status == OUTDATED


def test_casfinder_without_defensefinder_is_unknown(tmp_path, monkeypatch):
    _models(tmp_path, "CasFinder", "3.1.0")
    monkeypatch.setattr(db_check, "defensefinder_casfinder_pin", lambda: None)
    assert check_casfinder(str(tmp_path)).status == UNKNOWN


class _Headers(dict):
    def get_content_type(self):
        return self.get("Content-Type", "text/plain").split(";")[0]


class _Response:
    def __init__(self, headers):
        self.headers = _Headers(headers)

    def __enter__(self):
        return self

    def __exit__(self, *exc):
        return False


def test_vfdb_html_page_is_unreachable_not_a_newer_file(tmp_path, monkeypatch):
    # The bot check in front of VFDB answers with an HTML page that has its own Last-Modified date
    _write(tmp_path, "vfdb/VFDB.version", "2026-10-04 (latest)")
    monkeypatch.setattr(db_check, "_open", lambda url, **kw: _Response(
        {"Content-Type": "text/html", "Last-Modified": "Wed, 02 Dec 2026 06:24:47 GMT"}))
    status = check_vfdb(str(tmp_path))
    assert status.status == UNREACHABLE and "HTML" in status.note
    assert vfdb_source_version() is None
