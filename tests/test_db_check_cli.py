# coding: UTF8
"""dfast_file_downloader.py --check_update (run as a subprocess: the downloader dispatches on argv at import time)."""
import os
import subprocess
import sys

SCRIPT = os.path.join(os.path.dirname(__file__), "..", "scripts", "dfast_file_downloader.py")
# A proxy that refuses connections: every source query fails fast instead of reaching the network.
NO_NETWORK = {"HTTP_PROXY": "http://127.0.0.1:9", "HTTPS_PROXY": "http://127.0.0.1:9",
              "http_proxy": "http://127.0.0.1:9", "https_proxy": "http://127.0.0.1:9", "GIT_TERMINAL_PROMPT": "0"}


def run(*args, env=None):
    return subprocess.run([sys.executable, SCRIPT, *args], capture_output=True, text=True,
                          env=dict(os.environ, **(env or {})), timeout=600)


def _snapshot(root):
    return sorted((os.path.relpath(os.path.join(d, f), root), os.path.getmtime(os.path.join(d, f)))
                  for d, _, files in os.walk(root) for f in files)


def test_check_update_on_empty_root_is_an_error(tmp_path):
    # an empty or unmounted DB root must not pass silently (the weekly job would never mail)
    r = run("--check_update", "--dbroot", str(tmp_path), env=NO_NETWORK)
    assert r.returncode == 2, r.stdout + r.stderr
    rows = [line for line in r.stdout.splitlines() if "not installed" in line]
    assert len(rows) == 10
    assert "No reference DB found" in r.stderr
    assert os.listdir(str(tmp_path)) == []


def test_check_update_on_missing_root_is_an_error(tmp_path):
    r = run("--check_update", "--dbroot", str(tmp_path / "missing"), env=NO_NETWORK)
    assert r.returncode == 2
    assert "is not a directory" in r.stderr
    assert not (tmp_path / "missing").exists()


def test_check_update_leaves_root_untouched(tmp_path):
    root = str(tmp_path)
    files = {"card/CARD.version": "4.0.2\n", "vfdb/VFDB.version": "2026-10-04 (latest)\n",
             "cdd/rpsbproc_data/cdd.info": "cdd version 3.21\n", "hmm/NCBIfam_20.0.LIB": "",
             "rrna/Rfam_15.1_bac.hmm": "", "mefinder_db/mge_records.nin": "",
             "defense_finder_models/CasFinder/metadata.yml": "vers: 3.1.0\n"}
    for rel, text in files.items():
        os.makedirs(os.path.dirname(os.path.join(root, rel)), exist_ok=True)
        with open(os.path.join(root, rel), "w") as f:
            f.write(text)
    before = _snapshot(root)
    r = run("--check_update", "--dbroot", root, env=NO_NETWORK)
    assert r.returncode == 0, r.stdout + r.stderr  # only unreachable/unknown/not installed: nothing to update
    assert "unreachable" in r.stdout
    assert _snapshot(root) == before
