# coding: UTF8
"""VFDB input files: the download may be an HTML page (bot check of the VFDB site), or files from a web browser."""
import gzip
import os
import subprocess
import sys

import pytest

from dfc.models.vfdb import copy_vfdb_fasta

APP_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NT = (">VFG000001(gb|WP_000000001) (abcA) test toxin A [Test toxin (VF0001) - Exotoxin (VFC0001)] [Escherichia coli]\n"
      "ATGAAAGCATAA\n")
PRO = ">VFG000001(gb|WP_000000001) (abcA) test toxin A [Test toxin (VF0001) - Exotoxin (VFC0001)] [Escherichia coli]\nMKA\n"


@pytest.mark.parametrize("gzipped", [True, False])
def test_copy_vfdb_fasta_reads_gzipped_and_plain_files(tmp_path, gzipped):
    src = tmp_path / ("nt.fas.gz" if gzipped else "nt.fas")
    (gzip.open if gzipped else open)(str(src), "wt").write(NT)
    copy_vfdb_fasta(str(src), str(tmp_path / "out.fas"))
    assert (tmp_path / "out.fas").read_text() == NT


def test_copy_vfdb_fasta_rejects_an_html_page(tmp_path):
    src = tmp_path / "VFDB_setB_nt.fas.gz"
    src.write_text("<!DOCTYPE html>\n<html><title>WAF</title></html>\n")
    with pytest.raises(ValueError, match="not a FASTA file"):
        copy_vfdb_fasta(str(src), str(tmp_path / "out.fas"))


def test_vfdb_files_builds_the_database(tmp_path):
    nt, pro = tmp_path / "VFDB_setB_nt.fas.gz", tmp_path / "VFDB_setB_pro.fas"
    gzip.open(str(nt), "wt").write(NT)
    pro.write_text(PRO)
    db_root = tmp_path / "db"
    r = subprocess.run([sys.executable, os.path.join(APP_ROOT, "scripts", "reference_util_for_nucl.py"), "--vfdb",
                        "--vfdb_files", str(nt), str(pro), "--vfdb_update_date", "2026-12-06", "--dbroot", str(db_root)],
                       capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    ref = (db_root / "vfdb" / "VFDB.nucl.ref").read_text()
    assert "VFG000001" in ref and "test toxin A" in ref
    assert not (db_root / "vfdb_temp").exists()


def test_downloader_vfdb_files_implies_modules_vf(tmp_path):
    # dfast_file_downloader.py --vfdb_files passes the files to reference_util_for_nucl.py (issue #69)
    nt, pro = tmp_path / "VFDB_setB_nt.fas.gz", tmp_path / "VFDB_setB_pro.fas.gz"
    gzip.open(str(nt), "wt").write(NT)
    gzip.open(str(pro), "wt").write(PRO)
    db_root = tmp_path / "db"
    r = subprocess.run([sys.executable, os.path.join(APP_ROOT, "scripts", "dfast_file_downloader.py"),
                        "--vfdb_files", str(nt), str(pro), "--dbroot", str(db_root)], capture_output=True, text=True)
    assert r.returncode == 0, r.stdout + r.stderr
    assert "test toxin A" in (db_root / "vfdb" / "VFDB.nucl.ref").read_text()
    assert not (db_root / "card").exists()   # only VFDB


def test_downloader_vfdb_files_missing_file(tmp_path):
    r = subprocess.run([sys.executable, os.path.join(APP_ROOT, "scripts", "dfast_file_downloader.py"),
                        "--vfdb_files", str(tmp_path / "nt.fas.gz"), str(tmp_path / "pro.fas.gz"),
                        "--dbroot", str(tmp_path / "db")], capture_output=True, text=True)
    assert r.returncode != 0 and "file not found" in r.stderr
