# coding: UTF8
"""Pinned reference sources shared by dfast_file_downloader.py and the update check."""
from dfc.utils.reference_sources import NCBIFAM_RELEASE, PLASMIDFINDER_EXTRA_DATABASES, figshare_file_id


def test_pins_and_figshare_ids():
    assert NCBIFAM_RELEASE == "20.0"
    assert [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [
        "PseudomonasRepDB_v1.1.fsa", "WHRepDB_v1.1.fsa", "AcinetobacterPlasmidTyping_v3.fsa"]
    assert [d["figshare_article"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [26778175, 31883887, 30426412]
    assert figshare_file_id("https://ndownloader.figshare.com/files/69670398") == 69670398
