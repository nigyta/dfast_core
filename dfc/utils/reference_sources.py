# coding: UTF8
"""Pinned external reference sources, shared by dfast_file_downloader.py and the update check (db_check.py).

Standard library only.
"""

# NCBI HMM collection used by PGAP (TIGR models maintained by NCBI, NCBIFAM, and models derived from PRK clusters).
NCBIFAM_RELEASE = "20.0"

# Extra plasmid replicon databases added to the PlasmidFinder DB. "figshare_article" is the figshare article that
# publishes the file, used to find out whether a newer file has been published.
PLASMIDFINDER_EXTRA_DATABASES = [
    # {
    #     # figshare dataset: https://figshare.com/articles/dataset/repP_database_v1_0/31883911
    #     "url": "https://ndownloader.figshare.com/files/63271042",
    #     "filename": "repP_database_v2.fsa",
    #     "db_prefix": "repP_database_v2",
    #     "name": "repP",
    #     "description": "repP plasmid replicons",
    #     "fix_headers": False,
    # },
    {
        # figshare dataset: https://doi.org/10.6084/m9.figshare.26778175 (v1.1)
        "url": "https://ndownloader.figshare.com/files/69670398",
        "filename": "PseudomonasRepDB_v1.1.fsa",
        "figshare_article": 26778175,
        "db_prefix": "PseudomonasRepDB_v1.1",
        "name": "PseudomonasRepDB",
        "description": "PseudomonasRepDB database v1.1",
        "fix_headers": False,
    },
    {
        # figshare dataset: https://doi.org/10.6084/m9.figshare.31883887 (v1.1)
        "url": "https://ndownloader.figshare.com/files/69662724",
        "filename": "WHRepDB_v1.1.fsa",
        "figshare_article": 31883887,
        "db_prefix": "WHRepDB_v1.1",
        "name": "WHRepDB",
        "description": "WHRepDB database v1.1",
        "fix_headers": False,
    },
    {
        # figshare dataset: https://figshare.com/articles/dataset/AcinetobacterPlasmidTyping_database_v3_0/30426412
        # Github: https://github.com/MehradHamidian/AcinetobacterPlasmidTyping
        "url": "https://ndownloader.figshare.com/files/58980199",
        "filename": "AcinetobacterPlasmidTyping_v3.fsa",
        "figshare_article": 30426412,
        "db_prefix": "AcinetobacterPlasmidTyping_v3",
        "name": "APT DB",
        "description": "AcinetobacterPlasmidTyping database v3",
        # Headers contain spaces (e.g. ">R3-T1_1_NC010605.1 pACICU1_c38"), which
        # blastn truncates at the space, causing ref_acc to be empty in PlasmidFinder v3.
        # Replace spaces with underscores in FASTA headers to fix parsing.
        "fix_headers": True,
    },
]


def figshare_file_id(url):
    """The file id of a https://ndownloader.figshare.com/files/<id> URL."""
    return int(url.rstrip("/").rsplit("/", 1)[1])


# ---- DFAST protein references (dfast_file_downloader.py --protein) ----
# The DFAST web service runs on the NIG supercomputer. While it is down (e.g. maintenance), the same files are
# taken from the GitHub mirror (release assets of nigyta/dfast_core_db; every release carries all files) and
# checked against the SHA256SUMS of that release.

DFAST_SERVER_URL = "https://dfast.ddbj.nig.ac.jp/dfc/distribution/"
DFAST_MIRROR_URL = "https://github.com/nigyta/dfast_core_db/releases/latest/download/"


def _download(url, path, timeout=60):
    import shutil
    import urllib.request
    with urllib.request.urlopen(url, timeout=timeout) as response, open(path, "wb") as f:
        shutil.copyfileobj(response, f)


def _sha256(path):
    import hashlib
    digest = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def fetch_dfast_reference(filename, out_dir, logger=None):
    """Download <filename> into out_dir from the DFAST server, or from the GitHub mirror when the server cannot be
    reached. Returns the path. Raises OSError when neither works and ValueError when the mirror's checksum differs.
    No partial file is left behind."""
    import os
    output_file = os.path.join(out_dir, filename)
    tmp_file = output_file + ".part"
    try:
        _download(DFAST_SERVER_URL + filename, tmp_file)
        os.replace(tmp_file, output_file)
        if logger:
            logger.info("\tDownloaded from {}".format(DFAST_SERVER_URL + filename))
        return output_file
    except (OSError, ValueError) as e:  # URLError, HTTPError, timeouts
        if logger:
            logger.warning("\tCannot download from the DFAST server ({}). Trying the mirror {}".format(e, DFAST_MIRROR_URL))
    sums_file = os.path.join(out_dir, "SHA256SUMS.part")
    try:
        _download(DFAST_MIRROR_URL + filename, tmp_file)
        _download(DFAST_MIRROR_URL + "SHA256SUMS", sums_file)
        with open(sums_file) as f:
            expected = dict(reversed(line.split()) for line in f if line.strip())
        if expected.get(filename) != _sha256(tmp_file):
            raise ValueError("checksum of {} from the mirror does not match SHA256SUMS".format(filename))
        os.replace(tmp_file, output_file)
        if logger:
            logger.info("\tDownloaded from {} (checksum OK)".format(DFAST_MIRROR_URL + filename))
        return output_file
    finally:
        for path in (tmp_file, sums_file):
            if os.path.exists(path):
                os.remove(path)
