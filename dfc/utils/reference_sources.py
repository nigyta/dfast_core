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
