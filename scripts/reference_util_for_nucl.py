#! /usr/bin/env python
import sys
import os
import json
import shutil
import subprocess
import argparse
import urllib.request

from logging import getLogger, DEBUG, INFO, StreamHandler


app_root = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), ".."))
logger = getLogger("")
logger.setLevel(INFO)
logger.addHandler(StreamHandler())

CARD_DEFAULT_VERSION = "4.0.1"  # fallback if card.mcmaster.ca is unreachable

# srcPath = os.path.join(os.path.dirname(__file__), "..", "dfc")
sys.path.append(app_root)
# from dfc.tools.ghostx import Ghostx
# from dfc.tools.ghostz import Ghostz
# from dfc.tools.diamond import Diamond
from dfc.tools.blastn import Blastn
from dfc.models.nucref import NucRef
from dfc.models.card import CARD
from dfc.models.vfdb import VFDB, VFDB_DOWNLOAD_PAGE, copy_vfdb_fasta
# from dfc.tools.hmmer import Hmmer_hmmpress
# from dfc.models.protein import Protein
# from dfc.utils.reffile_util import fasta2dfast, dfast2fasta, genbank2dfast, prepare_database, prepare_database_dmnd, run_hmmpress




app_root = os.path.abspath(os.path.join(os.path.dirname(os.path.realpath(__file__)), ".."))
# description = """\
# Reference Utility for Nucleotide databases\n\

#     --protein, --cdd, --hmm: For DFAST reference libraries. 
#         Files will be downloaded to DB root directory by default.
#         DB root can be specified with "--dbroot" option.

#     --assembly, --assembly_fasta: For Reference genomes
#         Reference genome file will be downloaded from NCBI Assembly Database either in GenBank or Fasta format.
#         Files will be written to the current directory or the directory specified with "--out" option.

# """

parser = argparse.ArgumentParser(description="Reference Utility for Nucleotide databases",
                                 usage=None, epilog=None,
                                 # formatter_class=argparse.ArgumentDefaultsHelpFormatter,
                                 add_help=True #, # allow_abbrev=False
                                 # argument_default=argparse.SUPPRESS
                                 # formatter_class=argparse.RawTextHelpFormatter
                                 )

# group_basic = parser.add_argument_group("Basic options")
parser.add_argument("--card", action="store_true", help="Prepare reference data for CARD")
parser.add_argument("--card_version", type=str, help="CARD version number (default: fetch latest from card.mcmaster.ca). e.g. 3.2.9")
parser.add_argument("--vfdb", action="store_true", help="Prepare reference data for VFDB")
parser.add_argument("--vfdb_update_date", type=str, help="VFDB update date label (default: today's date). e.g. 2024-05-03")
parser.add_argument("--vfdb_files", nargs=2, metavar=("NT_FASTA", "PROT_FASTA"),
                    help="Build VFDB from VFDB_setB_nt.fas(.gz) and VFDB_setB_pro.fas(.gz) downloaded with a web browser "
                         "from http://www.mgc.ac.cn/VFs/download.htm, instead of downloading them")
# parser.add_argument("--plasmid", action="store_true", help="Prepare reference data for PlasmidDB")
parser.add_argument("-d", "--dbroot", help="DB root directory (default: APP_ROOT/db.\nFor --protein, --cdd, --hmm, --plasmidfinder. Not allowed with argument --out)", type=str, metavar="PATH")

args = parser.parse_args()

if not any([args.card, args.vfdb]):
    parser.print_help()
    sys.stderr.write(f"\nSpecify '--card' and/or '--vfdb'.\n\n")
    exit()


def get_latest_card_version():
    import re
    url = "https://card.mcmaster.ca/download"
    try:
        req = urllib.request.Request(url, headers={"User-Agent": "dfast_core"})
        with urllib.request.urlopen(req, timeout=10) as response:
            html = response.read().decode("utf-8", errors="replace")
        versions = re.findall(r"broadstreet-v([\d.]+)\.tar\.bz2", html)
        if not versions:
            raise ValueError("No version found in CARD download page")
        version = versions[0]  # first match is the latest
        logger.info(f"Latest CARD version retrieved from {url}: {version}")
        return version
    except Exception as e:
        logger.warning(f"Failed to retrieve latest CARD version: {e}")
        logger.warning(f"Falling back to default version: {CARD_DEFAULT_VERSION}")
        return CARD_DEFAULT_VERSION


def plasmiddb2ref(ref_file_name, db_name):
    D = NucRef.read_ref_file(ref_file_name)
    nucl_fasta_file_name = db_name + ".nucl.fasta"
    prot_fasta_file_name = db_name + ".prot.fasta"
    ref_tsv_file_name = db_name + ".nucl.ref"

    NucRef.write_nucl_fasta_file(D, nucl_fasta_file_name)
    NucRef.write_prot_fasta_file(D, prot_fasta_file_name)
    NucRef.write_tsv_file(D, ref_tsv_file_name)
    make_nucl_blast_db(nucl_fasta_file_name, db_name)


def make_nucl_blast_db(fasta_file_name, db_name):
    logger.setLevel(DEBUG)
    logger.info("Creating index files for BLASTN. {0}".format(db_name))
    blastn = Blastn()
    blastn.format_db(fasta_file_name, db_name)

def write_version_file(db_name, version):
    # db_name should be the same as the -db option of BLAST
    version_file = db_name + ".version"
    logger.info(f"Writing the version file to {version_file} [{version}]")
    with open(version_file, "w") as f:
        f.write(version)


def card2ref(card_json_file, db_name, CARD_VERSION):
    D = CARD.parse_card_json_file(card_json_file)
    nucl_fasta_file_name = db_name + ".nucl.fasta"
    prot_fasta_file_name = db_name + ".prot.fasta"
    ref_tsv_file_name = db_name + ".nucl.ref"

    CARD.write_nucl_fasta_file(D, nucl_fasta_file_name)
    CARD.write_prot_fasta_file(D, prot_fasta_file_name)
    CARD.write_tsv_file(D, ref_tsv_file_name)
    make_nucl_blast_db(nucl_fasta_file_name, db_name)
    write_version_file(db_name, CARD_VERSION)

def vfdb2ref(vfdb_nucl_fasta_file, vfdb_prot_fasta_file, db_name, VFDB_VERSION):
    D = VFDB.parse_vfdb_fasta_files(vfdb_nucl_fasta_file, vfdb_prot_fasta_file)
    nucl_fasta_file_name = db_name + ".nucl.fasta"
    prot_fasta_file_name = db_name + ".prot.fasta"
    ref_tsv_file_name = db_name + ".nucl.ref"

    VFDB.write_nucl_fasta_file(D, nucl_fasta_file_name)
    VFDB.write_prot_fasta_file(D, prot_fasta_file_name)
    VFDB.write_tsv_file(D, ref_tsv_file_name)
    make_nucl_blast_db(nucl_fasta_file_name, db_name)
    write_version_file(db_name, VFDB_VERSION)

def get_db_root(args):
    """
    Priority of DB_ROOT: command argument (--dbroot), env variable DFAST_DB_ROOT, default
    """
    db_root_env = os.getenv('DFAST_DB_ROOT')

    if args.dbroot:
        db_root = args.dbroot
    elif db_root_env:
        db_root = db_root_env
    else:
        db_root = os.path.join(app_root, "db")
    return db_root

if args.card:

    if not args.card_version:
        logger.info("CARD version not specified. Fetching latest version from GitHub...")
        CARD_VERSION = get_latest_card_version()
    else:
        CARD_VERSION = args.card_version
    logger.info(f"CARD_VERSION is set to '{CARD_VERSION}'")


    # Retrieve and convert CARD reference data
    db_root = get_db_root(args)
    tmp_dir = os.path.join(db_root, "card_temp")
    out_dir = os.path.join(db_root, "card")
    logger.info(f"Preparing reference data for CARD in {out_dir} [ver. {CARD_VERSION}]")
    logger.info(f"Created temporary working directory: {tmp_dir}")

    if os.path.exists(tmp_dir):
        logger.info(f'Will delete existing directory: "{tmp_dir}"')
        shutil.rmtree(tmp_dir)
    os.makedirs(tmp_dir, exist_ok=True)
    cmd = f"cd {tmp_dir} && curl -LO https://card.mcmaster.ca/download/0/broadstreet-v{CARD_VERSION}.tar.bz2 && "
    cmd += f"tar xf broadstreet-v{CARD_VERSION}.tar.bz2 && "
    cmd += f"rm broadstreet-v{CARD_VERSION}.tar.bz2"
    logger.info(f'Running command: "{cmd}"')
    p = subprocess.Popen(cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                        stderr=subprocess.PIPE, shell=True)
    out, err = p.communicate()

    card_json_file = os.path.join(tmp_dir, "card.json")
    db_name = os.path.join(out_dir, "CARD")
    if os.path.exists(out_dir):
        logger.info(f'Will delete existing directory: "{out_dir}"')
        shutil.rmtree(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    card2ref(card_json_file, db_name, CARD_VERSION)
    shutil.rmtree(tmp_dir)





if args.vfdb:
    import datetime
    if args.vfdb_update_date:
        VFDB_VERSION = args.vfdb_update_date
        logger.info(f"VFDB update date is set to '{VFDB_VERSION}'.")
    else:
        from dfc.utils.db_check import vfdb_source_version
        # The date of the source file when the server sends one (compared by --check_update), else today's date
        VFDB_VERSION = (None if args.vfdb_files else vfdb_source_version()) or \
            datetime.datetime.now().strftime("%Y-%m-%d") + " (latest)"
        logger.info(f"VFDB update date not specified. Version label: {VFDB_VERSION}.")

    db_root = get_db_root(args)
    tmp_dir = os.path.join(db_root, "vfdb_temp")
    out_dir = os.path.join(db_root, "vfdb")
    logger.info(f"Preparing reference data for VFDB in {out_dir}")
    if os.path.exists(tmp_dir):
        logger.info(f'Will delete existing directory: "{tmp_dir}"')
        shutil.rmtree(tmp_dir)
    os.makedirs(tmp_dir, exist_ok=True)

    vfdb_nucl_fasta_file = os.path.join(tmp_dir, "VFDB_setB_nt.fas")
    vfdb_prot_fasta_file = os.path.join(tmp_dir, "VFDB_setB_pro.fas")
    sources = args.vfdb_files or [os.path.join(tmp_dir, name + ".gz") for name in ("VFDB_setB_nt.fas", "VFDB_setB_pro.fas")]
    try:
        for src, dst in zip(sources, (vfdb_nucl_fasta_file, vfdb_prot_fasta_file)):
            if not args.vfdb_files:
                url = "http://www.mgc.ac.cn/VFs/Down/" + os.path.basename(src)
                logger.info(f"Downloading {url}")
                urllib.request.urlretrieve(url, src)
            copy_vfdb_fasta(src, dst)
    except (OSError, ValueError) as e:
        logger.error(f"Could not get the VFDB files: {e}")
        if not args.vfdb_files:
            logger.error("The VFDB site may return a web page (a browser check) instead of the file. Download "
                         f"VFDB_setB_nt.fas.gz and VFDB_setB_pro.fas.gz with a web browser from {VFDB_DOWNLOAD_PAGE} "
                         "and run: reference_util_for_nucl.py --vfdb --vfdb_files VFDB_setB_nt.fas.gz "
                         "VFDB_setB_pro.fas.gz [--dbroot DB_ROOT]")
        shutil.rmtree(tmp_dir)
        sys.exit(1)

    # The existing VFDB is replaced only after both files are in place
    db_name = os.path.join(out_dir, "VFDB")
    if os.path.exists(out_dir):
        logger.info(f'Will delete existing directory: "{out_dir}"')
        shutil.rmtree(out_dir)
    os.makedirs(out_dir, exist_ok=True)
    vfdb2ref(vfdb_nucl_fasta_file, vfdb_prot_fasta_file, db_name, VFDB_VERSION)
    shutil.rmtree(tmp_dir)


if __name__ == '__main__':
    pass
    # ref_file_name = "/work/db/plasmid_referece.nucref"
    # db_name = "/work/db/PLASMID_DB"
    # plasmiddb2ref(ref_file_name, db_name)

    # card_json_file = "/work/db/card.json"
    # db_name = "/work/db/CARD"
    # card2ref(card_json_file, db_name)

    # vfdb_nucl_fasta_file = "/work/db/VFDB_setB_nt.fas"
    # vfdb_prot_fasta_file = "/work/db/VFDB_setB_pro.fas"
    # db_name = "db/VFDB"
    # vfdb2ref(vfdb_nucl_fasta_file, vfdb_prot_fasta_file, db_name)
