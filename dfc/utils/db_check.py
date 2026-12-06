# coding: UTF8
"""Check the external reference DBs in a DB root against their sources (dfast_file_downloader.py --check_update).

Each checker reads the local version from files in the DB root and the latest version from the source (small HTTP
requests, `git ls-remote`, JSON APIs), and returns a DbStatus. The check never writes to the DB root. A DB that is not
installed is not queried. A failing query makes that DB `unreachable`; it never marks a DB `outdated`.
"""
import datetime
import email.utils
import glob
import importlib.util
import json
import os
import re
import subprocess
import urllib.error
import urllib.request
from dataclasses import dataclass

from dfc import dfast_version
from dfc.tools.barrnap import RFAM_RELEASE
from dfc.utils.reference_sources import NCBIFAM_RELEASE, PLASMIDFINDER_EXTRA_DATABASES, figshare_file_id

UP_TO_DATE = "up-to-date"
OUTDATED = "outdated"
NEW_RELEASE = "new release"
NOT_INSTALLED = "not installed"
UNKNOWN = "unknown"
UNREACHABLE = "unreachable"

NEEDS_DFAST_UPDATE = "needs a DFAST update"
HTTP_TIMEOUT = 20
GIT_TIMEOUT = 30
NETWORK_ERRORS = (OSError, subprocess.SubprocessError, ValueError)  # URLError/HTTPError are OSErrors, JSON errors ValueErrors


@dataclass
class DbStatus:
    name: str
    local: "str | None"
    latest: "str | None"
    status: str
    command: str
    note: str = ""


def parse_version(text):
    """The first dotted number in the text as a tuple of ints, e.g. "cdd version 3.21" -> (3, 21); None if none."""
    m = re.search(r"\d+(?:\.\d+)*", text or "")
    return tuple(int(x) for x in m.group().split(".")) if m else None


# ---- network helpers (they raise on failure; the checkers convert errors to UNREACHABLE) ----

def _open(url, method="GET", timeout=HTTP_TIMEOUT):
    request = urllib.request.Request(url, method=method, headers={"User-Agent": "dfast_core/{}".format(dfast_version)})
    return urllib.request.urlopen(request, timeout=timeout)


def fetch_text(url, timeout=HTTP_TIMEOUT, max_bytes=2000000):
    with _open(url, timeout=timeout) as response:
        return response.read(max_bytes).decode("utf-8", errors="replace")


def fetch_json(url, timeout=HTTP_TIMEOUT):
    return json.loads(fetch_text(url, timeout=timeout))


def http_last_modified(url, timeout=HTTP_TIMEOUT):
    """The Last-Modified date of a URL (HTTP HEAD), or None when the server does not send one.
    An HTML page in place of the file (e.g. the bot check in front of VFDB) raises ValueError: its date is not the file's."""
    with _open(url, method="HEAD", timeout=timeout) as response:
        if response.headers.get_content_type() == "text/html":
            raise ValueError("the server returned an HTML page instead of the file")
        value = response.headers.get("Last-Modified")
    return email.utils.parsedate_to_datetime(value).date() if value else None


def _git(args, timeout=GIT_TIMEOUT):
    env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
    return subprocess.run(["git"] + args, capture_output=True, text=True, timeout=timeout, check=True, env=env).stdout


def git_remote_head(url, timeout=GIT_TIMEOUT):
    out = _git(["ls-remote", url, "HEAD"], timeout=timeout).split()
    if not out:
        raise ValueError("no HEAD in {}".format(url))
    return out[0]


def git_remote_tags(url, timeout=GIT_TIMEOUT):
    tags = []
    for line in _git(["ls-remote", "--tags", url], timeout=timeout).splitlines():
        ref = line.split()[-1]
        if not ref.endswith("^{}"):
            tags.append(ref.rsplit("/", 1)[-1])
    return tags


def github_tags(repo, timeout=HTTP_TIMEOUT):
    return [tag["name"] for tag in fetch_json("https://api.github.com/repos/{}/tags".format(repo), timeout=timeout)]


# ---- helpers for checkers ----

def _read_first_line(path):
    with open(path) as f:
        return f.readline().strip()


def _highest(versions):
    parsed = [(parse_version(v), v) for v in versions if parse_version(v)]
    if not parsed:
        raise ValueError("no version found")
    return max(parsed)[1]


def _compare(name, local, latest, command):
    """outdated when the latest version is higher than the local one, unknown when either has no version."""
    if parse_version(local) is None or parse_version(latest) is None:
        return DbStatus(name, local, latest, UNKNOWN, command)
    status = OUTDATED if parse_version(latest) > parse_version(local) else UP_TO_DATE
    return DbStatus(name, local, latest, status, command)


def _pinned_release(name, local, latest, pinned, command):
    """For a DB whose release is pinned in DFAST: older than the pin -> outdated; a newer release at the source than
    the pin -> new release (DFAST must change before it can be downloaded)."""
    if parse_version(local) < parse_version(pinned):
        return DbStatus(name, local, latest, OUTDATED, command)
    if parse_version(latest) > parse_version(pinned):
        return DbStatus(name, local, latest, NEW_RELEASE, command, NEEDS_DFAST_UPDATE)
    return DbStatus(name, local, latest, UP_TO_DATE, command)


def checker(name):
    """Registers a checker; its name labels the record when the checker itself fails."""
    def register(func):
        func.db_name = name
        CHECKERS.append(func)
        return func
    return register


CHECKERS = []


def _query(name, local, command, func, *args):
    """Run a source query. Returns (value, None), or (None, DbStatus UNREACHABLE) when the query fails."""
    try:
        return func(*args), None
    except NETWORK_ERRORS as e:
        return None, DbStatus(name, local, None, UNREACHABLE, command, "{}: {}".format(type(e).__name__, e))


# ---- checkers ----

@checker("CDD")
def check_cdd(db_root):
    name, command = "CDD", "dfast_file_downloader.py --cdd Cog"
    info = os.path.join(db_root, "cdd", "rpsbproc_data", "cdd.info")
    if not os.path.exists(info):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local = _read_first_line(info)
    text, error = _query(name, local, command, fetch_text, "https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/cdd.info")
    if error:
        return error
    return _compare(name, local, text.strip().splitlines()[0].strip(), command)


@checker("NCBIfam")
def check_ncbifam(db_root):
    name, command = "NCBIfam", "dfast_file_downloader.py --hmm NCBIfam"
    releases = [m.group(1) for m in (re.match(r"NCBIfam_(\d+(?:\.\d+)*)\.LIB$", os.path.basename(p))
                                     for p in glob.glob(os.path.join(db_root, "hmm", "NCBIfam_*.LIB"))) if m]
    if not releases:
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local = _highest(releases)
    listing, error = _query(name, local, command, fetch_text, "https://ftp.ncbi.nlm.nih.gov/hmm/")
    if error:
        return error
    latest = _highest(re.findall(r'href="(\d+(?:\.\d+)*)/"', listing))
    return _pinned_release(name, local, latest, NCBIFAM_RELEASE, command)


@checker("Rfam")
def check_rfam(db_root):
    name, command = "Rfam", "dfast_file_downloader.py --rrna rfam"
    releases = [m.group(1) for m in (re.match(r"Rfam_(\d+(?:\.\d+)*)_bac\.hmm$", os.path.basename(p))
                                     for p in glob.glob(os.path.join(db_root, "rrna", "Rfam_*_bac.hmm"))) if m]
    if not releases:
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local = _highest(releases)
    readme, error = _query(name, local, command, fetch_text, "https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/README")
    if error:
        return error
    m = re.search(r"Release\s+(\d+(?:\.\d+)*)", readme)
    if not m:
        return DbStatus(name, local, None, UNKNOWN, command, "no release number in the Rfam README")
    return _pinned_release(name, local, m.group(1), RFAM_RELEASE, command)


@checker("CARD")
def check_card(db_root):
    name, command = "CARD", "dfast_file_downloader.py --modules amr"
    version_file = os.path.join(db_root, "card", "CARD.version")
    if not os.path.exists(version_file):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local = _read_first_line(version_file)
    page, error = _query(name, local, command, fetch_text, "https://card.mcmaster.ca/download")
    if error:
        return error
    versions = re.findall(r"broadstreet-v(\d+(?:\.\d+)*)\.tar\.bz2", page)
    if not versions:
        return DbStatus(name, local, None, UNKNOWN, command, "no version on the CARD download page")
    return _compare(name, local, _highest(versions), command)


VFDB_SOURCE_URL = "http://www.mgc.ac.cn/VFs/Down/VFDB_setB_nt.fas.gz"
# VFDB has no versions, only the date of the file, which may change often. A newer file is reported only when it is
# this many days newer than the local copy, so a weekly check does not ask for an update every week.
VFDB_TOLERANCE_DAYS = 30


def vfdb_source_version():
    """The VFDB version label recorded at download time, "<YYYY-MM-DD> (source date)", or None without a source date."""
    try:
        date = http_last_modified(VFDB_SOURCE_URL)
    except NETWORK_ERRORS:
        return None
    return "{} (source date)".format(date.isoformat()) if date else None


@checker("VFDB")
def check_vfdb(db_root):
    name, command = "VFDB", "dfast_file_downloader.py --modules vf"
    version_file = os.path.join(db_root, "vfdb", "VFDB.version")
    if not os.path.exists(version_file):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local = _read_first_line(version_file)
    source_date, error = _query(name, local, command, http_last_modified, VFDB_SOURCE_URL)
    if error:
        return error
    m = re.search(r"\d{4}-\d{2}-\d{2}", local)
    if source_date is None or not m:
        return DbStatus(name, local, source_date and source_date.isoformat(), UNKNOWN, command,
                        "VFDB publishes no version; no comparable date")
    days_newer = (source_date - datetime.date.fromisoformat(m.group())).days
    if days_newer >= VFDB_TOLERANCE_DAYS:
        return DbStatus(name, local, source_date.isoformat(), OUTDATED, command)
    note = "source file {} days newer (flagged from {} days)".format(days_newer, VFDB_TOLERANCE_DAYS) if days_newer > 0 else ""
    return DbStatus(name, local, source_date.isoformat(), UP_TO_DATE, command, note)


def git_local_head(path):
    """The HEAD commit of a local checkout (owned by anyone: the container user differs from the owner)."""
    return _git(["-c", "safe.directory=*", "-C", path, "rev-parse", "HEAD"]).strip() or None


@checker("PlasmidFinder DB")
def check_plasmidfinder_db(db_root):
    name, command = "PlasmidFinder DB", "dfast_file_downloader.py --modules plasmid"
    path = os.path.join(db_root, "plasmidfinder_db")
    if not os.path.isdir(os.path.join(path, ".git")):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    local, error = _query(name, None, command, git_local_head, path)
    if error:
        error.note = "cannot read the local commit: " + error.note
        error.status = UNKNOWN
        return error
    latest, error = _query(name, local[:7], command, git_remote_head,
                           "https://bitbucket.org/genomicepidemiology/plasmidfinder_db.git")
    if error:
        return error
    return DbStatus(name, local[:7], latest[:7], UP_TO_DATE if local == latest else OUTDATED, command)


@checker("PlasmidFinder extra DBs")
def check_plasmidfinder_extra(db_root):
    name, command = "PlasmidFinder extra DBs", "dfast_file_downloader.py --modules plasmid"
    path = os.path.join(db_root, "plasmidfinder_db")
    if not os.path.isdir(path):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    pinned = [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES]
    present = [f for f in pinned if os.path.exists(os.path.join(path, f))]
    local = "{}/{} pinned files".format(len(present), len(pinned))
    missing = [f for f in pinned if f not in present]
    if missing:
        return DbStatus(name, local, "{} pinned files".format(len(pinned)), OUTDATED, command,
                        "missing: " + ", ".join(missing))
    newer = []
    for db in PLASMIDFINDER_EXTRA_DATABASES:
        article, error = _query(name, local, command, fetch_json,
                                "https://api.figshare.com/v2/articles/{}".format(db["figshare_article"]))
        if error:
            return error
        if figshare_file_id(db["url"]) not in [f.get("id") for f in article.get("files", [])]:
            newer.append(db["name"])
    if newer:
        return DbStatus(name, local, "newer file on figshare", NEW_RELEASE, command,
                        "{} ({})".format(", ".join(newer), NEEDS_DFAST_UPDATE))
    return DbStatus(name, local, local, UP_TO_DATE, command)


@checker("MobileElementFinder")
def check_mefinder(db_root):
    name, command = "MobileElementFinder", "upgrade MobileElementFinder, then dfast_file_downloader.py --modules mge"
    path = os.path.join(db_root, "mefinder_db")
    if not os.path.exists(os.path.join(path, "mge_records.nin")):
        return DbStatus(name, None, None, NOT_INSTALLED, command)
    version_file = os.path.join(path, "mefinder.version")
    local = _read_first_line(version_file) if os.path.exists(version_file) else None
    tags, error = _query(name, local, command, git_remote_tags, "https://bitbucket.org/mhkj/mge_finder.git")
    if error:
        return error
    latest = ".".join(str(x) for x in parse_version(_highest(tags)))
    if local is None:
        return DbStatus(name, None, latest, UNKNOWN, command, "no mefinder.version (index built before this check existed)")
    return _compare(name, local, latest, command)


DEFENSE_COMMAND = "dfast_file_downloader.py --modules defense"


def _models_version(db_root, folder):
    """The `vers:` of defense_finder_models/<folder>/metadata.yml, "" when it has none, None when not installed."""
    metadata = os.path.join(db_root, "defense_finder_models", folder, "metadata.yml")
    if not os.path.exists(metadata):
        return None
    with open(metadata) as f:
        m = re.search(r"^vers:\s*(\S+)", f.read(), re.M)
    return m.group(1) if m else ""


@checker("DefenseFinder models")
def check_defensefinder(db_root):
    name = "DefenseFinder models"
    local = _models_version(db_root, "defense-finder-models")
    if local is None:
        return DbStatus(name, None, None, NOT_INSTALLED, DEFENSE_COMMAND)
    tags, error = _query(name, local, DEFENSE_COMMAND, github_tags, "mdmparis/defense-finder-models")
    if error:
        return error
    return _compare(name, local, _highest(tags), DEFENSE_COMMAND)


def defensefinder_casfinder_pin():
    """The CasFinder version that the installed defense-finder installs (`defense-finder update` runs
    `macsydata install CasFinder==<version>`), or None when defense-finder is not installed or pins none."""
    spec = importlib.util.find_spec("defense_finder_updater")
    if spec is None or not spec.origin:
        return None
    with open(spec.origin) as f:
        m = re.search(r"CasFinder==(\d+(?:\.\d+)*)", f.read())
    return m.group(1) if m else None


@checker("CasFinder")
def check_casfinder(db_root):
    # Compared with the version defense-finder pins, not with GitHub: --modules defense can only install that one.
    name = "CasFinder"
    local = _models_version(db_root, "CasFinder")
    if local is None:
        return DbStatus(name, None, None, NOT_INSTALLED, DEFENSE_COMMAND)
    pin = defensefinder_casfinder_pin()
    if pin is None:
        return DbStatus(name, local, None, UNKNOWN, DEFENSE_COMMAND,
                        "defense-finder not found; the CasFinder version it installs is unknown")
    status = _compare(name, local, pin, DEFENSE_COMMAND)
    status.note = "the version installed by defense-finder"
    return status


# ---- the whole check ----

def check_all(db_root):
    """One DbStatus per checker, in CHECKERS order. A checker that fails is reported as unknown; the rest still run."""
    statuses = []
    for func in CHECKERS:
        try:
            statuses.append(func(db_root))
        except Exception as e:  # a bug or an unexpected file must not stop the other checks
            statuses.append(DbStatus(getattr(func, "db_name", func.__name__), None, None, UNKNOWN, "",
                                     "check failed: {}: {}".format(type(e).__name__, e)))
    return statuses


def needs_attention(statuses):
    return any(s.status in (OUTDATED, NEW_RELEASE) for s in statuses)


def format_table(db_root, statuses):
    header = ("DB", "Local", "Latest", "Status", "Update")
    rows = [(s.name, s.local or "-", s.latest or "-", s.status, s.command) for s in statuses]
    widths = [max(len(r[i]) for r in [header] + rows) for i in range(len(header) - 1)]
    lines = ["Reference DBs in {} (checked {})".format(db_root, datetime.date.today().isoformat()), ""]
    for row in [header] + rows:
        lines.append("  ".join(cell.ljust(widths[i]) for i, cell in enumerate(row[:-1])) + "  " + row[-1])
    notes = ["  {}: {}".format(s.name, s.note) for s in statuses if s.note]
    if notes:
        lines += ["", "Notes:"] + notes
    return "\n".join(lines) + "\n"
