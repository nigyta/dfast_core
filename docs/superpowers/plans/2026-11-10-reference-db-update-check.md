# Reference DB Update Check Implementation Plan

> **For agentic workers:** REQUIRED SUB-SKILL: Use superpowers:subagent-driven-development (recommended) or superpowers:executing-plans to implement this plan task-by-task. Steps use checkbox (`- [ ]`) syntax for tracking.

**Goal:** `dfast_file_downloader.py --check_update` reports which external reference DBs in a DB root are older than their sources, and a weekly cron job on a012 mails `dfast@nig.ac.jp` when one is.

**Architecture:** A check module `dfc/utils/db_check.py` holds one checker per DB (local version from files in the DB root, latest version from the source over HTTP/git) and returns `DbStatus` records; the downloader option prints them and sets the exit code. Pinned source definitions move to `dfc/utils/reference_sources.py` so the downloader and the check share them. The cron job (outside the repo) runs the downloader inside the dfast_core Singularity image with a master checkout bound at `/dfast_core`.

**Tech Stack:** Python 3.10+ standard library (`urllib`, `subprocess`, `json`, `re`, `dataclasses`), git, pytest with monkeypatch, apptainer, bash, `smtplib`.

**Spec:** `docs/superpowers/specs/2026-11-10-reference-db-update-check-design.md`

## Global Constraints

- The check never writes to or deletes anything in the DB root.
- A failing network call never crashes the check and never marks a DB `outdated`; it gives `unreachable`.
- No large downloads: listings, small files, HTTP HEAD, `git ls-remote`, JSON APIs only. Each query has a timeout of at most 30 s.
- A DB that is not installed is `not installed` and triggers no network query.
- Status strings exactly: `up-to-date`, `outdated`, `new release`, `not installed`, `unknown`, `unreachable`.
- Exit code of `--check_update`: 1 if any record is `outdated` or `new release`, else 0.
- No version bump of dfast_core (user's decision). README documents the option; `docs/history.txt` gets a `Ver 1.6.2 (unreleased)` entry.
- Tracked files in English; no SMTP settings, credentials or host paths in the repository.
- The pinned releases (`NCBIFAM_RELEASE`, `RFAM_RELEASE`) and PlasmidFinder extra-DB pins have one definition each, imported where used.
- Unit tests never touch the network.

## Review Focus

1. Network down, timeouts, GitHub HTTP 403 (rate limit) → that record is `unreachable` with its local version still shown; exit 0 if nothing else is outdated. Tests in Task 2 and Task 3.
2. A DB root holding only some DBs (no `defense_finder_models`, no `mefinder_db`, Barrnap models only) → those are `not installed`, no query made, no mail. Tests in Task 2 and Task 4.
3. Version strings with text around them ("cdd version 3.21", "v1.1.2", "2026-10-04 (latest)") and numeric ordering ("9.0" < "20.0") → compared as numbers. Test in Task 2.
4. A git checkout owned by another user inside the container ("dubious ownership") → the local commit is still read. Test in Task 3.
5. The check leaves the DB root untouched (file list and mtimes identical after a run). Test in Task 4.

---

### Task 1: Shared source definitions

**Files:**
- Create: `dfc/utils/reference_sources.py`
- Modify: `scripts/dfast_file_downloader.py` (remove `ncbifam_release` and `plasmidfinder_extra_databases` definitions, lines ~55 and ~277-318; import them)
- Test: `tests/test_reference_sources.py`

**Interfaces:**
- Produces: `NCBIFAM_RELEASE: str = "20.0"`; `PLASMIDFINDER_EXTRA_DATABASES: list[dict]` (the three active entries, unchanged keys, plus `"figshare_article": int` = 26778175, 31883887, 30426412 respectively; the commented-out repP entry stays a comment); `figshare_file_id(url: str) -> int` (last path component of a `ndownloader.figshare.com/files/<id>` URL).
- The downloader uses `NCBIFAM_RELEASE` wherever it used `ncbifam_release`, and `PLASMIDFINDER_EXTRA_DATABASES` wherever it used `plasmidfinder_extra_databases`.

- [ ] **Step 1: Write the failing test**

```python
from dfc.utils.reference_sources import NCBIFAM_RELEASE, PLASMIDFINDER_EXTRA_DATABASES, figshare_file_id

def test_pins_and_figshare_ids():
    assert NCBIFAM_RELEASE == "20.0"
    assert [d["filename"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [
        "PseudomonasRepDB_v1.1.fsa", "WHRepDB_v1.1.fsa", "AcinetobacterPlasmidTyping_v3.fsa"]
    assert [d["figshare_article"] for d in PLASMIDFINDER_EXTRA_DATABASES] == [26778175, 31883887, 30426412]
    assert figshare_file_id("https://ndownloader.figshare.com/files/69670398") == 69670398
```

- [ ] **Step 2: Run it** — `python -m pytest -q tests/test_reference_sources.py` → FAIL (module missing).
- [ ] **Step 3: Create the module and switch the downloader to it.** The module imports nothing outside the standard library.
- [ ] **Step 4: Run** `python -m pytest -q tests/test_reference_sources.py tests/test_downloader_modules.py` → PASS, and `python scripts/dfast_file_downloader.py -h` prints help.
- [ ] **Step 5: Commit** `refactor: move NCBIfam and PlasmidFinder extra-DB pins to dfc/utils/reference_sources.py`

### Task 2: Check core and the CDD, NCBIfam, Rfam, CARD checkers

**Files:**
- Create: `dfc/utils/db_check.py`
- Test: `tests/test_db_check.py`

**Interfaces:**
- Consumes: `NCBIFAM_RELEASE` (Task 1), `RFAM_RELEASE` from `dfc.tools.barrnap`.
- Produces:
  - Constants `UP_TO_DATE, OUTDATED, NEW_RELEASE, NOT_INSTALLED, UNKNOWN, UNREACHABLE` with the exact strings above.
  - `@dataclass DbStatus(name: str, local: str | None, latest: str | None, status: str, command: str, note: str = "")`.
  - `parse_version(text: str) -> tuple[int, ...] | None` — the first `\d+(\.\d+)*` in the text as ints.
  - Network helpers, each with a `timeout` argument, raising on failure (callers convert): `fetch_text(url) -> str`, `http_last_modified(url) -> datetime.date | None`, `git_remote_head(url) -> str`, `git_remote_tags(url) -> list[str]`, `github_tags(repo) -> list[str]`, `fetch_json(url) -> object`.
  - Checkers `check_cdd, check_ncbifam, check_rfam, check_card`, each `(db_root: str) -> DbStatus`.
  - `CHECKERS: list` (all checkers in report order: CDD, NCBIfam, Rfam, CARD, VFDB, PlasmidFinder DB, PlasmidFinder extra DBs, MobileElementFinder, DefenseFinder models, CasFinder; Task 3 appends its six).
  - `check_all(db_root: str) -> list[DbStatus]`, `needs_attention(statuses: list[DbStatus]) -> bool`, `format_table(db_root: str, statuses: list[DbStatus]) -> str`.
- Network errors (`OSError` incl. `urllib.error.URLError`/`HTTPError`, `subprocess.SubprocessError`, `ValueError`, `json.JSONDecodeError`) inside a checker give `UNREACHABLE` with `local` filled and the error in `note`; any other exception from one checker is caught in `check_all`, reported as `UNKNOWN` with the error in `note`, and the other checkers still run.

Per-checker rules (paths relative to `db_root`; commands exact):

| name | installed when | local | latest | rule | command |
|---|---|---|---|---|---|
| `CDD` | `cdd/rpsbproc_data/cdd.info` exists | its first line | first line of `https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/cdd.info` | latest > local → outdated | `dfast_file_downloader.py --cdd Cog` |
| `NCBIfam` | a `hmm/NCBIfam_<rel>.LIB` (not `_TIGR`) exists | `<rel>` | highest `href="<n.n>/"` in `https://ftp.ncbi.nlm.nih.gov/hmm/` | local < `NCBIFAM_RELEASE` → outdated; else latest > `NCBIFAM_RELEASE` → new release (note "needs a DFAST update"); else up-to-date | `dfast_file_downloader.py --hmm NCBIfam` |
| `Rfam` | `rrna/Rfam_<rel>_bac.hmm` exists | `<rel>` | `Release <n.n>` in `https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/README` | same rule with `RFAM_RELEASE` | `dfast_file_downloader.py --rrna rfam` |
| `CARD` | `card/CARD.version` exists | its content | highest `broadstreet-v<ver>.tar.bz2` on `https://card.mcmaster.ca/download` | latest > local → outdated | `dfast_file_downloader.py --modules amr` |

- [ ] **Step 1: Write the failing tests** (build fake DB roots in `tmp_path`; monkeypatch the network helpers in `dfc.utils.db_check`):

```python
def test_parse_version_handles_text_and_numeric_order():
    assert parse_version("cdd version 3.21") == (3, 21)
    assert parse_version("v1.1.2") == (1, 1, 2)
    assert parse_version("2026-10-04 (latest)") == (2026,)   # dates are not versions; VFDB uses dates (Task 3)
    assert parse_version("no digits") is None
    assert parse_version("9.0") < parse_version("20.0")

def test_cdd_outdated(tmp_path, monkeypatch):     # cdd.info "cdd version 3.21", source "cdd version 3.22"
    assert check_cdd(str(tmp_path)).status == OUTDATED

def test_ncbifam_new_release_and_outdated(tmp_path, monkeypatch):
    # listing with 9.0/, 20.0/, 21.0/ and local NCBIfam_20.0.LIB -> NEW_RELEASE with "needs a DFAST update" in note
    # local NCBIfam_19.0.LIB -> OUTDATED
def test_rfam_barrnap_only_is_not_installed(tmp_path, monkeypatch):
    # rrna/ holds only barrnap_0.9_*.hmm -> NOT_INSTALLED, and the fetch helper is never called
def test_card_unreachable_keeps_local(tmp_path, monkeypatch):
    # CARD.version "4.0.2", fetch_text raises urllib.error.URLError -> status UNREACHABLE, local == "4.0.2"
def test_check_all_survives_a_crashing_checker(tmp_path, monkeypatch):
    # one checker raises RuntimeError -> that record UNKNOWN, the rest still returned (len == len(CHECKERS))
def test_needs_attention_and_table():
    # needs_attention is True only with OUTDATED or NEW_RELEASE; format_table contains db_root, every name, status and command
```

- [ ] **Step 2: Run** `python -m pytest -q tests/test_db_check.py` → FAIL (module missing).
- [ ] **Step 3: Implement** the module per the Interfaces block. `git_*` helpers run `git` with `timeout=30`; HTTP helpers use `urllib.request` with a `User-Agent` of `dfast_core/<dfast_version>` and `timeout=20`.
- [ ] **Step 4: Run** `python -m pytest -q tests/test_db_check.py` → PASS.
- [ ] **Step 5: Commit** `feat: check CDD, NCBIfam, Rfam and CARD against their sources`

### Task 3: Remaining checkers and version records at download time

**Files:**
- Modify: `dfc/utils/db_check.py`, `scripts/dfast_file_downloader.py` (`retrieve_mefinder_reference`), `scripts/reference_util_for_nucl.py` (VFDB version)
- Test: `tests/test_db_check.py`, `tests/test_mefinder_downloader.py`

**Interfaces:**
- Consumes: Task 1 pins, Task 2 helpers and `DbStatus`.
- Produces: `check_vfdb, check_plasmidfinder_db, check_plasmidfinder_extra, check_mefinder, check_defensefinder, check_casfinder` (appended to `CHECKERS` in the order of Task 2); `git_local_head(path: str) -> str | None` (runs `git -c safe.directory=* -C <path> rev-parse HEAD`); the version file `mefinder_db/mefinder.version`.

| name | installed when | local | latest | rule | command |
|---|---|---|---|---|---|
| `VFDB` | `vfdb/VFDB.version` exists | its content; date = first `YYYY-MM-DD` | `http_last_modified("http://www.mgc.ac.cn/VFs/Down/VFDB_setB_nt.fas.gz")` | no date either side → unknown; source date > local date → outdated | `dfast_file_downloader.py --modules vf` |
| `PlasmidFinder DB` | `plasmidfinder_db/.git` exists | `git_local_head` (show 7 chars) | `git_remote_head("https://bitbucket.org/genomicepidemiology/plasmidfinder_db.git")` | different → outdated | `dfast_file_downloader.py --modules plasmid` |
| `PlasmidFinder extra DBs` | `plasmidfinder_db/` exists | the pinned `filename`s present in it | for each entry, the file ids of `https://api.figshare.com/v2/articles/<figshare_article>` | a pinned file missing in the root → outdated; else a pinned file id absent from the article's current files → new release (note names the DB, "needs a DFAST update") | `dfast_file_downloader.py --modules plasmid` |
| `MobileElementFinder` | `mefinder_db/mge_records.nin` exists | `mefinder_db/mefinder.version` (missing → local None, status unknown, latest still shown) | highest tag of `git_remote_tags("https://bitbucket.org/mhkj/mge_finder.git")` | latest > local → outdated | `upgrade MobileElementFinder, then dfast_file_downloader.py --modules mge` |
| `DefenseFinder models` | `defense_finder_models/defense-finder-models/metadata.yml` exists | its `vers:` | highest of `github_tags("mdmparis/defense-finder-models")` | latest > local → outdated | `dfast_file_downloader.py --modules defense` |
| `CasFinder` | `defense_finder_models/CasFinder/metadata.yml` exists | its `vers:` | highest of `github_tags("macsy-models/CasFinder")` | latest > local → outdated | `dfast_file_downloader.py --modules defense` |

Download-time records:
- `retrieve_mefinder_reference`: after the index is verified, write `importlib.metadata.version("MobileElementFinder")` to `mefinder_db/mefinder.version`; if that raises `PackageNotFoundError`, write nothing and log a warning.
- `reference_util_for_nucl.py` VFDB without `--vfdb_update_date`: use `http_last_modified` of `VFDB_setB_nt.fas.gz` as `"<YYYY-MM-DD> (source date)"`; when it is unavailable keep today's `"<YYYY-MM-DD> (latest)"`. Import from `dfc.utils.db_check` the way the downloader imports `dfc` (app_root on `sys.path`).

- [ ] **Step 1: Write the failing tests**

```python
def test_vfdb_source_date_newer_is_outdated(tmp_path, monkeypatch):   # local "2026-10-04 (latest)", source 2026-11-01 -> OUTDATED
def test_vfdb_no_source_date_is_unknown(tmp_path, monkeypatch):       # http_last_modified -> None -> UNKNOWN
def test_plasmidfinder_db_commit_differs(tmp_path, monkeypatch):      # git_local_head "07648fd..." vs remote "abc..." -> OUTDATED, local shown as 7 chars
def test_git_local_head_ignores_ownership(monkeypatch):               # the git command run contains "-c", "safe.directory=*"
def test_plasmidfinder_extra_missing_pinned_file_is_outdated(tmp_path, monkeypatch)
def test_plasmidfinder_extra_new_figshare_file_is_new_release(tmp_path, monkeypatch)
def test_mefinder_without_version_file_is_unknown(tmp_path, monkeypatch)   # mge_records.nin only; tags v1.1.2 -> UNKNOWN, latest "1.1.2"
def test_casfinder_outdated_and_github_403_unreachable(tmp_path, monkeypatch)
    # vers 3.1.0 vs tags 3.1.1 -> OUTDATED; github_tags raising HTTPError(403) -> UNREACHABLE with local "3.1.0"
def test_mefinder_download_writes_version_file(...)   # in tests/test_mefinder_downloader.py, following its existing fakes
```

- [ ] **Step 2: Run** → FAIL.
- [ ] **Step 3: Implement** the six checkers, `git_local_head` and the two download-time records.
- [ ] **Step 4: Run** `python -m pytest -q tests/test_db_check.py tests/test_mefinder_downloader.py` → PASS.
- [ ] **Step 5: Commit** `feat: check VFDB, PlasmidFinder, MobileElementFinder and DefenseFinder models; record their versions`

### Task 4: `--check_update` in the downloader, docs

**Files:**
- Modify: `scripts/dfast_file_downloader.py`, `README.md` (downloader section), `docs/history.txt`
- Test: `tests/test_db_check_cli.py`

**Interfaces:**
- Consumes: `check_all`, `format_table`, `needs_attention` (Task 2).
- Produces: `dfast_file_downloader.py --check_update [--dbroot PATH]`: prints `format_table`, exits `1 if needs_attention else 0`, downloads nothing; `--check_update` counts as "something requested" in the no-arguments help check. It is handled after `get_db_root` is defined and before the first download block (`if args.protein:`), so no other action runs.

- [ ] **Step 1: Write the failing tests** (subprocess, like `tests/test_downloader_modules.py`):

```python
def test_check_update_on_empty_root_needs_no_network(tmp_path):
    r = run("--check_update", "--dbroot", str(tmp_path))
    assert r.returncode == 0
    assert r.stdout.count("not installed") == 10
    assert sorted(os.listdir(tmp_path)) == []          # nothing created

def test_check_update_leaves_root_untouched(tmp_path):
    # populate tmp_path with CARD.version, cdd.info, ... as in Task 2's fixtures but run with no network by
    # setting HTTPS_PROXY/HTTP_PROXY to an unreachable address (127.0.0.1:9) and GIT_TERMINAL_PROMPT=0;
    # snapshot (path, mtime) of every file before and after: identical; returncode == 0 (only unreachable)
```

- [ ] **Step 2: Run** `python -m pytest -q tests/test_db_check_cli.py` → FAIL.
- [ ] **Step 3: Add the option.** README: one paragraph and the command in the downloader section, listing the statuses and the exit code. `docs/history.txt`: prepend `Ver 1.6.2 (unreleased) ---------------------------------------` with one paragraph describing `--check_update` and the version files for VFDB/MobileElementFinder.
- [ ] **Step 4: Run** the full suite `PATH=<fake mefinder dir>:$PATH python -m pytest -q tests` → all pass; then a live smoke run against the shared DB read-only: `python scripts/dfast_file_downloader.py --check_update --dbroot /lustre9/open/shared_data/dfast/dfast_core_db` → table shows CDD `outdated` (3.21 vs 3.22) and CasFinder `outdated` (3.1.0 vs 3.1.1) if the sources are unchanged since 2026-11-10; exit 1.
- [ ] **Step 5: Commit** `feat: dfast_file_downloader.py --check_update`

### Task 5: Weekly job on a012 (outside the repository)

Runs only after the user approves merging `feature/db-check` into `master` and pushing it (finishing step). The test mail to `dfast@nig.ac.jp` is sent only after the user agrees.

**Files (on a012, account w3dfast, under `/home/w3dfast/dfast_db_check/`):**
- `dfast_core/` — `git clone https://github.com/nigyta/dfast_core.git` (master)
- `run.sh` — `git -C dfast_core pull --ff-only -q`; run in `/lustre9/open/shared_data/dfast/containers/dfast_core-latest.sif` with `/opt/pkg/apptainer/1.4.5/bin/apptainer exec --bind dfast_core:/dfast_core:ro --bind /lustre9/open/shared_data/dfast/dfast_core_db:/dfast_core_db:ro <sif> python3 /dfast_core/scripts/dfast_file_downloader.py --check_update --dbroot /dfast_core_db`, output to `log/<YYYY-MM-DD>.txt`; exit 1 → `python3 send_mail.py log/<date>.txt`; `--dry-run` prints the mail instead of sending; delete logs older than 90 days.
- `send_mail.py` — standard library only; reads `settings.env` (`SMTP_HOST`, `SMTP_PORT=465`, `SMTP_CA_FILE`, `MAIL_FROM`, `MAIL_TO=dfast@nig.ac.jp`); `smtplib.SMTP_SSL` with `ssl.create_default_context(cafile=SMTP_CA_FILE)` plus `VERIFY_X509_PARTIAL_CHAIN`; subject `[DFAST] Reference DB check: <n> to update (<YYYY-MM-DD>)`; body = the table, then one line pointing to the commands.
- `settings.env` — mode 600; `SMTP_HOST`/`SMTP_CA_FILE` from the new DFAST's settings (its compose file mounts the CA file into the api container; use the host path).
- crontab line: `0 8 * * 1 /home/w3dfast/dfast_db_check/run.sh >> /home/w3dfast/dfast_db_check/log/cron.log 2>&1` (Mondays 08:00 host time).

- [ ] **Step 1:** Clone, write the three files, `chmod 600 settings.env`. Never print `settings.env` or `.env` values.
- [ ] **Step 2:** Verify the relay: a `smtplib.SMTP_SSL(...).noop()` from the host with the CA file returns 250.
- [ ] **Step 3:** `./run.sh --dry-run` → log written, exit status reported, mail text printed (expect CDD and CasFinder rows if still outdated).
- [ ] **Step 4:** Ask the user before the test mail; on consent run `./run.sh` once and confirm delivery to `dfast@nig.ac.jp`.
- [ ] **Step 5:** Add the crontab line with `crontab -l | { cat; echo '<line>'; } | crontab -` and show `crontab -l`. Record the setup in memory (not in the repo).
