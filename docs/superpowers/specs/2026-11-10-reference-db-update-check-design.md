# Reference DB update check

**Date:** 2026-11-10
**Status:** design, approved scope (check only); implementation not started.

## Intent

DFAST depends on reference data published by others (NCBI CDD, the NCBI HMM collection, Rfam, CARD, VFDB,
PlasmidFinder, MobileElementFinder, DefenseFinder/CasFinder models). Today nobody knows a DB is out of date until
someone investigates by hand. On 2026-11-10 a manual survey found CDD 3.21 installed while NCBI publishes 3.22, and
CasFinder 3.1.0 installed while 3.1.1 is out.

The user wants:

1. `dfast_file_downloader.py` to report, for a DB root, which reference DBs are older than their source.
2. A weekly cron job that runs this check and mails `dfast@nig.ac.jp` (the DFAST mailing list) only when an
   outdated DB is found.
3. The check logic in its own module so that `dfast` itself can call it later (automatic update is the long-term
   aim, not part of this work).

Updates stay manual: after the mail, a maintainer runs the existing download options (`--cdd Cog`,
`--modules defense`, ...).

## Goals

- A reusable check module (suggested `dfc/utils/db_check.py`; name is the builder's call) with one entry point that
  takes a DB root and returns one record per DB: name, local version, latest version at the source, status, and
  the downloader command that updates it.
- Status values: `up-to-date`, `outdated`, `not installed` (the DB is absent from the DB root; not an error),
  `unknown` (no local version recorded, or the source publishes no comparable version), `unreachable` (the source
  could not be queried), and `new release` (a newer release exists that this DFAST version cannot download without
  a code change, see NCBIfam/Rfam below).
- A downloader option (suggested `--check_update`, with `--dbroot`) that runs the check, prints the records as a
  table and exits 0 when nothing is `outdated`/`new release`, and 1 otherwise, so the cron wrapper can decide from
  the exit code. Network problems never cause a non-zero exit by themselves. With `--check_update` the downloader
  downloads nothing.
- Downloads record a version where they do not today (VFDB, MobileElementFinder), so later checks can compare.
- A weekly cron job on a012 (account w3dfast) that runs the check in the dfast_core container on the shared DB and
  sends one mail when any DB is `outdated` or `new release`.

## Non-goals

- Updating any DB automatically, from the downloader, the cron job or `dfast`.
- Calling the check from `dfast` at run time (the module only has to be usable from it).
- DFAST's own protein references (`--protein`): the user maintains them. The module should make adding them later
  easy (one more checker), because other users may want it.
- Changing the pinned NCBIfam/Rfam releases or the pinned PlasmidFinder extra-DB files.
- A version bump or release of dfast_core for this work (user's decision); the code lands on master.
- Checking the new DFAST's own DB root (`/home/w3dfast/dfast-staging-202602/shared_data/dfc_db_root`): not needed
  now, because the new DFAST and legacy are expected to share one DB in the future (user's decision).

## Anti-goals

- The check must never write to or delete anything in the DB root (the shared DBs are used by the web services).
- A failing network call must not crash the check or mark a DB `outdated`.
- No large downloads: only listings, small metadata files, HTTP HEAD, `git ls-remote` and API calls.
- No credentials or SMTP settings in the repository, logs or mail.

## Per-DB checks (from the 2026-11-10 survey)

Paths are relative to the DB root. "Source" is what the check queries.

| DB | Local version | Source | Notes |
|---|---|---|---|
| CDD (COG) | first line of `cdd/rpsbproc_data/cdd.info` ("cdd version 3.21") | `https://ftp.ncbi.nlm.nih.gov/pub/mmdb/cdd/cdd.info` (first line) | updated by `--cdd Cog` |
| NCBIfam | release in file names `hmm/NCBIfam_<rel>.LIB` | highest numeric folder under `https://ftp.ncbi.nlm.nih.gov/hmm/` | the downloader pins `ncbifam_release = "20.0"`; a higher release at the source is `new release` (needs a DFAST code change), a local release lower than the pinned one is `outdated` |
| Rfam | release in `rrna/Rfam_<rel>_bac.hmm` | `https://ftp.ebi.ac.uk/pub/databases/Rfam/CURRENT/README` ("Release 15.1") | pinned as `RFAM_RELEASE`; same rule as NCBIfam. Barrnap models (`barrnap_0.9_*`) are fixed and not checked |
| CARD | `card/CARD.version` | latest `broadstreet-v<ver>.tar.bz2` on `https://card.mcmaster.ca/download` (reuse `get_latest_card_version` in `reference_util_for_nucl.py`, but without its fallback to a default) | |
| VFDB | `vfdb/VFDB.version` (today only the download date, "2026-10-04 (latest)") | VFDB publishes no version number; use the source file's `Last-Modified` or the site's "last update" date if one can be read | if no date can be read, `unknown`. From now on the download also records the source date when available |
| PlasmidFinder DB | git HEAD commit of `plasmidfinder_db/` | `git ls-remote https://bitbucket.org/genomicepidemiology/plasmidfinder_db.git HEAD` | |
| PlasmidFinder extra DBs | the file names in the root (`plasmidfinder_db/*.fsa`, `plasmidfinder_db/config`), e.g. `PseudomonasRepDB_v1.1.fsa` | the pins in `plasmidfinder_extra_databases`, and figshare article versions (figshare API) | *(designer's call)* files older than the current pins are `outdated` (update with `--modules plasmid`); a figshare version newer than the pin is `new release` (the pinned URL must change in code) |
| MobileElementFinder | not recorded today | latest tag of `https://bitbucket.org/mhkj/mge_finder.git` | from now on `--mefinder` writes the installed mefinder version (its MGEdb ships with the package) into `mefinder_db/`; existing installs show `unknown`. *(Designer's call)* a newer tag is `outdated`, and the update command is two steps: upgrade the mefinder package, then `--mefinder` |
| DefenseFinder models | `vers:` in `defense_finder_models/defense-finder-models/metadata.yml` | tags of `mdmparis/defense-finder-models` on GitHub | |
| CasFinder | `vers:` in `defense_finder_models/CasFinder/metadata.yml` | tags of `macsy-models/CasFinder` on GitHub | updated together with the DefenseFinder models (`--modules defense`) |

IntegronFinder (models inside the package) and the Barrnap models have nothing to check.

The new DFAST's DB root also has a `manifest.json` written by its own tooling (`data.card`, `data.vfdb`, `data.cdd`,
`data.ncbifam`, `data.plasmidfinder_db_commit`). The check reads the files above, not the manifest; the manifest is
only a cross-check during development.

## Constraints

- The cron job runs the check inside the dfast_core container (user's decision, for stability), so the module may
  use what the DFAST environment provides. Network access uses only the standard library (`urllib`, `subprocess`
  for `git ls-remote`); `git` and `curl` are in the image. The pinned release constants (`ncbifam_release` in the
  downloader, `RFAM_RELEASE` in `dfc/tools/barrnap.py`) stay the single source of truth; the module imports them
  rather than copying them.
- `dfast_file_downloader.py` dispatches on argv at import time; tests run it as a subprocess. Unit tests of the
  module mock the network; no test needs the network.
- Each source query has a short timeout (seconds); the whole check should finish in about a minute.
- GitHub API calls are unauthenticated (60 requests/hour); a weekly run needs two.

## The weekly job

- Runs on a012 as w3dfast from its crontab (it already has one entry), once a week.
- Checks one DB root: `/lustre9/open/shared_data/dfast/dfast_core_db` (legacy production and legacy staging).
- Runs the check in the Singularity image `/lustre9/open/shared_data/dfast/containers/dfast_core-latest.sif`
  (currently 1.6.1), with apptainer, binding the DB root read-only and a dfast_core source checkout at
  `/dfast_core`, the same way the web service runs DFAST (the image's own source is shadowed by the bind).
  *(Designer's call: Singularity rather than rootless podman, which needs a user session/XDG_RUNTIME_DIR under cron.)*
- Because there is no release, the check code is not in `/lustre9/open/shared_data/dfast/dfast_core` (which follows
  release tags and is what legacy production runs). The job uses a separate checkout of dfast_core master that only
  this job reads (path left to the builder, e.g. under w3dfast's home), refreshed with `git pull --ff-only` before
  each run. After the next release the job can use the shared checkout instead.
- When the check exits 1, the wrapper sends one mail to `dfast@nig.ac.jp` with the check's table: every DB with its
  local version, the source's version, the status and the update command; `unknown` and `unreachable` DBs are listed
  too. When nothing is outdated (even if some are `unknown`/`unreachable`), no mail is sent and the result only goes
  to the job's log.
- Mail transport: a012 cannot reach the relay `172.19.18.250:25`. The relay the new DFAST uses for its result mails
  (`DFAST_API_SMTP_HOST`, SMTPS on port 465, verified with `DFAST_API_SMTP_CA_FILE`) answers from a012, but TLS
  verification needs that CA file on the host. The wrapper sends with the host's `python3` (`smtplib`, standard
  library) and reads host, port, CA file and sender from a settings file outside the repository.
- The wrapper and its settings live outside the repository (host-specific), under w3dfast's home; only the check
  module and the downloader option are in dfast_core. A first run is checked by hand, and one test mail is sent to
  `dfast@nig.ac.jp` only after the user agrees.

## Left to the builder

- Module and function names, the record type, the exact table layout and mail wording.
- How VFDB's source date is obtained (or that it is reported `unknown`).
- How the figshare versions are queried.
- Where on a012 the wrapper, its settings, the master checkout and the log live, and the cron day/time.
- Locating the relay's CA file on a012 (the new DFAST's compose file mounts it into its api container).
