#! /usr/bin/env python
# coding: UTF8

from .base_tools import Tool


class DefenseFinder(Tool):
    """DefenseFinder (anti-phage defense and anti-defense systems)

    Tool type: functional annotation (used by components.DefenseFinder)
    URL: https://github.com/mdmparis/defense-finder
    REF: Tesson et al., 2022
    """
    version = None
    NAME = "DefenseFinder"
    VERSION_CHECK_CMD = ["defense-finder", "version", "2>/dev/null"]
    VERSION_PATTERN = r"DefenseFinder version (\d+\.\d+\.\d+)"
    VERSION_ERROR_MSG = "DefenseFinder is required for --modules defense. Install it with 'conda install -c bioconda defense-finder'."

    def get_command(self, query_file, out_dir, models_dir, cpu, cmd_options=""):
        # --skip-model-version-check: otherwise defense-finder asks the GitHub API for the latest
        # models on every run (its cache is in $HOME, which a fresh container does not keep) and
        # aborts with MacsyDataLimitError once the unauthenticated limit (60 requests/hour per IP)
        # is reached. The models are installed by dfast_file_downloader.py, not updated here.
        cmd = ["defense-finder", "run", "--db-type", "gembase", "--models-dir", models_dir,
               "-w", str(cpu), "-o", out_dir, "--skip-model-version-check"]
        if cmd_options:
            cmd += [opt for opt in cmd_options.split() if opt != "--skip-model-version-check"]
        return cmd + [query_file]
