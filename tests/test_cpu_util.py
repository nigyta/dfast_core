# coding: UTF8
"""Number of CPUs DFAST may use: the CPUs this process is allowed to run on (Slurm, taskset), not the node's cores."""
import logging

from dfc.utils import cpu_util
from dfc.utils.cpu_util import available_cpus, check_cpus, default_cpus


def _affinity(n):
    return lambda pid: set(range(n))


def test_available_cpus_follows_the_affinity_mask(monkeypatch):
    # issue #52: under `srun -c 2` or `taskset -c 0,1` cpu_count() still reports all cores of the node
    monkeypatch.setattr(cpu_util.os, "sched_getaffinity", _affinity(2), raising=False)
    monkeypatch.setattr(cpu_util.os, "cpu_count", lambda: 192)
    assert available_cpus() == 2


def test_available_cpus_without_sched_getaffinity_uses_cpu_count(monkeypatch):
    # macOS has no os.sched_getaffinity
    monkeypatch.delattr(cpu_util.os, "sched_getaffinity", raising=False)
    monkeypatch.setattr(cpu_util.os, "cpu_count", lambda: 8)
    assert available_cpus() == 8


def test_default_is_half_of_the_available_cpus_between_1_and_4(monkeypatch):
    for allowed, expected in ((192, 4), (6, 3), (2, 1), (1, 1)):
        monkeypatch.setattr(cpu_util.os, "sched_getaffinity", _affinity(allowed), raising=False)
        assert default_cpus() == expected, allowed


def test_requesting_more_than_available_warns(monkeypatch, caplog):
    monkeypatch.setattr(cpu_util.os, "sched_getaffinity", _affinity(2), raising=False)
    logger = logging.getLogger("test_cpu_util")
    with caplog.at_level(logging.WARNING):
        assert check_cpus(4, logger) is False
    assert any("4 CPUs" in r.message and "2" in r.message for r in caplog.records)
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        assert check_cpus(2, logger) is True
    assert not caplog.records


def test_default_config_uses_the_available_cpus(monkeypatch):
    monkeypatch.setattr(cpu_util.os, "sched_getaffinity", _affinity(2), raising=False)
    from dfc.utils.config_util import load_config
    import os
    app_root = os.path.abspath(os.path.join(os.path.dirname(__file__), ".."))
    config = load_config(app_root, os.path.join(app_root, "dfc", "default_config.py"))
    assert config.CPU == 1
