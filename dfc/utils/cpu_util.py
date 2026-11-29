# coding: UTF8
"""Number of CPUs DFAST may use.

multiprocessing.cpu_count() reports every core of the node, also when the process may run on only some of them
(a Slurm allocation, taskset). The affinity mask gives the CPUs this process may actually use (issue #52).
"""
import os


def available_cpus():
    """The number of CPUs this process may run on (the node's cores where the affinity mask is unavailable)."""
    try:
        return len(os.sched_getaffinity(0))
    except AttributeError:  # e.g. macOS
        return os.cpu_count() or 1


def default_cpus():
    """The default of --cpu: half of the available CPUs, at least 1 and at most 4."""
    return min(max(available_cpus() // 2, 1), 4)


def check_cpus(requested, logger):
    """Warn when more CPUs are requested than this process may use. Returns False in that case."""
    available = available_cpus()
    if requested > available:
        logger.warning("{} CPUs are requested (--cpu or CPU in the config file), but only {} are available to this "
                       "process. The processes will share them; consider --cpu {}.".format(requested, available, available))
        return False
    return True
