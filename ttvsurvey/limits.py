"""Shared-server limits (AGENTS.md): one library thread per process, at most
30 workers, niceness 18.

The environment must be set before numpy or numba is imported, so the package
``__init__`` calls :func:`set_thread_env`. CPU pinning is in ``scripts/limits.sh``.
"""

from __future__ import annotations

import os

# AGENTS.md: at most 30 logical CPUs and niceness 18.
MAX_WORKERS = 30
NICENESS = 18

THREAD_VARIABLES = (
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "NUMEXPR_NUM_THREADS",
    "NUMEXPR_MAX_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "NUMBA_NUM_THREADS",
)


def set_thread_env() -> None:
    """Override inherited values; login shells can set very large ones."""
    for name in THREAD_VARIABLES:
        os.environ[name] = "1"


def worker_count(requested: int) -> int:
    """Workers to start: at most 30 and no more than the CPUs this job is pinned to."""
    return max(1, min(requested, MAX_WORKERS, len(os.sched_getaffinity(0))))


def lower_priority() -> None:
    """Raise this process's niceness to exactly NICENESS (never lowers it)."""
    current = os.nice(0)
    if current < NICENESS:
        os.nice(NICENESS - current)


def init_worker() -> None:
    """Initializer for every process-pool worker."""
    set_thread_env()
    lower_priority()
    try:
        import torch
    except ImportError:  # optional: not a dependency of this package
        return
    torch.set_num_threads(1)
