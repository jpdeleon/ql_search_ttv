"""Shared-server limits: one library thread per process.

The environment must be set before numpy or numba is imported, so the package
``__init__`` calls :func:`set_thread_env`. CPU pinning is in ``scripts/limits.sh``.
"""

from __future__ import annotations

import os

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


def init_worker() -> None:
    """Initializer for every process-pool worker."""
    set_thread_env()
    try:
        import torch
    except ImportError:  # optional: not a dependency of this package
        return
    torch.set_num_threads(1)
