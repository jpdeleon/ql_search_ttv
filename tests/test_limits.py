"""Shared-server limits: one thread per library in every process."""

import os
import subprocess
import sys

from ttvsurvey import limits


def test_package_import_overrides_inherited_thread_settings():
    env = {**os.environ, "OMP_NUM_THREADS": "100", "NUMBA_NUM_THREADS": "64"}
    code = (
        "import os, ttvsurvey, numba;"
        "print(os.environ['OMP_NUM_THREADS'], numba.config.NUMBA_NUM_THREADS)"
    )

    out = subprocess.run(
        [sys.executable, "-c", code], env=env, capture_output=True, text=True, check=True
    )

    assert out.stdout.split() == ["1", "1"]


def test_init_worker_caps_torch_when_it_is_installed(monkeypatch):
    calls = []
    fake = type(sys)("torch")
    fake.set_num_threads = calls.append
    monkeypatch.setitem(sys.modules, "torch", fake)

    limits.init_worker()

    assert calls == [1]


def test_init_worker_works_without_torch(monkeypatch):
    monkeypatch.setitem(sys.modules, "torch", None)  # makes the import fail

    limits.init_worker()

    assert os.environ["NUMBA_NUM_THREADS"] == "1"


def test_worker_count_caps_at_30_and_the_pinned_cpus(monkeypatch):
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: set(range(128)))
    assert limits.worker_count(50) == limits.MAX_WORKERS == 30
    assert limits.worker_count(0) == 1
    monkeypatch.setattr(os, "sched_getaffinity", lambda pid: {0, 1, 2, 3})
    assert limits.worker_count(24) == 4


def test_init_worker_sets_niceness_to_exactly_18(monkeypatch):
    current = {"nice": 5}

    def fake_nice(increment):
        current["nice"] += increment
        return current["nice"]

    monkeypatch.setattr(os, "nice", fake_nice)
    monkeypatch.setitem(sys.modules, "torch", None)
    limits.init_worker()
    assert current["nice"] == limits.NICENESS == 18
    limits.init_worker()
    assert current["nice"] == 18
