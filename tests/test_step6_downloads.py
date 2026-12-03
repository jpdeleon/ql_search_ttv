"""AGENTS.md download rule: few concurrent requests, backoff, cache-only workers."""

import threading
import time

import pytest
import requests

from ttvsurvey import downloads, step_timing
from ttvsurvey import lightcurves as lcm


def _error(status, retry_after=None):
    reply = requests.Response()
    reply.status_code = status
    if retry_after:
        reply.headers["Retry-After"] = retry_after
    return requests.HTTPError(f"{status} error", response=reply)


def _failing(errors):
    queue = list(errors)

    def call():
        if queue:
            raise queue.pop(0)
        return "ok"

    return call


def test_backoff_retries_and_honours_retry_after():
    waits = []

    result = downloads.with_backoff(
        _failing([_error(429, "7"), _error(503)]), sleep=waits.append
    )

    assert result == "ok"
    assert waits == [7.0, 10.0]


def test_backoff_gives_up_and_ignores_other_errors():
    waits = []
    with pytest.raises(requests.HTTPError):
        downloads.with_backoff(_failing([_error(429)] * 9), sleep=waits.append)
    assert len(waits) == downloads.ATTEMPTS - 1

    with pytest.raises(ValueError, match="broken"):
        downloads.with_backoff(_failing([ValueError("broken")]), sleep=waits.append)
    assert len(waits) == downloads.ATTEMPTS - 1


def test_prefetch_uses_at_most_four_threads_and_survives_failures(monkeypatch):
    active, peak, lock = [0], [0], threading.Lock()

    def fetch(tic):
        with lock:
            active[0] += 1
            peak[0] = max(peak[0], active[0])
        time.sleep(0.02)
        with lock:
            active[0] -= 1
        if tic == 3:
            raise OSError("bad file")

    monkeypatch.setattr(step_timing, "first_light_curve", fetch)

    failed = step_timing.prefetch([str(i) for i in range(12)] + ["1", "not-a-number"])

    assert peak[0] <= downloads.MAX_REQUESTS == 4
    assert sorted(failed) == ["3", "not-a-number"]


def test_cache_only_workers_never_download(tmp_path, monkeypatch):
    monkeypatch.setenv(lcm.CACHE_ONLY, "1")
    monkeypatch.setattr(lcm, "_download", lambda *a: pytest.fail("network used"))

    with pytest.raises(LookupError, match="not cached"):
        lcm.fetch(5, "SPOC", cache=tmp_path)
