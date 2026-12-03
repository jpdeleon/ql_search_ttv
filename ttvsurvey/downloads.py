"""AGENTS.md: at most 4 concurrent requests per service, with backoff."""

from __future__ import annotations

import logging
import time
from collections.abc import Callable
from typing import TypeVar

import requests

LOG = logging.getLogger(__name__)
MAX_REQUESTS = 4
ATTEMPTS = 4
FIRST_WAIT_S = 5.0
T = TypeVar("T")


def _status(error: Exception) -> int | None:
    reply = getattr(error, "response", None)
    return getattr(reply, "status_code", None)


def with_backoff(call: Callable[[], T], sleep: Callable[[float], None] = time.sleep) -> T:
    """Retry on HTTP 429 or 5xx, doubling the wait; other errors pass through."""
    for attempt in range(ATTEMPTS):
        try:
            return call()
        except requests.HTTPError as error:
            status = _status(error)
            retriable = status == 429 or (status or 0) >= 500
            if not retriable or attempt == ATTEMPTS - 1:
                raise
            after = error.response.headers.get("Retry-After", "")
            wait = float(after) if after.isdigit() else FIRST_WAIT_S * 2**attempt
            LOG.warning("HTTP %s, retrying in %.0f s", status, wait)
            sleep(wait)
    raise AssertionError("unreachable")
