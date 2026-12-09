"""Retrieval date, query and checksum for every catalog snapshot."""

from __future__ import annotations

import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path


# Calibrated gp-joint revision used by the saved empirical-null searches.
QUICKLOOK_NULL_REVISION = "d497f2635ce1f1e8c2f5675489149338acd64f06"


def md5_file(path: Path) -> str:
    return _hash_file(path, hashlib.md5())


def sha256_file(path: Path) -> str:
    return _hash_file(path, hashlib.sha256())


def _hash_file(path: Path, digest) -> str:
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def write_snapshot(path: Path, query: str, source: str) -> dict:
    """Write ``<path>.meta.json`` next to a downloaded file and return it."""
    meta = {
        "file": Path(path).name,
        "retrieved_utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "source": source,
        "query": query,
        "sha256": sha256_file(path),
    }
    Path(f"{path}.meta.json").write_text(json.dumps(meta, indent=2) + "\n")
    return meta
