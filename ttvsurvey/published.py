"""Extract published TESS mid-times (BJD TDB) from arXiv HTML tables.

TOI-216: Dawson et al. 2021 (arXiv:2102.06754), Table 2. AU Mic: Boldog et al.
2025 (arXiv:2501.13575), Tables 3-4. Both use TESS photometry, so agreement is
not independent confirmation.
"""

from __future__ import annotations

import html
import logging
import re
from pathlib import Path

import pandas as pd
import requests

from ttvsurvey.config import BTJD_OFFSET, ROOT, USER_AGENT

LOG = logging.getLogger(__name__)
OUT = ROOT / "data" / "published"
TOI216 = "https://ar5iv.labs.arxiv.org/html/2102.06754"
AUMIC = "https://arxiv.org/html/2501.13575"
NUMBER = re.compile(r"^\d{4}\.\d+$")
GROUND = ("LCO", "Hazelwood", "El Sauce", "ASTEP", "LCOGT")


def _get(url: str) -> str:
    reply = requests.get(url, headers={"User-Agent": USER_AGENT}, timeout=90)
    reply.raise_for_status()
    return reply.text


def _text(fragment: str) -> str:
    bare = re.sub(r"<annotation.*?</annotation>|<[^>]+>", " ", fragment, flags=re.DOTALL)
    return " ".join(html.unescape(bare).split())


def _rows(table: str) -> list[list[str]]:
    return [
        [_text(c) for c in re.findall(r"<t[dh][^>]*>(.*?)</t[dh]>", row, re.DOTALL)]
        for row in re.findall(r"<tr.*?</tr>", table, re.DOTALL)
    ]


def parse_toi216(lines: list[str]) -> dict[str, pd.DataFrame]:
    """``lines``: one text item per table line. Labelled times are ground-based."""
    found: dict[str, list] = {}
    planet, inside, ground = "", False, False
    for i, line in enumerate(lines):
        if line in ("TOI-216b", "TOI-216c"):
            planet, inside = line, False
        elif line.startswith("Mid-transit times"):
            inside, ground = True, False
        elif inside and line.startswith(("Best fit", "Minimum")):
            inside = False
        elif inside and line in GROUND:
            ground = True
        elif inside and NUMBER.match(line):
            if not ground:
                errors = re.findall(r"[\d.]+", lines[i + 1])
                found.setdefault(planet, []).append(
                    (float(line) + BTJD_OFFSET, max(map(float, errors)))
                )
            ground = False
    names = {"TOI-216b": "TOI-216.02", "TOI-216c": "TOI-216.01"}
    return {
        names[k]: pd.DataFrame(v, columns=["tc_bjd", "tc_err"]) for k, v in found.items()
    }


def parse_aumic(rows: list[list[str]]) -> pd.DataFrame:
    """Rows of (designation, 'BJD-2450000 +/- err', ...); TESS rows only."""
    times = []
    for row in rows:
        if len(row) < 2 or not row[0].startswith("TESS"):
            continue
        value, error = re.findall(r"\d+\.\d+", row[1])[:2]
        times.append((float(value) + 2450000.0, float(error)))
    return pd.DataFrame(times, columns=["tc_bjd", "tc_err"])


def _toi216_lines(page: str) -> list[str]:
    for table in re.findall(r'<figure[^>]*class="ltx_table".*?</figure>', page, re.DOTALL):
        if "Mid-transit times" in table:
            pieces = re.sub(r"<annotation.*?</annotation>", "", table, flags=re.DOTALL)
            pieces = re.sub(r"<[^>]+>", " ", pieces.replace("</tr>", "\n"))
            return [" ".join(x.split()) for x in html.unescape(pieces).split("\n") if x.strip()]
    raise ValueError("TOI-216 mid-time table not found")


def _aumic_tables(page: str) -> dict[str, pd.DataFrame]:
    out = {}
    for table in re.findall(r"<figure[^>]*ltx_table.*?</figure>", page, re.DOTALL):
        caption = _text(table[: table.find("<table")] if "<table" in table else table)
        caption += _text("".join(re.findall(r"<figcaption.*?</figcaption>", table, re.DOTALL)))
        match = re.search(r"Observed mid-transit times.*?AU Mic ([bc])", caption)
        if match:
            out[f"AU_Mic_{match[1]}"] = parse_aumic(_rows(table))
    if not out:
        raise ValueError("AU Mic mid-time tables not found")
    return out


def _save(name: str, frame: pd.DataFrame, reference: str, out: Path) -> None:
    out.mkdir(parents=True, exist_ok=True)
    frame.assign(reference=reference, shared_photometry="TESS").to_csv(
        out / f"{name}.csv", index=False
    )
    LOG.info("%s: %d published times", name, len(frame))


def fetch_all(out: Path = OUT) -> None:
    for name, frame in parse_toi216(_toi216_lines(_get(TOI216))).items():
        _save(name, frame, "arXiv:2102.06754", out)
    for name, frame in _aumic_tables(_get(AUMIC)).items():
        _save(name, frame, "arXiv:2501.13575", out)


if __name__ == "__main__":
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    fetch_all()
