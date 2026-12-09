"""Run ``ql`` with a synthetic transit multiplied into the downloaded light curve.

Everything after the spec file is passed to the ``ql`` command line unchanged, so
the search, timing and vetting are exactly the survey's. Run with ``.venv-null``:

    python -m ttvsurvey.ql_inject spec.json run --name TIC... --ttv-search ...
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

from ttvsurvey.injection import InjectionSpec, inject


def injected_lc(lc, spec: InjectionSpec):
    """A copy of ``lc`` with the injected transits."""
    out = lc.copy()
    out.flux = inject(lc.time.value, lc.flux.value, spec) * lc.flux.unit
    return out


def main(argv: list[str] | None = None) -> None:
    argv = sys.argv[1:] if argv is None else argv
    spec = InjectionSpec(**json.loads(Path(argv[0]).read_text()))

    from quicklook.cli.app import app
    from quicklook.tql import TessQuickLook

    original = TessQuickLook.get_lc

    def get_lc(self, **kwargs):
        return injected_lc(original(self, **kwargs), spec)

    TessQuickLook.get_lc = get_lc
    app(args=argv[1:])


if __name__ == "__main__":
    main()
