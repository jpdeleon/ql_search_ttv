"""Command line: python -m ttvsurvey <step>."""

from __future__ import annotations

import argparse
import importlib
import logging
import os

import pandas as pd

from ttvsurvey.config import RESULTS_DIR

LOG = logging.getLogger("ttvsurvey")
WORKERS = 30
NICENESS = 18  # shared machine: stay out of the way

STEPS = ("sample", "controls", "targets", "inventory", "leads", "recovery", "discovery", "inject", "rank", "blends", "blind", "agol", "pilot")


def main(argv: list[str] | None = None) -> None:
    parser = argparse.ArgumentParser(prog="ttvsurvey", description=__doc__)
    parser.add_argument("step", choices=STEPS)
    parser.add_argument("--workers", type=int, default=WORKERS)
    parser.add_argument("--stars", type=int, default=200, help="pilot sample size")
    args = parser.parse_args(argv)
    os.nice(max(0, NICENESS - os.nice(0)))
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(name)s %(message)s")
    RESULTS_DIR.mkdir(exist_ok=True)

    if args.step in ("sample", "targets", "inventory"):
        importlib.import_module(f"ttvsurvey.step_{args.step}").run()
    elif args.step == "controls":
        from ttvsurvey import observed_controls

        observed_controls.main()
    elif args.step == "recovery":
        from ttvsurvey import step_recovery, step_recovery_young

        step_recovery.run()
        step_recovery_young.run()
    elif args.step == "discovery":
        from ttvsurvey import step_timing

        table = pd.read_csv(
            RESULTS_DIR / "inventory_young.csv", dtype={"tic_id": str, "gaia_dr3_id": str}
        )
        step_timing.run(table, "discovery", workers=args.workers)
    elif args.step == "inject":
        from ttvsurvey import step_injection

        step_injection.run(workers=args.workers)
    elif args.step == "blends":
        from ttvsurvey import step_blends

        step_blends.run()
    elif args.step == "leads":
        from ttvsurvey import step_leads

        step_leads.run(workers=args.workers)
    elif args.step == "blind":
        from ttvsurvey import step_blind

        step_blind.run(workers=args.workers)
    elif args.step == "pilot":
        from ttvsurvey import pilot

        pilot.run(n=args.stars)
    elif args.step == "agol":
        from ttvsurvey import agol

        agol.run(workers=args.workers)
    else:
        from ttvsurvey import step_report

        step_report.run()

if __name__ == "__main__":
    main()
