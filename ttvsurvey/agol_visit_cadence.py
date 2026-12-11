"""Replay the historical visit test on identical Agol photometry at two cadences."""
import os

import pandas as pd

from ttvsurvey import lightcurves
from ttvsurvey.agol_rebenchmark import binned_curve
from ttvsurvey.config import RESULTS_DIR, ROOT, SETTINGS
from ttvsurvey.step_timing import ephemeris
from ttvsurvey.timing import local_visits


def run():
    os.environ[lightcurves.CACHE_ONLY] = "1"
    folder = ROOT / "benchmarks/agol_visit_cadence"
    folder.mkdir(exist_ok=True)
    planets = pd.read_csv(RESULTS_DIR / "agol2025_planets.csv", dtype={"tic_id": str})
    original = pd.read_csv(RESULTS_DIR / "agol2025_timing.csv", dtype={"tic_id": str, "sectors": str})
    sample = planets.loc[planets.ttv_flag.eq(1)].merge(
        original[["planet_id", "tic_id", "author", "sectors", "visit_route_pass"]],
        on=["planet_id", "tic_id"], how="left", validate="one_to_one")
    if len(sample) != 94 or sample.author.isna().any():
        raise ValueError("Expected frozen photometry for all 94 archive-flagged planets")
    path = folder / "visit_cadence.csv"
    rows = pd.read_csv(path, dtype={"tic_id": str}).to_dict("records") if path.exists() else []
    completed = {r["planet_id"] for r in rows}
    for planet in sample.sort_values("planet_id").itertuples():
        if planet.planet_id in completed:
            continue
        lc = lightcurves.fetch(int(planet.tic_id), planet.author)
        if lc is None or lc.meta["sectors"] != list(map(int, planet.sectors.split())):
            raise ValueError(f"Cached photometry mismatch for {planet.planet_id}")
        binned = binned_curve(lc)
        eph = ephemeris(planet)
        record = dict(planet_id=planet.planet_id, tic_id=planet.tic_id, author=planet.author,
                      sectors=planet.sectors, archived_visit_pass=planet.visit_route_pass)
        for label, time, flux in (("native", lc.time, lc.flux),
                                  ("binned", binned.time.value, binned.flux.value)):
            result, _ = local_visits(time, flux, eph)
            visits, p = result["n_usable_visits"], result["local_visit_pvalue"]
            record.update({f"{label}_cadences": len(time), f"{label}_visits": visits,
                           f"{label}_p": p, f"{label}_pass": visits >= SETTINGS.min_visits_visit_route
                           and p < SETTINGS.pvalue_max})
        rows.append(record)
        table = pd.DataFrame(rows)
        tmp = path.with_suffix(".tmp")
        table.to_csv(tmp, index=False)
        tmp.replace(path)
        print(f"{len(rows)}/{len(sample)} {planet.planet_id}", flush=True)
        (folder / "README.md").write_text(
            "# Cadence comparison for the historical Agol visit test\n\n"
            f"{len(table)}/{len(sample)} archive-flagged planets completed. Among completed planets, "
            f"{table.native_pass.sum()}/{len(table)} pass at the original cadence and "
            f"{table.binned_pass.sum()}/{len(table)} pass after averaging into 30-minute bins. "
            f"{(table.native_pass != table.archived_visit_pass).sum()} original-cadence decisions differ "
            "from the archive.\n\nBoth fits use the same cached flux, sectors, catalog ephemeris, "
            "historical visit test, seed and ten error-calibration injections. Only the input binning "
            "changes. A pass here refers to the visit test alone.\n\n"
            "[Paired visit results](visit_cadence.csv) · [Window coverage for all 94 planets](window_coverage.md) · [Frozen planet catalog](../../results/agol2025_planets.csv)\n\n"
            "Reproduce with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.agol_visit_cadence`.\n")


if __name__ == "__main__":
    run()
