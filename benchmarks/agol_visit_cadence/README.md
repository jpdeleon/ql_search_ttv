# Cadence comparison for the historical Agol visit test

As of 2026-12-11 09:15 UTC, 64/94 archive-flagged planets completed and 30 remain. Among completed planets, 13/64 passed at the original cadence and 0/64 passed after averaging into 30-minute bins. The native-cadence visit count, p-value and pass decision reproduce the archive for 64/64 planets.

Both fits use the same cached flux, sectors, catalog ephemeris, historical visit test, seed and ten error-calibration injections. A pass here refers to the visit test alone.

[Paired results](visit_cadence.csv) · [Archived visits](../../results/agol2025_timing.csv) · [Window coverage for all 94 planets](window_coverage.md) · [Frozen planet catalog](../../results/agol2025_planets.csv)

Reproduce with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.agol_visit_cadence`. Add `--report-only` to summarize saved fits.
