# Matching controls with measured two-minute SPOC photometry

Of 498 archive-flagged benchmark planets, 474 have measured control matches on 407 distinct control TICs. The eligible pool contained 1381 planets. Matching used transit depth, TESS magnitude, orbital period, observed sector count and measured flux variability.

112/474 pairs have identical sector counts. The median benchmark-to-control variability ratio is 1.86. The matched controls therefore retain differences in coverage and variability.

[All pair assignments and unmatched reasons](controls.csv) · [Counts](summary.json) · [Measured variability by sector](sectors.csv) · [Blind Quicklook control outcomes](../../benchmarks/matched_controls/README.md)

Reproduce the assignments with the cached catalog inputs and `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.observed_controls --from-sectors`.
