# Activity checks on archived discovery timings

Of 108 discovery signals, 86 have archived transit timings. The review assessed all 1,127 timed epochs on those 86 signals for spot-crossing anomalies and possible flares. The other 22 signals have no timed epochs. The classifier marked 56/1,127 epochs for possible spot crossings and 1/1,127 for a possible flare. These are photometric flags.

Replaying the original vetting decisions reproduced all 86. With activity flags included, the same two signals passed both a timing route and automated vetting. Independent inspection of the individual transits is pending. [Decisions for all 86 signals](signals.csv) · [Per-epoch flags](epochs.csv) · [Counts](summary.json)

| Signal | Evidence for review |
| --- | --- |
| CTOI-238611475.01 | [28 transit panels](../figures/CTOI-238611475.01_transits.pdf) · [Epochs by PDF page and row](CTOI-238611475.01_epochs.csv) |
| TOI-6705.01 | [11 transit panels](../figures/TOI-6705.01_transits.pdf) · [Epochs by PDF page and row](TOI-6705.01_epochs.csv) · [SPOC and QLP timing comparison](TOI-6705.01_qlp_comparison.csv) · [Aperture dilution](TOI-6705.01_aperture_dilution.csv) · [Neighbor photometry](TOI-6705.01_tic_photometry.csv) |

The replay uses the [original timing decisions](../discovery_timing.csv), [measured epochs](../discovery_epochs.csv), and cached photometry for the original reduction. Run it with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.activity_review`.
