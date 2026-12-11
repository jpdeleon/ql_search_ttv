# TOI-6109 visit timing

Both planets completed the raw-flux visit test on the saved TESS sectors 18, 58 and 85. All six planet–visit fits have published measurements on every fitted cycle (11 cycles for b and 7 for c). Each offset uses the catalog epoch and period for that planet. The local measurement fits a single offset to the visit. The published comparison takes the median of the individual offsets on the same cycles.

In sector 58, b arrived 170 ± 4 minutes late and c arrived 28 ± 4 minutes early. The corresponding published medians are +161.36 and −35.89 minutes. Both reductions use the same TESS photometry. The tabulated local uncertainties describe the visit fits. Most published individual mid-times lack errors, so these differences have no combined significance estimate.

[Timing figure](visit_timing.png) · [Six visit comparisons](visit_comparison.csv) · [Local visit fits](../../../results/recovery_toi6109_visits.csv) · [Published times for b](../../../data/published/TOI-6109_b.csv) · [Published times for c](../../../data/published/TOI-6109_c.csv)

Reproduce with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey recovery` using the archived gallery light curve for TIC 384984325 and the local catalog snapshot at `catalog/nexsci_transiting_all.csv`.
