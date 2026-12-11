# Single-sector GP false-alarm calibration

As of 2026-12-11 09:37 UTC, 0/10 candidate sectors pass the conditional survey-wide threshold, 5/10 cannot pass, and 5 await a final decision.

Each trial injects a constant-period transit into the masked photometry. An exceedance is a usable draw with a null statistic at least as extreme as the observed one. The search-family correction uses the full number of searches recorded for each candidate. A candidate stops early when even zero further exceedances cannot give an adjusted p-value at or below 0.05.

| TIC | Sector | Attempted | Usable | Exceedances | Decision |
| --- | ---: | ---: | ---: | ---: | --- |
| 154304816 | 84 | 788 | 783 | 1 | Cannot pass |
| 166540320 | 56 | 97 | 97 | 1 | Cannot pass |
| 184892124 | 46 | 5,000 | 4,995 | 0 | In progress |
| 21223786 | 45 | 5,000 | 4,993 | 0 | In progress |
| 270618239 | 82 | 4,670 | 4,668 | 0 | In progress |
| 853388144 | 90 | 608 | 604 | 1 | Cannot pass |
| 175604551 | 88 | 1,000 | 1,000 | 0 | In progress |
| 234882234 | 87 | 92 | 89 | 1 | Cannot pass |
| 2778144 | 45 | 1,000 | 993 | 0 | In progress |
| 321947833 | 11 | 67 | 67 | 1 | Cannot pass |

For TIC 175604551 in sector 88 the entire allowed injection offset spans 86.4 seconds (0.130% of the orbit), shorter than a 120-second exposure. More draws refine the conditional probability within that interval. Phases outside it remain untested. [Sampling audit for all ten sectors](phase_sampling_audit.csv). Reproduce the table from the saved summary with the same command below using `--phase-audit`.

[Original screen](../empirical_vetted.csv) · [Detailed counts and final p-value bounds](summary.csv) · [Original injection replay](archive_replay.csv)

Quicklook revision `d497f2635ce1f1e8c2f5675489149338acd64f06`. Refresh the checkpoint with `PYTHONPATH=runs/null/quicklook scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.deep_null --report-only`.
