# TOI-1136 b timing prediction on later TESS sectors

Fitting a linear ephemeris to 12 published transits in sectors 14 and 15 reduced the median absolute prediction error in sectors 21, 22, 41 and 48 from 764.1 to 304.6 minutes. All 22 published later transits arrived earlier than either linear prediction. The catalog transit duration is 124.2 minutes.

| Input ephemeris | Later reference transits | Predictions within half a transit duration | Quicklook timings within half a duration of a reference |
| --- | ---: | ---: | ---: |
| Frozen catalog | 22 | 0/22 | 0/22 across three methods |
| Early linear fit | 22 | 1/22 | 0/22 across three methods |

Quicklook completed six fits using 30-minute SPOC data with biweight, GP and joint GP detrending. For each ephemeris, biweight returned one transit time and the two GP methods returned none. With the early ephemeris, the biweight measurement was 470.5 minutes later than published epoch 182. None of the six fits passed survey recovery or final vetting. This targeted experiment uses different sectors from the full-catalog benchmark and contributes no additional catalog recovery.

The 12 early and 22 later published transit times come from Dai et al. The early fit uses inverse-variance weighting. Each prediction uses the published epoch number. Later published times were reserved for scoring. They use the same TESS photometry as the Quicklook test. [Published measurements and sample assignments](reference_epochs.csv) · [Predictions for all 22 epochs](predictions.csv) · [Six fit summaries](comparison.csv) · [Measured epoch comparison](paired_epochs.csv)

The per-fit JSON files record the Quicklook arguments, revision and fitted epochs. The six river plots use the same ephemeris and method names as the JSON files. Replay using the pinned Quicklook checkout and local cache with `PYTHONPATH=runs/post112/quicklook:. MPLBACKEND=Agg MEMORY_PER_CPU_GB=4 scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.ephemeris_holdout`.
