# Agol recovery after Quicklook #112

Both revisions used the same frozen observations, 30-minute bins, catalog ephemerides, and 20 null injections. The pre-merge revision was `d497f2635ce1`. The post-merge revision was `64fbc0814b43`.

The [archived runtime patch](benchmark_runtime.patch) reduces the GLS frequency batch size and makes the river plot draw its O−C panel when timing residuals exist. To reproduce the post-merge figures, apply that patch to the clean post-merge checkout under `runs/post112/quicklook/`, then run `PYTHONPATH=runs/post112/quicklook MPLBACKEND=Agg MEMORY_PER_CPU_GB=6 scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.agol_rebenchmark --post112 --figures --workers 1`.

The Wōtan GP fits used `--flatten-method gp --gp-kernel squared_exp --gp-kernel-size 1`. Quicklook passed that squared-exponential kernel to Wōtan with no transit-training mask. The `gp-joint` fits used a separate rotation GP. All methods retained the target transits and used `--custom-ephem --ttv-search` with the catalog ephemeris. Enabling `--mask-ephem` in this revision removes masked cadences from the raw light curve before timing. A transit-masked, simple exponential-kernel GP therefore has no measured recovery rate in this comparison. [Supported kernels](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/cli/app.py#L39) · [Ephemeris masking](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/tql.py#L592) · [Wōtan arguments](https://github.com/jpdeleon/quicklook/blob/64fbc0814b4335a11a664748659a52cfcad32a9c/quicklook/tql.py#L2190)

The table covers all 94 archive-flagged planets. Survey recovery uses the planet or visit route. Native vetting uses Quicklook’s final detection flag.

| Method | Decision | Before | After | Change (percentage points) | Gained | Lost |
|---|---|---|---|---:|---|---|
| biweight | Survey recovery | 11/94 (11.7%) | 11/94 (11.7%) | +0.0 | None | None |
| biweight | Native vetting | 4/94 (4.3%) | 4/94 (4.3%) | +0.0 | None | None |
| gp | Survey recovery | 5/94 (5.3%) | 5/94 (5.3%) | +0.0 | None | None |
| gp | Native vetting | 2/94 (2.1%) | 2/94 (2.1%) | +0.0 | None | None |
| gp-joint | Survey recovery | 6/94 (6.4%) | 6/94 (6.4%) | +0.0 | None | None |
| gp-joint | Native vetting | 5/94 (5.3%) | 5/94 (5.3%) | +0.0 | None | None |

Of 146 planets, 145 had usable photometry for all three methods. The frozen cache had no light curve for Kepler-1625 b.

The historical native-cadence reduction recovered 23/94 (24.5%). At 30-minute cadence the three methods together recovered 12/94 (12.8%). Both reductions recovered 9 planets, the historical reduction alone recovered 14, and the 30-minute methods alone recovered 3 (KOI-13 b, TOI-1136 e, TOI-2525 b). Both missed 68. The cadence and reduction changed together, so this comparison cannot isolate a software-revision effect.

[Per-planet decisions](agol2025_quicklook.csv) · [Paired counts](paired_recovery.csv) · [Method overlap by planet and host](paired_methods.csv)

## Timing coverage at 30-minute cadence

All 94 archive-flagged planets had usable photometry. For 33/94, all three methods returned zero timed transits.

| Method | Zero timed transits | 1–2 timed transits | 3+ timed transits |
| --- | ---: | ---: | ---: |
| biweight | 39 | 23 | 32 |
| gp | 51 | 19 | 24 |
| gp-joint | 45 | 16 | 33 |

## Where the two GP methods disagree

Both methods recovered 3 planets. Wōtan GP alone recovered 2, GP-joint alone recovered 3, and 86 passed neither. Their union recovered 8/94. The table lists survey decisions with the number of timed transits, the timing p-value after dropping the worst transit, and median transit signal-to-noise.

| Planet | Recovered by | Wōtan GP epochs / p / S/N | GP-joint epochs / p / S/N |
| --- | --- | --- | --- |
| KOI-13 b | Wōtan GP | 144 / 4.87e-56 / 30.7 | 155 / 0.609 / 32.0 |
| TOI-1130 c | GP-joint | 2 / unavailable / 22.1 | 8 / 6.38e-21 / 45.9 |
| TOI-199 b | GP-joint | 9 / 0.0226 / 90.0 | 9 / 1.05e-202 / 63.1 |
| TOI-2525 b | Wōtan GP | 5 / 1.2e-06 / 12.6 | 4 / 1.52e-44 / 8.2 |
| TOI-270 c | GP-joint | 9 / 0.0928 / 12.3 | 33 / 4.76e-54 / 11.8 |

## Recovery by timing route

Of 14 historical-only recoveries, 13 passed only the historical visit test. The historical planet route alone recovered the following among those losses: WASP-148 b. The 30-minute methods recovered 0/94 through the visit route.

Using only the planet route on both reductions, the historical run recovered 8/94, and at least one of the three 30-minute methods recovered 12/94. They shared 7 planet-route recoveries. The latter count combines three methods and the cadences differ. [Decisions by planet, method and timing route](historical_route_comparison.csv)

Replaying the same historical visit test on the same flux recovered 22/94 at native cadence and 0/94 after 30-minute binning. Of the historical recoveries, 15 depended on the visit route alone. This paired experiment isolates the effect of binning on that route. [Paired visit fits](../agol_visit_cadence/README.md) · [Transit-window sampling](../agol_visit_cadence/window_coverage.md)

## What survey issue #15 measured

The archived Agol result was 23/94 (24.5%) both before the issue work (`9cb1b87`) and when PR #20 completed it (`7f06876`). The catalog, measured epochs, timing results, Agol driver and discovery timing module were byte-for-byte identical at those two revisions. The stored 23 recoveries therefore represent one measurement. Issue #15 tested empirical vetting of flagged sectors and calibrated cross-sector searches. It did not produce a second matched Agol measurement that could establish an improvement in that rate. The paired Quicklook #112 measurements above are a separate experiment. [Survey issue #15](https://github.com/jpdeleon/ql_search_ttv/issues/15) · [Repository changes through PR #20](https://github.com/jpdeleon/ql_search_ttv/compare/9cb1b87...7f06876) · [Survey outcomes](../../results/sector_gp/NOTES.md)

## Empirical false-alarm probability

| Method | Sample | Planets | Finite before | Finite after | Changed among paired finite values |
|---|---|---:|---:|---:|---:|
| biweight | all observed | 145 | 19 | 19 | 0 |
| biweight | archive flagged | 94 | 16 | 16 | 0 |
| gp | all observed | 145 | 12 | 12 | 0 |
| gp | archive flagged | 94 | 10 | 10 | 0 |
| gp-joint | all observed | 145 | 28 | 28 | 0 |
| gp-joint | archive flagged | 94 | 18 | 18 | 0 |

Each run requested 20 constant-period injections. The aggregate stores the empirical FAP and final vetting decision. Individual off-phase control scores and usability counts were outside the saved benchmark fields. [Paired FAP coverage and changes](paired_null.csv)

## Figures for planets passing native vetting

Each linked PNG has a river diagram on the left and the measured timing residuals with uncertainties on the right. The archive flag identifies membership in the 94-planet recovery denominator. Each method link gives its number of timed transits.

| Planet | Archive flagged | Biweight | GP | GP-joint |
| --- | --- | --- | --- | --- |
| TOI-1130 c | Yes | — | — | [8](TOI-1130_c/gp-joint_river.png) |
| TOI-199 b | Yes | [9](TOI-199_b/biweight_river.png) | — | [9](TOI-199_b/gp-joint_river.png) |
| TOI-216.01 | Yes | [12](TOI-216.01/biweight_river.png) | [12](TOI-216.01/gp_river.png) | [12](TOI-216.01/gp-joint_river.png) |
| TOI-2202 b | Yes | — | [31](TOI-2202_b/gp_river.png) | [31](TOI-2202_b/gp-joint_river.png) |
| TOI-2525 c | Yes | [6](TOI-2525_c/biweight_river.png) | — | — |
| TOI-270 c | Yes | [10](TOI-270_c/biweight_river.png) | — | [33](TOI-270_c/gp-joint_river.png) |
| WASP-39 b | No | — | [6](WASP-39_b/gp_river.png) | — |
