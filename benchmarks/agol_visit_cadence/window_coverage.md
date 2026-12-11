# Visit-test sampling across all 94 archive-flagged Agol planets

At native cadence, 89/94 planets had at least one predicted transit with ten samples within 0.04 days of mid-transit. After the benchmark's 30-minute binning, 0/94 did. The largest count in any binned window was five. Consequently every binned planet fails the historical visit test's sampling requirement before the visit-offset fit. Native-cadence eligibility alone does not establish a timing detection.

The count uses the frozen sectors and reduction for each planet, the catalog ephemeris, and each predicted mid-transit between the first and last observed timestamps. For each mid-transit the window is open at both ends. Timestamps are counted after the same per-sector binning as the Quicklook benchmark. The calculation checks the minimum near-transit count only. Full fits additionally require window coverage, usable visit fits and a significant visit-offset statistic.

[Per-planet window counts](epoch_window_counts.csv) · [Frozen planet catalog](../../results/agol2025_planets.csv) · [Visit test at the replay revision](https://github.com/jpdeleon/quicklook/blob/0b57d1ff8c13789a3cca1bacea0f77f61006843e/quicklook/ttv_local.py)
