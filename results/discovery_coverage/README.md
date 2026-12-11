# Under-1-Gyr discovery search coverage

As of 2026-12-11 09:49 UTC, 10,200 TICs account for 24,119 listed host–sector pairs. The manifest records 24,103 cached two-minute SPOC products, 16 pairs absent from the official sector lists and 0 unresolved pairs.

| Age | Eligible hosts | All obtainable sectors cached | All obtainable sectors searched | Failed | No published product under this TIC |
| --- | ---: | ---: | ---: | ---: | ---: |
| 100 to under 1000 myr | 3,622 | 3,621 | 10 | 1 | 1 |
| under 100 myr | 6,578 | 6,576 | 5 | 11 | 2 |

The search columns count native stitched searches on the requested TIC. The per-host table also records historical pilot and single-sector coverage, verified archive parents and same-Gaia aliases.

[Host catalog](hosts_under_1gyr.csv) · [SPOC products](spoc_products.csv) · [Per-host coverage](stitched_hosts.csv) · [Coverage by age](stitched_coverage_by_age.csv) · [Full-frame inventory](ffi_summary.json)

Refresh with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.discovery_coverage --stitched`.

The estimated FITS input footprint for 477,605 full-frame products is 217.0 GB. The estimate uses median file sizes from 243 cached products grouped by pipeline and sector range. It covers the full input collection and excludes generated results. [Size estimates by group](ffi_cache_size_estimate.csv) · [Full-frame run status](../ffi_search/README.md)

Direct stitched searches have 15 successful hosts, 12 failed hosts and 10,170 pending hosts. 3 hosts have no published product under their catalog TIC. The per-host table links the saved result and records the error message for each failure.

The [existing pilot fit audit](pilot_existing_fits.csv) records four target-matched SPOC products from runs that encountered an existing output. All four saved the TTV search flag and none reported a timing detection. The original pilot completion count remains 184/200.

The [pilot flux audit](pilot_nonpositive_by_sector.csv) reproduces all eleven logged non-positive corrected-flux fractions from the original 13 sector products. Each host exceeded the 1% limit after pooling its sectors. The aperture-flux fraction stayed below 1% in every sector.

TIC 253181080 originally failed its TIC lookup. The [offline rerun](../stitched_search/TIC253181080/blind.json) used sectors 99, 101, found a 14.385-day peak (SDE 8.92), and timed 0 transits.

The [sector 92 replay for TIC 323671287](TIC323671287_s092/result.json) timed 24 transits at 0.78838 days.

[Sector 92 timing comparison for TIC 323671287](TIC323671287_s092/README.md)

The three archived pilot TTV flags were replayed against a linear ephemeris with each contributing sector omitted. TIC 319935128 passed the timing cut in all five omissions, TIC 91949065 in all six. TIC 12743469 had only three timings across two sectors and neither omission left enough timings to test. [Sector-omission results](pilot_flag_sector_omissions.csv)

| Pilot-flagged TIC | Pilot period (days) | Stitched period (days) | Timed transits | Stitched vetted flag |
| --- | ---: | ---: | ---: | --- |
| [12743469](../stitched_search/TIC12743469/blind.json) | 15.91137 | 15.91137 | 3 | True |
| [319935128](../stitched_search/TIC319935128/blind.json) | 4.75173 | 4.75173 | 19 | True |
| [91949065](../stitched_search/TIC91949065/blind.json) | 7.46000 | 7.46000 | 17 | True |

Across 3 completed replays with a pilot archive, 39 of 39 distinct host–epoch pairs have timings in both runs. The largest absolute midtime difference is 0 seconds. [Per-epoch replay comparison](pilot_native_replay_epochs.csv)

The [alternate-reduction timing comparison](pilot_alternate_timing_summary.csv) uses cached QLP and TESS-SPOC photometry from the historical pilot sectors. Fits used the pilot TLS period, reference midtime and duration, masked detrending, and the survey planet-level timing test. Only TIC 319935128 in QLP passed (1/6 host–reduction pairs). Its ten shared midtimes differed from the pilot by a median absolute 64.7 minutes. The TESS-SPOC reduction for that host covered three of five pilot sectors and matched five midtimes within a median absolute 1.93 minutes. Shared-epoch O−C values use a separate weighted linear ephemeris per reduction, fitted on those same epochs. All reductions use TESS observations. [Epoch measurements](pilot_alternate_timing_epochs.csv)

With the same masked biweight detrending and timing fit, QLP and SPOC for TIC 319935128 still differed by a median absolute 41.9 minutes on nine epochs also timed by the pilot. [Common-method results for all three pilot flags](pilot_same_method_summary.csv) · [Per-epoch comparison](pilot_same_method_epochs.csv)

A separate check averaged the 120-second SPOC samples over QLP's 200- or 600-second exposure windows, weighting by time overlap and retaining windows with at least 95% SPOC coverage. Both fits used those same timestamps, yielded ten timings each, and passed the planet-level timing test. The nine shared timings differed by a median absolute 34.7 minutes. [Matched-cadence epochs](TIC319935128_pipeline_comparison/matched_cadence_epochs.csv) · [Coverage by sector](TIC319935128_pipeline_comparison/coverage.csv)
