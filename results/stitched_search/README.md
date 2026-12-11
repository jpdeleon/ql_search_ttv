# Blind discovery search on two-minute SPOC light curves

As of 2026-12-11 09:49 UTC, 15/10,200 catalog hosts have successful direct fits from native Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. 12 failed, 10,170 are pending and 3 have no published product under the catalog TIC.

Quicklook returned a vetted TTV flag for 3/15 completed hosts. These automated flags require inspection of the light curves.

The search runs `ql run --ttv-search` on the cached SPOC sectors for each TIC. [Input catalog](../discovery_coverage/hosts_under_1gyr.csv) · [Sector products](../discovery_coverage/spoc_products.csv) · [Host outcomes and errors](../discovery_coverage/stitched_hosts.csv) · [Counts](summary.json)

### Automated flags on direct catalog hosts

| TIC | Timed epochs | Review figures |
| --- | ---: | --- |
| 12743469 | 3 | [River plot](TIC12743469/blind_river.png) · [Timing residuals](TIC12743469/blind_ttv.png) · [Individual transits](TIC12743469/blind_ttv_transits.png) |
| 319935128 | 19 | [River plot](TIC319935128/blind_river.png) · [Timing residuals](TIC319935128/blind_ttv.png) · [Individual transits](TIC319935128/blind_ttv_transits.png) |
| 91949065 | 17 | [River plot](TIC91949065/blind_river.png) · [Timing residuals](TIC91949065/blind_ttv.png) · [Individual transits](TIC91949065/blind_ttv_transits.png) |

The pilot inspection attributed the signals on TICs 12743469, 319935128 and 91949065 to stellar variability. That interpretation awaits independent inspection. The timing statistic on TIC 319935128 passed after each of five sector omissions, and TIC 91949065 passed after all six. For TIC 12743469, either omission left fewer than three timings. These tests assess timing repeatability. [Pilot inspection](../../README.md#pilot-search-of-other-young-members) · [Epochs and sectors](../discovery_coverage/pilot_flag_epochs_by_sector.csv) · [Omission tests](../discovery_coverage/pilot_flag_sector_omissions.csv)

Sector 39 also produced an automated flag in the archive parent aperture for planned TIC 1310815606. Its host association remains unresolved. [Parent aperture and blend checks](TIC301300706/README.md)

### Single-sector sample aged 100 to under 1,000 Myr

A seeded sample (NumPy PCG64, seed 0) drew 10 TICs without replacement from 1,528 previously unsearched nonbenchmark hosts with one listed sector and a cached product, sorted by TIC as text. 9/10 completed, 1 failed and 0 are pending. 0 completed hosts received a vetted flag. [Eligible pool](../discovery_coverage/older_single_sector_pool.csv) · [Selection](../discovery_coverage/older_single_sector_sample.csv) · [Per-host results](older_single_sector_results.csv)

### Aperture-flux follow-up

The primary counts above use PDCSAP. These separate searches use SAP from the same SPOC product after the corrected flux failed the positivity check.

Across 12 failed hosts, 14/14 audited sector products meet the 1% nonpositive-flux limit in SAP. The estimated target fraction of the aperture ranges from 1.3% to 31.0%. [Flux counts and crowding by sector](positivity_failures_by_sector.csv)

Reproduce the flux counts with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.discovery_flux_audit`. To replay one fit, use `PYTHONPATH=runs/post112/quicklook:. MPLBACKEND=Agg scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.discovery_flux_audit --fit-sap TIC_NUMBER`.

Of 12 completed SAP searches, 1 timed at least one transit and 0 returned a vetted flag.

- TIC1121971996 · [Primary outcome](TIC1121971996/blind.json) · [SAP diagnostic](TIC1121971996/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC179635715 · [Primary outcome](TIC179635715/blind.json) · [SAP diagnostic](TIC179635715/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC253721744 · [Primary outcome](TIC253721744/blind.json) · [SAP diagnostic](TIC253721744/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC286072425 · [Primary outcome](TIC286072425/blind.json) · [SAP diagnostic](TIC286072425/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC28725672 · [Primary outcome](TIC28725672/blind.json) · [SAP diagnostic](TIC28725672/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC292508656 · [Primary outcome](TIC292508656/blind.json) · [SAP diagnostic](TIC292508656/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC323671287 · [Primary outcome](TIC323671287/blind.json) · [SAP diagnostic](TIC323671287/sap_diagnostic/result.json) · 54 timed epochs, vetted flag no
- TIC350820965 · [Primary outcome](TIC350820965/blind.json) · [SAP diagnostic](TIC350820965/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC463485098 · [Primary outcome](TIC463485098/blind.json) · [SAP diagnostic](TIC463485098/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC70723074 · [Primary outcome](TIC70723074/blind.json) · [SAP diagnostic](TIC70723074/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC70787781 · [Primary outcome](TIC70787781/blind.json) · [SAP diagnostic](TIC70787781/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC84177192 · [Primary outcome](TIC84177192/blind.json) · [SAP diagnostic](TIC84177192/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
