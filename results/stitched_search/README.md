# Blind discovery search on two-minute SPOC light curves

As of 2026-12-11 08:32 UTC, 15/10,200 catalog hosts have successful direct fits from native Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. 12 failed, 10,170 are pending and 3 have no published product under the catalog TIC.

Quicklook returned a vetted TTV flag for 3/15 completed hosts. These automated flags require inspection of the light curves.

The search runs `ql run --ttv-search` on the cached SPOC sectors for each TIC. [Input catalog](../discovery_coverage/hosts_under_1gyr.csv) · [Sector products](../discovery_coverage/spoc_products.csv) · [Host outcomes and errors](../discovery_coverage/stitched_hosts.csv) · [Counts](summary.json)

### Single-sector sample aged 100 to under 1,000 Myr

A seeded sample (NumPy PCG64, seed 0) drew 10 TICs without replacement from 1,528 previously unsearched nonbenchmark hosts with one listed sector and a cached product, sorted by TIC as text. 9/10 completed, 1 failed and 0 are pending. 0 completed hosts received a vetted flag. [Eligible pool](../discovery_coverage/older_single_sector_pool.csv) · [Selection](../discovery_coverage/older_single_sector_sample.csv) · [Per-host results](older_single_sector_results.csv)

### Aperture-flux follow-up

The primary counts above use PDCSAP. These separate searches use SAP from the same SPOC product after the corrected flux failed the positivity check.

- TIC1121971996 · [Primary outcome](TIC1121971996/blind.json) · [SAP diagnostic](TIC1121971996/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
- TIC179635715 · [Primary outcome](TIC179635715/blind.json) · [SAP diagnostic](TIC179635715/sap_diagnostic/result.json) · 0 timed epochs, vetted flag no
