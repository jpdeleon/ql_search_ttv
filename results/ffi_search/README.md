# Full-frame blind transit search

Partial as of 2026-12-11 12:38 UTC. The [input catalog](../discovery_coverage/ffi_host_sectors.csv) contains 90,206 distinct Gaia sources and 104,222 TIC–pipeline groups. Quicklook completed all listed pipelines for 2/90,206 sources.

| Successful groups | Failed | Ambiguous identity | Pending |
| ---: | ---: | ---: | ---: |
| 2 | 0 | 27 | 104,193 |

For 9 Gaia sources, every listed group has an ambiguous identity. Another 43 sources have both an excluded group and at least one group with an unambiguous catalog identity.

The batch checkpoint records 0 flagged cadence groups. 0 passed the source-identity checks in successful TIC–pipeline groups.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Each pipeline is searched separately at each measured cadence. Target fits and figures are stored in `TIC<id>/<pipeline>/<cadence>s/`. [Host outcomes and errors](host_pipeline_results.csv) · [Machine-readable summary](summary.json)

Of 92,098 distinct catalog TICs, 0 appear in the benchmark list and 0 additional TICs appear in the control lists. 26 TICs have conflicting Gaia assignments and are excluded from the blind fits. [Input catalog counts](../discovery_coverage/ffi_summary.json)
