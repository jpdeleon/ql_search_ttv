# Full-frame blind transit search

Partial as of 2026-12-11 08:56 UTC. The [input catalog](../discovery_coverage/ffi_host_sectors.csv) contains 90,206 distinct Gaia sources and 104,222 TIC–pipeline groups. Quicklook completed all listed pipelines for 0/90,206 sources.

| Successful groups | Failed | Ambiguous identity | Pending |
| ---: | ---: | ---: | ---: |
| 0 | 0 | 0 | 104,222 |

The batch checkpoint records 0 flagged cadence groups. 0 passed the source-identity checks in successful TIC–pipeline groups.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Each pipeline is searched separately at each measured cadence. Target fits and figures are stored in `TIC<id>/<pipeline>/<cadence>s/`. [Host outcomes and errors](host_pipeline_results.csv) · [Machine-readable summary](summary.json)
