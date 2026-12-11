# Full-frame blind transit search

Finished as of 2026-12-11 12:44 UTC. The [input catalog](manifest.csv) contains 2 distinct Gaia sources and 2 TIC–pipeline groups. Quicklook completed all listed pipelines for 2/2 sources.

| Successful groups | Failed | Ambiguous identity | Pending |
| ---: | ---: | ---: | ---: |
| 2 | 0 | 0 | 0 |

For 0 Gaia sources, every listed group has an ambiguous identity. Another 0 sources have both an excluded group and at least one group with an unambiguous catalog identity.

The batch checkpoint records 0 flagged cadence groups. 0 passed the source-identity checks in successful TIC–pipeline groups.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Each pipeline is searched separately at each measured cadence. Target fits and figures are stored in `TIC<id>/<pipeline>/<cadence>s/`. [Host outcomes and errors](host_pipeline_results.csv) · [Machine-readable summary](summary.json)

[Benchmark and control periods, transit counts and figures](cadence_results.md)
