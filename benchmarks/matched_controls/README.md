# Matched two-minute SPOC controls

Partial as of 2026-12-11 13:50 UTC. Native Quicklook completed 30/407 control hosts. 0 failed and 377 are pending. The input manifest lists 2,880/2,880 sector products.

Quicklook timed transits on 20/30 completed hosts. Raw TTV flags occurred on 2/30 and vetted flags on 1/30.

Completed hosts cover 35/474 matched planet rows. 10 match the catalog orbit within 1% and 1 match an orbital alias.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Each blind search uses `ql run --ttv-search` on all available two-minute SPOC sectors for the control host. [Matched catalog](../../results/observed_controls/controls.csv) · [Sector products](spoc_products.csv) · [Planet outcomes, figures and errors](per_planet.csv) · [Counts](summary.json)

Refresh with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_batch controls-report`.

Of 8 completed planet rows with events timed at the designated orbit, 0 passed final TTV vetting.

On 4/35 completed planet rows, the blind peak missed the designated orbit and matched a different cataloged planet on the same TIC within 1%. A companion match is recorded separately in the planet outcomes. [Orbits on all control hosts](catalog_orbits.csv) come from the 2026-12-03 NExScI transiting-planet snapshot.

Four control hosts also appear in the injection calibration. Their [paired blind fits](transit_mask_comparison.csv) compare the original photometry with the same sector products after masking known transits, before any injection.

| Sectors per host | Planned hosts | Completed hosts | Vetted flags on completed hosts |
| --- | ---: | ---: | ---: |
| 1 | 5 | 5 | 0 |
| 2 | 79 | 13 | 1 |
| 3 or more | 323 | 12 | 0 |

The single-sector subset has 5/5 completed hosts. 3/5 completed planet rows match the catalog period.

### Completed host fits

| TIC | Timed transits | Diagnostics |
| --- | ---: | --- |
| [122137575](TIC122137575/blind.json) | 3 | [river](TIC122137575/blind_river.png) · [ttv](TIC122137575/blind_ttv.png) · [ttv_transits](TIC122137575/blind_ttv_transits.png) |
| [139158696](TIC139158696/blind.json) | 4 | [river](TIC139158696/blind_river.png) · [ttv](TIC139158696/blind_ttv.png) · [ttv_transits](TIC139158696/blind_ttv_transits.png) |
| [166648874](TIC166648874/blind.json) | 4 | [river](TIC166648874/blind_river.png) · [ttv](TIC166648874/blind_ttv.png) · [ttv_transits](TIC166648874/blind_ttv_transits.png) |
| [173090902](TIC173090902/blind.json) | 4 | [river](TIC173090902/blind_river.png) · [ttv](TIC173090902/blind_ttv.png) · [ttv_transits](TIC173090902/blind_ttv_transits.png) |
| [173103335](TIC173103335/blind.json) | 7 | [river](TIC173103335/blind_river.png) · [ttv](TIC173103335/blind_ttv.png) · [ttv_transits](TIC173103335/blind_ttv_transits.png) |
| [175265494](TIC175265494/blind.json) | 0 | [tls](TIC175265494/blind_tls.png) |
| [18310799](TIC18310799/blind.json) | 4 | [river](TIC18310799/blind_river.png) · [ttv](TIC18310799/blind_ttv.png) · [ttv_transits](TIC18310799/blind_ttv_transits.png) |
| [195193025](TIC195193025/blind.json) | 0 | [tls](TIC195193025/blind_tls.png) |
| [281886199](TIC281886199/blind.json) | 0 | [river](TIC281886199/blind_river.png) |
| [291090078](TIC291090078/blind.json) | 3 | [river](TIC291090078/blind_river.png) · [ttv](TIC291090078/blind_ttv.png) · [ttv_transits](TIC291090078/blind_ttv_transits.png) |
| [301603728](TIC301603728/blind.json) | 2 | [river](TIC301603728/blind_river.png) |
| [301609547](TIC301609547/blind.json) | 1 | [river](TIC301609547/blind_river.png) |
| [308073360](TIC308073360/blind.json) | 5 | [river](TIC308073360/blind_river.png) · [ttv](TIC308073360/blind_ttv.png) · [ttv_transits](TIC308073360/blind_ttv_transits.png) |
| [308098254](TIC308098254/blind.json) | 9 | [river](TIC308098254/blind_river.png) · [ttv](TIC308098254/blind_ttv.png) · [ttv_transits](TIC308098254/blind_ttv_transits.png) |
| [320411045](TIC320411045/blind.json) | 12 | [river](TIC320411045/blind_river.png) · [ttv](TIC320411045/blind_ttv.png) · [ttv_transits](TIC320411045/blind_ttv_transits.png) · [per-sector timing tests](TIC320411045/sector_timing.csv) · [variability phase check](TIC320411045/variability.md) |
| [321857016](TIC321857016/blind.json) | 32 | [river](TIC321857016/blind_river.png) · [ttv](TIC321857016/blind_ttv.png) · [ttv_transits](TIC321857016/blind_ttv_transits.png) |
| [325335564](TIC325335564/blind.json) | 0 | [river](TIC325335564/blind_river.png) |
| [337632006](TIC337632006/blind.json) | 0 | [tls](TIC337632006/blind_tls.png) |
| [351766445](TIC351766445/blind.json) | 2 | [river](TIC351766445/blind_river.png) |
| [366683184](TIC366683184/blind.json) | 0 | [tls](TIC366683184/blind_tls.png) |
| [366696612](TIC366696612/blind.json) | 4 | [river](TIC366696612/blind_river.png) · [ttv](TIC366696612/blind_ttv.png) · [ttv_transits](TIC366696612/blind_ttv_transits.png) |
| [413753029](TIC413753029/blind.json) | 0 | [tls](TIC413753029/blind_tls.png) |
| [434226736](TIC434226736/blind.json) | 0 | [tls](TIC434226736/blind_tls.png) |
| [460205581](TIC460205581/blind.json) | 48 | [river](TIC460205581/blind_river.png) · [ttv](TIC460205581/blind_ttv.png) · [ttv_transits](TIC460205581/blind_ttv_transits.png) |
| [49040478](TIC49040478/blind.json) | 3 | [river](TIC49040478/blind_river.png) · [ttv](TIC49040478/blind_ttv.png) · [ttv_transits](TIC49040478/blind_ttv_transits.png) |
| [49462779](TIC49462779/blind.json) | 0 | [tls](TIC49462779/blind_tls.png) |
| [80611440](TIC80611440/blind.json) | 8 | [river](TIC80611440/blind_river.png) · [ttv](TIC80611440/blind_ttv.png) · [ttv_transits](TIC80611440/blind_ttv_transits.png) |
| [82050863](TIC82050863/blind.json) | 2 | [river](TIC82050863/blind_river.png) |
| [8260536](TIC8260536/blind.json) | 0 | [tls](TIC8260536/blind_tls.png) |
| [97714451](TIC97714451/blind.json) | 6 | [river](TIC97714451/blind_river.png) · [ttv](TIC97714451/blind_ttv.png) · [ttv_transits](TIC97714451/blind_ttv_transits.png) |
