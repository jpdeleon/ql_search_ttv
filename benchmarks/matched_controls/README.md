# Matched two-minute SPOC controls

Partial as of 2026-12-11 08:19 UTC. Native Quicklook completed 4/407 control hosts. 0 failed and 403 are pending. The input manifest lists 2,880/2,880 sector products.

Quicklook timed transits on 3/4 completed hosts. Raw TTV flags occurred on 0/4 and vetted flags on 0/4.

Completed hosts cover 4/474 matched planet rows. 3 match the catalog orbit within 1% and 0 match an orbital alias.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Each blind search uses `ql run --ttv-search` on all available two-minute SPOC sectors for the control host. [Matched catalog](../../results/observed_controls/controls.csv) · [Sector products](spoc_products.csv) · [Planet outcomes, figures and errors](per_planet.csv) · [Counts](summary.json)

Refresh with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_batch controls-report`.

### Completed host fits

| TIC | Timed transits | Figures |
| --- | ---: | --- |
| [175265494](TIC175265494/blind.json) | 0 | [tls](TIC175265494/blind_tls.png) |
| [308098254](TIC308098254/blind.json) | 9 | [river](TIC308098254/blind_river.png) · [ttv](TIC308098254/blind_ttv.png) · [ttv_transits](TIC308098254/blind_ttv_transits.png) |
| [321857016](TIC321857016/blind.json) | 32 | [river](TIC321857016/blind_river.png) · [ttv](TIC321857016/blind_ttv.png) · [ttv_transits](TIC321857016/blind_ttv_transits.png) |
| [80611440](TIC80611440/blind.json) | 8 | [river](TIC80611440/blind_river.png) · [ttv](TIC80611440/blind_ttv.png) · [ttv_transits](TIC80611440/blind_ttv_transits.png) |
