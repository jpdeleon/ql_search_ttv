# Published transit timing inventory

Inventory completed 2026-12-11 at revision `db86755-dirty`. Processed all 550 planned planets, with 0 failed and 0 pending lookups in this catalog run. Literature coverage remains incomplete.

The inputs are the [frozen archive-flagged planets](../benchmarks.csv) and the [resolved Agol planets](../agol2025_planets.csv). Membership is counted by planet.

| Input membership | Published timing coverage | Missing |
| --- | ---: | ---: |
| Archive only | 397/404 | 7 |
| Agol list only | 38/52 | 14 |
| In both lists | 91/94 | 3 |
| All planets | 526/550 | 24 |

Wu et al. report five JWST transit times for [WASP-39 b](../../data/published/WASP-39_b.csv) and two for [WASP-43 b](../../data/published/WASP-43_b.csv). Both planets already have timing references. None of the five WASP-39 b observations shares an orbital cycle with a measured Agol survey transit. WASP-43 b belongs to the archive-only sample. [JWST timing catalog, Table 3](https://doi.org/10.3847/1538-4365/aea075)

For LP 791-18 b, two LCO telescopes at Siding Spring observed the same transit on 2019 June 11. The LCO fit gives one [measured midpoint](../../data/published/LP_791-18_b.csv). Figure 5 identifies the planet and observing date axis, resolving the TOI prefix typo in the Section 3.1 fit description. [Crossfield et al., Section 3.1 and Figure 5](https://doi.org/10.3847/2041-8213/ab3d30)

## Planets without a published timing reference

HD 110067 d, HD 110067 e, HD 110067 f, HD 110067 g, K2-138 b, K2-184 b, K2-342 b, Kepler-1185 b, Kepler-1705 c, Kepler-37 e, TOI-1246 b, TOI-1246 c, TOI-1246 e, TOI-1408 b, TOI-1408 c, TOI-178 b, TOI-2076 e, TOI-5404.01, TOI-561 b, TOI-5624 e, TOI-6695 b, TOI-700 b, TOI-700 d, TOI-700 e

Luque et al. identify eight HD 110067 d–g transits in TESS sectors 23 and 49. The event labels lack per-transit uncertainties and are used for cycle identification. The native-cadence survey timed five of these events. The 30-minute biweight, GP and GP-joint fits timed four, three and two, respectively. All use the same TESS observations. [Published event labels](hd110067_observed_events.csv) · [Native-cadence matches](hd110067_survey_epoch_matches.csv) · [30-minute matches](hd110067_quicklook_post112_epoch_matches.csv) · [Discovery paper](https://doi.org/10.1038/s41586-023-06692-3)

The review labels the large-TTV planet TOI-5404b and cites Vítková et al. The cited study identifies TOI-4504 c (TIC 349972412), an 82.54-day warm Jupiter. The frozen survey instead searched TOI-5404.01 (TIC 56798909) at 2.177475 days. Keep the survey result for reproducibility. Use the [TOI-4504 c timing comparison](toi4504_c_literature_comparison.csv) for the cited planet. TOI-5404.01 has no archive TTV flag and contributes zero planets to the 94-planet recovery denominator. [Review, p. 21](https://britastro.org/wp-content/uploads/2022/11/Fabrycky_Agol_TTVs_2025.pdf#page=22) · [Vítková et al.](https://arxiv.org/abs/2412.05609)

Only 2/14 published TOI-4504 c midpoints fall inside the frozen two-duration timing window (±14.99 hours around the 82.819093-day catalog ephemeris at BJD 2458400.937291). Those two are in sectors 3 and 6. All nine published events with cached two-minute SPOC photometry at the midpoint fall outside the window. This measures search-window coverage before fitting. [Per-event window comparison](toi4504_c_benchmark_window.csv)

For TOI-561 b, Patel et al. Table 2 gives a single reference epoch from a joint fit to CHEOPS and TESS. Their separate fits to individual CHEOPS transits held the timing fixed and varied only the planet-to-star radius ratio. Those fits supply no independent per-event timing uncertainties for the benchmark. [Patel et al., Table 2 and transit-depth analysis](https://iris.unito.it/retrieve/handle/2318/2088366/1919596/Patel_2023.pdf)

For K2-138 b, Vivien et al. list three literature epochs in Table C.1, two at the same cycle. Christiansen et al. report insufficient signal to time individual K2 transits of b, and Vivien et al. report no confirmed b transit in their CHEOPS visits. The three entries therefore supply no verified event-by-event timing series for this comparison. [K2 discovery analysis](https://exoplanetarchive.ipac.caltech.edu/docs/aj_155_2_57.pdf#page=7) · [CHEOPS analysis and Table C.1](https://www.aanda.org/articles/aa/pdf/2024/08/aa48013-23.pdf#page=12)

Kepler-37 e is KOI-245.04 (51.21 days). The cached Holczer and Rowe timing catalogs contain 34 and 35 measurements for Kepler-37 d (KOI-245.01, 39.79 days), respectively, and neither supplies a measured midpoint for e. The HARPS-N analysis treats e as a putative planet and discusses the timing signal measured on d. [Per-planet counts](planets.csv) · [HARPS-N analysis](https://doi.org/10.1093/mnras/stab2192)

For Kepler-1705 c, the [photodynamical timing table](kepler1705c_photodynamic_times.csv) contains 107 median transit times and their lower and upper posterior quantiles. The analysis fitted the orbital dynamics to the Kepler light curve. These model timings are available for comparison, while individually fitted transit midpoints remain unverified. The table adds 2454833 to the three released date columns. [Leleu et al., Table 3](https://arxiv.org/pdf/2111.06825#page=8) · [VizieR release](https://doi.org/10.26093/cds/vizier.36550066)

For TOI-6695 b, Eberhardt labels the transits in TESS sectors 8, 34 and 61 at 2458525.65, 2459249.55 and 2459973.53 days, respectively. The fourth label, 2460375.80 days, corresponds to an ingress observed at El Sauce in two bands. These rounded photodynamical times identify observed cycles. The figure gives no per-event uncertainty for a precision timing comparison. [Eberhardt, Fig. 4.6](https://archiv.ub.uni-heidelberg.de/volltextserver/36957/1/Dissertation_Jan_Eberhardt.pdf#page=76)

TOI-2076 e is the innermost planet, on a 3.02-day orbit. Barber et al. attempted to fit its individual transit times, but the shallow transits frequently gave unconverged fits and the TTV amplitude remained unconstrained. The inventory has timing references for b, c and d. [Barber et al., §5.1](https://ui.adsabs.harvard.edu/abs/2025AJ....170...32B) · [Released data](https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/AJ/170/32)

Two K2 targets have published detections with timing residuals plotted against transit number. K2-184 b is EPIC 211594205.01, on a 16.98-day orbit. The K2-OjOS data availability statement directs readers to the corresponding author. K2-342 b is EPIC 212058012.01, on an 11.56-day orbit. The individual midpoints and their errors remain unverified for both targets. [K2-184 b analysis](https://arxiv.org/pdf/2109.03346#page=18) · [K2-342 b analysis](https://doi.org/10.1093/mnras/stab2305)

## Measurements and reproduction

Of 2,229 entries in the individual published tables, 2,182 have a finite positive timing uncertainty. The per-planet counts include repeated observations or fits when supplied by the source. The [planet table](planets.csv) lists timing counts by source and paths to the [individual published tables](../../data/published/). A planet counts once if it has a published table or a matching catalog timing. The separate [Exoplanet Watch observations](archive_observations.csv) include contributed fits. The [snapshot metadata](summary.json) records their source and checksum.

The [Agol same-cycle comparisons](local_published_agol_comparison.csv) list published and survey times, their differences, and the observing instruments. The within_half_duration flag compares the absolute timing difference with half the catalog transit duration. A blank flag means the comparison could not be evaluated. The [Quicklook benchmark](../../benchmarks/agol_quicklook_post112/rerun_comparison.md) reports detection rates and links to the fits and figures.

For TOI-125 b and c, the quarter-period matching window pairs 13 and 8 survey timings with the same orbital cycle in [Naponiello et al. Table A.1](https://arxiv.org/pdf/2612.02068#page=12). Only 11 and 6, respectively, fall within half the catalog transit duration of the designated planet. Two sector 68 survey times labeled b fall 5.2 and 7.6 minutes before published transits of c and d. The sector 69 survey time labeled c falls 1.0 minute after a published transit of d. The remaining discrepant sector 95 timing falls 1.41 days from the nearest tabulated event of any of the four planets. The [per-epoch differences](local_published_agol_comparison.csv) retain the survey labels so these discrepancies remain visible.

The five WASP-148 b gallery midtimes in May and June 2024 fell 3.51–8.63 minutes later than the [Almenara et al. photodynamical forecasts](https://wrap.warwick.ac.uk/id/eprint/168457/1/WRAP-Photodynamical-analysis-resonant-planetary-system-WASP-148-22.pdf#page=21). The [forecast comparison](wasp148_gallery_forecast.csv) preserves the asymmetric 68.3% prediction intervals. Independent ground observations cover only the last two cycles, June 5 and June 13.

For TOI-1749 c, the sector 23 survey midpoint at BJD 2458932.98649 is 227.2 minutes later than the published c transit at epoch 55. It falls only 1.1 minutes after the published d transit, well within the 55.5-minute catalog half-duration for d. Both fits use TESS photometry. [Fukui et al. Table 5](https://doi.org/10.3847/1538-3881/ac13a5) · [Planet c timings](../../data/published/TOI-1749_c.csv) · [Planet d timings](../../data/published/TOI-1749_d.csv)

For TOI-1246 b and c, Turtelboom et al. section 4.1 includes transit midpoints in the four-planet fit. Figure 5 shows folded light curves. The event-by-event residuals in section 4.2 and Figure 6 cover d and e. We found no tabulated times with individual uncertainties for b or c in this paper. For TOI-1246 e, six survey midtimes through sector 41 match six of the seven bars in [Turtelboom et al. Figure 6](https://doi.org/10.3847/1538-3881/ac69e5). The seventh bar (transit 2) is a partial transit described in the caption. The paper counts six observed transits in section 2.1.1. The [epoch comparison](toi1246_e_figure6_comparison.csv) uses Table 3 (BTJD 1700.7134 and period 37.9216 days) for survey O−C. Figure centers were read to the nearest minute against the labeled linear axis. Both analyses use TESS photometry. These graphical residuals are excluded from tabulated midtime coverage.

Rebuild from the repository root with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.benchmark_references`.
