# Activity checks on archived discovery timings

Of 108 discovery signals, 86 have archived transit timings. The review assessed all 1,127 timed epochs on those 86 signals for spot-crossing anomalies and possible flares. The other 22 signals have no timed epochs. The classifier marked 56/1,127 epochs for possible spot crossings and 1/1,127 for a possible flare. These are photometric flags.

Replaying the original vetting decisions reproduced all 86. With activity flags included, the same two signals passed both a timing route and automated vetting. Independent inspection of the individual transits is pending. [Decisions for all 86 signals](signals.csv) · [Per-epoch flags](epochs.csv) · [Counts](summary.json)

| Signal | Evidence for review |
| --- | --- |
| CTOI-238611475.01 | [28 transit panels](../figures/CTOI-238611475.01_transits.pdf) · [Epochs by PDF page and row](CTOI-238611475.01_epochs.csv) |
| TOI-6705.01 | [11 transit panels](../figures/TOI-6705.01_transits.pdf) · [Epochs by PDF page and row](TOI-6705.01_epochs.csv) · [SPOC and QLP timing comparison](TOI-6705.01_qlp_comparison.csv) · [Aperture dilution](TOI-6705.01_aperture_dilution.csv) · [Neighbor photometry](TOI-6705.01_tic_photometry.csv) |

The replay uses the [original timing decisions](../discovery_timing.csv), [measured epochs](../discovery_epochs.csv), and cached photometry for the original reduction. Run it with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.activity_review`.

## CTOI-238611475.01

The 28 timed dips span depths of 2.64–8.00%. The median depth was 5.47% across 13 events in sector 61 and 5.65% across 15 in sector 62. One event in each sector has a possible spot-crossing flag. The difference-image check returned a median offset of 45.5 arcseconds across two sectors (2.17 TESS pixels). Replaying the catalog-ephemeris difference stack on the two cached SPOC pixel files gives an offset from the FITS target coordinates of 68.5″ east and 2.9″ north in sector 61, and 15.3″ east and 15.1″ north in sector 62. The centroids use two and three pixels above half the local peak, respectively. The positions differ by about 55″, so a single source location is unresolved by this measurement. The original inspection recorded variable V-shaped dips and rejected a planetary interpretation. The independent review remains open. [Per-event measurements](CTOI-238611475.01_epochs.csv) · [Transit panels](../figures/CTOI-238611475.01_transits.pdf) · [Centroid measurements](../blend_checks.csv) · [Original inspection](../../data/inspection_log.csv)

Centering a separate difference image on each measured dip changes the localization. Each image uses the median flux within ±0.3 fitted durations of the measured midpoint, with a baseline interpolated between the median images 0.8–1.5 durations before and after. All 28 events had at least three cadences in each window. The median of the event images in sector 61 places the centroid 2.1″ east and 2.0″ south of the target (13 events, two pixels above half maximum). Sector 62 gives 4.5″ west and 3.2″ north (15 events, one pixel). Each sector's early and late halves reproduce its peak pixel. Both offsets are within one TESS pixel. The off-target interpretation from the catalog-ephemeris stack is therefore sensitive to the choice of baseline and event window. The event-centered images are consistent with dimming in the target pixel and leave unresolved blends and the nature of the dips open. [Measured midpoints and durations](CTOI-238611475.01_epochs.csv)

## Which star hosts the TOI-6705.01 transit?

The eleven SPOC aperture measurements have median depths of 0.290% in sector 38 (three events), 0.309% in sector 65 (three), 0.355% in sector 99 (two), and 0.257% in sector 101 (three). The event counts are small and these depths have no quoted uncertainties. Sector-to-sector differences alone cannot identify the host. [Per-event depths and aperture crowding](TOI-6705.01_aperture_dilution.csv)

Neighbor TIC 1149651669 is 2.376 TESS magnitudes fainter than the target. For a two-star aperture, let `q = 0.1121` be the neighbor-to-target flux ratio before aperture losses and `r` the ratio of their aperture throughputs (neighbor divided by target). A total eclipse of the neighbor then gives an aperture depth of `q*r/(1+q*r)`. Even the deepest measured event (0.421%) requires only `r ≥ 0.0377` for a neighbor eclipse to be possible. At equal throughput, a 3.07% eclipse of the neighbor explains the median event. Other aperture sources would dilute the eclipse further. Photometry that resolves the 3.62″ pair during transit could identify the dimming star. [TIC photometry](TOI-6705.01_tic_photometry.csv) · [SPOC and QLP midpoints](TOI-6705.01_qlp_comparison.csv)
