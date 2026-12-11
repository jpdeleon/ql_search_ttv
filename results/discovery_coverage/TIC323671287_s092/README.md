# TIC 323671287 timing phase comparison

The sector 92 corrected-flux replay found a period of 0.788379 days and measured 24 events. The aperture-flux search over sectors 91 and 92 found 0.788211 days and measured 54 events. Both used the same sector 92 SPOC product. For each corrected-flux midpoint, the nearest aperture-flux midpoint lies 0.493–0.505 orbital periods away (median 0.498, using the corrected-flux period). Zero of the 24 midpoints match within a quarter period. The similar periods therefore describe different sets of events. The reductions also used different sector coverage, so this comparison cannot attribute the phase shift to flux correction alone. Neither fit passed automated vetting.

[Corrected-flux fit](result.json) · [Aperture-flux fit](../../stitched_search/TIC323671287/sap_diagnostic/result.json) · [Per-event separations](nearest_sap_epochs.csv)

## Flux at the two sets of midpoints

On identical sector 92 exposures, both sets of midpoints fall on dips in both flux columns. At the 24 corrected-flux midpoints, the median local depth was 4.15% in SAP and 80.31% in PDCSAP. At the 27 usable aperture-flux midpoints, it was 4.32% in SAP and 85.43% in PDCSAP. Every usable event had a positive local depth in both columns. Three other aperture-flux midpoints lacked sufficient coverage for this check. The two searches selected different dips present in the same photometry. The physical source of those dips remains unresolved.

The calculation uses finite SAP and PDCSAP values from the same default-quality two-minute exposures. For both sets of midpoints it uses the sector 92 fitted duration of 0.09499 days. The central median uses samples within one quarter-duration of the midpoint. The local baseline interpolates the median fluxes at the median timestamps 0.75–1.25 durations before and after the midpoint. Each of the three windows requires at least three samples. Depth is the fractional decrease from a positive baseline, expressed as a percentage. [Per-event depths and exposure counts](sector92_phase_depths.csv)
