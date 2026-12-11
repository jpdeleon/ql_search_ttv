# TIC 323671287 timing phase comparison

The sector 92 corrected-flux replay found a period of 0.788379 days and measured 24 events. The aperture-flux search over sectors 91 and 92 found 0.788211 days and measured 54 events. Both used the same sector 92 SPOC product. For each corrected-flux midpoint, the nearest aperture-flux midpoint lies 0.493–0.505 orbital periods away (median 0.498, using the corrected-flux period). Zero of the 24 midpoints match within a quarter period. The similar periods therefore describe different sets of events. The reductions also used different sector coverage, so this comparison cannot attribute the phase shift to flux correction alone. Neither fit passed automated vetting.

[Corrected-flux fit](result.json) · [Aperture-flux fit](../../stitched_search/TIC323671287/sap_diagnostic/result.json) · [Per-event separations](nearest_sap_epochs.csv)

## Flux at the two sets of midpoints

On identical sector 92 exposures, both sets of midpoints fall on dips in both flux columns. At the 24 corrected-flux midpoints, the median local depth was 4.15% in SAP and 80.31% in PDCSAP. At the 27 usable aperture-flux midpoints, it was 4.32% in SAP and 85.43% in PDCSAP. Every usable event had a positive local depth in both columns. Three other aperture-flux midpoints lacked sufficient coverage for this check. The two searches selected different dips present in the same photometry. The Gaia eclipsing-binary solution below identifies a likely source.

The calculation uses finite SAP and PDCSAP values from the same default-quality two-minute exposures. For both sets of midpoints it uses the sector 92 fitted duration of 0.09499 days. The central median uses samples within one quarter-duration of the midpoint. The local baseline interpolates the median fluxes at the median timestamps 0.75–1.25 durations before and after the midpoint. Each of the three windows requires at least three samples. Depth is the fractional decrease from a positive baseline, expressed as a percentage. [Per-event depths and exposure counts](sector92_phase_depths.csv)

## Gaia eclipsing-binary counterpart

Gaia DR3 lists the target itself, source 4057271715547946880, in its eclipsing-binary catalog. Its fitted frequency gives an orbital period of 0.78819651 ± 0.00000107 days. The primary and secondary eclipse phases differ by 0.50002 cycles. This independently supports an eclipsing-binary origin for the near-0.788-day TESS signal and its two sets of dips half a cycle apart. The sector 92 FITS header reports CROWDSAP = 0.0514, so the target supplies only about 5% of the modeled aperture flux. The TESS depths include substantial blending.

A 63-arcsecond cone around the SPOC pointing (266.7276911°, −29.3256480°) returned 150 Gaia DR3 sources. Only the target has an entry in the DR3 eclipsing-binary table within that cone. Gaia catalog completeness limits this neighbor check. [Gaia source and binary frequency crossmatch](gaia_63arcsec.csv) · [Full Gaia binary model](gaia_eb.csv) · [Gaia archive](https://gea.esac.esa.int/archive/)

### Predicted eclipses in sector 92

All 30 aperture-flux midpoints fall nearest Gaia's predicted primary eclipse, with a median absolute offset of 3.76 minutes. All 24 corrected-flux midpoints fall nearest the predicted secondary eclipse, with a median absolute offset of 3.88 minutes. The largest absolute offset across the 54 midpoints is 8.69 minutes. This comparison includes three measured aperture-flux midpoints that lacked enough baseline for the separate depth check.

For each eclipse, the predicted barycentric JD in TCB is 2455197.5 plus Gaia's reference time plus (integer cycle + eclipse phase) divided by frequency. The comparison converts the prediction to TDB and subtracts 2457000 to match the TESS clock. Each row uses the closer of the predicted primary and secondary minima. The offsets are relative to an extrapolated Gaia model. [Per-event clock comparison](gaia_eclipse_epoch_comparison.csv) · [Gaia DR3 eclipsing-binary field definitions](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/)
