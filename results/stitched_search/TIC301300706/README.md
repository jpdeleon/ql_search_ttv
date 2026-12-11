# Sector 39 parent-aperture timing signal

The sector 39 archive lists planned TIC 1310815606 as a duplicate of parent TIC 301300706. The parent SPOC product gave a 0.85459-day signal with 30 measured transit times and passed automated timing vetting. The direct discovery count uses TICs with their own searched products. The parent fit is recorded separately. [Archive dispositions](../../../data/published/tic_dispositions.csv) · [Fitted epochs and settings](blind.json) · [Timing diagram](blind_ttv.png) · [Individual transits](blind_ttv_transits.png)

The difference-image centroid lies 6.35 arcseconds from the pointing. Two Gaia DR3 sources lie within 2.14 arcseconds of it, with G magnitudes of 11.81 and 12.35. These measurements leave the host unresolved. The odd and even depths were 1.45% and 1.36% (3.49 formal standard errors apart), and the secondary depth was 0.022% (1.69 standard errors). [Pixel measurements](blend_s039.json) · [Gaia sources](gaia_neighbors_s039.csv) · [Gaia query metadata](gaia_neighbors_source.json)

Reproduce the pixel checks with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_blend FIT LIGHT_CURVE PIXELS`, using the parent fit JSON and the SPOC product filenames in the pixel measurements.

### Sector 39 timing agreement across reductions

All 30 two-minute SPOC events have a matching cycle in the ten-minute TESS-SPOC reduction of the parent aperture. The median absolute mid-time difference is 5.85 minutes. The 30 QLP timings under artifact TIC 301300709 differ from the two-minute timings by a median absolute 5.04 minutes. After fitting a separate inverse-variance-weighted linear ephemeris to each reduction on those cycles, the Pearson correlations between timing residuals are 0.916 and 0.873, respectively. QLP on the parent TIC timed zero events. The agreement supports a signal in the shared photometry. It cannot identify which star produced it. [Paired cycle times and errors](sector39_timing_comparison.csv) · [Parent full-frame fits](../../ffi_verified_parents/README.md) · [Artifact QLP fit](../../ffi_spoc_gaps/TIC301300709/qlp/600s/blind.json)
