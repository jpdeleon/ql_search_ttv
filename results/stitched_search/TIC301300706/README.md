# Sector 39 parent-aperture timing signal

The sector 39 archive lists planned TIC 1310815606 as a duplicate of parent TIC 301300706. The parent SPOC product gave a 0.85459-day signal with 30 measured transit times and passed automated timing vetting. The direct discovery count uses TICs with their own searched products. The parent fit is recorded separately. [Archive dispositions](../../../data/published/tic_dispositions.csv) · [Fitted epochs and settings](blind.json) · [Timing diagram](blind_ttv.png) · [Individual transits](blind_ttv_transits.png)

The difference-image centroid lies 6.35 arcseconds from the pointing. Two Gaia DR3 sources lie within 2.14 arcseconds of it, with G magnitudes of 11.81 and 12.35. These measurements leave the host unresolved. The odd and even depths were 1.45% and 1.36% (3.49 formal standard errors apart), and the secondary depth was 0.022% (1.69 standard errors). [Pixel measurements](blend_s039.json) · [Gaia sources](gaia_neighbors_s039.csv) · [Gaia query metadata](gaia_neighbors_source.json)

Reproduce the pixel checks with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_blend FIT LIGHT_CURVE PIXELS`, using the parent fit JSON and the SPOC product filenames in the pixel measurements.
