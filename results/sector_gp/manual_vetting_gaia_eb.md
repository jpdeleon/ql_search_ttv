# Gaia eclipsing binaries in the manual-vetting sample

The 2026-12-11 crossmatch covers all 273 hosts and 387 sector folders in the [figure queue](../../for_manual_vetting/). Two host IDs occur in the Gaia DR3 eclipsing-binary catalog. Both sector fits selected a harmonic of the cataloged binary period.

| TIC | Sector | Quicklook period (days) | Gaia binary period (days) | Quicklook / Gaia |
| --- | ---: | ---: | ---: | ---: |
| [184071291](../../for_manual_vetting/TIC184071291_s062/) | 62 | 2.514074 | 1.256908 | 2.00021 |
| [320228013](../../for_manual_vetting/TIC320228013_s010/) | 10 | 6.809146 | 13.596451 | 0.50080 |

These two targets warrant an eclipsing-binary interpretation during review. For the other 271 sources, an absent catalog row leaves their nature open. This check tests the assigned host only. A [separate neighbor screen for the ten deep-null fields](deep_null/gaia_eb_field_screen.md) identifies a period- and phase-matched binary near TIC 175604551.

Both hosts had already failed the empirical survey screen. For TIC 184071291, the control also triggered and the empirical false-alarm probability was 0.619. For TIC 320228013 the empirical false-alarm probability was 0.105. Both probabilities reach 1.0 after correction for 8,333 searches. Neither host entered the ten-sector deep-null calibration or the ranked shortlist. [Empirical decisions](empirical_vetted.csv) · [Deep-null sample](deep_null/summary.csv) · [Ranked shortlist](../candidates.csv)

The input was the sector GP manual-vetting export at repository revision d0980da. Existing survey catalogs supplied 223 Gaia IDs. For the other 50 targets the survey positional matcher propagated member positions to the TIC coordinate epoch and found one member within two arcseconds for each TIC. The two binary matches both came from the under-one-gigayear discovery catalog with zero competing member matches. Two bulk queries selected the exact source IDs from gaiadr3.vari_eclipsing_binary. Period in days is the reciprocal of the catalog frequency. All 273 lookups completed with zero pending or failed. [Full per-sector crossmatch](manual_vetting_gaia_eb.csv) · [Gaia catalog definitions](https://gaia.aip.de/metadata/gaiadr3/vari_eclipsing_binary/)
