# False timing detection on TIC 259230140

Both three-day, 3,000 ppm injections had strictly constant transit times. Quicklook recovered the orbit and measured 49 of 54 sampled transits in each draw across SPOC sectors 38, 39, 65, 99, 100, 101 and 102. Only the second draw passed final TTV vetting.

| Measurement | Draw 0 | Draw 1 |
| --- | ---: | ---: |
| Median absolute timing error (minutes) | 3.15 | 3.52 |
| Timing p-value after dropping the worst epoch | 2.75 × 10⁻¹⁴ | 2.18 × 10⁻²⁹ |
| Rotation estimate (days) | 1.50257 | 0.74935 |
| Rotation-alias veto | Yes | No |
| Raw timing test passed after omitting one sector at a time | 7/7 | 7/7 |

Each raw timing test continued to pass when any single sector was removed and the linear ephemeris refitted. The two trials use the same host, masked cadences, transit depth and duration, with different injection epochs. Both selected the same 2.999972-day orbit. The measured rotation period in draw 0 put the orbit within the veto tolerance of twice that period. Draw 1 passed the veto and constitutes a false timing detection for the injected orbit. The rotation estimates describe the injected photometry. Neither establishes the physical origin of the timing residuals.

[Draw 0 fit](trial_04.json) · [Draw 1 fit](trial_05.json) · [Measured and injected epochs](constant_3000ppm_epoch_errors.csv) · [Sector omission fits](constant_3000ppm_sector_omissions.csv) · [Full calibration counts](../recovery_by_bin.csv)
