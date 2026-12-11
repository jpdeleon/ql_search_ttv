# Stitched injection calibration

Partial as of 2026-12-11 11:38 UTC. Of 1,440 planned trials on 40 hosts, 290 succeeded, 0 failed and 1,150 are pending.

Each trial injects a transit train into the masked, cached two-minute SPOC flux before the blind Quicklook search. A recovery requires a blind peak at the injected orbital period with SDE ≥ 7 and a vetted timing signal at that period.

| Injected TTV semi-amplitude | Planned | Successful | Failed | Pending | Any vetted flag / successful | Recovered at injected period / successful |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 0 min | 720 | 160 | 0 | 560 | 9/160 | 1/160 |
| 10 min | 360 | 81 | 0 | 279 | 5/81 | 2/81 |
| 30 min | 360 | 49 | 0 | 311 | 6/49 | 3/49 |

The 0-minute trials are constant-period controls. A timing detection in that group is a false alarm for the injection. Rates use successful trials and can change as the remaining periods, depths and hosts are processed. Some trials were run early for their large sampled timing ranges.

[Saved-fit counts](recovery_summary.json) · [Seeded trial plan](injection_plan.csv) · [Cached sector products](../discovery_coverage/calibration_spoc_products.csv) · [Counts by injected signal](recovery_by_bin.csv) · [Observing conditions](recovery_by_observing_conditions.csv) · [Per-trial timing accuracy, first unmet recovery criterion and vetting flags](timing_recovery.csv) · [Flagged trials and controls](flagged_trials.csv)

In the per-trial table, `n_timed` counts measured mid-times and `sampled_injected_epochs` counts injected transits with data during transit. `matched_epochs` counts distinct injected transits with a measured mid-time within half the injected duration. Compare matches with both denominators to assess timing coverage when the blind period is close to the injected orbit. Blank epoch counts indicate unavailable measurements.

Quicklook revision `64fbc0814b4335a11a664748659a52cfcad32a9c`. Per-host directories hold the trial JSON and logs. A completed matched control also has figures under `no_injection/`.

For TIC 151284882 the strongest TLS peak was at 20.727 days before injection and 20.730 days after injection. The maximum power within 1% of three days rose from 1.28 to 7.10. Within the historical 1–20 day search range, the strongest point in the injected native spectrum was at 19.74257 days (power 7.54, using the full-grid normalization). [Period range comparison](TIC151284882/historical_period_range_trial_03.json) · [Uninjected periodogram](TIC151284882/no_injection/blind_tls.png)

For TIC 259230140 the second 3-day, 3,000 ppm constant-period draw passed final TTV vetting at the injected orbit. [Both draws and sector omission tests](TIC259230140/constant_3000ppm.md)

[Paired historical and native Quicklook outcomes](constant_3d_1000ppm_historical_comparison.csv) cover the completed 3-day, 1,000 ppm constant-period injections.

[Historical and native recovery by injection condition](historical_recovery_by_bin.csv) uses successful draws shared by the two runs. The historical timing search used the injected ephemeris. Native Quicklook timed the orbit selected by its search. [Paired decisions by host and draw](historical_recovery_by_trial.csv)

### Conditions with all planned historical and native trials paired

Counts are trials. At zero timing amplitude, a vetted timing signal at the injected period is a false alarm.

| Orbit (days) | Depth (ppm) | TTV (min) | Trials | Orbit historical | Orbit native | Orbit and timing historical | Orbit and timing native |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 3 | 1,000 | 0 | 80 | 18 | 17 | 1 | 0 |
| 3 | 1,000 | 10 | 40 | 10 | 8 | 1 | 0 |
| 3 | 1,000 | 30 | 40 | 9 | 8 | 2 | 1 |
| 3 | 3,000 | 0 | 80 | 35 | 29 | 2 | 1 |
| 3 | 3,000 | 10 | 40 | 21 | 17 | 4 | 2 |

[Where the 3-day, 1,000 ppm TTV injections were lost](shallow_injection_losses.md) compares both timing amplitudes on the same 40 hosts.

Uninjected fits completed for 31/31 hosts that missed both variable-timing injections. 0 failed and 0 are pending. On 29/31 completed hosts the pre-injection peak and all four injected peaks span at most 1% in period. Among the 29 baselines with a rotation estimate, 7 had a peak within 1% of half, once or twice that rotation period. [Per-host periods](shallow_competing_periods.csv)

For the two raw detections rejected by the rotation veto in the first 39 completed 3-day, 1,000 ppm, 10-minute draws, the [paired rotation measurements](rotation_replay_3d_1000ppm_10min.csv) compare the same masked cadences before and after injection.

Masking one blind TLS duration on either side of each predicted transit before GLS cleared the rotation veto for TIC 259230140 in both the 10-minute TTV injection and a constant-period control with a raw timing flag. For TIC 460205581 the veto persisted in both trials. These checks evaluated only the rotation criterion. [Variable-timing injections](rotation_blind_transit_mask_replay.csv) · [Constant-period injections](rotation_blind_mask_constant_controls.csv)

A separate fit to vetted injected-period recoveries with at least six timed epochs estimates the modulation period and phase using the measured midtimes and formal errors. Each trial fits a linear ephemeris plus sine and cosine at each frequency, from one cycle per measured baseline to one cycle per two fitted orbital periods. The [lowest chi-square fits among period aliases and search boundaries](recovered_modulation_periods.csv) include the injected modulation period for comparison. These fits are conditional on successful trials with sufficient timing coverage.

Refresh this checkpoint from disk with `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.stitched_batch calibration-report`.
