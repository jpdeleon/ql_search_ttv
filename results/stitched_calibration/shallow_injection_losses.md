# Recovery losses for 3-day, 1,000 ppm transits

The blind orbital search selected a different period or an alias in **64 of 80** variable-timing trials. Both timing amplitudes were tested on all 40 hosts. Of those hosts, 31 missed the orbit in both draws, seven recovered it in both, one recovered it only at 10 minutes, and one only at 30 minutes. The draws have independently generated transit parameters, so a within-host difference cannot be attributed to amplitude alone.

| First unmet criterion or final outcome | 10-minute semi-amplitude | 30-minute semi-amplitude |
| --- | ---: | ---: |
| Different orbital period | 31 | 31 |
| Orbital alias | 1 | 1 |
| Raw timing test failed | 6 | 4 |
| Raw timing flag rejected by vetting | 2 | 3 |
| Vetted at injected period | 0 | 1 |
| **Total trials** | **40** | **40** |

Among the eight trials per amplitude that passed the orbital search, 2/8 and 4/8 respectively passed the raw timing test. After vetting, 0/40 and 1/40 were recovered end to end. These counts apply to this orbit and depth. They exclude constant-period controls.

To reproduce the table, select period 3 days, depth 0.001, and amplitudes 10 and 30 minutes from the [per-trial decisions](timing_recovery.csv). Count each amplitude by `recovery_stage`. Pair the two amplitudes by `tic_id` and compare `blind_period_recovered` for the host counts. The [injection plan](injection_plan.csv) records the draws.

### Competing periods on the 31 hosts that missed both variable-timing injections

On 29/31 hosts the four blind peak periods agreed to within 1% across the two constant-period draws and both variable-timing draws (largest divided by smallest ≤ 1.01). Each host received all four injections into its own light curve. TIC 150424946 switched between 1.280 and 2.589 days. TIC 77951245 switched between 52.85 and 39.36 days.

The pre-injection comparison is complete for all 31 hosts. On 29/31, the peak selected before injection and the four peaks selected after injection differed by at most 1% in period. The pre-injection peak on TIC 150424946 was 2.589 days, matching two of its four injected runs. On TIC 77951245 it was 39.36 days, matching the 30-minute draw. All 31 hosts therefore selected a peak already present before injection in at least one draw.

Of the 29 hosts with a rotation estimate, seven had a pre-injection peak within 1% of half, once or twice that estimate. These period matches alone do not establish a physical origin. The denominator is the 31 hosts that missed both shallow variable-timing injections. [Per-host blind periods](shallow_competing_periods.csv) · [Calibration summary](README.md)

### Depth comparison across the same 40 hosts

All 40 hosts completed the first constant-period draw at both 1,000 and 3,000 ppm. The blind search recovered the injected 3-day orbit with SDE ≥ 7 on 8/40 hosts at 1,000 ppm and 13/40 at 3,000 ppm. Eight hosts recovered it at both depths, five only at 3,000 ppm, and 27 at neither. At both depths the same two hosts had vetted timing signals at other periods. Neither depth produced a vetted timing signal at the injected orbit.

Each pair uses identical cached products, sectors, transit masks and Quicklook settings. The seeded injection epoch differs between depths for every host, so the five additional recoveries measure the difference between these two sets of draws. They cannot be attributed to depth alone. The second draw is outside this comparison.

[Paired measurements for all 40 hosts](constant_3d_depth_comparison_draw0.csv) · [Seeded injection plan](injection_plan.csv). To reproduce, pair trial 00 and trial 04 by TIC, classify orbital recovery with `period_class == "P"` and `sde >= 7`, and compare timing decisions using `vetted` and `timing_period_class`.
