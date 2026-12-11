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

The first three hosts with a saved comparison had a blind fit to the same masked light curve before injection. On TIC 13416465 and TIC 238235254 the pre-injection peaks agreed with all four injected peaks. On TIC 77951245 the pre-injection peak matched the 30-minute draw at 39.36 days. These comparisons establish that the selected peaks were present before injection on those three hosts. The [run summary](README.md) tracks all subsequent comparisons. The physical origin of the peaks remains unknown. [Per-host blind periods](shallow_competing_periods.csv)
