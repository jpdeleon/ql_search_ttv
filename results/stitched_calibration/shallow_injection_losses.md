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

All 40 hosts completed two constant-period draws at each depth. Each of the 80 pairs uses the same host and draw index. An orbit counts as recovered under the corresponding pipeline's published orbital criterion.

| Pipeline | Both depths | Only 1,000 ppm | Only 3,000 ppm | Neither depth |
| --- | ---: | ---: | ---: | ---: |
| Native Quicklook | 17 | 0 | 12 | 51 |
| Historical search | 18 | 0 | 17 | 45 |

Native Quicklook recovered the orbit in at least one draw on 9/40 hosts at 1,000 ppm and 16/40 at 3,000 ppm. The historical counts were 10/40 and 19/40 hosts respectively. Every host recovered at the shallower depth was also recovered at the greater depth in each pipeline. These are orbital detections. The TOI-837 comparison below shows why a period match can have a pre-injection counterpart.

The saved native fits agree on products, sectors, Quicklook revision and arguments for all 80 pairs. The mask counts agree for every pair in the seeded plan and in all 73 pairs with the counts recorded in both fit files. Each pair has the same injected duration and different injection epochs, so the comparison includes differences in phase coverage. [Decisions for both draws](historical_recovery_by_trial.csv) · [First-draw measurements](constant_3d_depth_comparison_draw0.csv) · [Seeded injection plan](injection_plan.csv).

### TOI-837 already has a peak within the three-day orbital recovery window

After masking the cataloged 8.3249113-day transit of TOI-837 b, the uninjected search selected 2.994525 days (SDE 22.89) and timed 45 events. The two three-day, 3,000 ppm constant-period draws selected 2.994229 and 2.994574 days (SDE 23.53 and 22.57) and timed 46 events apiece. All three fits used the same seven SPOC sectors and excluded the same 3,767 cadences. All three triggered the raw timing test and were rejected by the rotation-alias veto at an estimated rotation period of 2.978745 days.

Of the 46 measured mid-times per injected draw, 30 in the first draw and 35 in the second coincided with events timed in the uninjected light curve. The median absolute offsets for those pairs were 4.76 and 4.52 minutes. Matching used half the injected transit duration and every pair was unique within its draw. Against the known injected centers, only 9/56 and 2/60 sampled transits matched. The two draws count toward orbital recovery under the published period and SDE criterion, but the uninjected comparison shows that a qualifying peak already existed.

The 3,000 ppm draw with 10-minute timing variations also selected 2.994574 days. Of its 44 measured mid-times, 41 coincided with uninjected events within half the injected duration (median difference 5.25 minutes), while only four matched the 56 sampled injected transits. The raw timing test passed and the rotation veto rejected it. [Variable-timing draw](TIC460205581/trial_06.json)

[Uninjected fit](TIC460205581/no_injection/blind.json) · [Uninjected timing diagram](TIC460205581/no_injection/blind_ttv.png) · [First draw](TIC460205581/trial_04.json) · [Second draw](TIC460205581/trial_05.json)

### Matched blind searches before injection on all 40 hosts

Both 3-day, 3,000 ppm constant-period draws now have a matched uninjected search on every host. The 80 comparisons use identical photometric products, sectors, masked cadence counts, pipeline, cadence, Quicklook revision and search settings within each pair.

| Injected search outcome | Pre-injection peak within 1% of selected period | Pre-injection peak farther than 1% | Total |
| --- | ---: | ---: | ---: |
| Recovered the injected orbit | 2 | 27 | 29 |
| Missed the injected orbit | 45 | 6 | 51 |

The two recoveries with a coincident pre-injection peak are the TOI-837 draws above. Of the 51 missed recoveries, 45 selected a period already present within 1% before injection. Period agreement alone does not identify the physical source. The comparison divides the pre-injection peak period by the injected fit's selected period and counts ratios within 0.01 of unity. Orbital recovery uses the survey period criterion and SDE ≥ 7. [All 80 paired fits and epoch counts](constant_3d_3000ppm_baselines.csv)

### A measured 10-minute signal that missed the blind timing test

On TIC 151284882 the uninjected peak was at 20.727 days. The 3,000 ppm, three-day injection with 10-minute timing semi-amplitude moved the selected peak to 3.000085 days. All 17 measured mid-times matched injected centers, covering 17/18 sampled transits. The known injected timing residuals span 13.79 minutes across these epochs after fitting a linear ephemeris. The median absolute difference between measured and injected mid-times was 0.79 minutes.

Fitting the measured times with a free epoch, free linear period, and a sinusoid fixed to the injected modulation period (129.415 days) and phase gives a semi-amplitude of 10.53 ± 2.06 minutes, using the quoted independent timing errors. The blind raw timing test did not flag this trial (robust p = 0.0706). The fixed-phase result uses information supplied by the injection and is diagnostic only. This trial remains a miss in the end-to-end survey count. [Measured and injected times](TIC151284882/trial_06.json) · [Uninjected search](TIC151284882/no_injection/blind.json) · [Per-trial amplitudes](timing_recovery.csv)

### Rotation veto on TIC 166053959

Quicklook recovered the three-day orbit and flagged timing variation in the 3,000 ppm, 10-minute injection. All 51 measured times matched injected centers (59 sampled transits), with a median absolute timing error of 0.61 minutes. Fitting the measured times at the known 462.80-day modulation period and injected phase gave a semi-amplitude of 9.93 ± 0.14 minutes under the quoted independent timing errors.

The final timing decision was negative. The estimated rotation period changed from 0.879476 days on the uninjected data to 0.999951 days on the injected data. Three times the latter estimate lies within the 3% rotation-alias tolerance of the 2.999996-day timing orbit. Applying the same harmonic check to the uninjected rotation estimate would clear this particular veto. Both constant-period draws at this depth also gave the 0.999951-day estimate and neither triggered the raw timing test. These measurements establish a missed injected TTV on this host. The effect of changing the veto across the survey requires a separate comparison.

A full replay using the uninjected rotation estimate passed final Quicklook vetting. The period search, all 51 measured mid-times and uncertainties, and the raw timing statistic reproduced exactly. Across the two fit records, only the rotation estimate, rotation-alias flag and final decision changed. This replay is separate from the survey count. [Verified field comparison](TIC166053959/rotation_replay_draw_2.json)

[Variable-timing injection](TIC166053959/trial_06.json) · [Uninjected fit](TIC166053959/no_injection/blind.json) · [Constant-period draw 0](TIC166053959/trial_04.json) · [Constant-period draw 1](TIC166053959/trial_05.json)

### Event attribution on TIC 238235254

The 3-day, 3,000 ppm injection with 10-minute timing semi-amplitude passed the native end-to-end criterion at 3.000005 days. Quicklook timed 38 events, of which 36 matched 42 sampled injected transits. Before injection, and in both constant-period draws at the same depth, the vetted signal was instead at 1.484088 days.

The pinned Quicklook timing test on all 38 saved mid-times reproduced the robust p-value of 2.13 × 10⁻¹⁰. Measured epochs 11 and 252 fell outside the half-duration matching window. After omitting those two and refitting the linear ephemeris to the 36 matched times, the all-event p-value was 0.0112 and the drop-worst p-value was 0.382. Both exceed the 0.001 raw-detection threshold. At the known modulation period and phase the fitted semi-amplitude was 0.62 ± 6.21 minutes. The published blind decision counts this trial as recovered, but its matched events alone do not establish detection of the injected modulation. [Injected fit and matched epochs](TIC238235254/trial_06.json) · [Uninjected fit](TIC238235254/no_injection/blind.json)

The 30-minute injection on this host also passed blind vetting. Quicklook measured 35 midpoints, of which 30 matched the 46 sampled injected transits. Replaying the pinned timing test reproduced the all-35 robust p-value of 3.26 × 10⁻³¹. For the 30 matched events, the linear-ephemeris p-value was 0.00358 and the drop-worst p-value was 0.0660, both above the 0.001 threshold. The blind recovery therefore depends on including unmatched timings in both amplitude trials. [30-minute trial and epoch matches](TIC238235254/trial_07.json)

For the 10-minute injection on TIC 238235254, the injected timing residuals at the 36 matched epochs had an RMS of 2.11 minutes after an unweighted linear ephemeris fit. The median quoted uncertainty per transit was 8.58 minutes. After independently removing a linear ephemeris from the measured times at those epochs, the Pearson correlation with the injected residuals was −0.07. For the 30-minute injection the corresponding values were 9.37 minutes RMS, 8.77 minutes median uncertainty and a correlation of 0.79. The draws used different modulation periods (263 and 360 days) and sampled different epochs. The correlation measures agreement with the known waveform and uses no detection threshold. [10-minute draw](TIC238235254/trial_06.json) · [30-minute draw](TIC238235254/trial_07.json)

### Recovery on TIC 422923265

The 3,000 ppm injection with a three-day orbit and a 10-minute timing semi-amplitude passed final vetting. All 17 measured times matched injected transits across sectors 18, 58 and 85, covering 17/21 sampled events. The median absolute timing difference was 1.03 minutes. Refitting the matched events reproduced the robust timing p-value of 1.94 × 10⁻⁵. Both constant-period draws at the same depth recovered the orbit with no raw timing flag. The uninjected fit selected 34.45 days and timed zero events.

At the known injected phase and modulation period (565.72 days), the fitted semi-amplitude was 11.10 ± 1.55 minutes under the quoted independent errors. A separate search using the 17 measured times favored 560.50 days with a semi-amplitude of 12.16 minutes. The 218.74-day and 163.72-day solutions were also close in chi-square (5.97 and 6.20 versus 5.80), so the best period falls near the input but is weakly distinguished from alternatives. This result describes an injection into the masked host photometry. [Injected fit](TIC422923265/trial_06.json) · [Uninjected fit](TIC422923265/no_injection/blind.json) · [Ranked modulation periods](recovered_modulation_periods.csv)

### Full 40-host comparison at 3,000 ppm and 10 minutes

For three-day transits with a 10-minute timing semi-amplitude, the historical pipeline recovered 21/40 orbits and 4/40 timing signals end to end. Native Quicklook recovered 17/40 orbits, all also recovered historically, and 2/40 timing signals. Seven of the 17 native orbital recoveries passed the raw timing test at the injected orbit. The historical timing fit used the injected ephemeris and Quicklook timed the selected orbit.

TIC 422923265 was the sole timing recovery shared by the two pipelines. The native-only recovery on TIC 238235254 fell below the timing threshold when restricted to measured events matching injected centers. Of the 23 native orbital misses, 21 selected a period within 1% of the strongest pre-injection peak. Of the 17 native orbital recoveries, only TOI-837 selected a peak already present within 1% before injection. Each baseline used the same products, sectors, transit mask, cadence, pipeline, revision and search settings as its injected fit. [Paired trial decisions](historical_recovery_by_trial.csv) · [Counts by condition](historical_recovery_by_bin.csv)

### Full 40-host comparison at 3,000 ppm and 30 minutes

Native Quicklook flagged timing variations at the injected three-day orbit on 4/40 hosts. Replaying its linear-ephemeris test on just the measured events matched to injected transits retained 3/4 flags. All measured events matched on TIC 151284882 (17/17), TIC 18310799 (17/17) and TIC 422923265 (18/18). On TIC 238235254, 30/35 events matched and the drop-worst p-value increased to 0.066, above the 0.001 threshold. All four replays using the full event lists reproduced the saved drop-worst p-values. The blind recovery rate for this condition is 4/40 (10%); 3/40 (7.5%) passed both blind vetting and this injected-event check. [Blind decisions on all 40 hosts](paired_3d_3000ppm_30min.csv) · [Matched-event replay on the four positives](matched_3d_3000ppm_30min_positives.csv)

A sinusoid fitted to the matched midpoints with the injected modulation period and phase held fixed gave semi-amplitudes of 31.03 ± 1.44 minutes on TIC 151284882, 29.31 ± 1.64 on TIC 18310799, and 30.83 ± 1.88 on TIC 422923265. All three agree with the 30-minute input within one formal standard error. On TIC 238235254 the same fit gave 31.39 ± 5.43 minutes even though the matched events failed the blind timing test. The sinusoid fit uses the known injection waveform and a free linear ephemeris. Its uncertainties assume independent quoted timing errors. These four fits describe the blind positives only.

## Constant-period false alarm on TIC 259230140

All 49 measured midpoints in the 3-day, 3,000 ppm constant-period control matched injected events. Assigning the saved midpoints to the seven input sectors by their SPOC time bounds and refitting the pinned Quicklook linear ephemeris after each single-sector omission retained the raw flag in 7/7 tests. The largest drop-worst p-value was 9.25 × 10⁻²², after omitting sector 38. The sector medians of measured minus injected time ranged from −1.93 minutes in sector 38 to +3.61 minutes in sector 100. This false alarm survives both event matching and omission of any one sector. [Epochs and injection truth](TIC259230140/trial_05.json) · [Sector products](TIC259230140/input_products.csv)

Across the two completed 3-day constant-period depth groups (1,000 and 3,000 ppm, 80 trials each), 30 trials on 16 hosts had a significant blind peak at the injected orbit, timing at that orbit and at least one matched midpoint. For a matched event, divide the absolute difference between measured and injected time by its quoted timing error. Of 542 such events, 336/542 (62.0%) fell within one quoted error and 40/542 (7.4%) exceeded three. Seven of the 16 hosts contributed at least one difference above three errors. In the flagged trial on TIC 259230140, 15/49 fell within one error and 11/49 exceeded three. These fractions describe matched events only and pool repeat injections on the same photometry.

## Three depths on the same 40 hosts

For the first constant-period draw at three days, the blind search recovered the injected orbit with SDE ≥ 7 on 8/40 hosts at 1,000 ppm, 13/40 at 3,000 ppm, and 27/40 at 10,000 ppm. All hosts recovered at either shallower depth also recovered at 10,000 ppm. At 10,000 ppm, 0/40 trials passed TTV vetting, as expected for the injected constant period. Each depth used its own seeded transit phase, so this paired-host comparison includes differences in observed epochs. The counts cover trial indices 0, 4 and 8 in the [injection plan](injection_plan.csv).

For all 13 missed 10,000 ppm injections, the winning TLS period was within 0.10% of the winner in the host's uninjected light curve. Every missed injection had sampled transits (7–47 epochs per host). Only TIC 271443321 had normalized TLS power above 7 within 1% of three days (14.70), and its pre-existing 3.239-day peak still won (SDE 29.32). The other twelve had local peak powers below 7. These are comparisons with the same host photometry and do not identify the physical origin of each competing peak. [Per-host periods, powers and sampled epochs](missed_3d_10000ppm_draw0.csv)

On the 27 recovered orbits in the 10,000 ppm draw, Quicklook timed 562/673 sampled transits. Every fitted midpoint matched an injected event. The median absolute midpoint error across events was 1.14 minutes and the median quoted error was 2.81 minutes. Of the 562 timings, 413 fell within one quoted error. All 25 deviations beyond three quoted errors came from four hosts: TIC 259230140 (10/50 matched events), TIC 427943483 (8/18), TIC 269519402 (5/20), and TIC 144995073 (2/15). The other 23 hosts contributed 459 matched events. [Timing accuracy by host](timing_accuracy_3d_10000ppm_draw0.csv)

Both constant-period draws at 10,000 ppm are complete for all 40 hosts. With a three-day injected orbit and a blind SDE threshold of 7, both draws recovered the same 27/40 hosts (67.5%) and missed the same 13/40. None of the 80 trials produced a vetted TTV trigger. The two draws reused each host’s photometry with different injected transit phases. [Per-host injection plan, trial indices 8 and 9](injection_plan.csv)
