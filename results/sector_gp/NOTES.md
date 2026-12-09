# Per-sector gp-joint TTV search of young Perren2023 members, 2026-12-05

`python -m ttvsurvey.sector_gp run|collect`, then `python -m ttvsurvey.sector_gp_vet [export]`.
Quicklook `50f2eb2` (`.venv-pilot`). One blind run per star and 2-minute SPOC sector:

```
ql run --name TIC<id> --sector <s> --exptime 120 --pipeline SPOC \
  --flatten-method gp-joint --edge-cutoff 0.25 --period-limits 0.5 12 \
  --ttv-search --ttv-window 2 --save --cores 7
```

`--period-limits 0.5 12` keeps at least 3 transits inside one sector. `--edge-cutoff 0.25`
removes the segment-edge ramps that seeded false candidates on TOI-6109 (Quicklook docs).
At most 4 runs at once, 7 cores each, niceness 18.

Queue (`queue.csv`): tier 1 = hosts of known young signals (`inventory_young.csv`, 84 stars
with 2-minute data, 262 sectors); tier 2 = pilot leads with SDE >= 9 (78 stars, 274
sectors); tier 3 = other members below 100 Myr with Tmag < 10 (6,119 sectors).

## Vetting

A star-sector is *flagged* if Quicklook's raw or vetted TTV test fires, SDE >= 7 and the
period is not a rotation alias. Each flag then gets:

1. **Off-phase controls**: the same run with `--custom-ephem` at the found period, shifted
   0.25/0.5/0.75 in phase. If a control is timed with p < 1e-3, the flag is variability
   (`control_also_fires`). Most controls time nothing (no dip above the seed S/N), recorded
   as `control_quiet`; this confirms the dip, not the timing errors.
2. **Method agreement**: gp-joint mid-times against Quicklook's raw-flux cubic mid-times,
   each detrended by its own line. Needs >= 4 shared epochs, Pearson r >= 0.7 and reduced
   chi2 of the difference <= 3. Both use the same photometry, so agreement does not exclude
   shared systematics (spots, noise in faint stars).

## Tiers 1-2 result (531 searches): no credible new TTV candidate

- Raw TTV test fired on 26 of 154 tier-1 star-sectors with >= 3 timed transits. That rate
  confirms the p-values are not calibrated on young stars.
- 35 flagged: 6 `control_also_fires`, 5 `too_few_common_epochs`, 12 `methods_disagree`,
  12 `survives`.
- Of the 12 survivors, 6 are 23-132 ppt deep (eclipsing-binary depths): TOI-5090.01 (known
  EB-depth KP), CTOI-238611475.01 (already rejected), CTOI-270022396.01, CTOI-270618239.01,
  CTOI-853388144.01 and CTOI-278341415.01.
- **CTOI-278341415.01** (ASCC 114, 56 Myr, P 1.088 d) survives in 3 sectors (amplitude
  23-44 min), but Tmag 14.8, ~3% scatter, per-transit S/N ~4, 22 R_earth and depth changing
  23-32 ppt between sectors. The O-C looks like noise. Not credible.
- **CTOI-166540320.01** (ASCC 113, 170 Myr): 34 min amplitude set by one -45 min epoch,
  S/N ~5 per transit, fires in 1 of 5 sectors, neighbour at 1.7". Not credible.
- **TOI-6248.01** s84 (4 transits; s83 disagrees), **K2-100 b** s45 (10 min, S/N 4.5;
  1 of 4 sectors), **CTOI-21223786.01** s45 (1 of 4 sectors pass; the other three disagree
  between methods): no signal repeats across sectors.

A real TTV of tens of minutes should recur in neighbouring sectors. None of the planet-depth
survivors does.

## Tier 3 result (5,974 searches): no credible new TTV candidate

Batch finished 2026-12-07 03:32. The 80 `failed` runs (ExoFOP "No TIC data found" or
HTTP 502) were retried with `--retry-failed`, then all flags were vetted (08:27).

- All tiers: 6,510 searches, 321 flagged. 148 `control_also_fires`, 102
  `too_few_common_epochs`, 54 `methods_disagree`, 17 `survives` (12 tier 1, 5 tier 3).
- Tier 3: 286 flagged. 142 `control_also_fires` (half the tier-3 flags: off-phase windows
  on these active stars time "TTVs" just as well), 97 too few epochs, 42 disagree, 5 survive.
  Quicklook's own vetted TTV test passes on none of them.
- The 5 tier-3 survivors, inspected by eye:
  - **TIC 175604551** (NGC 2451, 53 Myr, Tmag 6.5) s88: P 0.7687 d, 0.52 ppt, SDE 24-27 in
    all 4 sectors. The *transit* is robust, but the timing is not: the methods disagree in
    s7/s34/s35 (r = 0.00, -0.27, 0.46), and the raw-flux visit offset is -1 +/- 1 min.
    The 11 min "amplitude" comes from underestimated gp-joint errors. This is the best
    **transit lead** of the survey (USP-like on a young star) but needs a blend check
    (crowded field, neighbour at 10"); it is not a TTV candidate.
  - **TIC 2778144** (Teutsch 89): Teff 12,800 K, 1.2 kpc, V-shaped 2.7 ppt dip with
    odd-even 8-10 sigma in most of its 7 sectors. An EB at 2.74 d; the "TTV" is primary/
    secondary alternation.
  - **TIC 321947833** (Stock 14): odd-even 12 sigma; other sectors find 5.41 d. An EB at
    5.41 d.
  - **TIC 326182163** (HSC 2630): the period changes between sectors (0.617/0.678/0.925 d),
    and the 43 min amplitude rests on 7 transits at S/N 3.5. Noise.
  - **TIC 234882234** (NGC 2244, 5 Myr): 1.44 ppt at P 3.095 d, but 6 transits at S/N 4.8,
    RUWE 5.0 (likely a binary), neighbour at 3.7" and flare spikes. Only one 2-minute
    sector; robust p 2.5e-4. Not credible as a TTV; a weak transit lead at most.
- A star flagged in several sectors at a consistent period, but not surviving, was
  either an EB (odd-even) or had its controls fire.

Conclusion: the per-sector gp-joint `--ttv-search` finds no young TTV candidate among the
Perren2023 members with 2-minute data. The one useful by-product is the transit signal on
TIC 175604551.

## Rerun with the empirical null, 2026-12-08

`python -m ttvsurvey.sector_gp_null run|collect`. The 321 flagged star-sectors, plus
TOI-580.01, rerun with `--ttv-null 20` on Quicklook `d497f26` (`.venv-null`; commits in
`quicklook_versions.json`). Tables: `null_rerun.csv`, `null_toi580.csv`. The 7 runs that
failed on ExoFOP "No TIC data found" passed on retry. Raw p-values match the original
runs on all 321, so differences below come from the checks, not from the Quicklook upgrade.

`null_verdict` is the first null check failed, ignoring Quicklook's other vetoes:

| old verdict | control_fires | injection_reaches | follows_rotation | passes_null | untested |
|---|---|---|---|---|---|
| control_also_fires (148) | 88 | 10 | 0 | 9 | 41 |
| methods_disagree (54) | 9 | 11 | 2 | 20 | 12 |
| survives (17) | 2 | 1 | 1 | 11 | 2 |
| too_few_common_epochs (102) | 13 | 33 | 0 | 40 | 16 |

- **Vetted detections drop from 7 to 3, none added.** Removed: TIC 238611475 s62 (control),
  270022396 s57 (rotation), 427312571 s57 and 461683405 s11 (injection). Left: TIC 21223786
  s44 and s72 (methods disagree) and TIC 270618239 s82 (38.8 ppt, eclipsing-binary depth).
  The tiers 1-3 conclusion stands.
- 4 of the 17 survivors now fail: TIC 238611475 s62, 270022396 s57, 307733361 s45,
  326182163 s102.
- 314 of the 321 have median per-transit S/N below 10, which Quicklook rejects anyway.
- **`untested` (71) is not a pass**: no control and no injection could be timed. Quicklook
  itself does not reject on this.
- Even in `passes_null`, the controls rarely test anything: windows without a dip are not
  timed. With 20 injections the smallest possible FAP is 0.048.
- **The two control tests do not agree, so `sector_gp_vet.py` keeps its own.** A control
  fires in 148 flags with the old test and 112 with the null. Requiring the robust p-value
  too, as the null does, only lowers the old count to 142. Of the 55 flags that still fire
  only in the old test, 51 have no timed control in the null. The cause is not isolated;
  one candidate is that the old test leaves the real transits in the light curve.

### TOI-580.01 (TIC 81419525): not established

Timed at the catalogue ephemeris. The raw test fires in s34, s35, s61, s62 and s89 (not
s88, 5 transits). No control could be timed in any sector; one of the injections reaches
the real signal in s62 only.

| sector | median S/N | Quicklook vetted | method agreement (r, chi2) |
|---|---|---|---|
| 34 | 9.9 | rejected: S/N | no (0.45, 2.4) |
| 35 | 10.2 | rejected: rotation alias | yes (0.88, 1.7) |
| 61 | 10.4 | **detected** | yes (0.85, 2.4) |
| 62 | 7.0 | rejected: S/N, injection | no (0.30, 299) |
| 89 | 5.6 | rejected: S/N | no (0.47, 4.9) |

Only s61 passes everything. s35 and s61 are worth a closer look, but this is not a TTV
detection.

## Operational notes

- The first batch driver died silently at 13:05 (started without `setsid`). Restarted
  detached; runs resume from `runs/sector_gp/status.jsonl`.
- `pkill -f "<pattern>"` also kills helper shells whose command line contains the pattern;
  use a bracketed pattern (`[t]tvsurvey...`).
- Tier 3 first stalled on TIC 390675012 (Tmag 2.98): gp-joint ran >24 min per sector.
  Timeout lowered 1800 -> 900 s (slowest normal run 646 s) and tier-3 stars with
  Tmag < 6 (720 sectors) moved to the end of the queue.
- The driver and hourly export loop died again at about 17:35 with no error, no OOM and
  plenty of free memory, leaving a 1.5 h gap. Restarted at 19:09. `runs/sector_gp/hourly_watchdog.sh`
  now refreshes the export hourly and restarts the driver if it is gone with work left.
- Tier-3 `failed` runs (14 of 768 by 21:09) are intermittent ExoFOP "No TIC data found"
  replies. Retry them once after the batch, before vetting.
- MAST was degraded from about 14:00 on 12-06. Light-curve queries hit astroquery's
  600 s limit, and the log text classed them `no_data` (marked done, never retried):
  37 runs, 29 of them after 14:00. Now classed `mast_timeout`, which is retried along
  with the older `no_data` records that show the timeout. Workers back off 60 s doubling
  to 15 min while timeouts come in a row. Driver restarted at 16:35.
- 2 controls failed on an ExoFOP non-JSON reply ("No TIC data found"), not reproducible.
- All flags vetted 2026-12-07; historical verdicts in `vetted.csv`.
- The local `for_manual_vetting/` contains figures grouped by TIC and sector. Both export commands keep the inspection index in `runs/manual_vetting_index.csv`. The original HDF5 products and logs live under `runs/`.

## Empirical survey screen, 2026-12-09

Run `python -m ttvsurvey.sector_gp_vet` to generate `empirical_vetted.csv` from
the existing null reruns, archived timing agreement and cached extension products.
The table covers the 321 original flags and 66 extension flags. Historical
off-phase rerun verdicts remain in `vetted.csv`.

At an individual empirical FAP of at most 0.05, 10 original flags and zero
extension flags passed the control, nuisance and timing-agreement checks.
The empirical FAP uses (1 + exceedances) / (1 + usable injections).
A Bonferroni correction across all 8,333 distinct measured blind star-sectors
gives zero survey candidates. The separate targeted TOI-580.01 rerun is outside
this blind family. Even a perfect 20-injection null gives FAP 1/21, far above
0.05/8,333. These runs cannot resolve survey-wide significance. A more sensitive
test needs deeper null sampling or calibration of the entire search maximum.

The local MuSCAT database was checked on 2026-12-09 for the ten individual-screen
survivors. A 30 arcsec match between their cached TESS target-list coordinates
and 3,415 parseable MuSCAT target positions returned zero matches. Another 131
MuSCAT entries lacked usable coordinates. This check covers target pointings
only. Incidental field stars and those 131 entries remain unassessed.

For reproducibility the calibrated CLI uses the editable Quicklook checkout at
`runs/null/quicklook` in `.venv-null`. The run commands check its Git revision
against `QUICKLOOK_NULL_REVISION` in `ttvsurvey/provenance.py`. The extension
and injection trials used the plotting-only change saved in
`../sector_gp_ext/quicklook_river_fix.patch`.

## Detrending robustness of the ten individual-screen survivors, 2026-12-10

Run `scripts/limits.sh 1 .venv-null/bin/python -m ttvsurvey.sector_robustness`.
The analysis uses cached, pre-flattening SPOC flux and uncertainties from the
selected sector. It holds the seed period, epoch, duration and Quicklook timing
fitter fixed. Each reduction excludes points within 1.5 durations of the
predicted transit center when estimating its baseline and splits at gaps over
0.5 days. The base window is the larger of 0.3 days and three transit durations.

The nine reductions pair window factors 1, 1.7 and 2.5 with biweight smoothing,
a local quadratic, or an exponential-kernel Gaussian process. For the GP the
window is the correlation time. Its prior amplitude is the larger of the robust
out-of-transit scatter and median flux error. The other two methods interpolate
the out-of-transit baseline across the mask. All nine reductions use the same
trapezoid timing fitter, with Quicklook's red-noise error inflation.

For each epoch timed in all nine reductions and the original GP-joint run, the
consensus mid-time is the median. Its error combines the median timing error
and the sample standard deviation of the nine mid-times in quadrature. The
reductions share the same exposures, so the error is not divided by the square
root of nine. Persistence requires all nine reductions and the consensus to
reject a linear ephemeris at p < 0.001, including after dropping the largest
timing residual in units of its error. At least four shared epochs and
correlation r >= 0.7 with the original GP-joint O-C pattern are also required.

| TIC | Sector | Positive fits | Shared epochs | Median systematic (min) | Persists |
| --- | ---: | ---: | ---: | ---: | --- |
| 154304816 | 84 | 0/9 | 4 | 0.53 | No |
| 166540320 | 56 | 9/9 | 11 | 0.47 | Yes |
| 184892124 | 46 | 9/9 | 11 | 0.06 | Yes |
| 21223786 | 45 | 5/9 | 14 | 1.70 | No |
| 270618239 | 82 | 9/9 | 9 | 0.33 | Yes |
| 853388144 | 90 | 9/9 | 13 | 1.09 | Yes |
| 175604551 | 88 | 6/9 | 8 | 21.04 | No |
| 234882234 | 87 | 0/9 | 5 | 0.56 | No |
| 2778144 | 45 | 9/9 | 17 | 1.30 | Yes |
| 321947833 | 11 | 1/9 | 1 | 6.94 | No |

Three persistent cases have eclipse-like depths of 132.5, 38.8 and 70.7 ppt
(TIC 184892124, 270618239 and 853388144). TIC 2778144 already shows primary and
secondary eclipse alternation. TIC 166540320 has a 1.7 arcsec neighbour and
fired in only one of five sectors in the previous survey. All five retain the
single-sector empirical FAP of 1/21 and the survey-wide calibration limit above.

The [summary](robustness_summary.csv) includes the consensus p-values and
O-C correlations. The [fit table](robustness_fits.csv) contains each reduction;
the [epoch table](robustness_epochs.csv) contains the 1,003 individual timing
measurements (BTJD, errors in days).
