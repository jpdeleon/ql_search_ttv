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
- All flags vetted 2026-12-07; verdicts in `vetted.csv` and `for_manual_vetting/index.csv`.
- `for_manual_vetting/` holds a copy of every flagged star-sector with `index.csv`
  (verdicts included). It is refreshed hourly while the batch runs and once at the end.
