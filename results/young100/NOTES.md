# Young (<100 Myr) priority signals, checked 2026-12-04

Signals are ranks 1-4 of the gallery's `young100_candidate_ranking.csv`.
**None is a credible TTV candidate.** Tables here come from
`scripts/time_young100.py` (run with `PYTHONPATH=.`). The source positions and
fixed-ephemeris depths below came from a one-off follow-up and are recorded only
in this file. Difference images use up to 3 sectors per star.

| TIC | Verdict | Evidence |
| --- | --- | --- |
| 396380145 | Signal is not on the target | Difference-image source 63-70" away (sectors 17, 18, 24), 4" from TIC 396380179 (T=12.3). TESS-SPOC depth at the QLP ephemeris is -0.35 +/- 0.16 ppt, against 3.80 +/- 0.10 ppt in QLP. |
| 138829413 | Signal is not on the target | Source 68-73" away (sectors 6, 32, 98), 4" from TIC 138829403 (T=9.8). QLP depth is 5.0, 4.5 and 0.4 ppt in sectors 6, 32 and 98. |
| 264739473 | Unresolved, fails vetting | Source 10-40" from target, in a different direction each sector (target T=7.3). Odd and even depths 1.74 and 0.67 ppt. Only 5 transits timed, all in one visit; O-C correlates with depth. |
| 450690604 | Timing is not credible | 2.4-3.0 ppt in SPOC, TESS-SPOC and QLP. O-C half-amplitude about 2 h, correlated with local flux slope (rho 0.8-0.9). Odd/even 2.9-3.7 sigma. Source 6-25" from target (sectors 11, 37, 38). |

- `timing.csv` marks 396380145 (QLP) as `vetting_pass`, with a 22 min amplitude.
  That timing belongs to a blended source and must not be ranked. `vet()` does
  not include the difference-image check.
- The TESS-SPOC row for 396380145 refined to the edge of the period range
  because that reduction shows no signal. Ignore its ephemeris.
- Neither neighbor (396380179, 138829403) matched the selected member table, and
  neither is in the TOI or CTOI snapshots. Their own light curves were not
  examined.
- `CTOI-238235254.01` in the main survey has the same period and epoch as the
  eclipses of TIC 238235259, 16" away.

## Screen of the whole young search, 2026-12-05

**No new young TTV candidate was found.**

Stages (`python -m ttvsurvey.step_screen repeat|position|time`):

- 1,525 stars searched; 1,069 have at least 3 sectors. 48 show a repeating
  period of 1 d or more; 46 are selected members with no TOI/CTOI entry.
- Position of the 46: 24 on target, 13 off target, 9 unresolved.
- 24 on target: 23 have a period at the rotation period or a harmonic, a
  secondary eclipse, or depth over 40 ppt (reasons overlap). The other,
  TIC 56551765, has a lopsided V-shaped dip and reduction-dependent timing.
  TIC 166302995 (excluded as a rotation alias) was inspected too: V-shaped,
  no coherent O-C.
- 9 unresolved, timed anyway: none credible. TIC 452481404 passes `vet()` in two
  reductions, but odd and even depths differ about threefold in all three, so it
  is an eclipsing binary at twice the period.

Leads that are not candidates:

- **TOI-580.01** (TIC 81419525, ocsn254, 11 Myr, membership 0.59, below the 0.70
  cut). On target (offsets 19.6, 2.6, 0.8"). Passes `vet()` in SPOC only. O-C
  scatter 7.7 min with reduced chi2 4.2, rank correlation 0.55-0.84 between
  reductions, but no periodicity (FAP 1) and no visit offsets. ExoFOP notes a
  variable host, multiple stars in the pixel and a V shape.
- **melotte102** (IC 2602, 36 Myr): 382 gallery candidate files in subfolders
  that `step_leads.candidate_files()` does not read. 231 timed, 5 pass the planet
  route (`melotte102_leads_timing.csv`). Four are periodic variability. The fifth
  is the known TOI-837 b, already in the discovery sample, where it fails vetting.

Limits:

- Stars with fewer than 3 sectors, periods under 1 d and single transits were
  not screened. Weak or shallow planets in variable stars can fail the
  repeat cut.
- Nine second-reduction downloads failed on unreadable files in
  `~/.lightkurve/cache`, left by threaded downloads. Verdicts use QLP.
- TessCut and light-curve downloads must stay serial. `step_timing.prefetch`
  in the main survey is still threaded.
- The unresolved, TOI-580 and melotte102 checks came from one-off scripts that
  are not kept; their outputs are `screen_extra_timing.csv` and
  `melotte102_leads_timing.csv`.

## Second round, 2026-12-05

**Still no new young TTV candidate.**

- Pool: pilot signals with SDE >= 9 (78), young-search near misses (2),
  two-sector repeats (5) and repeats under 1 d (108). Dropped 74 as rotation
  aliases and 21 as deeper than 40 ppt; timed 98 (`round2_signals.csv`,
  `round2_timing.csv`). 60 pass a timing route, 6 pass `vet()` somewhere.
- Five of the six are stellar variability by eye (`round2_passes.png`):
  TIC 91949065, 323292649, 80723032, 243499472, 359762838.
- TIC 319935128 (vdbh121, 4 Myr, P 4.7517 d) has a distinct folded dip, but
  timing the same light curves 0.2-0.8 in phase away from it gives equally
  small p-values (down to 1e-135) and similar or larger O-C scatter. Depth is
  0.3-1.5 ppt between sectors; position unresolved (55, 11, 21").

**Pipeline problem:** on active stars the timing p-values do not separate a
signal from no signal. `vet()` should include an off-phase control before any
planet-route pass is believed. The off-phase test was run only on
TIC 319935128 (one-off script, not kept; log in `t319.log`).

## TOI-580.01: injection control and window test, 2026-12-05

This supersedes the earlier "no new candidate" entries only to this extent:
TOI-580.01 is a **tentative, low-confidence lead for excess timing scatter**. It
does **not** qualify for the survey ranking.

| Reduction | Real reduced chi2 | 39 injected constant-period controls: median / max | Chi2 with window x1.7 / x2.5 |
| --- | --- | --- | --- |
| QLP | 3.36 | 0.16 / 2.02 | 2.38 / 1.63 |
| TESS-SPOC | 4.61 | 0.21 / 3.54 | 3.73 / 2.88 |
| SPOC | 4.29 | 0.20 / 1.38 | 3.36 / 2.42 |

For: no control reaches the real chi2 in any reduction (the reductions share
pixels, so they are not independent); on target in difference images; odd and
even depths agree; no web search result reporting its timing (not a full NExScI
or ExoFOP check).

Against:

- Membership probability 0.59 in ocsn254, below the 0.70 cut.
- Scatter in minutes is not exceptional (3 to 6 of 39 controls match it), so the
  excess rests on the formal timing errors.
- Excess shrinks with wider detrending windows; QLP at x2.5 no longer passes.
- No periodicity in O-C and no visit offsets, unlike a planetary perturber.
- Injected controls sit away from the real transit phase, so variability locked
  to that phase is not tested.
- ExoFOP: variable hot host, multiple stars in the pixel, V-shaped, possible
  secondary. It may not be a planet.
- Found after screening more than 100 signals; no trial correction applied.

Ephemeris (SPOC fit): P = 1.5498352 d, T0 = 2459229.76262 BJD (TDB).
Controls: `toi580_controls.csv` (one-off script, not kept; log `rob580.log`).

## Survey follow-up, 2026-12-09

In the broader young-star sample, ten of 387 flagged sectors passed the individual
empirical screen. The available 20-injection null cannot establish survey-wide
significance across 8,333 blind searches. In 378 variable-signal trials the same
individual screen recovered 65 signals at the correct orbital period. It accepted
zero of 126 constant-period trials. See the [sector results](../sector_gp/NOTES.md)
and [recovery map](../ttv_recovery/sensitivity.csv).

The cross-sector follow-up combined cached GP-detrended sectors for 1,491
catalog and blind seeds on 1,194 stars. Of 875 signals with calibrated timing
tests, 267 passed the individual 5% threshold. The 63-injection resolution
precludes a survey-wide claim. Among 20-minute injected signals the correct
model class passed the individual test for 24.5% of sinusoids and 6.4% of
quadratic drifts. See the [full-baseline search results](../sector_gp/NOTES.md#cross-sector-timing-search-2026-12-10).
