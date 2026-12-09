# TTV injection-recovery through the blind per-sector search, 2026-12-08

`python -m ttvsurvey.ttv_recovery plan|run|collect`. Tables: `grid.csv`, `trials.csv`,
`pilot.csv` (18 trials at lower injected S/N, used only to set the levels).

## Setup

- 21 quiet young stars (tier 3, Tmag < 10, SDE < 7 in the survey), 7 per third of the
  variability distribution (medians 0.46, 2.7 and 30 ppt).
- Transits multiplied into the light curve as Quicklook loads it (`ql_inject`), then the
  survey's blind `ql run` plus `--ttv-null 20`. Quicklook `d497f26` plus
  `../sector_gp_ext/quicklook_river_fix.patch` (plotting only).
- Per-transit S/N targets 15, 30, 60 (from point-to-point scatter), random period 1-6 d.
  TTV semi-amplitude 10, 30, 60 min, super-period 10 or 40 d: 378 trials. Constant
  period: 126 trials.
- The S/N the timing fit measures is below the target: median ratio 0.71, 0.49, 0.28 from
  the quietest to the most variable third.

## Recovery of variable signals (378 trials)

"Raw" means the right period was found and the raw TTV test fired; "vetted" also passes
every Quicklook veto.

| | period found | raw | vetted |
|---|---|---|---|
| all | 70% | 58% | 16% |
| S/N 15 / 30 / 60 | 71 / 71 / 69% | 49 / 60 / 64% | 7 / 17 / 22% |
| amplitude 10 / 30 / 60 min | 89 / 70 / 53% | 64 / 61 / 48% | 17 / 20 / 10% |
| super-period 10 / 40 d | 53 / 88% | 47 / 68% | 12 / 19% |
| variability low / mid / high | 89 / 72 / 51% | 74 / 59 / 40% | 10 / 25 / 12% |

- **Constant periods: 4 of 126 fire the raw test, none passes the vetoes.**
- **Timing errors are about right**: median rms of (measured - injected) / error is 1.05
  (90th percentile 1.63).
- Large or fast TTVs are lost at the period search, before any timing: a strictly periodic
  TLS template smears them.

## What removes a real signal (218 raw detections, 59 vetted)

| veto | hits | only veto |
|---|---|---|
| rotation alias | 41% | 47 |
| median per-transit S/N < 10 | 30% | 41 |
| empirical null | 30% | 15 |

- **The rotation-alias veto is the largest loss, and it misfires on quiet stars**: with
  random injected periods it flags 66% of the found signals in the quietest third, against
  11-12% in the other two. A likely cause is that the rotation period measured on a star
  with under 1 ppt variability is not real; not checked.
- Of the 66 null rejections, 44 are `follows_rotation` (20% of raw detections at both
  super-periods), also on injected signals with no link to rotation.

## A looser rule

Raw test + passes the null + the two timing methods agree (r >= 0.7, chi2 <= 3), ignoring
Quicklook's alias and S/N vetoes:

- recovers 29% of the variable signals (vetted: 16%), with 0 of 126 constant periods
  passing (under about 2.4% at 95% confidence);
- applied to the first survey's 321 flags, picks the 11 earlier survivors that pass the
  null and nothing else. No new candidate.

This rule was chosen on these trials, so its rate is optimistic until tested on new ones.

## What the survey's null result means

Even at S/N 60 the vetted pipeline recovers about 1 in 5 injected TTVs of 10-60 min on
bright (Tmag < 10) young stars. "No candidate found" is therefore a weak limit: it does not
show that such TTVs are rare in this sample.

## Caveats

- 21 stars, so rates by variability rest on 7 stars each.
- Sinusoidal TTVs of one planet in one sector; no spot crossings, no depth changes.
- Hosts are brighter than Tmag 10.

## Empirical survey screen

The individual screen used for the combined surveys recovered 65/378 variable
signals (17.2%) and accepted 0/126 constant-period injections at the injected
period. Recovery was 22/126, 22/126 and 21/126 across increasing thirds of
injected depth / point-to-point noise. Across increasing thirds of host
variability it was 13/126, 37/126 and 15/126. Across increasing thirds of the
original light curve's measured rotation period it was 5/126, 27/126 and
33/126. Each rotation bin contains seven hosts. Period estimates on quiet stars
can be unreliable. The bounds and denominators are in `sensitivity.csv`.

A threshold audit retaining the same nuisance, rotation, SDE and method-agreement
cuts recovered 61/378 variable trials at empirical FAP ≤ 1/21, 65/378 at 0.05,
and 67/378 at 0.10. All three gave zero accepted constant-period trials at the
injected period out of 126. We retain 0.05 for individual screening: it recovers
four more injections than the strictest cut, and doubling it gains only two.
The same trial grid informed this choice. The 126 controls cannot measure
false-alarm rates at the survey-wide threshold.
