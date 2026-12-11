# Quicklook survey of transit timing variations in young clusters

The science goal is a **ranked list of previously unreported transit timing variation (TTV) candidates among transiting planets and planet candidates in young Perren2023 clusters**. The unit of discovery is a timing signal on a specific transiting object. A known planet can qualify if its TTVs are new. For each entry, the survey should show which transits departed from a constant period, whether the departures survive an independent reduction, and why another observation would help. Quicklook supplies the single-target search. This repository holds the survey design, the `ttvsurvey` pipeline and its first results. **The first pass found no new TTV candidate**; see [Results and limitations](#results-and-limitations-2026-12-03). [Quicklook TTV search](https://github.com/jpdeleon/quicklook/blob/4ba01b97d3f901fd547fa968f6aa21254f90dc81/docs/ttv-search.md)

## Survey workflow

1. **Build a planet-level recovery sample from NExScI.** Fetch transiting planets with `ttv_flag=1` from the NASA Exoplanet Archive using the query below. Retain planet names and aliases even when several rows share a TIC. Attach a paper with measured mid-times, epoch conventions and uncertainties to each benchmark. Reserve some systems for a held-out test. The benchmark sample also includes every system named in the [Agol & Fabrycky review targets](#benchmark-targets-from-the-agol--fabrycky-review) below. Build a control sample matched in cadence, transit depth, sector coverage and stellar variability. A zero or missing archive flag alone cannot establish constant timing. [Archive column definitions](https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html)
2. **Recover established TTVs first.** Start with TOI-216 c, then test TOI-2202 b and WASP-148 b over the gallery sectors. Run blind to published mid-times, keeping the original TLS period and any aliases. Repeat at the catalog planet ephemeris to distinguish a missed transit train from a timing failure. Score each planet on observed epochs only. Record correct period, usable timings, rejection of a linear ephemeris and agreement with published mid-times as separate outcomes. For the last test, match cycle numbers, put both measurements on BJD (TDB), and report time differences with errors and any shared photometry. [TOI-216 discovery and timing analysis](https://doi.org/10.3847/1538-3881/ab24ba)
3. **Repeat recovery on young, active hosts.** Start with TOI-6109 b and c in the approximately 75 Myr Alpha Persei cluster. Time each planet separately across sectors 18, 58 and 85. Check for the large late visit of b and compare c at the same visits. Use AU Mic b and c as an independent young moving-group benchmark with published transit tables. Restrict the comparison to overlapping observations. Report young-host recovery separately, including stars where rotation wins the blind search, flares spoil transits, or the time span samples too little of the TTV. [TOI-6109 analysis](https://escholarship.org/uc/item/9vn1j2dr) · [AU Mic observed transit times](https://doi.org/10.1051/0004-6361/202243076)
4. **Freeze the young-cluster target list.** Use the Perren et al. Unified Cluster Catalogue (UCC) cluster table and its Gaia DR3 member table from the same release. Record the release DOI and checksum. Proposed first-pass cuts are cluster age below 1 Gyr and membership probability at least 0.70. Record age source, units, uncertainty and conflicting estimates. Report the subset below 100 Myr separately. Keep uncertain ages, ambiguous memberships and stars outside these cuts in an audit table. Cross-match Gaia DR3 to TIC with release-aware identifiers, epoch-corrected coordinates, separation and competing matches. Preserve Gaia IDs as strings or 64-bit integers throughout. One star can have several proposed memberships. [Perren et al. 2023](https://doi.org/10.1093/mnras/stad2826) · [Versioned UCC release](https://doi.org/10.5281/zenodo.10779488) · [UCC membership selection](https://ucc.ar/faq/)
5. **Inventory transit signals and TESS coverage.** Join members to confirmed planets, TOIs/CTOIs and gallery transit-search products. Seed one run per known ephemeris. For other members with photometry, search stitched sectors for transit trains, starting with gallery TLS leads and then the remaining eligible members. Vet the underlying transit before interpreting its timing. Record searched and usable sectors, cadence, pipeline, aperture, quality mask, actual period grid, predicted epochs in coverage and losses to gaps. Keep an explicit denominator from cluster members through stars searched, signals found and planets with enough timed epochs. [ExoFOP-TESS](https://exofop.ipac.caltech.edu/tess/) · [MAST TESS holdings](https://archive.stsci.edu/missions-and-data/tess)
6. **Time transits and calibrate the search.** Fit each mid-time and a weighted linear ephemeris. For epoch E, compute O−C = observed mid-time − (T₀ + E × P). Inspect `ttv_pvalue`, `ttv_pvalue_robust` (drop the worst timing), `ttv_beta`, `ttv_detected_raw`, the vetted `ttv_detected` and alternate cycle counts. Quicklook's flattened-light-curve test requires both p-values below 0.001 and applies period, rotation-alias and median transit S/N checks. For active stars also examine raw-flux local fits, injection-calibrated visit errors and `ttv_local_visit_pvalue`. Record which test selected each candidate. Inject constant-period and variable-time transits into real cluster light curves before detrending. Vary amplitude, modulation period, orbital period, depth and rotation phase across representative cadences and baselines. Run the same searches and retries on injections and controls. Report recovery and false-alarm counts with denominators in each bin. Freeze run settings and selection criteria before inspecting discovery rankings.
7. **Vet the surviving timing signals.** Inspect individual transits in raw, flattened and independently reduced flux. Mark partial ingress/egress, spot crossings, flares, overlapping planets, momentum dumps and sector edges. Compare O−C with stellar rotation phase, fitted depth, duration and local slope. Repeat after dropping suspect epochs and whole visits where enough visits remain. Resolve period harmonics and competing cycle counts. Check odd/even depths, secondary eclipses, neighboring stars, difference images and centroids for binaries or blends. Archive the rationale for retaining or rejecting each signal.
8. **Check novelty and rank for follow-up.** Search NExScI, ExoFOP and the timing literature using the host aliases, planet designation and period. Log the date and references for each check. Keep published recoveries, ambiguous associations and unresolved false positives in separate tables. Rank the survivors by the rule below and publish the timing measurements alongside the shortlist.

## Fetch the NExScI positive controls

Run this from the survey checkout. The composite table gives one row per planet. Use the referenced solution in the Archive's `ps` table or the timing paper to obtain a mutually consistent epoch, period, uncertainties and time standard before a targeted fit. Keep the full positive-control set when selecting the young subset because archive stellar ages can be missing.

```bash
mkdir -p catalog
curl --fail --show-error --silent --get 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync' \
  --data-urlencode 'query=select pl_name,hostname,tic_id,ttv_flag,st_age,pl_orbper,pl_tranmid,pl_trandur from pscomppars where tran_flag=1 and ttv_flag=1 order by pl_name' \
  --data-urlencode 'format=csv' -o catalog/nexsci_transiting_ttv.csv
```

The query returned **498 planet rows** when checked on 2026-12-03, including both TOI-216 signals, TOI-2202 b, both TOI-6109 planets and both AU Mic planets. Save the retrieval date, query and checksum with each snapshot. Use the broader transiting-planet and candidate catalogs at the discovery stage so the flag does not preselect the result. [NExScI TAP service](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html)

## Benchmark targets from the Agol & Fabrycky review

Agol & Fabrycky review transit timing and duration variations ([arXiv:1706.09849](https://arxiv.org/abs/1706.09849)). The survey targets include every exoplanet system that the text names. The review has no target table, so the list was read from the running text and is kept in [`data/agol2025_targets.csv`](data/agol2025_targets.csv). Naming a system does not mean the review reports TTVs for it. These are benchmarks and do not enter the young-cluster ranking unless they pass the step 4 and 5 selection on their own.

- **Kepler, KOI and K2:** Kepler-9, Kepler-11, Kepler-13 (KOI-13), Kepler-16, Kepler-18, Kepler-19, Kepler-30, Kepler-35, Kepler-36, Kepler-46 (KOI-872), Kepler-47, Kepler-51, Kepler-64 (PH1), Kepler-88 (KOI-142), Kepler-89 (KOI-94), Kepler-108, Kepler-117, Kepler-223, Kepler-413, Kepler-419, Kepler-1625, KOI-120, KOI-1822, K2-24, K2-138, K2-146
- **TOI and TIC:** TOI-125, TOI-178, TOI-199, TOI-216, TOI-270, TOI-561, TOI-700, TOI-1130, TOI-1136, TOI-1227, TOI-1246, TOI-1266, TOI-1408, TOI-1749, TOI-1803, TOI-2015, TOI-2076, TOI-2096, TOI-2202, TOI-2525, TOI-2818, TOI-4562, TOI-5404, TIC 279401253
- **Other:** AU Mic, GJ 876, HD 110067, HD 152843, HIP 41378, LP 791-18, TRAPPIST-1, WASP-12, WASP-39, WASP-47, WASP-148, PSR B1257+12, PTFO 8-8695

On 2026-12-03, 58 of the 63 systems resolved to 146 transiting planets or candidates (145 in NExScI, one TOI candidate for TOI-5404). GJ 876, KOI-120, KOI-1822, PSR B1257+12 and PTFO 8-8695 have no transiting planet to time in those tables. `python -m ttvsurvey agol` writes the resolved list to `results/agol2025_planets.csv` and times each planet.

The review calls one target TOI-5404b, but the cited timing study measured TOI-4504 c. The frozen run used TOI-5404.01, which has no archive TTV flag. In a separate test on TOI-4504 c, the biweight fit matched 0/9 covered published midpoints with the two-duration search window and 7/9 with eight durations. The seven matches had a median absolute timing difference of 1.83 minutes. The wider window was chosen after examining this planet’s published excursions. [Target identification](results/benchmark_references/README.md) · [Paired fits and timing comparison](benchmarks/toi4504_quicklook/README.md#timing-window-sensitivity)

## Run the survey pipeline

The `ttvsurvey` package runs the workflow. Install it into a virtual environment that has Quicklook, then run the steps in order. Parallel steps default to 30 workers at niceness 18, with one library thread per process. On a shared server, prefix each command with `scripts/limits.sh N`, which also pins the job to N CPUs (at most 30), and pass `--workers N`. Timing steps first download with at most 4 concurrent requests, backing off on HTTP 429 or 5xx; their worker processes then read only the cache.

```bash
uv venv .venv
uv pip install -p .venv -e ../quicklook pyarrow pytest pytest-cov
.venv/bin/python -m ttvsurvey sample      # NExScI snapshot and historical catalog-only controls
scripts/limits.sh 1 .venv/bin/python -m ttvsurvey controls  # match observed coverage and variability
.venv/bin/python -m ttvsurvey targets     # step 4: UCC members, age and probability cuts
.venv/bin/python -m ttvsurvey inventory   # step 5: planets, TOIs and CTOIs on members
.venv/bin/python -m ttvsurvey.published   # published mid-times for steps 2-3
.venv/bin/python -m ttvsurvey leads       # step 5: time saved gallery TLS leads
scripts/limits.sh 28 .venv/bin/python -m ttvsurvey pilot --stars 200   # step 5: search other young members
.venv/bin/python -m ttvsurvey recovery    # steps 2-3
.venv/bin/python -m ttvsurvey discovery   # steps 6-7: timing and automated vetting
.venv/bin/python -m ttvsurvey inject      # step 6: injections and false alarms
.venv/bin/python -m ttvsurvey rank        # steps 7-8: second reduction, figures, ranking
.venv/bin/python -m ttvsurvey blind       # step 6: blind period search of the injections
.venv/bin/python -m ttvsurvey blends      # step 7: blend checks and trial accounting
.venv/bin/python -m ttvsurvey agol        # review benchmark targets
.venv/bin/python -m pytest
```

Step 8 ranks a signal only when it appears in both review logs, `data/inspection_log.csv` (`planet_id,credible_transit,vetting_ok,notes`) and `data/novelty_log.csv` (`planet_id,checked_date,previously_reported,references,notes`). Outputs are written to `results/`.

One departure from step 4: the release named there (10.5281/zenodo.10779488) carries no cluster ages, so the pipeline reads cluster and member tables from UCC release 260615 (10.5281/zenodo.20705026) and checks their MD5 sums. Input paths for UCC, TOI and gallery files are set in `ttvsurvey/config.py`.

## Results and limitations (2026-12-03)

**The shortlist (`results/candidates.csv`) is empty.** This does not show that these stars lack TTVs: the injection tests below recover few of them.

### Sample and discovery

- 498 NExScI positive controls and 480 matched controls.
- 515,890 stars pass the age and membership cuts, 230,770 of them below 100 Myr.
- 108 young transit signals on 102 hosts: 86 timed, 18 without a usable transit, 4 without a light curve.
- 16 signals passed a timing route and 2 also passed automated vetting. Neither is ranked: CTOI-238611475.01 is not a credible planetary transit, and the host of TOI-6705.01 is unresolved. TOI-1227 b has published TTVs and is listed as a published recovery.

Independent review is pending for the two signals that passed automated vetting. The per-transit panels show all 28 timed epochs for CTOI-238611475.01 and all 11 for TOI-6705.01. [CTOI-238611475.01 panels](results/figures/CTOI-238611475.01_transits.pdf) · [TOI-6705.01 panels](results/figures/TOI-6705.01_transits.pdf)

### Gallery transit-search leads

The gallery marks 866 saved TLS searches as planet candidates. Their Gaia DR2 identifier equals a selected DR3 member for 834; the other 32 are unresolved. Of the 834, 281 have at least three timed transits and 2 pass the planet route: TIC 32608083 (ocsn79, period 0.80 d, amplitude 43 min) and TIC 245819740 (Hyades, 1.03 d, 106 min). Neither is a credible transit signal: both folded light curves (`results/figures/leads/`) show continuous periodic variability with no flat baseline, so the timed events are troughs of that variation. This reading of the figures has not been independently checked. Neither is ranked (`results/leads_timing.csv`).

### Pilot search of other young members

6,723 members below 100 Myr have 2-minute SPOC data, no gallery search and no known signal. A seeded random sample of 200 was searched blind with `ql run` (Quicklook `8001b12`, TLS 2.3, at most 6 of the latest sectors per star), 4 jobs of 7 cores.

- 184 searches completed. 11 failed on Quicklook's non-positive raw flux limit, 4 with `FileExistsError` and 1 with no TIC entry.
- 78 reach SDE of at least 9, 42 of them with periods below 1.5 d. They have not been vetted, and a high SDE alone does not indicate a planet.
- Quicklook flags TTVs on 3: TIC 319935128, TIC 91949065 and TIC 12743469. From their summary figures none is a credible planetary transit (stellar variability dominates). This reading has not been independently checked. None is ranked.
- Projected cost of all 6,723: about 2.4 days at 4 jobs, 420 GB of downloads and 60 GB of outputs, and at the same rate about 2,800 leads to vet.

The pilot needs the latest Quicklook in a second environment: clone it, then `uv venv .venv-pilot` and `uv pip install -p .venv-pilot -e <clone>`. Tables are in `results/pilot_*`.

### Recovery of established TTVs

- TOI-216 c is recovered blind (5 transits, amplitude 10.25 min), with a median 0.5 min difference from published mid-times. A fresh `ql run` also finds its 34.54 d period and detects the TTVs. For TOI-216 b the blind period is an alias.
- TOI-2202 b gives p = 3.1e-4, but the drop-worst test (p = 0.13) fails. WASP-148 b does not reject a linear ephemeris.
- For TOI-6109 b the blind search settles on the wrong period, including in a fresh `ql run` (25.37 d). Targeted timing recovers the late sector 58 visit.
- On AU Mic, flattened-light-curve mid-times differ from published ones by a median 70 min (b) and 148 min (c). Raw-flux local fits agree to 7-8 min, with reduced chi-square far above 1.
- Of 146 planets from the Agol & Fabrycky review, 108 were timed. Of the 65 timed planets that NExScI flags for TTVs, 23 passed a timing route.

**Quicklook TTV recovery on the Agol target list (2026-12-10).** The 63 listed
systems resolve to 146 planets and candidates around 58 hosts. We ran three
Quicklook configurations for all 145 planets with cached photometry. Kepler-1625 b
had no cached light curve. All 94 archive-flagged TTV planets remain in the
recovery denominator.

| Outcome among archive-flagged planets | Biweight | Wōtan GP | GP-joint |
| --- | ---: | ---: | ---: |
| At least one transit timed | 55/94 (58.5%) | 43/94 (45.7%) | 49/94 (52.1%) |
| Passed the original recovery rule | 11/94 (11.7%) | 5/94 (5.3%) | 6/94 (6.4%) |
| Quicklook raw detection | 16/94 (17.0%) | 10/94 (10.6%) | 18/94 (19.1%) |
| Passed Quicklook vetting | 4/94 (4.3%) | 2/94 (2.1%) | 5/94 (5.3%) |

The original recovery rule requires at least one timing and either a planet-level
TTV detection meeting the period and S/N cuts, or a significant raw-flux visit
timing result (at least three usable visits, p < 0.001). All recoveries in this
run came from the planet-level test. Quicklook requires ten samples within
±0.04 d of mid-transit for the visit test. At 30-minute cadence all three methods
returned zero usable visits. Biweight recovered every flagged planet
recovered by GP, plus TOI-1136 d, TOI-1136 e, TOI-1266 b, TOI-199 b,
TOI-2525 c and TOI-270 c.

On the post-#112 rerun, at least one method recovered 12/94 flagged planets
across 10/41 hosts. GP-joint added TOI-1130 c to the 11 biweight recoveries.
For Quicklook’s final vetting flag, the methods together flagged 6/94 planets
on six hosts. GP-joint vetted TOI-1130 c and TOI-2202 b in addition to three
also vetted by biweight. Only biweight vetted TOI-2525 c. These unions describe
overlap across the three searches. [Paired planet and host outcomes](benchmarks/agol_quicklook_post112/paired_methods.csv)

The historical search recovered **23/94 (24.5%)** at native cadence. Issue #15
evaluated cross-sector vetting and retained that archived Agol measurement.
The three Quicklook methods together recovered **12/94 (12.8%)** on the same
30-minute bins, which made the dense Wōtan GP fit feasible. Both the cadence
and the reduction changed between the historical and Quicklook searches.
[Issue #15 and per-method comparison](benchmarks/agol_quicklook_post112/rerun_comparison.md)

A paired replay isolated the effect of binning on the historical visit test.
Using identical photometry, sectors, ephemerides and injection draws, **22/94**
passed at native cadence and **0/94** passed at 30-minute cadence. The most
densely sampled binned transit window had five measurements, below the ten
required. Fifteen of the 23 historical recoveries depended on the visit test
alone. [Paired fits](benchmarks/agol_visit_cadence/README.md) · [Window counts](benchmarks/agol_visit_cadence/window_coverage.md)

Repeating the 30-minute benchmark after Quicklook #112 changed zero of the
94 archive-flagged planets' recovery or final vetting decisions in any method.
The pre-merge revision was `d497f2635ce1` and the post-merge revision was
`64fbc0814b43`. Both used identical sectors, input sample counts, catalog
ephemerides and 20 null injections per requested test. [Paired recovery and false-alarm results](benchmarks/agol_quicklook_post112/rerun_comparison.md) · [Quicklook issue comment](https://github.com/jpdeleon/quicklook/issues/105#issuecomment-7609132111)

The driver invokes the pinned `ql run` command with `--ttv-search`,
`--custom-ephem`, `--ttv-window 2` and `--ttv-null 20`. The GP uses
`--flatten-method gp --gp-kernel squared_exp --gp-kernel-size 1`, Wōtan's
squared-exponential kernel. The control uses `--flatten-method biweight`.
Both Wōtan methods use `--window-length 1`. With `--flatten-method gp-joint`,
Quicklook fits a shared transit shape and individual transit times on the raw
flux with a rotation GP. All three configurations use `--edge-cutoff 0`. The driver leaves
`--mask-ephem` off because Quicklook removes those cadences before timing.
The two Wōtan fits use unmasked data for detrending. The preliminary TLS grid spans
±2% around the shorter of the catalog period and one quarter of the baseline.
For TOI-561 b the TLS grid is centered at 0.65 d to clear its solar-density
period floor. For WASP-47 e the short-period TLS template has no in-transit
samples, so the preliminary search uses the period of WASP-47 b (4.159151 d).
Quicklook times each target at its own catalog ephemeris in all three configurations.

Reproduce from the cached light curves and pinned checkout with
`MPLBACKEND=Agg MEMORY_PER_CPU_GB=6 scripts/limits.sh 4 .venv-null/bin/python -m ttvsurvey.agol_rebenchmark --workers 4`.
The [per-planet results](benchmarks/agol_quicklook/agol2025_quicklook.csv) include transit counts,
both recovery routes, raw and vetted Quicklook verdicts, and empirical null FAPs.
Add `--planet "TOI-1130 c" --figures` to the benchmark command to write a river
diagram and O−C panel for each method under `benchmarks/agol_quicklook/TOI-1130_c/`.

### Injections and false alarms

1440 injections into 40 young hosts. Blind recovery means TLS finds the injected period with SDE of at least 7. Timing means the vetted planet route or the visit route, seeded with the true ephemeris. The last column counts trials passing both.

| TTV amplitude | Trials | Blind recovery | Timing | Both |
| --- | --- | --- | --- | --- |
| none | 720 | 283 (39%) | 25 (3.5%) | 12 (1.7%) |
| 10 min | 360 | 147 (41%) | 41 (11%) | 32 (9%) |
| 30 min | 360 | 140 (39%) | 52 (14%) | 45 (12.5%) |

- Blind recovery rises with depth: 16% at 0.1%, 35% at 0.3% and 68% at 1%.
- Rows with no injected TTV are false alarms. They are far more frequent than the p < 0.001 cut implies.
- The discovery sample ran 94 timing tests (67 planet-level, 27 visit-level), so about 3 passes are expected by chance (`results/trial_accounting.json`).

The native Quicklook calibration uses the same 40 hosts and seeded draws. For 3-day, 1,000 ppm transits with a 10-minute timing semi-amplitude, it recovered the injected orbit on 8/40 hosts and the timing variation on 0/40. The historical workflow recovered 10/40 orbits and 1/40 timing variations. For 30-minute timing variations at the same period and depth, native Quicklook recovered 8/40 orbits and 1/40 TTVs. The historical workflow recovered 9/40 orbits and 2/40 TTVs. On the 80 constant-period draws, the two workflows produced 0/80 and 1/80 vetted timing signals at the injected orbit, respectively. The native run is ongoing across the remaining depths and periods. [Calibration checkpoint and per-trial measurements](results/stitched_calibration/README.md)

For the three-day, 3,000 ppm injections with a 30-minute timing semi-amplitude, native Quicklook recovered 4/40 signals end to end and the historical workflow recovered 7/40 on the same draws. Two hosts passed both workflows. [Paired host outcomes](results/stitched_calibration/paired_3d_3000ppm_30min.csv)

At 3,000 ppm, both three-day constant-period draws are complete on all 40 hosts. Native Quicklook recovered the orbit in 29/80 trials and the historical pipeline in 35/80. They produced false TTV detections at the injected orbit in 1/80 and 2/80 trials respectively, all on TIC 259230140. Two of the 29 native orbital recoveries selected a peak already present before injection on TOI-837. Of 51 misses, 45 selected a period within 1% of the uninjected peak. [Matched baseline comparisons](results/stitched_calibration/constant_3d_3000ppm_baselines.csv) · [Paired historical and native outcomes](results/stitched_calibration/historical_recovery_by_bin.csv)

### Blend checks

`results/blend_checks.csv` covers the 16 reviewed signals. CTOI-238235254.01, CTOI-238611475.01 and CTOI-298292983.01 have difference-image centroids more than one TESS pixel (21") from the target. The images cannot separate the 3.6" neighbor of TOI-6705.01. Odd/even errors assume white noise and overstate the significance on variable stars (the confirmed planet TOI-1227 b scores 7.6 sigma). A centroid offset above 21" or a secondary eclipse above 3 sigma now blocks a signal from the ranking. These two thresholds were set after the first results were seen; they can only remove candidates.

### Remaining work

| Task | Verified progress and remaining work |
| --- | --- |
| Blind coverage | Complete the two-minute search across 10,200 eligible hosts and the full-frame search across 90,206 Gaia sources. All 15 requested sectors of the three TICs without direct products were searched using [archive parent TICs](results/discovery_coverage/spoc_parent_products.csv) or a [same-Gaia alias](results/discovery_coverage/spoc_gaia_alias_products.csv). [Two-minute search report](results/discovery_coverage/README.md) · [Full-frame outcomes](results/ffi_search/README.md) |
| Calibration | Native Quicklook now times the orbit selected by its blind search. Finish the 1,440 seeded trials and the single-sector false-alarm simulations. [Injection results](results/stitched_calibration/README.md) · [False-alarm decisions](results/sector_gp/deep_null/README.md). Sector 88 pixel data and 34 eclipse times associate the signal at TIC 175604551 with a nearby Gaia eclipsing binary. [Source identification](results/sector_gp/deep_null/gaia_eb_field_screen.md#sector-88-pixel-localization) |
| Matched controls | Measured sector count and variability enter the matching alongside depth, magnitude and period. Complete the blind fits on the 407 matched control hosts and assess the remaining coverage differences. [Matching quality](results/observed_controls/README.md) · [Search outcomes](benchmarks/matched_controls/README.md) |
| Published timings | The reference inventory covers 526/550 benchmark planets. Independent timings are still needed for three of five WASP-148 b gallery transits and all five TOI-2202 b gallery transits. [Missing references](results/benchmark_references/README.md) · [WASP-148 b comparisons](results/benchmark_references/wasp148_varastro_comparison.csv) |
| Human vetting | Independent human verdicts remain pending for both young leads after automated activity checks and literature searches. [CTOI-238611475.01 panels](results/figures/CTOI-238611475.01_transits.pdf) · [TOI-6705.01 panels](results/figures/TOI-6705.01_transits.pdf) · [Activity checks](results/activity_review/README.md) · [Novelty log](data/novelty_log.csv) |

The frozen UCC 260615 membership selection excludes TOI-6109, AU Mic, DS Tuc, HIP 67522 and V1298 Tau from the discovery sample.

## Run Quicklook on the benchmarks

Use the Quicklook environment with the `ql` executable. From the survey checkout, give each target, planet and reduction its own output directory. The first example searches for the transit period. The second supplies a linear ephemeris for a spotted host and withholds its individual transit times. The six ephemeris values are mid-time and uncertainty, period and uncertainty, and duration and uncertainty. Here the epoch is full BJD (TDB), period is in days, and the 1.75-hour duration and 0.2-hour uncertainty are supplied in days. The latter pair are starting estimates from the Quicklook example. [Quicklook installation](https://github.com/jpdeleon/quicklook/blob/main/docs/installation.md) · [Quicklook benchmark examples](https://github.com/jpdeleon/quicklook/blob/4ba01b97d3f901fd547fa968f6aa21254f90dc81/docs/ttv-search.md)

```bash
mkdir -p runs/TOI-216/blind runs/TOI-6109/b
ql run --name TOI-216 --sectors 1,2,3,4,5,6 --exptime 120 \
  --window-length 1 --ttv-search --save --outdir runs/TOI-216/blind
ql run --name TOI-6109 --sectors 18,58,85 --exptime 120 --ttv-search \
  --custom-ephem 2458791.0538 0.001 5.690476 0.00001 0.0729167 0.0083333 \
  --save --outdir runs/TOI-6109/b
```

For a new member with a plausible transit train, use the first command with its TIC, actual sectors, available cadence and a detrending window suited to its transit duration. Inspect `*_tls.h5`, the summary PNG, `*_ttv.png` and `*_ttv_transits.png` when produced. Save the exact command, Quicklook revision, input product IDs and logs. Record a failed fit or unavailable light curve explicitly.

## What the gallery already establishes

The local gallery root is `/ut2/jerome/github/research/project/tql-gallery/gallery`. These paths are relative to that root.

| Gallery input | How to use it |
| --- | --- |
| `benchmarks/05_ttv/{targets,expected,scores}.csv` and `results/*_tls.h5` | Reuse the control manifest and real photometry. The saved blind scores flag TOI-216 c. They miss TOI-1130, WASP-148, TOI-2202 and TOI-6109 in the listed sectors. The host flag is repeated on planet rows, so check the fitted period before crediting a planet. |
| `young_planets/ttv/young_hosts_50d_results.csv` | Compare the biweight and notch runs by TIC and sector. For K2-264 both recover a roughly 0.71-day peak off the catalog period. The biweight run times ten events. Count these as a period mismatch. Check the actual TLS grid maximum, which can be much shorter than the configured 50 days. |
| `Perren2023/*.batch`, cluster ID lists, cluster subdirectories and `Perren2023_vetted.csv` | Recover prior targets, sectors, files and transit-vetting notes. Some batch commands label identifiers Gaia DR2 and use per-sector TGLC. Resolve the DR2/DR3 mapping against UCC, then stitch compatible observations. Filter cache files and deduplicate by star, planet, sector and extraction. A gallery PC disposition is a lead for transit inspection. |

### Recovery pilot on saved photometry

On 2026-12-03 we reran the timing stage of Quicklook revision `4ba01b9` on the gallery's `benchmarks/05_ttv/results` HDF5 light curves. For the first three rows, take finite `time_flat, flux_flat` pairs and the saved TLS `period, T0, duration` from the JSON `_scalar_data` attribute. Apply `fit_transit_times`, inflate its errors with `red_noise_beta` and `inflate_errors`, then call `ttv_statistics`. Amplitude below is half the peak-to-peak O−C about the fitted linear ephemeris. These are timing-stage measurements using archived reductions. Fresh downloads, a new TLS search and a comparison of individual mid-times against the published tables are outside this pilot.

| Object and TESS sectors | Timing result | Interpretation |
| --- | --- | --- |
| TOI-216 c, S1–6 | 5 transits, amplitude 10.25 min, p = 8.9 × 10⁻²⁴, drop-worst p = 1.5 × 10⁻⁹ | Recovers the known timing signal on the outer planet. |
| TOI-2202 b, S94–96 | 5 transits, amplitude 3.18 min, p = 0.00031, drop-worst p = 0.13 | Correct orbital period. The robust test misses the known TTV in this window. |
| WASP-14 b, S50 | 6 transits, amplitude 0.81 min, p = 0.079, drop-worst p = 0.90 | Gallery comparison star passes a linear ephemeris over this sector. |
| TOI-6109 b, S18/58/85 | Visit offsets +6 ± 8, +170 ± 4 and +18 ± 1.5 min from the input ephemeris, respectively | Targeted raw-flux timing recovers the late S58 transits missed by blind TLS. |

For the TOI-6109 row, call `run_local_ttv(time_raw, flux_raw, 5.690476, 1791.0538, 1.75/24)` on the saved TIC 384984325 product with default injections and seed. The arrays use BTJD (BJD TDB − 2457000). Multiply the usable visits' fitted offsets and calibrated errors by 1440 for minutes. These visit offsets use the supplied ephemeris. The first three rows use a refitted line, so their amplitudes have a different reference.

## Ranked survey product

Publish one candidate row per transiting object. Require a credible transit on the matched cluster member, a documented novelty check, and timing evidence that passes the frozen planet-level or visit-level criteria. For the visit-level route, require at least three usable visits to test departure from a fitted line and calibrate its threshold on the young controls. Use the following proposed ordering, fixed before opening the discovery sample.

| Priority | Evidence |
| --- | --- |
| 1 — follow up first | The timing departure survives event-level vetting and an independent extraction or external timing data. Multiple visits support the interpretation, the host membership is secure, and the cycle assignment is resolved. |
| 2 — obtain another visit | The timing departure survives vetting, but the evidence spans a single visit, an independent extraction is unavailable, or viable cycle counts predict different future transit windows. State which observation would distinguish them. |

Within each tier, sort by the empirically estimated false-alarm rate for comparable controls (lowest first), then number of independent visits (highest first), then TIC and planet ID. Record the control counts and uncertainty, including an upper limit for zero observed false alarms. Apply the same trial accounting across planets, search windows, reductions and both timing tests.

The candidate CSV should include rank, TIC/Gaia/planet IDs, cluster, age and membership probability with sources, sectors and cadence, timed/covered epoch counts, reference ephemeris and time standard, O−C amplitude and units, both p-values, local visit evidence, cycle alternatives, tier, novelty references, vetting notes and the next useful observing window with uncertainty. Link to the light curves, O−C diagram and individual transit panels. Deliver a companion epoch table with observed mid-time in BJD (TDB), error, O−C, depth, duration, sector, quality flags and rejection reason. Publish benchmark recoveries, misses, selection counts and sensitivity with the shortlist, including an empty shortlist if no new candidate qualifies.
