# Independent ground timings in the ExoClock comparison

ExoClock Data Release D supplies 4,591 fitted BJD(TDB) midtimes for 61 planets in the combined benchmark lists. Pairing each published time with the nearest measured Agol transit within one quarter of the catalog period gives 439 measurement pairs. Of these, 429 use TESS observations and 10 use independent ground observations. The ground pairs cover seven WASP-12 b, two KOI-13 b and one WASP-39 b measurements. [Per-measurement comparisons](exoclock_drd_agol_comparison.csv) · [Source and checksum](exoclock_drd_source.json)

None of the release measurements pairs with the five targeted WASP-148 b gallery epochs or the five targeted TOI-2202 b epochs. Later ground data cover two of the WASP-148 b epochs:

| Targeted epoch | Ground timing comparison |
| --- | --- |
| WASP-148 b, 285 | The June 5 ExoClock observation gives TESS minus ground of +4.17 ± 6.14 minutes (combined formal uncertainty). [Comparison](wasp148_exoclock_live_comparison.csv) |
| WASP-148 b, 286 | Two ground fits rated poor give TESS minus ground of −6.79 and +52.86 minutes. They disagree and leave this timing inconclusive. [Individual fits](wasp148_varastro_comparison.csv) |

Independent ground midtimes remain unpaired for WASP-148 b epochs 282–284 and TOI-2202 b epochs 108, 109, 111, 112 and 113. [WASP-148 b targeted epochs](../recovery_epochs/WASP-148_b_targeted.csv) · [TOI-2202 b targeted epochs](../recovery_epochs/TOI-2202_b_targeted.csv) · [ExoFOP observing coverage](gallery_exofop_coverage.csv)

To replay the release comparison, run `scripts/limits.sh 1 .venv/bin/python -m ttvsurvey.exoclock`. The command checks the release SHA-256 before extracting and pairing midtimes.
