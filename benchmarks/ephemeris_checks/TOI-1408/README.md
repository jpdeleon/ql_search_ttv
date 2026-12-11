# TOI-1408 targeted ephemeris check

Completed on 2026-12-11 for both planets (2/2), using the cached 120-second SPOC light curves for TIC 364186197. All four timing fits finished. Each planet's catalog and literature-period fits share flattened flux and transit masks. The frozen Agol benchmark keeps its original settings. [Fit settings, counts and vetting](summary.csv)

| Planet | Timings with catalog ephemeris | Timings with published mean ephemeris | Final vetting with published mean |
| --- | ---: | ---: | --- |
| b | 30/92 covered cycles | 90/94 | Passed |
| c | 25/187 covered cycles | 23/184 | Failed median transit S/N cut |

## Same-cycle comparison with published TESS measurements

Figure 2 shows separate fits to individual transits as black TESS markers. We extracted their centers from the vector figure on PDF page 8, calibrated the axes using labeled ticks, and used the time axis to assign integer epochs. Survey O−C uses the paper's posterior mean ephemerides (BJD 2458740.8584 and 4.424703 days for b, BJD 2458739.845 and 2.19592 days for c). The CSV records approximate graphical residuals in minutes. Both fits use TESS photometry. The counts below refer to black markers visible in the figure. [Epoch comparison](korth_figure2_epoch_comparison.csv) · [Korth et al. 2024, Figure 2](https://doi.org/10.3847/2041-8213/ad65fd)

| Planet | Survey timings matched / plotted TESS timings | Median absolute survey–figure difference |
| --- | ---: | ---: |
| b | 63/68 | 1.0 minute |
| c | 15/114 | 11.6 minutes |

For c, the 15 matched epochs had a median absolute published O−C of 99 minutes. The other 99 had a median of 271 minutes. The matched sample therefore underrepresents the largest departures from a linear ephemeris.

For b, a 138-day sinusoid fitted through sector 76 reduced the median absolute prediction error across 27 subsequent timings from 4.27 to 1.86 minutes. [Later-sector predictions](b_later_sector_predictions.csv) · [Model comparison](b_later_sector_summary.csv)

### Ground photometry coverage

Korth et al. Table 1 supplies 8,061 flux measurements from MuSCAT3, LCOGT, NOT and Palomar. Grouping by instrument and filter and splitting sequences at gaps longer than half a day gives 18 observing windows. None brackets any of the 90 measured SPOC midtimes of planet b from the published-mean-ephemeris fit. The closest window edge is 22.05 days from a measured SPOC midtime. The table provides exposure timestamps and flux uncertainties. It does not tabulate fitted midtimes with individual timing uncertainties for b or c.

[Ground windows](ground_window_coverage.csv) · [SPOC midtimes for b](b_published_mean_epochs.csv) · [Publisher's machine-readable Table 1](https://content.cld.iop.org/journals/2041-8205/971/2/L28/revision1/apjlad65fdt1_mrt.txt). Source SHA-256 `3e6b624a388d778febab22830bf0865528023cee6d35c21eb42c88a0c7b6fec2`.


### Ground-based timing measurements in Figure 2

The lower panel contains 14 gray markers for individual ground-based transit times of planet b. Using the same axis calibration as for the TESS points above, we assigned each marker an integer epoch and read its approximate O−C. Adding that residual to the published mean ephemeris places 13/14 midpoints inside a Table 1 observing window. Four MuSCAT3 passbands cover the same event at epoch 172. Epoch 232 has no matching Table 1 window. None of the 14 epochs coincides with a measured SPOC epoch in the published-mean fit. These graphical estimates support epoch identification. A tabulated midpoint with its uncertainty is still needed for the precision reference inventory. [Ground timing estimates and window matches](b_ground_figure2_epochs.csv) · [Korth et al., Figure 2 and Table 1](https://doi.org/10.3847/2041-8213/ad65fd)
