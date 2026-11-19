# First search findings

## Result

The pilot recovered the published 2020 outburst of **SPICY 102591** (Gaia20eae, AT 2020nrs, PGIR20dwf). ZTF r brightened from 17.5564 to 15.0939 mag between May 28 and June 25, a gain of 2.46 mag over 27.93 days. Its bright-state median was 4.24 mag above the 2018–2019 median. ZTF g also brightened. [Transient Name Server](https://www.wis-tns.org/object/2020nrs) · [Cruz-Sáenz de Miera et al. (2022)](https://doi.org/10.3847/1538-4357/ac477f)

NEOWISE W2 went from 10.08 mag in September 2019 to 9.11 in April 2020 and 8.41 in September 2020. The rise was underway by April, before the steep optical rise. Its onset is unresolved. Both W2 steps were below the 1.00 mag single-step threshold.

The individual figures show measured magnitudes. ZTF bars show measurement errors, and NEOWISE bars show the visit scale. [ZTF g](../plots/lightcurves/ZTF/Gaia20eae/g_540115100028497.png) · [ZTF r](../plots/lightcurves/ZTF/Gaia20eae/r_540215100013926.png) · [Gaia G](../plots/lightcurves/Gaia/Gaia20eae/G.png) · [NEOWISE W1](../plots/lightcurves/NEOWISE/Gaia20eae/W1.png) · [NEOWISE W2](../plots/lightcurves/NEOWISE/Gaia20eae/W2.png)

## Infrared candidates

Five targets showed seven two-band steps. Dates bracket the largest W2 gain for each source. The three LAMOST-only targets produced zero flags.

| Source | Published label | W2 gain (mag) | UTC visit dates |
| --- | --- | ---: | --- |
| J101215.34-572750.8 | Burst | 3.27 | 2017-01-03 to 2017-06-16 |
| J190113.16+045734.4 | Burst | 2.10 | 2018-09-19 to 2019-04-08 |
| J203803.29+423253.8 | Burst | 2.08 | 2017-11-06 to 2018-05-23 |
| J083904.93-410334.5 | Irregular | 1.37 | 2020-04-27 to 2020-11-22 |
| J221558.86+600551.3 | Periodic | 1.36 | 2016-07-09 to 2016-12-25 |

## Sample and cuts

The 16 targets include 11 SPICY-only sources, three LAMOST-only sources and two shared sources. All had NEOWISE data, with 4,335 of 6,761 exposures passing the cuts. Of nine ZTF queries, four had usable series, four returned zero rows and one had a single clean point. [Per-target results](../data/pilot/screening_results.json)

- **NEOWISE.** Require errors ≤0.20 mag, good frames, one match per frame, no deblending or moon and artifact flags, and ≤1% saturation. Group exposures separated by ≤30 days and keep visits with ≥3 points. The visit scale is the largest of 0.03 mag, the median formal error and 1.4826 times the median absolute deviation. Flag neighboring visits separated by ≤250 days with gains ≥0.50 mag in W1 and ≥1.00 mag in W2, each ≥5 times the two visit scales added in quadrature. Record whether the next visit stays ≥0.50 mag above the earlier baseline in both bands when there is enough coverage.
- **ZTF.** Keep `catflags=0` and errors ≤0.20 mag. Compare nightly medians within each object and filter using 14-, 30- or 90-day windows on each side. Require ≥3 nights per side, an observing gap ≤45 days and ≤the window length, and a gain ≥1.00 mag and ≥5 times the two window scales added in quadrature. Keep the strongest split per window length.

## Reproduce the pilot

IRSA queries used 2″ cones on 2026-11-13. [NEOWISE inputs](../data/pilot/neowise/) · [ZTF inputs](../data/pilot/ztf/) · [NEOWISE archive](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/expsup/sec2_3.html) · [ZTF API](https://irsa.ipac.caltech.edu/docs/program_interface/ztf_lightcurve_api.html)

Run from the repository root. The plot requires Matplotlib.

```powershell
$pilot = 'data/pilot'
py -3 scripts/lightcurves.py --input $pilot --out "$pilot/screening_results.json" --plot "$pilot/spicy_102591_lightcurve.png"
```

The expanded search tests two-step rises, recovers the published event in NEOWISE and checks the results against images and simulated events. [Search and validation](testforsearch.md)
