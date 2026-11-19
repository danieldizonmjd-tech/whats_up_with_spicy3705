# Brightening search and validation

## Catalog sample

On 2026-11-13 we searched 2,348 positions. We selected 1,111 Illuminating Youth sources labeled Burst or with a published W2 range ≥1 mag and grouped the LAMOST observations by valid Gaia DR3 source ID into 1,237 targets. [Illuminating Youth Table 2](../data/raw/illuminating_youth_mid_ir_variability_color_evolution_mrt.txt) · [LAMOST Table 4](../data/raw/lamost_halpha_emission_stars_yso_candidates_deep_learning_mrt.txt)

## Published event recovered

The pilot found the 2.46 mag ZTF r rise of **Gaia20eae (SPICY 102591)** in 2020. Independent Gaia G medians changed from 19.22 mag (40 baseline transits) to 15.17 mag (4 bright-state transits). Four ZTF r difference image pairs placed the change 0.03–0.09″ from the Gaia counterpart and 0.91–0.96″ from its faint neighbor. Apertures gave 4.30–4.58 mag of brightening, while two comparison stars changed by <0.10 mag. The two-step NEOWISE rule also recovered the rise. [Pilot result](casetest.md) · [Gaia alert](https://gsaweb.ast.cam.ac.uk/alerts/alert/Gaia20eae/) · [ZTF image comparison](../data/validation/gaia20eae_image_check.png)

## Infrared search

The 34 NEOWISE batches returned 771,838 exposure matches within 2″. After the pilot cuts, a one-step rise requires gains ≥0.50 mag in W1 and ≥1.00 mag in W2, each ≥5 combined visit scales. The two-step rule applies the same endpoint thresholds and requires ≥0.10 mag per band at each step. Each visit gap must be ≤250 days. [Visit quality cuts](casetest.md#sample-and-cuts)

The prior-brightness check needs ≥3 visits in the 1,000 days before the rise window. The bright state must exceed the peak in that baseline by ≥0.25 mag in W1 and ≥0.40 mag in W2.

| Sample | Targets | With rows | Eligible for prior-brightness check | Flagged | Above prior brightness |
| --- | ---: | ---: | ---: | ---: | ---: |
| Illuminating Youth | 1,111 | 1,111 | 971 | 244 | 107 |
| LAMOST | 1,237 | 1,227 | 1,007 | 2 | 0 |

Of the 107 sources above prior brightness, 17 had a positional match in 27,076 Gaia alerts (2″ radius) or 1,338 published entries (3″). The remaining 90 need alias and event-date checks before assessing novelty. [Ranked flags](../data/catalog_search/candidate_review.json) · [Full results and coverage](../data/catalog_search/catalog_ir_results.json) · [Gaia alerts](https://gsaweb.ast.cam.ac.uk/alerts/alertsindex) · [OYCAT](https://arxiv.org/abs/2509.24876) · [Morris et al.](https://arxiv.org/abs/2501.03929) · [Contreras Peña et al.](https://uhra.herts.ac.uk/id/eprint/26050/)

## Why SPICY 3705

The original rule ranked SPICY 3705 **2nd of 246 flagged sources** and **2nd of 90** that passed the earlier-brightness check and had no match in the reference lists. W2 gained 2.795 mag across two steps spanning 367 days. The original thresholds and injections gave candidate ranks and recovery rates. An event-level false-alarm probability was still open. [Ranked source list](../data/catalog_search/candidate_review.json)

### Check against historical brightness

The published catalog used NEOWISE through December 13, 2022. Compare the last two visits after that date with the brightest visit in the retained historical data. Pair earlier visits backward from the cutoff and include at least six pairs. Visits within each pair must be 90–250 days apart. The score is the smaller of the W1 and W2 gains, using the fainter of the two late visits in each band. A positive score means both late visits beat both historical peaks. [Illuminating Youth §II](https://arxiv.org/html/2503.13971v1#S2) · [NEOWISE final release](https://irsa.ipac.caltech.edu/data/WISE/docs/release/NEOWISE/)

**SPICY 3705 ranked 1st of 1,760 eligible sources.** The December 2023 and May 2024 visits both beat the earlier peaks by about 0.70 mag or more in W1 and 0.89 mag or more in W2. Fifteen sources had positive scores. For SPICY 3705 the last block scored highest, giving **p = 0.10**, the smallest possible value with ten blocks, if blocks are interchangeable under the null. The Bonferroni-adjusted value is 1.00 across 1,760 sources. Slow trends and correlation between blocks can affect this test. [Exact permutation testing](https://arxiv.org/abs/1411.7565)

For the 1,658 sources eligible in both windows, use the same number of historical pairs per source in each window. One source exceeded SPICY 3705's score in the equally long window starting December 14, 2020. That earlier window overlaps the data used to select the Illuminating Youth sample and includes real variables. This comparison measures how unusual the score was in these data.

![Number of NEOWISE sources reaching each late-state score in the follow-up and earlier windows](../plots/neowise_late_state_test.png)

From the repository root, reproduce the calculation and the figure from the saved matches.

```powershell
py -3 scripts/validate.py --late-state data/validation/neowise_late_state.json --late-state-plot plots/neowise_late_state_test.png
```

[Full source-level results](../data/validation/neowise_late_state.json)

### Correlated variability simulations

Fit each source's earlier retained visits in W1 and W2 and forecast its two later visits jointly at the observed dates and measurement scales. Use exponential time correlations with three assumed timescales. The Student-t forecast uses five degrees of freedom and the same covariance as the 365-day Gaussian forecast. In each of 20,000 simulated catalogs per model and window, repeat the late-state score and record the largest value across the eligible sources. [Irregularly sampled light-curve model](https://arxiv.org/abs/0903.5315)

Positive scores occurred in 47 of 1,678 sources from December 14, 2020 through August 2, 2022, and in 15 of 1,760 sources from December 14, 2022 through August 1, 2024. The count columns give the central 95% ranges from the simulations.

| Forecast | Follow-up catalogs reaching 0.699 mag | Positive scores in 2020–2022 | Positive scores in 2022–2024 |
| --- | ---: | ---: | ---: |
| Gaussian, 180 days | 18.7% | 8–23 | 6–20 |
| Gaussian, 365 days | 72.0% | 23–44 | 19–39 |
| Gaussian, 730 days | 97.6% | 44–72 | 38–65 |
| Student-t, 365 days | 84.0% | 19–40 | 16–35 |

Every model missed the observed count in at least one window. The simulations assume independent, stationary sources and condition on the observed visit coverage. Recurrent variability and field-wide calibration effects remain to be tested. The earlier window overlaps the Illuminating Youth selection data. These fractions show sensitivity to the assumed variability model. A calibrated false-alarm rate still requires independent comparison light curves, including known recurrent variables.

```powershell
py -3 scripts/validate.py --late-state-null data/validation/neowise_correlated_null.json
```

[Simulation results and source forecasts](../data/validation/neowise_correlated_null.json)

## Optical search

ZTF DR24 used g/r objects within 2″ with ≥6 catalog observations and the pilot's nightly window cuts. Data returned for 4,235 of 4,237 requested object IDs. VSX matched 42 of the 44 flagged positions within 3″, including 10 Miras. Gaia20eae was the only optical flag within a rise window that passed the infrared prior-brightness check. The three W2 image leads had zero eligible ZTF splits. [ZTF archive](https://irsa.ipac.caltech.edu/Missions/ztf.html) · [Optical results](../data/catalog_search/ztf_dr24/optical_results.json) · [VSX queries](../data/validation/followup/optical_vsx_downloads.json)

| Sample | With a ZTF object | With eligible split | Flagged |
| --- | ---: | ---: | ---: |
| Illuminating Youth | 269 | 145 | 11 |
| LAMOST | 1,130 | 1,093 | 33 |

## Image measurements for three leads

W2 images share a sky grid, zeropoint and valid pixels. The gains use local sky subtraction and 5″, 7″ and 9″ apertures. The difference peaks lie within 0.4″ of the targets, compared with a W2 PSF about 6″ wide. Blending below that scale remains possible. [Image measurements and comparison stars](../data/validation/image_checks.json) · [NEOWISE image archive](https://irsa.ipac.caltech.edu/ibe/docs/wise/neowiser/p1bm_frm/)

| Source | UTC visit dates | W1 / W2 gain (mag) | W2 image gain (mag) | Later visits |
| --- | --- | ---: | ---: | --- |
| SPICY 3705 | 2022-12-08 to 2023-12-10 | 3.245 / 2.795 | 2.71–2.72 | Still bright in May 2024. |
| SPICY 102351 | 2022-04-15 to 2023-04-17 | 2.820 / 2.647 | 2.47–2.61 | Faded by September 2023. A smaller rise occurred in 2018. |
| SPICY 105048 | 2016-10-11 to 2017-10-07 | 0.877 / 1.063 | 1.13–1.14 | Still bright in 2018, with another rise by October 2023. |

Comparison stars changed by ≤0.20 mag for SPICY 3705 and ≤0.06 mag for SPICY 102351. The image comparisons support real brightness changes. The exact onsets and causes remain unresolved. [SPICY 3705 follow-up](whatisspicy3705.md) · [SPICY 102351 images](../data/validation/spicy102351_image_check.png) · [SPICY 105048 images](../data/validation/spicy105048_image_check.png) · [Alias and position queries](../data/validation/followup/top_lead_downloads.json)

The red circles mark the endpoints selected by the catalog search. SPICY 5667 shows repeated rises and still needs an image check. [SPICY 102351](../plots/lightcurves/NEOWISE/SPICY102351/) · [SPICY 105048](../plots/lightcurves/NEOWISE/SPICY105048/) · [SPICY 5667](../plots/lightcurves/NEOWISE/SPICY5667/) · [Gaia20eae](../plots/lightcurves/NEOWISE/Gaia20eae/)

## Recovery and contaminants

The 85-target sample includes five published eruptions. NEOWISE recovered Gaia20eae and Gaia18dvy with the two-step rule. The other three controls lacked a close pair of usable visits. Eight quiet infrared controls produced zero flags. ZTF flagged Gaia20eae and the 229-day Mira NSVS J0837373+395804. [Gaia18dvy](https://arxiv.org/abs/2005.11537) · [Mira VSX entry](../data/validation/references/J083737.22+395803.6_vsx.tsv) · [Controls and simulations](../data/validation/validation_results.json)

Using real cadence and scatter from eight comparison light curves, we injected 320 rises per cell. The table shows recovery for a 1.25 mag gain in both NEOWISE bands.

| Rise + bright phase (days) | One step | Either rule | With prior-brightness check | No visits during event |
| --- | ---: | ---: | ---: | ---: |
| 14 + 90 | 156 | 156 | 156 | 134 |
| 90 + 250 | 218 | 318 | 318 | 0 |
| 300 + 450 | 0 | 298 | 298 | 0 |

All 320 returns from a simulated 2 mag dip triggered a rise rule, and zero passed the prior-brightness check. In 12 quiet ZTF r series, 2 mag rises were recovered in 67/192 trials for 7 + 14 days and 103/192 for 30 + 90 days. These results apply to the sampled cadence and event shapes. Estimating a catalog-wide rate requires a representative sample.

## Reproduce the run

Use the dependencies in the [README](../README.md). Run from the repository root.

```powershell
$data = 'data'
$refs = "$data/validation/references"
py -3 scripts/catalog_search.py references --references $refs
py -3 scripts/validate.py --directory "$data/validation" --pilot "$data/pilot" --raw "$data/raw"
py -3 scripts/catalog_search.py neowise --raw "$data/raw" --references $refs --out "$data/catalog_search"
py -3 scripts/catalog_search.py ztf --raw "$data/raw" --references $refs --out "$data/catalog_search/ztf_dr24"
py -3 scripts/images.py --directory "$data/validation" --catalog-search "$data/catalog_search/catalog_ir_results.json"
```

Add `--download` to the validation command for missing photometry or `--selection-only` to regenerate the sample. Keep the local bulk photometry caches with their manifests when archiving. [Validation photometry](../data/validation/photometry_downloads.jsonl) · [Literature inputs](../data/validation/references/literature_downloads.json) · [ZTF object queries](../data/catalog_search/ztf_dr24/object_downloads.json) · [ZTF light-curve queries](../data/catalog_search/ztf_dr24/light_curve_downloads.json)
