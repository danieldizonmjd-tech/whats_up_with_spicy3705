# SPICY 3705 infrared follow-up

SPICY 3705 is a cataloged Class I YSO candidate, also named 2MASS J09095512-4839451 and SSTVELC G270.0054-00.4813. Its 2MASS ICRS position is RA 137.479670°, Dec −48.662529°. Illuminating Youth labeled it Irregular using data through December 2022. The 2023 rise was absent from the alert and outburst records checked. [SPICY catalog](https://irsa.ipac.caltech.edu/data/SPITZER/SPICY/overview.html) · [SIMBAD references](../data/validation/spicy3705_followup/simbad_refs.csv) · [Illuminating Youth](https://arxiv.org/html/2503.13971v1#S2) · [Reference checks](testforsearch.md#infrared-search)

## Measured bright states

The catalog search ranked SPICY 3705 second. Its late NEOWISE state ranked first in a retrospective comparison, with a conditional block-test p-value of 0.10. [Selection and statistical check](testforsearch.md#why-spicy-3705) The catalog-wide rarity of the 2023–2024 state remains unresolved after testing correlated variability models. [Correlated variability simulations](testforsearch.md#correlated-variability-simulations)

**NEOWISE.** W2 changed from 12.01 mag on 2022-12-08 to 10.43 on 2023-05-16, 9.22 on 2023-12-10 and 9.07 on 2024-05-14. From December 2022 to December 2023, the W2 gain was 2.795 mag in the catalog and 2.71–2.72 mag across three image apertures. W1−W2 went from 1.82 to 1.37 mag. The final visit was about 1 mag brighter than the brightest usable visit before the rise. The six-month cadence leaves the onset unresolved. [W2 images](../data/validation/spicy3705_image_check.png)

The marked points bracket the catalogued rise. Bars show the visit scales. The two comparison stars changed by at most 0.20 mag in the independent image measurements. [W1 light curve](../plots/lightcurves/NEOWISE/SPICY3705/W1.png) · [W2 light curve](../plots/lightcurves/NEOWISE/SPICY3705/W2.png) · [Image photometry](../data/validation/image_checks.json)

**SPHEREx.** Of 104 DR1 and QR3 detector 6 cutouts, 84 yielded fits and 60 passed the cuts (4.45–4.90 µm, S/N >5, reduced χ² ≤15). The fit uses each image's effective PSF for the target and cataloged neighbors, plus a local background plane. Quoted uncertainties are fit errors. [DR1 archive](https://irsa.ipac.caltech.edu/data/SPHEREx/docs/overview_dr1.html) · [Cutout PSF method](https://caltech-ipac.github.io/irsa-tutorials/spherex-psf/)

| SPHEREx comparison | Pairs within 0.012 µm | Median later / earlier flux | Change |
| --- | ---: | ---: | --- |
| May 2025 to May–June 2026 | 8 | 3.50 | 1.36 mag brighter |
| Dec 2025–Jan 2026 to May–June 2026 | 5 | 3.30 | 1.30 mag brighter |
| May 20 to May 29, 2026 | 2 | 0.51 | 0.73 mag fainter |

Changing the fit radius from 6 to 5 pixels gave ratios of 3.49, 3.28 and 0.51. Three comparison stars gave 0.89–1.05 for the winter-to-May interval, while the target gave 3.30. In the 13 May–June cutouts that passed the cuts, fitted centroids were within 0.6″ of the 2MASS position on the image astrometry. Unresolved blends may still contribute. [SPHEREx figure](../data/validation/spicy3705_followup/spherex_followup.png) · [Fluxes and wavelength pairs](../data/validation/spicy3705_followup/spherex_photometry.json)

## Coverage and interpretation

The checked VIRCAM and DECam images predate the NEOWISE rise. Gaia DR3 gives a mean G of 20.28 mag. TESS covered the field in February–April 2023, but the inspected cutouts show blended peaks and leave the target flux undetermined. [Archive queries](../data/validation/spicy3705_followup/archive_queries.json) · [TESS inspection](../data/validation/spicy3705_followup/tess_cutout_inspection.json)

SPHEREx confirms later infrared variability. The gap leaves the connection to the 2023 rise open. Comparing flux across the two instruments requires accounting for their different passbands. Higher-resolution near-infrared imaging and spectra at two brightness levels would help distinguish accretion from changing dust extinction. [Spectroscopy follow-up](spicy3705spectroscopy.md)

## 2019 VVVX

In the supplied photometry, the target was 0.42 mag fainter in Kₛ on April 27 than on March 10. J and H each have one night. The plots use the listed measurement errors and preliminary magnitudes without an airmass correction. [J](../plots/lightcurves/VVVX/SPICY3705/J.png) · [H](../plots/lightcurves/VVVX/SPICY3705/H.png) · [Kₛ](../plots/lightcurves/VVVX/SPICY3705/Ks.png) · [Nightly photometry](../data/validation/spicy3705_followup/vvvx/SPICY_3705_VVVX_nightly_summary.csv) · [Comparison table](../data/validation/spicy3705_followup/vvvx/SPICY_3705_VVVX_comparison_stars.csv)

## Reproduce the SPHEREx measurements

Run from the repository root with Astropy, NumPy, SciPy and Matplotlib. The download uses saved SIA responses and records FITS URLs and checksums. [Cutout manifest](../data/validation/spicy3705_followup/spherex_cutouts.json)

```powershell
$dir = 'data/validation/spicy3705_followup'
py -3 scripts/spherex.py download --directory $dir
py -3 scripts/spherex.py --directory $dir --plot "$dir/spherex_followup.png"
```
