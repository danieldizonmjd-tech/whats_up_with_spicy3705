# SPICY 3705 spectroscopy follow-up

We want spectra and same-night near-infrared photometry at two brightness levels to test whether accretion or changing dust extinction explains the variability. [NEOWISE and SPHEREx follow-up](whatisspicy3705.md)

## What the archive adds

The checked ESO and Gemini searches found zero target spectra. The wider ESO footprint query timed out. MAST returned images or cubes, with zero HST or JWST matches in the dedicated query. Archival coverage leaves the near-infrared line strengths undetermined. [ESO footprint and pointing queries](../data/validation/spicy3705_followup/spectroscopy/archive_pointing_confirmation.json) · [ESO processed spectra](../data/validation/spicy3705_followup/spectroscopy/eso_ssap_search.json) · [Gemini and MAST queries](../data/validation/spicy3705_followup/spectroscopy/archive_search_retries.json)

The SPHEREx extraction retrieved 244/245 detector 2–5 cutouts. Including detector 6, 229/257 fits passed S/N >5 and reduced χ² ≤15. The latest matched detector 2–5 exposure in DR1 and QR3 was June 14, 2026. The July 1–November 13, 2026 query returned zero all-band rows. [Cutout manifest](../data/validation/spicy3705_followup/spectroscopy/spherex_cutouts.json) · [Later coverage](../data/validation/spicy3705_followup/spectroscopy/spherex_later_coverage.json)

From May 15 to 19, 2026, flux increased by factors of 2.02–2.45 at 1.86–1.95 µm and 1.88 near 4.60 µm. The three stars with reliable fits in all three short-wavelength pairs gave ratios of 0.89–1.05. The two 4.60 µm controls gave 0.92 and 1.05. The four wavelength pairs match within 0.012 µm and bracket the rise within 4.55 days.

From May 20 to 29 the target faded and reddened. The two bands in each visit share an exposure ID and agree in time within one second. For each band, the wavelengths match within 0.012 µm across the 9.58-day interval. The uncertainties are from the fits.

Each figure shows one wavelength-matched pair with target fit errors. Its title gives the mean wavelength of the two observations. [SPHEREx plots](../plots/lightcurves/SPHEREx/SPICY3705/)

| Channels near (µm) | Fade near 2 µm (mag) | Fade near 4.75 µm (mag) | Near minus mid-IR color change (mag) |
| --- | ---: | ---: | ---: |
| 2.04 and 4.74 | 1.00 ± 0.08 | 0.77 ± 0.02 | +0.24 ± 0.08 |
| 2.09 and 4.78 | 1.02 ± 0.06 | 0.70 ± 0.02 | +0.32 ± 0.06 |

A 5-pixel fit radius gave color changes of +0.23 and +0.31 mag. Comparison star changes ranged from −0.26 to +0.03 mag. One May 20 channel overlaps Brγ, but its 0.0547 µm bandwidth leaves the line unresolved. The selected bright-state channels miss the CO 2–0 bandhead at 2.2935 µm. [Flux, color and channel checks](../data/validation/spicy3705_followup/spectroscopy/spherex_spectral_checks.json) · [Spectral sampling figure](../data/validation/spicy3705_followup/spectroscopy/spherex_spectral_sampling.png)

## Observing sequence

1. Measure a recent baseline with calibrated, dithered JHKₛ imaging in one night. Use stable comparison stars, resolve the neighbor about 9″ away, and repeat every 2–3 nights when practical.
2. Use the same spectrograph setup at both brightness levels and take JHKₛ images on both nights. Aim for a second spectrum within roughly 48 hours of a confirmed Kₛ rise of ≥0.7 mag, subject to scheduling. If the first spectrum catches the bright state, repeat after fading.
3. Measure Brγ flux and equivalent width, CO overtone profiles, and veiling or photospheric absorption. Use colors to constrain reddening and same-night imaging to check the flux scale and slit losses. A rise in extinction-corrected Brγ with increased veiling or a changed CO spectrum would support variable accretion. Reddening with stable normalized line profiles would favor obscuration. [Guo et al.](https://academic.oup.com/mnras/article/504/1/830/6189701) · [Connelley and Reipurth](https://arxiv.org/abs/1806.08880)

## Acquisition and exposure estimate

VVVX measured Kₛ = 13.64–13.69 Vega in three April 2019 catalogs, with matches within 0.13″ of 2MASS. Use this historical range for preliminary exposure planning and update it with current imaging. [VVVX calibration](https://www.eso.org/rm/api/v1/public/releaseDescriptions/181) · [Matched photometry and astrometry](../data/validation/spicy3705_followup/spectroscopy/observing_field.json)

| Object | ICRS at 2027-04-01 UTC | Gaia DR3 source | Mean G (mag) |
| --- | --- | --- | ---: |
| SPICY 3705 | 09:09:55.115 −48:39:45.058 | 5326780412307523328 | 20.28 |
| Offset star | 09:09:50.893 −48:39:53.549 | 5326780038647145728 | 15.37 |

For X-shooter blind-offset acquisition, the move **from target to offset star** is −41.83″ east and −8.50″ north. Apply Gaia proper motion at the observation date and finalize the charts in Phase 2. [Gaia positions](../data/validation/spicy3705_followup/spectroscopy/gaia_acquisition_geometry.json) · [ESO acquisition convention](https://www.eso.org/sci/facilities/paranal/instruments/xshooter/doc/VLT-MAN-ESO-14650-4942_P114v1.pdf) · [Target chart](../data/validation/spicy3705_followup/spectroscopy/finder_target_z.jpg) · [Offset chart](../data/validation/spicy3705_followup/spectroscopy/finder_offset_z.jpg) · [Kₛ chart](../data/validation/spicy3705_followup/spectroscopy/finder_target_ks.png)

Use the standard 0.9″ × 11″ NIR slit (R ≈ 5,600) and 4 × 300 s in ABBA for 1,200 s on source. Aim for continuum S/N ≥30 per resolution element. Check sky, telluric and flux calibration. At K = 13.7, the ETC gives median S/N per spectral bin of 52 near Brγ and 31 near CO. At K = 14.5, it gives 26 and 15. Recalculate for the observed state and include overheads in the total time. [Slit characteristics](https://eso.org/sci/facilities/paranal/instruments/xshooter/inst.html) · [ETC inputs and results](../data/validation/spicy3705_followup/spectroscopy/xshooter_etc_summary.json)

At Paranal the target culminates near 66°. The planning calculation gives 5.9 h and 4.4 h in astronomical darkness above 40° on the nights ending 2027-03-15 and 2027-04-15 UTC. [ESO call announcement](https://www.hq.eso.org/sci/publications/announcements/sciann17816.html)

## Reproduce the measurements

Run from the repository root after generating the detector 6 measurements. Use `--fit-radius 5 --output <separate JSON file>` for the radius check. [Detector 6 commands](whatisspicy3705.md#reproduce-the-spherex-measurements)

```powershell
$dir = 'data/validation/spicy3705_followup'
py -3 scripts/spherex.py download --spectroscopy --directory $dir
py -3 scripts/spherex.py --spectroscopy --directory $dir --plot "$dir/spectroscopy/spherex_spectral_sampling.png"
py -3 scripts/images.py finder --directory "$dir/spectroscopy"
```

Finder inputs are recorded in the [DECaPS2 queries](../data/validation/spicy3705_followup/spectroscopy/decaps2_finding_queries.json), [VISTA images](../data/validation/spicy3705_followup/spectroscopy/vista_cutouts.json), [VISTA catalog queries](../data/validation/spicy3705_followup/spectroscopy/vista_catalog_cutouts.json) and [Gaia astrometry](../data/validation/spicy3705_followup/spectroscopy/gaia_acquisition_geometry.csv).
