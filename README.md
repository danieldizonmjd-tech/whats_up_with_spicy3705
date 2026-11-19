# What's Up With SPICY 3705?

I found a sudden brightening in young stellar object candidates from Illuminating Youth and LAMOST.
The pilot recovered the published 2020 outburst of Gaia20eae. The NEOWISE search ranked SPICY 3705 second of 246 flagged sources. [Selection and statistical check](docs/testforsearch.md#why-spicy-3705)

## Scripts

- [lightcurves.py](scripts/lightcurves.py) measures rises in NEOWISE and ZTF light curves.
- [catalog_search.py](scripts/catalog_search.py) searches both surveys and checks published outburst lists.
- [validate.py](scripts/validate.py) tests the search on real and simulated light curves and compares late states across the catalog.
- [images.py](scripts/images.py) checks the brightening in images and makes finder charts.
- [spherex.py](scripts/spherex.py) measures the SPICY 3705 infrared rise, fade and color change.

## Results

- [Catalog-wide late-state test](plots/neowise_late_state_test.png) compares the two survey windows.

### Individual light curves

- SPICY 3705 [NEOWISE W1](plots/lightcurves/NEOWISE/SPICY3705/W1.png) · [W2](plots/lightcurves/NEOWISE/SPICY3705/W2.png) · [SPHEREx wavelength pairs](plots/lightcurves/SPHEREx/SPICY3705/) · [VVVX J, H and Ks](plots/lightcurves/VVVX/SPICY3705/)
- [All NEOWISE sources](plots/lightcurves/NEOWISE/) · [ZTF](plots/lightcurves/ZTF/) · [Gaia G](plots/lightcurves/Gaia/Gaia20eae/G.png) · [Plot index](plots/lightcurves/summary.csv)

From the repository root, save one PNG per source and band. ZTF files include the object ID, and each SPHEREx file covers one wavelength-matched pair.
The W1 and W2 points are visit medians. Red circles mark the endpoints selected by the catalog screen.

```powershell
py -3 scripts/lightcurves.py --figures plots/lightcurves
```

## Run the pilot

From the project folder, use Python 3.10 or later. The catalog downloads also use `curl`.

```powershell
py -3 -m pip install numpy matplotlib scipy astropy pdfplumber pypdf
py -3 scripts/lightcurves.py --input data/pilot
```

See the [catalog sample](docs/testforsearch.md#catalog-sample), [full search and validation](docs/testforsearch.md#reproduce-the-run),
and [SPICY 3705 follow-up](docs/whatisspicy3705.md).
