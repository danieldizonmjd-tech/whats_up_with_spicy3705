## Download and measure the SPHEREx images of SPICY 3705.

import argparse
import json
import math
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import timedelta
from hashlib import sha256
from http.client import HTTPException
from io import BytesIO
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.io.votable import parse_single_table
from astropy.wcs import WCS
from scipy.interpolate import RegularGridInterpolator
from scipy.ndimage import map_coordinates

from lightcurves import MJD_EPOCH, read_ipac, write_json

## Files and settings
root = Path(__file__).resolve().parents[1]
DIRECTORY = root / "data/validation/spicy3705_followup"
RA, DEC = 137.479670, -48.662529  # 2MASS coordinates in degrees
COLLECTIONS = ("spherex_dr1", "spherex_qr3")
SIA = "https://irsa.ipac.caltech.edu/SIA"
SPECTROSCOPY_BANDS = (("hk", "1.48e-6 2.42e-6"), ("lm", "2.45e-6 5.0e-6"))  # meters
SPECTROSCOPY_START_MJD = 60995  # only the late 2025 baseline and later visits
cutout_size_deg = "0.028"
retry_size_deg = "0.03"
max_bytes = 9_000_000

# Photometry settings
TARGET = "SPICY 3705"
SOURCE_BIT = 1 << 21  # source-mask bit. Keep these pixels for the point-source fit.
fit_radius_pixels = 6.0
core_radius_pixels = 2.5
min_snr = 5
max_reduced_chi2 = 15
w2_wavelength_um = (4.45, 4.90)  # detector 6 points used for the W2 comparison
max_wavelength_difference_um = 0.012
SEASONS = {
    "May 2025": (60790, 60830),
    "Dec 2025–Jan 2026": (60995, 61055),
    "May–Jun 2026": (61165, 61205),
}

# Dates and wavelengths for the near- and mid-infrared comparisons
may_15, may_19, may_20, may_29 = 61175, 61179, 61180, 61189  # UTC MJD at midnight in 2026
max_time_difference_days = 1 / 86400  # one second
WINDOWS = (
    ("Nov 2025–Jan 2026", SPECTROSCOPY_START_MJD, 61055, "#61788e", "o"),
    ("May 6, 2026", 61166, 61167, "#973647", "s"),
    ("May 15, 2026", 61175, 61176, "#457949", "D"),
    ("May 19–21, 2026", 61179, 61182, "#b45420", "^"),
    ("May 29–Jun 1, 2026", 61189, 61193, "#74518d", "v"),
)
FEATURES = {"Br gamma": 2.1661, "CO overtone bandhead": 2.2935}  # microns


## Read the saved archive search or ask IRSA for the images
def archive_rows(directory, spectroscopy=False):
    # Detector 6 is close to W2. The other search adds the shorter wavelengths.
    queries = (("w2", "4.43e-6 4.86e-6"),)
    detectors = {6}
    max_records = 500
    if spectroscopy:
        queries = SPECTROSCOPY_BANDS
        detectors = {2, 3, 4, 5}
        max_records = 800

    cutout_params = urlencode({"center": f"{RA:.6f},{DEC:.6f}d", "size": cutout_size_deg})
    for collection in COLLECTIONS:
        for label, band in queries:
            path = directory / f"{collection}_{label}.xml"
            if not path.is_file():
                params = {
                    "POS": f"CIRCLE {RA} {DEC} 0.0003",
                    "COLLECTION": collection,
                    "BAND": band,
                    "MAXREC": max_records,
                }
                with urlopen(f"{SIA}?{urlencode(params)}", timeout=30) as response:
                    payload = response.read()
                table = parse_single_table(BytesIO(payload))
                path.write_bytes(payload)
            else:
                table = parse_single_table(path)
            for row in table.to_table(use_names_over_ids=True):
                detector = int(str(row["energy_bandpassname"]).rsplit("D", 1)[-1])
                mjd = float(row["t_min"])
                if detector not in detectors or (spectroscopy and mjd < SPECTROSCOPY_START_MJD):
                    continue
                yield {
                    "obs_id": str(row["obs_id"]),
                    "detector": detector,
                    "collection": collection,
                    "mjd_start": mjd,
                    "url": f"{row['access_url']}?{cutout_params}",
                }


## Get one cutout and keep the old file if its checksum matches
def cutout(directory, row, previous):
    path = directory / f"{row['obs_id']}_d{row['detector']}.fits"
    result = {**row, "file": path.name}
    if path.is_file() and previous.get("url") == row["url"]:
        if sha256(path.read_bytes()).hexdigest() == previous.get("sha256"):
            return previous
    # A slightly larger cutout can work when the original size fails on the server.
    retry_url = row["url"].replace(f"size={cutout_size_deg}", f"size={retry_size_deg}")
    for attempt, url in enumerate((row["url"], retry_url)):
        try:
            with urlopen(url, timeout=20) as response:
                blob = response.read(max_bytes + 1)
            # FITS starts with SIMPLE and is padded in blocks of 2880 bytes.
            if not blob.startswith(b"SIMPLE  =") or len(blob) > max_bytes or len(blob) % 2880:
                raise ValueError("Invalid or oversized FITS response")
            partial = path.with_suffix(".partial")
            partial.write_bytes(blob)
            partial.replace(path)
            if attempt:
                result["retry_url"] = url
            return {**result, "bytes": len(blob), "sha256": sha256(blob).hexdigest()}
        except (OSError, ValueError, HTTPException) as exc:
            error = str(exc)
            if attempt == 0:
                result["initial_error"] = error
                time.sleep(0.5)
    return {**result, "retry_url": retry_url, "error": error}


## Download the cutouts and save the archive records
def download_cutouts(directory, spectroscopy, workers):
    if spectroscopy:
        directory = directory / "spectroscopy"
    cutout_dir = directory / "cutouts"
    cutout_dir.mkdir(parents=True, exist_ok=True)

    # The wavelength searches can return the same exposure. Count each detector image once.
    by_obs = {(row["obs_id"], row["detector"]): row for row in archive_rows(directory, spectroscopy)}
    rows = sorted(by_obs.values(), key=lambda row: row["mjd_start"])
    if not rows:
        raise ValueError("No matching detector images in the archived SIA results")
    manifest = directory / "spherex_cutouts.json"
    previous = {}
    if manifest.is_file():
        for row in json.loads(manifest.read_text(encoding="utf-8")):
            # The first detector 6 manifest did not need a detector column.
            previous[row["obs_id"], row.get("detector", 6)] = row

    records = []
    with ThreadPoolExecutor(max_workers=workers) as pool:
        downloads = []
        for row in rows:
            saved = previous.get((row["obs_id"], row["detector"]), {})
            downloads.append(pool.submit(cutout, cutout_dir, row, saved))
        for n, job in enumerate(downloads, 1):
            records.append(job.result())
            if n % 10 == 0 or n == len(downloads):
                print(f"{n}/{len(downloads)} detector images checked", flush=True)
    partial = manifest.with_suffix(".partial")
    write_json(partial, records)
    partial.replace(manifest)
    print(f"{sum('bytes' in row for row in records)}/{len(rows)} images available")


## Get the target and neighbor positions for the fit
def positions(directory):
    # A neighbor can contribute light even if its center is outside the fit radius.
    sources = {TARGET: (RA, DEC)}
    for row in read_ipac(directory / "allwise_45arcsec.tbl"):
        distance = float(row["dist"])  # arcsec
        if 2 < distance <= 45 and float(row["w2mpro"]) < 14.5:
            sources[row["designation"]] = (float(row["ra"]), float(row["dec"]))
    for row in read_ipac(directory / "spitzer_vela_catalog.tbl"):
        if not 2 < float(row["dist"]) <= 20 or row["mag4_5"] == "null":
            continue
        pos = SkyCoord(float(row["ra"]), float(row["dec"]), unit="deg")
        neighbors = SkyCoord(list(sources.values()), unit="deg")
        # Skip a Spitzer source if we already included it as an AllWISE source.
        if np.min(pos.separation(neighbors)) > 2 * u.arcsec:
            sources[row["designation"]] = (pos.ra.deg, pos.dec.deg)
    return SkyCoord(list(sources.values()), unit="deg"), list(sources)


## Read the profile and wavelength at the source position
def effective_psf(epsfs, header, x, y, xx, yy):
    # Use the point spread function (PSF) associated with the nearest sampled spot.
    dx = epsfs.data["XCENTER"] - (x + 1 - header["CRPIX1A"])
    dy = epsfs.data["YCENTER"] - (y + 1 - header["CRPIX2A"])
    psf = epsfs.data["EPSF"][np.argmin(dx**2 + dy**2)]
    oversample = epsfs.header["OVSMPX"]
    center = (np.array(psf.shape) - 1) / 2
    indices = [center[0] + oversample * (yy - y), center[1] + oversample * (xx - x)]
    profile = map_coordinates(psf, indices, order=1, mode="constant", cval=0.0)
    return oversample**2 * profile  # convert the oversampled profile to image pixels


def wavelength_at_target(wave_table, header, x, y):
    # The WAVE-TAB grid uses FITS pixel coordinates in the parent detector.
    y_parent = y + 1 + header["CRVAL2W"] - header["CRPIX2W"]
    x_parent = x + 1 + header["CRVAL1W"] - header["CRPIX1W"]
    wave = RegularGridInterpolator((wave_table["Y"][0], wave_table["X"][0]), wave_table["VALUES"][0])
    central, width = wave([[y_parent, x_parent]])[0]
    return float(central), float(width)


def pixel_area_sr(wcs, x, y):
    # Map the four pixel corners to the sky. The polygon area is in steradians.
    center = wcs.pixel_to_world(x, y)
    corners = wcs.pixel_to_world(
        [x - 0.5, x + 0.5, x + 0.5, x - 0.5], [y - 0.5, y - 0.5, y + 0.5, y + 0.5],
    )
    east, north = center.spherical_offsets_to(corners)
    a, b = east.rad, north.rad
    return float(abs(a @ np.roll(b, 1) - b @ np.roll(a, 1)) / 2)


## Fit the source profiles and the sky background in one image
def photometry(file, sky_positions, names, fit_radius):
    with fits.open(file) as frames:
        header = frames["IMAGE"].header
        values = frames["IMAGE"].data.astype(float)
        variance = frames["VARIANCE"].data.astype(float)
        flags = frames["FLAGS"].data
        wcs = WCS(header)
        x, y = wcs.world_to_pixel(sky_positions)
        if not (2 <= x[0] <= values.shape[1] - 3 and 2 <= y[0] <= values.shape[0] - 3):
            raise ValueError("target near image edge")
        yy, xx = np.indices(values.shape)
        distance = np.hypot(xx - x[0], yy - y[0])
        good = np.isfinite(values) & np.isfinite(variance) & (variance > 0)
        good &= (flags & ~SOURCE_BIT) == 0
        core = distance <= core_radius_pixels
        if np.mean(good[core]) < 0.9 or not good[round(y[0]), round(x[0])]:
            raise ValueError("flagged or missing core pixels")
        used = good & (distance <= fit_radius)
        profiles = [
            effective_psf(frames["EPSF"], header, cx, cy, xx, yy)
            for cx, cy in zip(x, y)
        ]
        active = [j for j, profile in enumerate(profiles) if profile[used].sum() >= 0.3]
        if not active or active[0] != 0:
            raise ValueError("insufficient PSF coverage")
        # The last three columns fit a flat sky level and slopes in x and y.
        components = [profiles[j] for j in active]
        components.extend([np.ones_like(values), xx - x[0], yy - y[0]])
        matrix = np.column_stack([p[used] for p in components])
        # A pixel with a larger error gets less weight in the least-squares fit.
        scale = np.sqrt(variance[used])
        weighted = matrix / scale[:, None]
        params, _, rank, _ = np.linalg.lstsq(weighted, values[used] / scale, rcond=None)
        if rank != weighted.shape[1] or len(scale) - rank < 15:
            raise ValueError("fit geometry does not constrain the flux")
        residual = values - np.einsum("i,ijk->jk", params, components)
        dof = len(scale) - rank
        reduced_chi2 = float(np.sum(residual[used]**2 / variance[used]) / dof)
        covariance = np.linalg.inv(weighted.T @ weighted)
        uncertainties = np.sqrt(np.diag(covariance) * max(1, reduced_chi2))
        fluxes = {}
        for index, j in enumerate(active):
            factor = 1e9 * pixel_area_sr(wcs, x[j], y[j])  # MJy/sr to mJy for this pixel area
            fluxes[names[j]] = {
                "mjy": float(params[index] * factor),
                "error_mjy": float(uncertainties[index] * factor),
            }

        central, width = wavelength_at_target(frames["WCS-WAVE"].data, header, x[0], y[0])
        # Add just the target back to the residual image for a separate aperture check.
        isolated = residual + params[0] * profiles[0]
        aperture = core & good
        aperture_mjy = float(isolated[aperture].sum() / profiles[0][aperture].sum()
                             * 1e9 * pixel_area_sr(wcs, x[0], y[0]))
        # Shift the profile a little along x and y to see how it changes per pixel.
        # Fit those changes with the fluxes to check for a small offset from the catalog.
        derivatives = []
        for dx, dy in ((0.05, 0), (0, 0.05)):
            plus = effective_psf(frames["EPSF"], header, x[0] + dx, y[0] + dy, xx, yy)
            minus = effective_psf(frames["EPSF"], header, x[0] - dx, y[0] - dy, xx, yy)
            derivatives.append((plus - minus)[used] / 0.1)
        extended = np.column_stack((weighted, np.column_stack(derivatives) / scale[:, None]))
        update, _, centroid_rank, _ = np.linalg.lstsq(extended, residual[used] / scale, rcond=None)
        offset = None
        if params[0] > 0 and centroid_rank == extended.shape[1]:
            dx, dy = update[-2:] / params[0]
            if np.hypot(dx, dy) < 0.5:
                free_pos = wcs.pixel_to_world(x[0] + dx, y[0] + dy)
                offset = float(sky_positions[0].separation(free_pos).arcsec)
        return {
            "file": file.name, "mjd_utc": float(header["MJD-AVG"]),
            "wavelength_um": central, "bandwidth_um": width,
            "pipeline_version": frames[0].header["VERSION"],
            "fit_reduced_chi2": reduced_chi2,
            "linearized_centroid_offset_arcsec": offset,
            "aperture_mjy": aperture_mjy, "sources": fluxes,
        }


## Record rejected images alongside the fits
def fit_cutout(file, sky, names, radius, rejected):
    try:
        return photometry(file, sky, names, radius)
    except (OSError, KeyError, ValueError, ArithmeticError, np.linalg.LinAlgError) as error:
        rejected.append({"file": file.name, "reason": str(error)})


def passes_snr(flux):
    return flux["error_mjy"] > 0 and flux["mjy"] > min_snr * flux["error_mjy"]


## Compare measurements close in wavelength
def in_window(points, start, end):
    return [p for p in points if start <= p["mjd_utc"] < end]


def wavelength_pairs(first, second, max_offset=max_wavelength_difference_um):
    for i, earlier in enumerate(first):
        for j, later in enumerate(second):
            gap = abs(earlier["wavelength_um"] - later["wavelength_um"])
            if gap <= max_offset:
                yield gap, i, j


def same_wavelength_pairs(points, early_window, late_window, max_offset=max_wavelength_difference_um):
    first, second = in_window(points, *early_window), in_window(points, *late_window)
    # Start with the closest wavelength pair and use each image once.
    used_first, used_second, result = set(), set(), []
    for _, i, j in sorted(wavelength_pairs(first, second, max_offset)):
        if i in used_first or j in used_second:
            continue
        a, b = first[i], second[j]
        used_first.add(i)
        used_second.add(j)
        ratios = {}
        for name in sorted(a["sources"].keys() & b["sources"].keys()):
            before = a["sources"][name]["mjy"]
            after = b["sources"][name]["mjy"]
            if min(before, after) > 0:
                ratios[name] = after / before
        result.append({"earlier": a["file"], "later": b["file"],
                       "earlier_um": a["wavelength_um"], "later_um": b["wavelength_um"],
                       "flux_ratios": ratios})
    return result


## Plot the same fluxes by date and by wavelength
def plot_w2(points, output):
    import matplotlib.pyplot as plt

    fig, (by_date, by_wave) = plt.subplots(1, 2, figsize=(11, 4.6), sharey=True, layout="constrained")
    fig.suptitle("SPICY 3705 in SPHEREx")
    for (label, (start, end)), color in zip(SEASONS.items(), ("#3572a8", "#73797f", "#b54c21")):
        data = in_window(points, start, end)
        if not data:
            continue
        flux = [p["sources"][TARGET]["mjy"] for p in data]
        error = [p["sources"][TARGET]["error_mjy"] for p in data]
        dates = [MJD_EPOCH + timedelta(days=p["mjd_utc"]) for p in data]
        wavelengths = [p["wavelength_um"] for p in data]
        for ax, x in ((by_date, dates), (by_wave, wavelengths)):
            ax.errorbar(x, flux, yerr=error, fmt="o", markersize=4, linewidth=0.7,
                        alpha=0.77, label=label, color=color)
    by_date.set(xlabel="Observation date (UTC)", ylabel="Flux density (mJy)")
    by_wave.set(xlabel="Central wavelength (µm)")
    by_wave.legend(frameon=False, loc="upper left", fontsize=8)
    for ax in (by_date, by_wave):
        ax.grid(axis="y", alpha=0.22)
    fig.autofmt_xdate()
    fig.savefig(output, dpi=180)
    plt.close(fig)


## Measure detector 6 and compare the three seasons near W2
def measure_w2(directory, radius, output, figure):
    output = output or directory / "spherex_photometry.json"
    sky, names = positions(directory)
    points, rejected = [], []
    for file in sorted((directory / "cutouts").glob("*_d6.fits")):
        point = fit_cutout(file, sky, names, radius, rejected)
        if point is not None:
            points.append(point)
    if not points:
        raise ValueError("No usable SPHEREx cutouts")
    points.sort(key=lambda p: p["mjd_utc"])
    # Use good fits in the band close to W2. Keep all fitted points in the saved file.
    clean = []
    for point in points:
        if not w2_wavelength_um[0] <= point["wavelength_um"] <= w2_wavelength_um[1]:
            continue
        star = point["sources"][TARGET]
        if point["fit_reduced_chi2"] <= max_reduced_chi2 and star["mjy"] > min_snr * star["error_mjy"]:
            clean.append(point)
    recent = "May–Jun 2026"
    pairs = {}
    for early in tuple(SEASONS)[:-1]:
        pairs[f"{early} to {recent}"] = same_wavelength_pairs(clean, SEASONS[early], SEASONS[recent])
    pairs["2026-05-20 to 2026-05-29"] = same_wavelength_pairs(clean, (may_20, may_20 + 1), (may_29, may_29 + 1))
    write_json(output, {
        "target": TARGET, "fit_radius_pixels": radius,
        "paired_wavelength_max_difference_um": max_wavelength_difference_um,
        "points": points, "rejected": rejected,
        "quality_selected_files": [p["file"] for p in clean], "wavelength_pairs": pairs,
    })
    if figure:
        plot_w2(clean, figure)
    for label, entries in pairs.items():
        flux_ratios = [row["flux_ratios"][TARGET] for row in entries]
        if flux_ratios:
            ratio = float(np.median(flux_ratios))
            print(label, len(entries), "pairs, median ratio", round(ratio, 2),
                  "gain mag", round(2.5 * math.log10(ratio), 2))
    print(f"{len(clean)} quality-selected points, {len(points)} fitted, {len(rejected)} rejected")


## Measure the new detector cutouts and add the detector 6 results
def spectrum(directory, fit_radius):
    sky, names = positions(directory)
    spec = directory / "spectroscopy"
    manifest = json.loads((spec / "spherex_cutouts.json").read_text(encoding="utf-8"))
    points, rejected = [], []
    for row in manifest:
        if "error" in row:
            continue
        point = fit_cutout(spec / "cutouts" / row["file"], sky, names, fit_radius, rejected)
        if point is not None:
            points.append({**point, "obs_id": row["obs_id"], "detector": row["detector"]})

    # Refit detector 6 only if the color check needs a different radius.
    d6 = json.loads((directory / "spherex_photometry.json").read_text(encoding="utf-8"))
    for prior in d6["points"]:
        if prior["mjd_utc"] < SPECTROSCOPY_START_MJD:
            continue
        file = prior["file"]
        point = prior
        if fit_radius != d6["fit_radius_pixels"]:
            point = fit_cutout(directory / "cutouts" / file, sky, names, fit_radius, rejected)
        if point is not None:
            points.append({**point, "obs_id": file.removesuffix("_d6.fits"), "detector": 6})
    return manifest, sorted(points, key=lambda p: (p["mjd_utc"], p["detector"])), rejected


## Check if the wavelength bands overlap Br gamma or CO
def feature_coverage(points):
    coverage = {}
    band3 = [p for p in points if p["detector"] == 3]
    for name, start, end, _, _ in WINDOWS:
        group = in_window(band3, start, end)
        wavelengths = [p["wavelength_um"] for p in group]
        overlap = {}
        # The bandwidth is wide. Overlap only tells us that the line falls in that channel.
        for line, wavelength in FEATURES.items():
            overlap[line] = [p["file"] for p in group if abs(p["wavelength_um"] - wavelength) <= p["bandwidth_um"] / 2]
        coverage[name] = {
            "detector_3_points": len(group),
            "wavelength_span_um": [min(wavelengths), max(wavelengths)] if wavelengths else None,
            "overlapping_bandpasses": overlap,
        }
    return coverage


## Compare the star and the nearby comparison sources at the same wavelength
def compare_band(early, late):
    earlier_fluxes, later_fluxes = early["sources"], late["sources"]
    before, after = earlier_fluxes[TARGET], later_fluxes[TARGET]
    ratio = after["mjy"] / before["mjy"]
    # Positive mag change means the source faded. Carry the flux fit errors into magnitudes.
    fading = -2.5 * math.log10(ratio)
    relative_error = math.hypot(before["error_mjy"] / before["mjy"], after["error_mjy"] / after["mjy"])
    controls = {}
    for name, reference in earlier_fluxes.items():
        if name == TARGET or name not in later_fluxes:
            continue
        later_reference = later_fluxes[name]
        if passes_snr(reference) and passes_snr(later_reference):
            controls[name] = later_reference["mjy"] / reference["mjy"]
    return {
        "detector": early["detector"],
        "files": [early["file"], late["file"]],
        "dates_mjd": [early["mjd_utc"], late["mjd_utc"]],
        "wavelengths_um": [early["wavelength_um"], late["wavelength_um"]],
        "fluxes_mjy": [before["mjy"], after["mjy"]],
        "later_over_earlier": ratio,
        "fading_mag": fading,
        "fit_error_mag": (2.5 / math.log(10)) * relative_error,
        "control_flux_ratios": controls,
    }


def points_on_date(points, mjd, detector):
    return [p for p in in_window(points, mjd, mjd + 1) if p["detector"] == detector]


def may_rebrightening(points):
    # May 15 and May 19 share four nearly identical bandpasses.
    comparisons = []
    for detector in (3, 6):
        earlier = points_on_date(points, may_15, detector)
        later = points_on_date(points, may_19, detector)
        comparisons.extend(compare_band(earlier[i], later[j]) for _, i, j in wavelength_pairs(earlier, later))
    return comparisons


def simultaneous_fade(points):
    # Compare colors only when the two detectors saw the target in the same exposure.
    detector_6 = {p["obs_id"]: p for p in points if p["detector"] == 6}
    earlier = points_on_date(points, may_20, 3)
    later = points_on_date(points, may_29, 3)
    comparisons = []
    for _, i, j in wavelength_pairs(earlier, later):
        early, late = earlier[i], later[j]
        early6, late6 = detector_6.get(early["obs_id"]), detector_6.get(late["obs_id"])
        if early6 is None or late6 is None:
            continue
        gap = abs(early6["wavelength_um"] - late6["wavelength_um"])
        if not gap <= max_wavelength_difference_um:
            continue
        early_gap = abs(early["mjd_utc"] - early6["mjd_utc"])
        late_gap = abs(late["mjd_utc"] - late6["mjd_utc"])
        if max(early_gap, late_gap) > max_time_difference_days:
            continue
        k, mid_ir = compare_band(early, late), compare_band(early6, late6)
        comparisons.append({
            "bands": [k, mid_ir],
            "color_change_mag": k["fading_mag"] - mid_ir["fading_mag"],
            "fit_error_color_mag": math.hypot(k["fit_error_mag"], mid_ir["fit_error_mag"]),
        })
    return comparisons


## Plot the flux by wavelength for each visit
def plot_colors(points, path):
    import matplotlib.pyplot as plt

    fig, ax = plt.subplots(figsize=(9.2, 4.8), layout="constrained")
    for label, start, end, color, marker in WINDOWS:
        group = in_window(points, start, end)
        if not group:
            continue
        wavelengths = [p["wavelength_um"] for p in group]
        flux = [p["sources"][TARGET]["mjy"] for p in group]
        error = [p["sources"][TARGET]["error_mjy"] for p in group]
        ax.errorbar(wavelengths, flux, yerr=error, fmt=marker, markersize=4,
                    alpha=0.75, lw=0.65, color=color, label=label)
    ax.set(title="SPICY 3705 in SPHEREx", xlabel="Central wavelength (µm)", ylabel="Flux density (mJy)",
           yscale="log")
    ax.grid(axis="y", alpha=0.20)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    fig.savefig(path, dpi=180)
    plt.close(fig)


## Save the wavelength coverage and the May rise and fade measurements
def measure_colors(directory, radius, output, figure):
    manifest, points, rejected = spectrum(directory, radius)
    clean = [p for p in points if p["fit_reduced_chi2"] <= max_reduced_chi2 and passes_snr(p["sources"][TARGET])]
    coverage = feature_coverage(clean)
    fade = simultaneous_fade(clean)
    requested = Counter(row["detector"] for row in manifest)
    downloaded = Counter(row["detector"] for row in manifest if "error" not in row)
    data = {
        "fit_radius_pixels": radius,
        "requested_by_detector": dict(requested),
        "downloaded_by_detector": dict(downloaded),
        "quality_selected_files": [p["file"] for p in clean],
        "points": points,
        "rejected": rejected,
        "feature_coverage": coverage,
        "may_15_to_19_rebrightening": may_rebrightening(clean),
        "simultaneous_fade": fade,
    }
    out = output or directory / "spectroscopy/spherex_spectral_checks.json"
    write_json(out, data)
    if figure:
        plot_colors(clean, figure)
    print(f"{len(clean)}/{len(points)} fitted points passed quality cuts")
    for label, entry in coverage.items():
        print(label, entry)
    for row in fade:
        print("Simultaneous May 20 to 29 flux ratios",
              [round(b["later_over_earlier"], 3) for b in row["bands"]],
              "color change", round(row["color_change_mag"], 3))


## Run the download or make the measurements
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Download or measure the SPHEREx images of SPICY 3705.")
    parser.add_argument("action", nargs="?", default="measure", choices=("measure", "download"))
    parser.add_argument("--directory", type=Path, default=DIRECTORY)
    parser.add_argument("--spectroscopy", action="store_true", help="Use detectors 2–5 for the line coverage and color checks")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent cutout requests when downloading")
    parser.add_argument("--fit-radius", type=float, default=fit_radius_pixels, help="Radius of the source fit in pixels")
    parser.add_argument("--output", type=Path, help="Save the measurements to this JSON file")
    parser.add_argument("--plot", type=Path, help="Save an optional figure")
    args = parser.parse_args()

    if args.action == "download":
        if not 1 <= args.workers <= 5:
            parser.error("--workers must be between 1 and 5")
        download_cutouts(args.directory, args.spectroscopy, args.workers)
    else:
        if not 3 <= args.fit_radius <= 7:
            parser.error("--fit-radius must be between 3 and 7 pixels")
        if args.plot:
            import matplotlib
            matplotlib.use("Agg")
        measure = measure_colors if args.spectroscopy else measure_w2
        measure(args.directory, args.fit_radius, args.output, args.plot)
