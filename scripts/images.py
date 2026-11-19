## Check the brightening in ZTF and NEOWISE images and show the field for follow-up.

import argparse
import csv
import json
import math
import warnings
from datetime import timedelta
from pathlib import Path
from statistics import median

import matplotlib
import matplotlib.patheffects as path_effects
import numpy as np
from astropy import units as u
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import FITSFixedWarning, WCS
from scipy.ndimage import gaussian_filter, map_coordinates
from scipy.optimize import least_squares

from lightcurves import MJD_EPOCH, read_ipac, wise_visits, write_json
from spherex import DEC, DIRECTORY as spherex_dir, RA

matplotlib.use("Agg")  # save plots to files
import matplotlib.pyplot as plt
from matplotlib.patches import Circle

## Files and settings
root = Path(__file__).resolve().parents[1]
validation_dir = root / "data/validation"
image_zeropoint = 20  # mag, common scale for the difference images
ztf_seeing_arcsec = 2.8
ztf_radii_arcsec = (2.5, 3.5, 5.0)
w2_radii_arcsec = (5.0, 7.0, 9.0)
w2_sky_annulus_arcsec = (12, 18)
GAIA = SkyCoord(291.41926288188, 15.12960606505, unit="deg")
GAIA_NEIGHBOR = SkyCoord(291.41903073922, 15.12944813844, unit="deg")
SPICY = SkyCoord(294.146506, 21.890704, unit="deg")
FOLLOWUP_TARGETS = {
    "spicy3705": ("J090955.14-483944.9", ((2., 16.), (3., -18.))),
    "spicy102351": ("J192453.23+134830.6", ((18., 21.), (26., -6.5))),
}

# SPICY 3705 finder charts
observing_dir = spherex_dir / "spectroscopy"
acquisition_date = "2027-04-01"  # UTC, used for the planning coordinates
OFFSET_ID = "5326780038647145728"
TARGET_ID = "5326780412307523328"
SPICY_3705 = SkyCoord(RA, DEC, unit="deg")
KS_IMAGE = "vista_ADP.2021-03-12T18-13-07.124.fits"
match_radius_arcsec = 0.3
vista_aperture = 3  # VVVX catalog aperture number
chart_pixels = 500


## Put each image on the same sky grid and flux scale
def local_images(paths, position, radius, scale, target_seeing=None):
    axis = np.linspace(-radius, radius, 2 * round(radius / scale) + 1)
    x, y = np.meshgrid(axis, axis)
    sky = position.spherical_offsets_by(x * u.arcsec, y * u.arcsec)
    images = []
    for path in paths:
        with fits.open(path) as file:
            header = file[0].header
            data = file[0].data.astype(float)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", category=FITSFixedWarning, message="RADECSYS.*")
            wcs = WCS(header).celestial
        zero = header["MAGZP"]
        xp, yp = wcs.world_to_pixel(sky)
        # Resample first, then remove the sky level and scale the image to the same zeropoint.
        aligned = map_coordinates(data, [yp, xp], order=1, mode="constant", cval=np.nan)
        aligned = (aligned - np.nanmedian(aligned)) * 10 ** ((image_zeropoint - zero) / 2.5)
        if target_seeing:
            # Match the image blur before subtracting the ZTF frames.
            sigma = math.sqrt(max(0, target_seeing ** 2 - header["SEEING"] ** 2)) / (2.355 * scale)
            if sigma > 0.01:
                aligned = gaussian_filter(aligned, sigma)
        wise = "MJD_OBS" in header
        mjd = header["MJD_OBS" if wise else "OBSMJD"]
        images.append({"file": path.name, "mjd": mjd, "values": aligned})
    return x, y, images


## Fit the position of the brightest change
def difference_centroid(image, x, y, width, bound):
    region = (np.hypot(x, y) <= width * 1.6) & np.isfinite(image)
    xx, yy, zz = x[region], y[region], image[region]
    if len(zz) < 15:
        raise ValueError("Too few finite pixels around target")

    def error(p):
        peak, cx, cy, sigma, background = p
        radius_squared = (xx - cx)**2 + (yy - cy)**2
        model = peak * np.exp(-radius_squared / (2 * sigma**2)) + background
        return model - zz

    z0 = np.median(zz)
    fit = least_squares(
        error, [max(0.01, float(zz.max() - z0)), 0, 0, width / 2.355, z0],
        bounds=([0, -bound, -bound, width / 5, -np.inf],
                [np.inf, bound, bound, width, np.inf]),
    )
    if not fit.success or not np.isfinite(fit.x).all():
        raise ValueError("Difference centroid fit failed")
    return tuple(float(v) for v in fit.x[1:3])


## Measure both images with the same aperture and sky pixels
def aperture_gain(low, high, x, y, radius, sky_inner, sky_outer):
    dist = np.hypot(x, y)
    common = np.isfinite(low) & np.isfinite(high)
    disc = dist <= radius
    aperture = disc & common
    annulus = (dist >= sky_inner) & (dist <= sky_outer) & common
    coverage = float(aperture.sum() / disc.sum())
    if coverage < 0.9 or annulus.sum() < 20:
        return None, round(coverage, 3)
    before, after = [float(np.sum(img[aperture] - np.median(img[annulus]))) for img in (low, high)]
    gain = round(2.5 * math.log10(after / before), 3) if min(before, after) > 0 else None
    return gain, round(coverage, 3)


def pair_measurements(low, high, x, y, radii, width, bound, sky_annulus):
    dx, dy = difference_centroid(high - low, x, y, width, bound)
    gains, coverage = {}, {}
    for radius in radii:
        gains[str(radius)], coverage[str(radius)] = aperture_gain(low, high, x, y, radius, *sky_annulus)
    return {"east_arcsec": round(dx, 3), "north_arcsec": round(dy, 3),
            "offset_arcsec": round(math.hypot(dx, dy), 3), "aperture_gain_mag": gains,
            "aperture_common_coverage": coverage}


def field_comparison_stars(images, x, y, positions, radius, sky_annulus):
    # Do the same aperture check away from the target to see if the field changed too.
    results = []
    for east, north in positions:
        gains = []
        for frame in images[1:]:
            gain, coverage = aperture_gain(
                images[0]["values"], frame["values"], x - east, y - north, radius, *sky_annulus
            )
            gains.append({
                "file": frame["file"], "mjd": frame["mjd"],
                "gain_mag": gain, "aperture_common_coverage": coverage,
            })
        results.append({"east_arcsec": east, "north_arcsec": north, "measurements": gains})
    return results


## Compare against the independent Gaia alert photometry
def gaia_medians(path):
    with path.open(encoding="ascii", newline="") as stream:
        if stream.readline().strip() != "Gaia20eae":
            raise ValueError("Gaia alert name mismatch")
        data = [
            (float(row["JD(TCB)"]) - 2400000.5, float(row["averagemag"]))
            for row in csv.DictReader(stream) if row["averagemag"] not in {"null", "untrusted"}
        ]
    results = []
    for label, lo, hi in (("baseline", 58200, 58785), ("bright", 59030, 59120), ("later", 59700, 60500)):
        vals = [mag for mjd, mag in data if lo <= mjd < hi]
        results.append({"phase": label, "mjd_tcb_range": [lo, hi], "transits": len(vals), "median_g": median(vals)})
    return results


## Group NEOWISE images from before, during and after the bright states
def by_phase(directory):
    phases = {"baseline": "before", "peak": "bright", "late": "after", "rebrightening": None}
    prefix = "J193635.15+215326.5_w2_"
    images = {}
    for phase, extra in phases.items():
        paths = sorted(directory.glob(f"{prefix}{phase}_*.fits"))
        if extra:
            paths.extend(directory.glob(f"{prefix}{extra}_neowiser.fits"))
        if paths:
            images[phase] = local_images(paths, SPICY, 29, 1)[2]
    return images


def median_stack(images):
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered", category=RuntimeWarning)
        return np.nanmedian([image["values"] for image in images], axis=0)


def image_provenance(images):
    return [{"file": image["file"], "mjd": image["mjd"]} for image in images]


## Plot the image checks and the full NEOWISE visits
def comparison_plot(output, title, images, difference, radius, offsets, label):
    fig, axes = plt.subplots(1, len(images)+1, figsize=(11, 3.6), layout="constrained")
    fig.suptitle(title, fontsize=15)
    scale = max(np.nanpercentile(im["values"], 99.7) for im in images)
    extent = (-radius, radius, -radius, radius)
    for axis, record in zip(axes, images):
        axis.imshow(np.arcsinh(record["values"]/(scale/9)), origin="lower",
                    cmap="gray", extent=extent, vmin=-0.2,
                    vmax=np.arcsinh(9), interpolation="nearest")
        date = MJD_EPOCH + timedelta(days=record["mjd"])
        axis.set_title(date.strftime("%b %Y"), fontsize=10)
    # Center the difference image on zero so positive and negative changes use the same scale.
    diffscale = max(abs(np.nanpercentile(difference, 1)), abs(np.nanpercentile(difference, 99.5)))
    axes[-1].imshow(difference, origin="lower", cmap="RdBu_r", vmin=-diffscale, vmax=diffscale,
                    extent=extent, interpolation="nearest")
    axes[-1].set_title(label, fontsize=10)
    for index, axis in enumerate(axes):
        axis.set_xlim(radius, -radius)
        axis.set_xlabel("East offset (arcsec)")
        if index == 0:
            axis.set_ylabel("North offset (arcsec)")
        else:
            axis.tick_params(labelleft=False)
        axis.scatter([0], [0], s=65, facecolors="none", edgecolors="#ebae46", linewidths=0.9)
        for dx, dy in offsets:
            axis.scatter([dx], [dy], s=26, marker="+", color="#55d4d5", linewidths=1)
    fig.savefig(output, dpi=180)
    plt.close(fig)


def lead_lightcurve(visits, output, title):
    fig, axes = plt.subplots(2, 1, figsize=(8.5, 5), sharex=True, layout="constrained")
    fig.suptitle(title, fontsize=15)
    for axis, band, color in zip(axes, ("w1", "w2"), ("#3966a3", "#9a570b")):
        axis.errorbar(
            [MJD_EPOCH + timedelta(days=v["mjd"]) for v in visits],
            [v[band] for v in visits], yerr=[v[f"{band}_scale"] for v in visits],
            fmt="o-", linewidth=0.85, markersize=4.5, color=color,
        )
        axis.set_ylabel(f"{band.upper()} (mag)")
        axis.invert_yaxis()
        axis.grid(axis="y", alpha=0.22)
    axes[-1].set_xlabel("NEOWISE visit date (UTC)")
    fig.savefig(output, dpi=180)
    plt.close(fig)


## Repeat the W2 image check for the two full-catalog leads
def additional_checks(directory, catalog_search):
    review = json.loads(catalog_search.read_text(encoding="utf-8"))
    targets = {row["name"]: row for row in review["results"]}
    results = {}
    for label, (name, field_stars) in FOLLOWUP_TARGETS.items():
        target = targets[name]
        position = SkyCoord(target["ra"], target["dec"], unit="deg")
        phases = []
        field_phases = []
        for phase in range(4):
            paths = sorted((directory / "followup").glob(f"{name}_phase{phase}_*.fits"))
            if not paths:
                raise ValueError(f"{name}: missing cutouts for phase {phase}")
            x, y, images = local_images(paths, position, 29, 1)
            phases.append({"file": paths[0].name, "mjd": median(img["mjd"] for img in images),
                           "values": median_stack(images), "frames": image_provenance(images)})
            fx, fy, field_images = local_images(paths, position, 41, 1)
            field_phases.append({**phases[-1], "values": median_stack(field_images)})
        low = phases[0]
        comparisons = []
        for phase in phases[1:]:
            check = pair_measurements(
                low["values"], phase["values"], x, y, w2_radii_arcsec, 6.5, 4, w2_sky_annulus_arcsec,
            )
            comparisons.append({"mjd": phase["mjd"], **check})
        title = f"SPICY {label.removeprefix('spicy')}"
        comparison_plot(directory / f"{label}_image_check.png", f"{title} in NEOWISE W2",
                        [low, phases[2], phases[3]], phases[2]["values"] - low["values"], 29,
                        [], "Bright state minus baseline")
        lead_lightcurve(target["visit_photometry"], directory / f"{label}_lightcurve.png",
                        f"{title} in NEOWISE W1 and W2")
        results[label] = {"source": name, "baseline_mjd": low["mjd"], "comparisons": comparisons,
                          "w2_field_comparison_stars": field_comparison_stars(
                              field_phases, fx, fy, field_stars, 5., (8, 11)
                          ),
                          "frames_by_phase": [phase["frames"] for phase in phases]}
    return results


## Run the difference images and field-star checks
def check_images(directory, catalog_results):
    refs = directory / "references"
    ## Gaia20eae is the known control. Compare both bright images to two baseline images.
    ztf_phases = ("2019_baseline", "2020_bright", "2020_bright_later", "2023_baseline")
    ztf_paths = [refs / f"gaia20eae_ztf_{phase}.fits" for phase in ztf_phases]
    x, y, ztf = local_images(ztf_paths, GAIA, 18, 0.4, target_seeing=ztf_seeing_arcsec)
    z_pairs = []
    for low in (ztf[0], ztf[-1]):
        for high in ztf[1:3]:
            check = pair_measurements(
                low["values"], high["values"], x, y, ztf_radii_arcsec, ztf_seeing_arcsec, 2, (7, 10),
            )
            dx, dy = check["east_arcsec"], check["north_arcsec"]
            fit_position = GAIA.spherical_offsets_by(dx * u.arcsec, dy * u.arcsec)
            z_pairs.append({
                "baseline": low["file"], "bright": high["file"], **check,
                "distance_to_faint_gaia_neighbor_arcsec": round(fit_position.separation(GAIA_NEIGHBOR).arcsec, 3),
            })
    neighbor = tuple(v.arcsec for v in GAIA.spherical_offsets_to(GAIA_NEIGHBOR))
    comparison_plot(
        directory / "gaia20eae_image_check.png", "Gaia20eae in ZTF r",
        [ztf[0], ztf[1], ztf[-1]], ztf[1]["values"] - ztf[0]["values"], 18,
        [neighbor], "June 2020 minus June 2019",
    )
    ## SPICY 105048 was bright more than once. Measure each phase against the same baseline.
    w2 = by_phase(refs)
    axis = np.linspace(-29, 29, 59)
    x, y = np.meshgrid(axis, axis)
    peaks = {phase: median_stack(images) for phase, images in w2.items()}
    baseline = peaks["baseline"]
    lead = {
        phase: pair_measurements(baseline, peaks[phase], x, y, w2_radii_arcsec, 6.5, 5.0, w2_sky_annulus_arcsec)
        for phase in ("peak", "late", "rebrightening")
    }
    comparison_plot(
        directory / "spicy105048_image_check.png", "SPICY 105048 in NEOWISE W2",
        [{**w2[phase][0], "values": peaks[phase]} for phase in ("baseline", "peak", "rebrightening")],
        peaks["peak"]-baseline, 29, [], "October 2017 minus October 2016",
    )
    path = directory / "neowise/J193635.15+215326.5.tbl"
    visits, _ = wise_visits(read_ipac(path))
    lead_lightcurve(visits, directory / "spicy105048_lightcurve.png",
                    "SPICY 105048 shows more than one bright state")
    zx, zy, control_frames = local_images(ztf_paths, GAIA, 23, 0.4, target_seeing=ztf_seeing_arcsec)
    star_checks = field_comparison_stars(control_frames, zx, zy, ((7., -10.), (-12.5, -6.5)), 3., (4.5, 6.))
    result = {
        "gaia20eae": {"independent_gaia_g": gaia_medians(refs/"gaia20eae_lightcurve.csv"),
                      "ztf_r_image_checks": z_pairs, "ztf_field_comparison_stars": star_checks,
                      "gaia_neighbor_separation_arcsec": round(
                          GAIA.separation(GAIA_NEIGHBOR).arcsec, 3)},
        "spicy105048": {"neowise_w2_image_checks": lead,
                        "frames_by_phase": {phase: image_provenance(images) for phase, images in w2.items()}},
    }
    if catalog_results:
        result.update(additional_checks(directory, catalog_results))
    output = directory / "image_checks.json"
    write_json(output, result)
    print("Saved image measurements to", output)


## Move the Gaia coordinates to the observing date
def catalog_positions(directory, epoch):
    with (directory / "gaia_acquisition_geometry.csv").open(encoding="utf-8", newline="") as source:
        rows = {row["source_id"]: row for row in csv.DictReader(source)}
    positions = {}
    for source_id in (TARGET_ID, OFFSET_ID):
        row = rows[source_id]
        catalog_position = SkyCoord(float(row["ra"]), float(row["dec"]), unit="deg")
        years = epoch.tcb.jyear - float(row["ref_epoch"])
        # Gaia gives the motion along east and north in milliarcsec per year.
        positions[source_id] = catalog_position.spherical_offsets_by(
            years * float(row["pmra"]) * u.mas, years * float(row["pmdec"]) * u.mas,
        )
    target, offset = positions[TARGET_ID], positions[OFFSET_ID]
    # ESO asks for the move from the science target to the offset star.
    east, north = target.spherical_offsets_to(offset)
    reference = {
        "target_source_id": TARGET_ID,
        "offset_source_id": OFFSET_ID,
        "epoch": epoch.isot,
        "target_ra_deg": target.ra.deg,
        "target_dec_deg": target.dec.deg,
        "offset_ra_deg": offset.ra.deg,
        "offset_dec_deg": offset.dec.deg,
        "offset_star_gaia_g": float(rows[OFFSET_ID]["phot_g_mean_mag"]),
        "offset_star_ruwe": float(rows[OFFSET_ID]["ruwe"]),
        "separation_arcsec": target.separation(offset).arcsec,
        "target_to_offset_east_arcsec": east.arcsec,
        "target_to_offset_north_arcsec": north.arcsec,
    }
    return target, offset, reference


## Find the VISTA catalog row and calculate its magnitude
def vista_photometry(directory):
    manifest = json.loads((directory / "vista_catalog_cutouts.json").read_text(encoding="utf-8"))
    results = []
    for product in manifest:
        with fits.open(directory / product["file"]) as hdus:
            header = hdus[0].header.copy()
            header.update(hdus[1].header)
            table = hdus[1].data
            stars = SkyCoord(table["RA"].astype(float), table["DEC"].astype(float), unit="rad")
            separations = SPICY_3705.separation(stars)
            index = int(np.argmin(separations))
            separation = separations[index].arcsec
            row = table[index]
            if separation > match_radius_arcsec or row["Error_bit_flag"] != 0:
                raise ValueError(f"No unflagged counterpart within {match_radius_arcsec} arcsec in {product['file']}")
            airmass = (header["ESO TEL AIRM START"] + header["ESO TEL AIRM END"]) / 2
            flux = float(row[f"Aper_flux_{vista_aperture}"])
            if flux <= 0:
                raise ValueError(f"Nonpositive aperture flux in {product['file']}")
            flux_error = float(row[f"Aper_flux_{vista_aperture}_err"])
            # VVVX DR2 uses flux per second, with a correction for airmass and aperture.
            mag = header["MAGZPT"] - 2.5 * np.log10(flux / header["DIT"])
            mag -= header["EXTINCT"] * (airmass - 1)
            mag -= header[f"APCOR{vista_aperture}"]
            other_stars = separations[np.arange(len(table)) != index]
            results.append({
                "date_utc": header["DATE-OBS"],
                "filter": header["FILTER"],
                "magnitude_vega": mag,
                "aperture": vista_aperture,
                "flux_error_mag": (2.5 / np.log(10)) * flux_error / flux,
                "zeropoint_error_mag": header["PHOTZPER"],
                "classification_flag": int(row["Classification"]),
                "match_separation_arcsec": separation,
                "nearest_other_catalog_source_arcsec": other_stars.min().arcsec,
                "catalog_product": product["id"],
            })
    return sorted(results, key=lambda row: row["date_utc"])


## Make the charts
def position_text(coordinate):
    return coordinate.to_string("hmsdms", sep=":", precision=2)


def finding_chart(path, destination, center, center_name, band_name, target, offset, magnitude, epoch, field):
    # Put the pixels on a grid in arcseconds so east and north are the same on both surveys.
    half = field / 2
    step = field / chart_pixels
    axis = np.linspace(-half + step / 2, half - step / 2, chart_pixels)
    east, north = np.meshgrid(axis, axis)
    sky = center.spherical_offsets_by(east * u.arcsec, north * u.arcsec)
    with fits.open(path) as hdus:
        item = next(hdu for hdu in hdus if hdu.data is not None)
        wcs = WCS(item.header, naxis=2).celestial
        x, y = wcs.world_to_pixel(sky)
        values = map_coordinates(item.data.astype(float), [y, x], order=1, cval=np.nan)

    # The stretch makes faint sources visible while keeping the bright stars in the frame.
    low, high = np.nanpercentile(values, [28, 99.65])
    scaled = np.clip((values - low) / (high - low), 0, 1)
    display = np.arcsinh(10 * scaled) / np.arcsinh(10)
    fig, ax = plt.subplots(figsize=(7.2, 7.9))
    fig.subplots_adjust(left=0.065, right=0.935, bottom=0.096, top=0.884)
    fig.text(0.065, 0.958, f"SPICY 3705  |  {center_name}", fontsize=18, weight="bold", va="top")
    fig.text(0.065, 0.916, f"{band_name}  ·  {field}″ × {field}″  ·  ICRS {position_text(center)}",
             fontsize=10, color="#374151", va="top")
    ax.imshow(display, extent=(-half, half, -half, half), origin="lower", cmap="gray_r", vmin=0, vmax=1)
    ax.set(xlim=(half, -half), ylim=(-half, half), xticks=[], yticks=[])
    halo = [path_effects.withStroke(linewidth=2.6, foreground="white")]  # keep labels readable over stars
    for point, label, color, ring in (
        (target, "Target", "#005971", 2.9),
        (offset, f"Offset star (G {magnitude:.1f})", "#902e27", 3.4),
    ):
        de, dn = center.spherical_offsets_to(point)
        px, py = de.arcsec, dn.arcsec
        if abs(px) >= half or abs(py) >= half:
            continue
        circle = Circle((px, py), ring, fill=False, color=color, linewidth=1.6, path_effects=halo)
        ax.add_patch(circle)
        # Use the interior side of the ring for the label near the edges.
        right = px >= -half / 3
        ax.annotate(label, (px, py), xytext=(15 if right else -15, 10), textcoords="offset points",
                    ha="left" if right else "right", va="center", color=color,
                    weight="bold", fontsize=10, path_effects=halo)

    # The plot uses increasing east offset toward the left.
    origin = (half - 13, -half + 12)
    for label, end in (("N", (origin[0], origin[1] + 11)), ("E", (origin[0] + 9, origin[1]))):
        arrow = ax.annotate("", xy=end, xytext=origin, arrowprops={"arrowstyle": "->", "lw": 1.35})
        arrow.arrow_patch.set_path_effects(halo)
        dx, dy = (0, 3) if label == "N" else (2.4, 0)
        ax.text(end[0] + dx, end[1] + dy, label, ha="center", va="center", fontsize=9, path_effects=halo)
    scale_y = -half + 8
    scale_right = -half + 6
    ax.plot([scale_right, scale_right + 20], [scale_y, scale_y], color="black", lw=1.6, path_effects=halo)
    ax.text(scale_right + 10, scale_y + 2, "20″", ha="center", va="bottom", fontsize=9, path_effects=halo)
    fig.text(0.065, 0.059, f"Target {position_text(target)}   ·   2MASS J09095512-4839451",
             fontsize=9, color="#005971")
    fig.text(0.065, 0.033, f"Offset Gaia DR3 {OFFSET_ID}   ·   position at {epoch.isot[:10]}",
             fontsize=9, color="#902e27")
    fig.savefig(destination, dpi=165, facecolor="white")
    plt.close(fig)


## Save the finder charts and the target and offset star coordinates
def make_finder_charts(directory, epoch_date):
    epoch = Time(epoch_date, scale="utc")
    target, offset, reference = catalog_positions(directory, epoch)
    data = {
        "crossmatch_center": {"ra_deg": RA, "dec_deg": DEC, "catalog": "2MASS J09095512-4839451"},
        "acquisition_geometry": reference,
        "vista_vvvx_photometry": vista_photometry(directory),
    }
    write_json(directory / "observing_field.json", data)
    # X-shooter needs a 2 arcmin optical chart for each pointing. The infrared chart shows the counterpart.
    charts = (
        ("decaps2_z_finding_cutout.fits", "finder_target_z.jpg", target, "Target field", "DECaPS2 z", 120),
        ("decaps2_z_offset_cutout.fits", "finder_offset_z.jpg", offset, "Offset star field", "DECaPS2 z", 120),
        (KS_IMAGE, "finder_target_ks.png", target, "Near-infrared counterpart",
         "VISTA VVVX Ks · 2019-04-27 UTC", 96),
    )
    for image, filename, center, center_name, band_name, field in charts:
        finding_chart(directory / image, directory / filename, center, center_name, band_name, target,
                      offset, reference["offset_star_gaia_g"], epoch, field)
    print("Target", position_text(target), "offset star", position_text(offset))
    print("Target to offset star (east, north, arcsec)", reference["target_to_offset_east_arcsec"],
          reference["target_to_offset_north_arcsec"])


## Run the image checks or make the finder charts
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Check the brightening in images or make the SPICY 3705 finder charts.")
    parser.add_argument("action", nargs="?", default="check", choices=("check", "finder"))
    parser.add_argument("--directory", type=Path, help="Folder with the image inputs")
    parser.add_argument("--catalog-search", type=Path, help="Use the NEOWISE search results to include the two extra leads")
    parser.add_argument("--epoch", default=acquisition_date, help="Proposed acquisition date in UTC for the finder charts")
    args = parser.parse_args()

    if args.action == "finder":
        make_finder_charts(args.directory or observing_dir, args.epoch)
    else:
        check_images(args.directory or validation_dir, args.catalog_search)
