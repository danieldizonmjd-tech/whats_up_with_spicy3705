## Find brightenings in the saved NEOWISE and ZTF light curves.

import argparse
import csv
import json
import math
import re
from bisect import bisect_left
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from datetime import datetime, timedelta
from pathlib import Path
from statistics import median

## Files and settings
root = Path(__file__).resolve().parents[1]
data_dir = root / "data"
if not data_dir.is_dir():
    data_dir = root / "scripts/data"  # Desktop copy
pilot_dir = data_dir / "pilot"
MJD_EPOCH = datetime(1858, 11, 17)  # day zero of Modified Julian Date
MAX_VISIT_GAP_DAYS = 250  # long gaps cannot bracket the same rise
PRIOR_BASELINE_DAYS = 1000  # look back this many days for earlier bright visits
visit_split_days = 30  # exposures closer than this belong to the same visit
max_magerr = 0.2
plot_workers = 4
min_scatter = 0.03  # mag, keeps a quiet visit from looking perfectly measured
min_w1_gain = 0.5  # mag
min_w2_gain = 1.0  # mag
rise_sigma = 5  # multiple of the combined visit or window scatter
ztf_windows_days = (14, 30, 90)  # length on each side of a possible rise
min_ztf_gain = 1.0  # mag


## Read and save the survey data
def write_json(path, content):
    path.write_text(json.dumps(content, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def read_ipac(path):
    lines = path.read_text(encoding="ascii").splitlines()
    header = next((index for index, line in enumerate(lines) if line.startswith("|")), None)
    if header is None or not all(line.startswith("|") for line in lines[header : header + 4]):
        raise ValueError(f"{path}: missing IPAC table header")
    # The bars give the bounds of each fixed-width column.
    names = lines[header]
    bars = [i for i, char in enumerate(names) if char == "|"]
    fields = {names[a + 1:b].strip(): slice(a + 1, b) for a, b in zip(bars, bars[1:])}
    rows = [{name: line[span].strip() for name, span in fields.items()}
            for line in lines[header + 4:] if line.strip()]
    # Reject truncated downloads using the row count in the header.
    count = re.search(r"RowsRetrieved\s*=\s*(\d+)", "\n".join(lines[:header]))
    if not count or int(count[1]) != len(rows):
        raise ValueError(f"{path}: archive row count differs from parsed row count")
    return rows


def robust_level(magnitudes, errors):
    center = median(magnitudes)
    mad = median(abs(value - center) for value in magnitudes)
    scatter = 1.4826 * mad  # converts median absolute deviation to a sigma-like scale
    return center, max(min_scatter, median(errors), scatter)


## Combine good NEOWISE exposures into visits
def wise_visits(rows):
    frame_counts = Counter((row["scan_id"], row["frame_num"]) for row in rows)
    exposures = []
    for row in rows:
        try:
            # Use a single, unblended catalog detection from a good frame.
            if frame_counts[row["scan_id"], row["frame_num"]] != 1:
                continue
            if not all(float(row[key]) > 0 for key in ("qual_frame", "qi_fact", "saa_sep")):
                continue
            if row["nb"] != "1" or row["na"] != "0":
                continue
            # These flags catch artifacts, moon contamination and saturation in either band.
            if row["cc_flags"][:2] != "00" or row["moon_masked"] != "00":
                continue
            if not all(0 <= float(row[key]) <= 0.01 for key in ("w1sat", "w2sat")):
                continue
            mjd = float(row["mjd"])
            w1, w1err = float(row["w1mpro"]), float(row["w1sigmpro"])
            w2, w2err = float(row["w2mpro"]), float(row["w2sigmpro"])
        except ValueError:
            continue
        if all(map(math.isfinite, (mjd, w1, w2))) and 0 < w1err <= max_magerr and 0 < w2err <= max_magerr:
            exposures.append((mjd, w1, w1err, w2, w2err))

    groups = []
    for exposure in sorted(exposures):
        if not groups or exposure[0] - groups[-1][-1][0] > visit_split_days:
            groups.append([])
        groups[-1].append(exposure)
    visits = []
    for group in groups:
        if len(group) < 3:
            continue
        mjds, w1s, w1errs, w2s, w2errs = zip(*group)
        w1, w1_scale = robust_level(w1s, w1errs)
        w2, w2_scale = robust_level(w2s, w2errs)
        visits.append({
            "mjd": median(mjds),
            "w1": w1,
            "w2": w2,
            "w1_scale": w1_scale,
            "w2_scale": w2_scale,
            "exposures": len(group),
        })
    return visits, len(exposures)


## Check for a rise between two visits
def wise_gain(before, after):
    # Smaller magnitudes are brighter. Require the minimum gain and five times the scatter in both bands.
    w1 = before["w1"] - after["w1"]
    w2 = before["w2"] - after["w2"]
    w1_noise = math.hypot(before["w1_scale"], after["w1_scale"])
    w2_noise = math.hypot(before["w2_scale"], after["w2_scale"])
    if w1 >= max(min_w1_gain, rise_sigma * w1_noise) and w2 >= max(min_w2_gain, rise_sigma * w2_noise):
        return w1, w2


def wise_events(visits):
    for i, (before, after) in enumerate(zip(visits, visits[1:])):
        gap = after["mjd"] - before["mjd"]
        gain = wise_gain(before, after)
        if gap > MAX_VISIT_GAP_DAYS or gain is None:
            continue
        # Did it stay bright on the next usable visit, compared with the earlier baseline?
        history = [visit for visit in visits[:i] if before["mjd"] - visit["mjd"] <= 900]
        next_visit = visits[i + 2] if i + 2 < len(visits) else None
        if next_visit and next_visit["mjd"] - after["mjd"] > MAX_VISIT_GAP_DAYS:
            next_visit = None
        stays_bright = None
        if len(history) >= 3 and next_visit:
            w1_baseline = median(visit["w1"] for visit in history)
            w2_baseline = median(visit["w2"] for visit in history)
            stays_bright = w1_baseline - next_visit["w1"] >= 0.5 and w2_baseline - next_visit["w2"] >= 0.5

        yield {
            "before_mjd": round(before["mjd"], 5),
            "after_mjd": round(after["mjd"], 5),
            "visit_gap_days": round(gap, 2),
            "w1_brightening_mag": round(gain[0], 3),
            "w2_brightening_mag": round(gain[1], 3),
            "w1_before_mag": round(before["w1"], 4),
            "w1_after_mag": round(after["w1"], 4),
            "w2_before_mag": round(before["w2"], 4),
            "w2_after_mag": round(after["w2"], 4),
            "before_exposures": before["exposures"],
            "after_exposures": after["exposures"],
            "earlier_baseline_visits": len(history),
            "next_mjd": round(next_visit["mjd"], 5) if next_visit else None,
            "bright_at_next_visit": stays_bright,
        }


## Check rises across one or two NEOWISE visit gaps
def two_visit_rises(visits):
    for before, middle, after in zip(visits, visits[1:], visits[2:]):
        if max(middle["mjd"] - before["mjd"], after["mjd"] - middle["mjd"]) > MAX_VISIT_GAP_DAYS:
            continue
        # Both bands should get brighter at each step.
        first_step = min(before["w1"] - middle["w1"], before["w2"] - middle["w2"])
        second_step = min(middle["w1"] - after["w1"], middle["w2"] - after["w2"])
        if min(first_step, second_step) < 0.10:
            continue
        if wise_gain(before, after) is not None:
            yield before["mjd"], after["mjd"]


def infrared_events(visits):
    result = []
    one_step = ((e["before_mjd"], e["after_mjd"]) for e in wise_events(visits))
    for kind, events in (("one_step", one_step), ("two_steps", two_visit_rises(visits))):
        for start, end in events:
            before = min(visits, key=lambda v: abs(v["mjd"] - start))
            after = min(visits, key=lambda v: abs(v["mjd"] - end))
            earlier = [v for v in visits if 0 < before["mjd"] - v["mjd"] <= PRIOR_BASELINE_DAYS]

            # A recovery from a dip can pass the rise rule. Compare with the brightest earlier visit.
            w1_above_earlier_peak = None
            w2_above_earlier_peak = None
            outside_envelope = False
            if earlier:
                gain1 = min(v["w1"] for v in earlier) - after["w1"]
                gain2 = min(v["w2"] for v in earlier) - after["w2"]
                w1_above_earlier_peak = round(gain1, 3)
                w2_above_earlier_peak = round(gain2, 3)
                outside_envelope = len(earlier) >= 3 and gain2 >= 0.40 and gain1 >= 0.25
            result.append({
                "rule": kind,
                "before_mjd": round(before["mjd"], 5),
                "after_mjd": round(after["mjd"], 5),
                "w1_gain_mag": round(before["w1"] - after["w1"], 3),
                "w2_gain_mag": round(before["w2"] - after["w2"], 3),
                "earlier_visits": len(earlier),
                "w1_above_earlier_peak_mag": w1_above_earlier_peak,
                "w2_above_earlier_peak_mag": w2_above_earlier_peak,
                "outside_earlier_envelope": outside_envelope,
                "w2_before_mag": round(before["w2"], 4),
                "w2_after_mag": round(after["w2"], 4),
            })
    return result


## Read ZTF and group the good measurements by object and filter
def read_ztf(path):
    series, counts = defaultdict(list), Counter()
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.DictReader(stream)
        required = {"oid", "filtercode", "mjd", "mag", "magerr", "catflags"}
        if not required.issubset(reader.fieldnames or ()):
            raise ValueError(f"{path}: missing ZTF photometry columns")
        for row in reader:
            oid = row["oid"]
            counts[oid] += 1  # count rejected measurements in the raw total
            try:
                if int(row["catflags"]) != 0:
                    continue
                mjd, mag, magerr = float(row["mjd"]), float(row["mag"]), float(row["magerr"])
                if all(map(math.isfinite, (mjd, mag))) and 0 < magerr <= max_magerr:
                    series[oid, row["filtercode"]].append({"mjd": mjd, "mag": mag, "magerr": magerr})
            except (TypeError, ValueError):
                continue
    return series, counts


## Compare the magnitudes of the nights on either side of a possible rise
def optical_windows(points):
    for window in optical_window_evaluations(points):
        if window["event"] is not None:
            yield window["event"]


def optical_window_evaluations(points):
    groups = defaultdict(list)
    for point in points:
        groups[math.floor(point["mjd"])].append(point)
    days = sorted(groups)
    levels, scales = [], []
    # Count a night once even if ZTF took several exposures that night.
    for day in days:
        mag, scale = robust_level(
            [point["mag"] for point in groups[day]], [point["magerr"] for point in groups[day]]
        )
        levels.append(mag)
        scales.append(scale)

    # Slide the split through the light curve. Save the strongest change at each window length.
    for span in ztf_windows_days:
        best = None
        eligible_splits = 0
        for index, day in enumerate(days):
            start = bisect_left(days, day - span)
            stop = bisect_left(days, day + span)
            nights_before = index - start
            nights_after = stop - index
            if nights_before < 3 or nights_after < 3:
                continue
            if day - days[index - 1] > min(45, span):
                continue
            eligible_splits += 1
            old, old_scale = robust_level(levels[start:index], scales[start:index])
            new, new_scale = robust_level(levels[index:stop], scales[index:stop])
            gain = old - new
            threshold = max(min_ztf_gain, rise_sigma * math.hypot(old_scale, new_scale))
            if gain >= threshold and (best is None or gain > best[0]):
                best = (gain, day, nights_before, nights_after)
        event = None
        if best is not None:
            gain, day, n_before, n_after = best
            event = {
                "window_days_per_side": span,
                "split_mjd": day,
                "brightening_mag": round(gain, 3),
                "nights_before": n_before,
                "nights_after": n_after,
            }
        yield {"window_days_per_side": span, "eligible_splits": eligible_splits, "event": event}


## Run the checks for each saved light curve
def screen(directory):
    results = {}
    for path in sorted((directory / "neowise").glob("*.tbl")):
        rows = read_ipac(path)
        visits, clean_count = wise_visits(rows)
        results[path.stem] = {"neowise": {
            "raw_exposures": len(rows), "clean_exposures": clean_count,
            "visits": len(visits), "events": list(wise_events(visits)),
        }}
    for path in sorted((directory / "ztf").glob("*.csv")):
        series, counts = read_ztf(path)
        band_results = []
        for (oid, band), points in sorted(series.items()):
            nights = {math.floor(point["mjd"]) for point in points}
            band_results.append({
                "oid": oid,
                "filter": band,
                "nights": len(nights),
                "events": list(optical_windows(points)),
            })
        results.setdefault(path.stem, {})["ztf"] = {
            "raw_detections": sum(counts.values()),
            "clean_detections": sum(map(len, series.values())),
            "series": band_results,
        }
    if not results:
        raise ValueError(f"{directory}: no NEOWISE or ZTF photometry tables found")
    return results


## Plot the known 2020 brightening
def plot_spicy_102591(directory, output):
    import matplotlib
    matplotlib.use("Agg")  # save the plot to a file
    import matplotlib.pyplot as plt
    from matplotlib.dates import DateFormatter, MonthLocator, YearLocator

    source = "J192540.64+150746.0"
    visits, _ = wise_visits(read_ipac(directory / "neowise" / f"{source}.tbl"))
    optical, _ = read_ztf(directory / "ztf" / f"{source}.csv")
    band_specs = [
        ("ZTF g", "#397949", "o", optical["540115100028497", "zg"]),
        ("ZTF r", "#a23431", "o", optical["540215100013926", "zr"]),
    ]
    for band, color, marker in (("w1", "#3966a3", "s"), ("w2", "#9a570b", "D")):
        points = [{"mjd": v["mjd"], "mag": v[band], "magerr": v[f"{band}_scale"]} for v in visits]
        band_specs.append((f"NEOWISE {band.upper()}", color, marker, points))

    fig, (full, zoom) = plt.subplots(2, 1, figsize=(9, 7), layout="constrained")
    fig.suptitle("SPICY 102591 brightening in 2020", fontsize=17)
    full.set_title(f"{source}  |  Full light curve", loc="left", fontsize=11)
    zoom.set_title("2020 optical rise", loc="left", fontsize=11)
    for axis in (full, zoom):
        axis.grid(axis="y", alpha=0.18)
        axis.spines[["top", "right"]].set_visible(False)
        axis.axhline(0, color="#5d6269", linewidth=0.8, alpha=0.75)
        axis.set_ylabel("Change from baseline (mag)")
        axis.invert_yaxis()
    # Mark the two ZTF visits that bracket the optical rise.
    rise_start = MJD_EPOCH + timedelta(days=58997.4427)
    rise_end = MJD_EPOCH + timedelta(days=59025.3738)
    zoom.axvspan(rise_start, rise_end, facecolor="#d9dce0", alpha=0.6, zorder=0)
    for label, color, marker, points in band_specs:
        baseline = median(p["mag"] for p in points if 58200 <= p["mjd"] < 58700)
        optical_band = label.startswith("ZTF")
        zoom_points = [p for p in points if 58900 <= p["mjd"] <= 59200]
        for axis, selected in ((full, points), (zoom, zoom_points)):
            dates = [MJD_EPOCH + timedelta(days=p["mjd"]) for p in selected]
            mags = [p["mag"] - baseline for p in selected]
            errors = [p["magerr"] for p in selected]
            axis.errorbar(dates, mags, yerr=errors, fmt=marker, color=color, linewidth=0.6,
                          markersize=2.4 if optical_band else 5,
                          alpha=0.55 if optical_band else 0.95, label=label)
    full.xaxis.set_major_locator(YearLocator(2))
    full.xaxis.set_major_formatter(DateFormatter("%Y"))
    full.legend(loc="upper left", ncol=2, frameon=False)
    zoom.set_xlim(MJD_EPOCH + timedelta(days=58900), MJD_EPOCH + timedelta(days=59200))
    zoom.xaxis.set_major_locator(MonthLocator(interval=2))
    zoom.xaxis.set_major_formatter(DateFormatter("%b %Y"))
    zoom.set_xlabel("Observation date (UTC)")
    zoom.text(0.97, 0.94, "May 28 to June 25\n2.46 mag brighter in ZTF r",
              transform=zoom.transAxes, ha="right", va="top", fontsize=9)
    fig.savefig(output, dpi=180)
    plt.close(fig)


## Plot one light curve per source and band
def save_light_curve(output, survey, source, band, points, samples, table, ylabel,
                     event=None, oid="", timescale="UTC", title=None):
    import matplotlib.pyplot as plt
    from matplotlib.dates import AutoDateLocator, ConciseDateFormatter, MONTHLY
    from matplotlib.ticker import AutoMinorLocator

    points = sorted(points)
    dates = [MJD_EPOCH + timedelta(days=p[0]) for p in points]
    values = [p[1] for p in points]
    errors = None if points[0][2] is None else [p[2] for p in points]

    folder = output / survey / source
    folder.mkdir(parents=True, exist_ok=True)
    file = folder / (f"{band}_{oid}.png" if oid else f"{band}.png")
    label = title or f"{source.replace('SPICY', 'SPICY ')}  {survey} {band}"
    if oid:
        label += f"  ({oid})"

    fig, ax = plt.subplots(figsize=(6.5, 3))
    ax.errorbar(dates, values, yerr=errors, fmt="o", color="black", ms=2.8, elinewidth=0.6)
    if event:
        # Use the endpoints chosen by the catalog screen, at their measured dates.
        indices = [min(range(len(points)), key=lambda i: abs(points[i][0] - event[key]))
                   for key in ("before_mjd", "after_mjd")]
        ax.plot([dates[i] for i in indices], [values[i] for i in indices],
                "o", mfc="none", mec="#b2182b", ms=6)
        # A positive magnitude gain means the second visit was brighter.
        gain = values[indices[0]] - values[indices[1]]
        label += f"  ({gain:+.2f} mag)"
    ax.set_title(label, fontsize=10, loc="left")

    # Magnitudes decrease as a source brightens. Leave gaps between visits visible.
    if ylabel.endswith("(mag)"):
        ax.invert_yaxis()
    if dates[0] == dates[-1]:
        ax.set_xlim(dates[0] - timedelta(days=2), dates[0] + timedelta(days=2))
        ax.text(0.02, 0.06, "One epoch", transform=ax.transAxes, fontsize=8)
    locator = AutoDateLocator(minticks=3, maxticks=6)
    # A quarterly locator can need eight ticks on a two-year light curve.
    locator.maxticks[MONTHLY] = 8
    ax.xaxis.set_major_locator(locator)
    ax.xaxis.set_major_formatter(ConciseDateFormatter(locator))
    ax.yaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", top=True, right=True)
    ax.set(xlabel=f"Observation date ({timescale})", ylabel=ylabel)
    fig.tight_layout()
    fig.savefig(file, dpi=300)
    plt.close(fig)

    return {
        "survey": survey, "source": source, "band": band, "object_id": oid,
        "measurements": len(points), "input_points": samples,
        "first_mjd": points[0][0], "last_mjd": points[-1][0], "timescale": timescale,
        "input": table, "plot": file.relative_to(output).as_posix(),
    }


## Read the bulk archive and the extra pilot and validation tables
def catalog_visits(search, catalog):
    from catalog_search import batch_matches

    targets = catalog["results"]
    for batch in catalog["batches"]:
        if batch["status"] != "ok":
            raise ValueError("The catalog plots need the complete NEOWISE search")
        size = batch["targets"]
        group, targets = targets[:size], targets[size:]
        table = search / batch["file"]
        matches = batch_matches(table, [(r["input_id"], r) for r in group])
        for row in group:
            visits, _ = wise_visits(matches.get(row["input_id"], []))
            if len(visits) != row["visits"]:
                raise ValueError(f"Visit count differs from the saved search for {row['name']}")
            if visits:
                yield row["name"], visits, table


def ztf_light_curves(data, folders):
    directory = data / "catalog_search/ztf_dr24"
    results = json.loads((directory / "optical_results.json").read_text(encoding="utf-8"))
    downloads = json.loads((directory / "light_curve_downloads.json").read_text(encoding="utf-8"))
    # Keep each object ID separate because nearby optical sources can share a cone.
    names = {(s["oid"], s["band"]): row["name"] for row in results["results"]
             for s in row["series"] if s["status"] == "ok"}
    saved = set()
    for batch in downloads:
        if batch["status"] not in ("ok", "partial"):
            continue
        table = directory / batch["file"]
        series, _ = read_ztf(table)
        for (oid, band), points in sorted(series.items()):
            if (oid, band) in names and (oid, band) not in saved:
                saved.add((oid, band))
                yield names[oid, band], oid, band, points, table
    if saved != names.keys():
        raise ValueError("The ZTF input files differ from the saved search")

    for folder in folders:
        for table in sorted((folder / "ztf").glob("*.csv")):
            series, _ = read_ztf(table)
            for (oid, band), points in sorted(series.items()):
                if band in ("zg", "zr") and (oid, band) not in saved:
                    saved.add((oid, band))
                    yield table.stem, oid, band, points, table


## Keep SPHEREx comparisons at matched wavelengths
def spherex_light_curves(followup):
    seen = set()
    for file in (followup / "spectroscopy/spherex_spectral_checks.json", followup / "spherex_photometry.json"):
        result = json.loads(file.read_text(encoding="utf-8"))
        points = {p["file"]: p for p in result["points"]}
        if "wavelength_pairs" in result:
            pairs = [(p["earlier"], p["later"]) for group in result["wavelength_pairs"].values() for p in group]
        else:
            pairs = [tuple(p["files"]) for p in result["may_15_to_19_rebrightening"]]
            pairs.extend(tuple(p["files"]) for row in result["simultaneous_fade"] for p in row["bands"])
        for before, after in pairs:
            if (before, after) in seen:
                continue
            seen.add((before, after))
            epochs = [points[name] for name in (before, after)]
            wavelength = sum(p["wavelength_um"] for p in epochs) / 2
            curve = [(p["mjd_utc"], p["sources"]["SPICY 3705"]["mjy"],
                      p["sources"]["SPICY 3705"]["error_mjy"]) for p in epochs]
            start, end = (MJD_EPOCH + timedelta(days=p[0]) for p in curve)
            band = f"{wavelength:.4f}um_{start:%Y%m%d}_{end:%Y%m%d}"
            title = f"{wavelength:.4f} µm, {start:%Y-%m-%d} to {end:%Y-%m-%d}"
            yield band, curve, file, title


## Get the individual series in the order we want to plot them
def light_curve_jobs(data):
    search = data / "catalog_search"
    catalog = json.loads((search / "catalog_ir_results.json").read_text(encoding="utf-8"))
    review = json.loads((search / "candidate_review.json").read_text(encoding="utf-8"))
    events = {r["name"]: r["ranked_event"] for r in review["flagged_sources"]}
    names = {
        "J090955.14-483944.9": "SPICY3705",
        "J101215.34-572750.8": "SPICY5667",
        "J192453.23+134830.6": "SPICY102351",
        "J193635.15+215326.5": "SPICY105048",
        "J192540.64+150746.0": "Gaia20eae",
    }
    folders = (data / "pilot", data / "validation")
    followup = data / "validation/spicy3705_followup"
    def plot(survey, name, band, points, samples, table, ylabel="Magnitude (mag)", **settings):
        return dict(survey=survey, source=names.get(name, name), band=band, points=points,
                    samples=samples, table=table.relative_to(data).as_posix(), ylabel=ylabel, **settings)

    def plot_wise(name, visits, table, event=None):
        for band in ("W1", "W2"):
            key = band.lower()
            points = [(v["mjd"], v[key], v[f"{key}_scale"]) for v in visits]
            yield plot("NEOWISE", name, band, points, sum(v["exposures"] for v in visits),
                       table, ylabel="Vega magnitude (mag)", event=event)

    # Read the saved follow-up measurements before scanning the bulk archive.
    table = followup / "vvvx/SPICY_3705_VVVX_nightly_summary.csv"
    with table.open(newline="", encoding="utf-8-sig") as stream:
        nights = list(csv.DictReader(stream))
    for band in ("J", "H", "Ks"):
        points = [((datetime.fromisoformat(r["night"]) - MJD_EPOCH).total_seconds() / 86400,
                   float(r["mag_no_aircorr"]), float(r["magerr"])) for r in nights if r["band"] == band]
        if points:
            yield plot("VVVX", "SPICY3705", band, points, len(points), table,
                       ylabel="Vega magnitude (mag)", title=f"SPICY 3705  VVVX {band} (no airmass correction)")

    for band, points, table, title in spherex_light_curves(followup):
        yield plot("SPHEREx", "SPICY3705", band, points, len(points), table, ylabel="Flux density (mJy)",
                   title=f"SPICY 3705  SPHEREx {title}")

    table = data / "validation/references/gaia20eae_lightcurve.csv"
    with table.open(encoding="ascii", newline="") as stream:
        stream.readline()  # the first line is the source name
        points = [(float(r["JD(TCB)"]) - 2400000.5, float(r["averagemag"]), None)
                  for r in csv.DictReader(stream) if r["averagemag"] not in {"null", "untrusted"}]
    if points:
        yield plot("Gaia", "Gaia20eae", "G", points, len(points), table, timescale="TCB")

    saved_names = set()
    for name, visits, table in catalog_visits(search, catalog):
        yield from plot_wise(name, visits, table, events.get(name))
        saved_names.add(name)
    for folder in folders:
        for table in sorted((folder / "neowise").glob("*.tbl")):
            if table.stem in saved_names:
                continue
            visits, _ = wise_visits(read_ipac(table))
            if visits:
                yield from plot_wise(table.stem, visits, table)
                saved_names.add(table.stem)

    for name, oid, band, points, table in ztf_light_curves(data, folders):
        measurements = [(p["mjd"], p["mag"], p["magerr"]) for p in points]
        yield plot("ZTF", name, band[-1], measurements, len(points), table, oid=oid)


## Save the plots and one index
def render_curve(output, job):
    return save_light_curve(output, **job)


def plot_followup(data, output, workers):
    from functools import partial
    from itertools import islice
    import matplotlib
    matplotlib.use("Agg")

    output.mkdir(parents=True, exist_ok=True)
    jobs = iter(light_curve_jobs(data))
    summary = []
    # Limit how many full light curves are sent to the workers at once.
    with ProcessPoolExecutor(max_workers=workers, initializer=matplotlib.use, initargs=("Agg",)) as pool:
        render = partial(render_curve, output)
        while batch := list(islice(jobs, 400)):
            summary.extend(pool.map(render, batch, chunksize=10))
            print(f"Saved {len(summary):,} light curves", flush=True)

    with (output / "summary.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(sorted(summary, key=lambda r: r["plot"]))
    print(f"Saved {len(summary):,} individual plots in {output}", flush=True)


## Run from the command line
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Screen the pilot or plot the saved light curves.")
    parser.add_argument("--input", type=Path, default=pilot_dir)
    outputs = parser.add_mutually_exclusive_group()
    outputs.add_argument("--out", type=Path, help="Write the screening results as JSON")
    outputs.add_argument("--figures", type=Path, metavar="FOLDER", help="Save individual curves from the archive beside --input")
    parser.add_argument("--plot-workers", type=int, default=plot_workers, help="Processes for --figures")
    parser.add_argument("--plot", type=Path, help="Save the SPICY 102591 figure (requires Matplotlib)")
    args = parser.parse_args()
    if args.figures:
        if args.plot:
            parser.error("--figures and --plot must be run separately")
        if args.plot_workers < 1:
            parser.error("--plot-workers must be positive")
        plot_followup(args.input.parent, args.figures, args.plot_workers)
        raise SystemExit(0)
    result = screen(args.input)
    if args.out:
        write_json(args.out, result)
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
    if args.plot:
        plot_spicy_102591(args.input, args.plot)
