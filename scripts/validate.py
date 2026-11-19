## Check the brightening rules against real light curves and fake rises and dips.

import argparse
import hashlib
import json
import math
import random
import time
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timedelta
from functools import partial
from itertools import pairwise
from pathlib import Path
from statistics import median_high, quantiles
from urllib.error import HTTPError, URLError
from urllib.parse import urlencode
from urllib.request import urlopen

from catalog_search import (
    NEOWISE, WISE_FIELDS, ZTF, batch_matches, catalogs, match_radius_arcsec, nearest_matches,
    raw_dir, read_alert_index, read_references, target_row,
)
from lightcurves import (
    MAX_VISIT_GAP_DAYS, MJD_EPOCH, data_dir, infrared_events, optical_windows,
    pilot_dir, read_ipac, read_ztf, wise_visits, write_json,
)

## Files and settings
root = Path(__file__).resolve().parents[1]
validation_dir = root / "data/validation"
simulation_seed = 102592
release_cutoff = datetime(2022, 12, 14)  # UTC, the first day after the published coverage
release_end = datetime(2024, 8, 2)  # exclusive, after the last NEOWISE visit on August 1
placebo_cutoff = datetime(2020, 12, 14)
placebo_end = placebo_cutoff + (release_end - release_cutoff)
min_block_gap_days = 90
min_history_blocks = 6
spicy_3705 = "J090955.14-483944.9"
null_trials = 20_000
null_seed = 3705
null_timescales_days = (180, 365, 730)
null_tail_df = 5
ir_repeats = 40
ztf_repeats = 16
ir_amplitudes = (0.75, 1.25, 2.0)  # mag
ir_rise_hold_days = ((14, 90), (90, 250), (300, 450))
ztf_amplitudes = (1.25, 2.0, 3.0)  # mag
ztf_rise_hold_days = ((7, 14), (30, 90), (90, 150))
SEED = 102591  # use the same random picks every time
shared_gaia_ids = {"2067370761198194432", "2068911864187660544"}
CONTROL_REFERENCES = {
    "Gaia17bpi": "https://arxiv.org/abs/1812.06640",
    "Gaia18dvy": "https://arxiv.org/abs/2005.11537",
    "Gaia19ajj": "https://arxiv.org/abs/1910.05790",
    "Gaia20eae": "https://arxiv.org/abs/2112.04140",
    "Gaia21bty": "https://arxiv.org/abs/2307.08802",
}


## Choose a fixed sample of variables, quiet sources and known outbursts
def select_sample(raw, pilot, alerts_file):
    rng = random.Random(SEED)
    ir, lamost = catalogs(raw)
    used = {p.stem for p in (pilot / "neowise").glob("*.tbl")}
    # Include the catalogs' two known overlaps once, in the earlier pilot.
    lamost = [t for t in lamost if t["gaia_id"] not in shared_gaia_ids]

    def sample(pool, n, label):
        pool = [t for t in pool if t["name"] not in used]
        picked = rng.sample(sorted(pool, key=lambda t: t["name"]), n)
        used.update(target["name"] for target in picked)
        return [target | {"stratum": label} for target in picked]

    targets = []
    for label in ("Burst", "Irregular", "Curved", "Linear"):
        targets.extend(sample(
            [t for t in ir if t["ir_label"] == label and t["w2_range"] >= 1],
            8, f"ir_high_amplitude_{label.lower()}",
        ))
    targets.extend(sample(
        [t for t in ir if t["ir_label"] == "Burst" and t["w2_range"] < 1], 8, "ir_lower_amplitude_burst",
    ))
    targets.extend(sample(
        [t for t in ir if t["ir_label"] == "NV" and t["w2_range"] <= 0.25 and 8 <= t["w2_median"] <= 13],
        8, "ir_low_variability_comparison",
    ))
    targets.extend(sample(
        [t for t in ir if t["ir_label"] in {"Drop", "Periodic"} and t["w2_range"] >= 0.75],
        8, "ir_dip_or_periodic_comparison",
    ))
    for label, n in (("lamost_starred", 10), ("lamost_unflagged", 10), ("lamost_lpv", 4)):
        targets.extend(sample([t for t in lamost if t["stratum"] == label], n, label))

    for alert in read_alert_index(alerts_file):
        if alert["name"] in CONTROL_REFERENCES:
            if alert["name"] == "Gaia20eae":
                name, ra, dec = "J192540.64+150746.0", 291.419208, 15.129584
            else:
                name, ra, dec = alert["name"], alert["ra"], alert["dec"]
            targets.append(target_row(
                name=name, ra=ra, dec=dec, stratum="published_outburst_control",
                catalog="gaia_alerts", reference=CONTROL_REFERENCES[alert["name"]],
            ))
    if len(targets) != 85 or len({t["name"] for t in targets}) != len(targets):
        raise ValueError("Unexpected target count or duplicate identifiers")
    return targets


## Get the photometry and check the saved table
def survey_url(target, survey):
    position = f"{target['ra']:.8f} {target['dec']:.8f}"
    if survey == "neowise":
        params = dict(
            catalog="neowiser_p1bs_psd", spatial="Cone", objstr=position,
            radius=match_radius_arcsec, radunits="arcsec", selcols=WISE_FIELDS, outfmt=1,
        )
        return NEOWISE + "?" + urlencode(params)
    radius_deg = match_radius_arcsec / 3600  # ZTF takes a radius in degrees
    params = dict(CIRCLE=f"{position} {radius_deg:.13f}", BANDNAME="g,r", FORMAT="CSV")
    return ZTF + "?" + urlencode(params)


def rows_in_file(path, survey):
    if survey == "neowise":
        return len(read_ipac(path))
    _, counts = read_ztf(path)
    return sum(counts.values())


def download(target, survey, out, pilot):
    suffix = ".tbl" if survey == "neowise" else ".csv"
    name = target["name"]
    relative = Path(survey) / (name + suffix)
    url = survey_url(target, survey)
    record = {"target": name, "survey": survey, "url": url}
    path = out / relative
    origin = "validation"
    if name == "J192540.64+150746.0":
        path = pilot / relative
        origin = "pilot"

    # Zero rows is a valid archive result. None means we still need the file.
    n = None
    if path.is_file():
        try:
            n = rows_in_file(path, survey)
        except (UnicodeError, ValueError, KeyError):
            if origin == "pilot":
                raise

    if n is None:
        # Save to a temporary file until we can read the whole table.
        temp = path.with_suffix(".partial")
        for attempt in range(2):
            try:
                with urlopen(url, timeout=12) as response:
                    payload = response.read(5_000_001)
                if not payload or len(payload) > 5_000_000:
                    raise ValueError("empty or oversized response")
                temp.write_bytes(payload)
                n = rows_in_file(temp, survey)
                temp.replace(path)
                break
            except (HTTPError, URLError, TimeoutError, UnicodeError, ValueError, KeyError) as error:
                temp.unlink(missing_ok=True)
                if attempt == 1:
                    return {**record, "status": "failed", "error": str(error)[:250]}
                time.sleep(1)

    return {
        **record,
        "status": "ok" if n else "no_rows",
        "rows": n,
        "origin": origin,
        "file": relative.as_posix(),
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
    }


def prepare_sample(directory, raw, pilot, workers, selection_only):
    targets = select_sample(raw, pilot, directory / "references/gaia_science_alerts.csv")
    for survey in ("neowise", "ztf"):
        (directory / survey).mkdir(parents=True, exist_ok=True)
    write_json(directory / "targets.json", {"seed": SEED, "targets": targets})
    if selection_only:
        print("Saved", len(targets), "targets in", directory / "targets.json")
        return

    # Each worker gets one target at a time. The saved tables are read again on a rerun.
    with (directory / "photometry_downloads.jsonl").open("w", encoding="utf-8") as stream:
        for survey in ("neowise", "ztf"):
            get_light_curve = partial(download, survey=survey, out=directory, pilot=pilot)
            with ThreadPoolExecutor(max_workers=workers) as pool:
                for count, entry in enumerate(pool.map(get_light_curve, targets), 1):
                    stream.write(json.dumps(entry) + "\n")
                    stream.flush()
                    if count % 10 == 0 or count == len(targets):
                        print(f"{survey}: {count}/{len(targets)}", flush=True)


def selected_ztf(series):
    chosen = {}
    for (oid, band), points in sorted(series.items()):
        n = len({math.floor(point["mjd"]) for point in points})
        if band not in chosen or n > chosen[band][0]:
            chosen[band] = (n, oid, points)
    return chosen


## Read the validation sample and screen the downloaded photometry
def catalog_screen(directory, pilot):
    manifest = json.loads((directory / "targets.json").read_text(encoding="utf-8"))
    with (directory / "photometry_downloads.jsonl").open(encoding="utf-8") as stream:
        downloads = {(r["target"], r["survey"]): r for r in map(json.loads, stream)}
    alerts, literature = read_references(directory / "references")
    results, lightcurves = [], {}
    for target in manifest["targets"]:
        name = target["name"]
        info = target.copy()
        visits, chosen = [], {}
        for survey in ("neowise", "ztf"):
            record = downloads.get((name, survey), {})
            item = {"download_status": record.get("status", "not_attempted")}
            if record.get("status") in {"ok", "no_rows"}:
                path = (pilot if record["origin"] == "pilot" else directory) / record["file"]
                item["raw_rows"] = record["rows"]
                if survey == "neowise":
                    visits, count = wise_visits(read_ipac(path))
                    item.update({
                        "clean_exposures": count,
                        "visits": len(visits),
                        "events": infrared_events(visits),
                    })
                else:
                    series, _ = read_ztf(path)
                    chosen = selected_ztf(series)
                    item["series"] = [
                        {"band": band, "oid": oid,
                         "nights": len({math.floor(p["mjd"]) for p in points}),
                         "events": list(optical_windows(points))}
                        for (oid, band), points in sorted(series.items())
                    ]
            info[survey] = item
        info["gaia_alerts"] = nearest_matches(target, alerts, 2.0)
        info["literature_matches"] = nearest_matches(target, literature, 3.0)
        results.append(info)
        lightcurves[name] = (visits, chosen)
    return results, lightcurves


## Make fake events using the real observation dates
def inject_event(points, bands, start, rise, hold, amplitude):
    # Change the magnitude linearly up to the given amplitude, then hold it there.
    # A negative brightening amplitude makes a dip.
    injected = []
    for point in points:
        row = point.copy()
        if start <= point["mjd"] < start + rise + hold:
            fraction = min((point["mjd"] - start) / rise, 1.0) if rise else 1.0
            for band in bands:
                row[band] -= amplitude * fraction
        injected.append(row)
    return injected


def wilson(found, trials):
    # 95% binomial interval for the recovery fraction from these injections.
    if trials == 0:
        return None
    p = found / trials
    z = 1.96
    width = z * z / trials
    center = (p + width / 2) / (1 + width)
    half = z * math.sqrt(p * (1 - p) / trials + width / (4 * trials)) / (1 + width)
    return [round(max(0.0, center - half), 4), round(min(1.0, center + half), 4)]


def summarize_cells(cells):
    return [
        {"amplitude_mag": amplitude, "rise_days": rise, "hold_days": hold,
         "injections": counts["trials"], "recovered": counts["recovered"],
         "median_samples_during_event": counts["median_in_event"],
         "injections_with_no_event_samples": counts["unsampled"],
         "fraction": round(counts["recovered"] / counts["trials"], 4),
         "wilson95_mc_only": wilson(counts["recovered"], counts["trials"])}
        for (amplitude, rise, hold), counts in sorted(cells.items())
    ]


def simulate_infrared(templates, rng, n_repeat):
    cells = {"one_step": {}, "one_or_two_steps": {}, "one_or_two_steps_with_prior_envelope": {}}
    dip_flags = Counter()
    trials = len(templates) * n_repeat
    for amplitude in ir_amplitudes:
        for rise, hold in ir_rise_hold_days:
            key = (amplitude, rise, hold)
            recovered = Counter()
            sample_counts = []
            for visits in templates:
                for _ in range(n_repeat):
                    # Leave two years of baseline before the fake infrared rise.
                    start = rng.uniform(visits[0]["mjd"] + 730, visits[-1]["mjd"] - rise - hold)
                    injected = inject_event(visits, ("w1", "w2"), start, rise, hold, amplitude)
                    sample_counts.append(sum(start <= v["mjd"] < start + rise + hold for v in visits))
                    relevant = [
                        event for event in infrared_events(injected)
                        if start < event["after_mjd"] < start + rise + hold
                        and event["before_mjd"] < start + rise
                    ]
                    recovered["one_step"] += any(e["rule"] == "one_step" for e in relevant)
                    recovered["one_or_two_steps"] += bool(relevant)
                    recovered["one_or_two_steps_with_prior_envelope"] += any(
                        e["outside_earlier_envelope"] for e in relevant
                    )
            sampling = {"trials": trials, "median_in_event": median_high(sample_counts),
                        "unsampled": sample_counts.count(0)}
            for method in cells:
                cells[method][key] = {**sampling, "recovered": recovered[method]}

    # Check how often returning from a 250-day dip looks like an outburst.
    for visits in templates:
        for _ in range(n_repeat):
            start = rng.uniform(visits[0]["mjd"] + 730, visits[-1]["mjd"] - 350)
            dipped = inject_event(visits, ("w1", "w2"), start, 0, 250, -2)
            events = [
                e for e in infrared_events(dipped)
                if e["before_mjd"] < start + 250 <= e["after_mjd"] <= start + 500
            ]
            dip_flags["trials"] += 1
            dip_flags["raw_flags"] += bool(events)
            dip_flags["above_prior_envelope_flags"] += any(e["outside_earlier_envelope"] for e in events)
    return {
        "templates": len(templates), "trials_per_template_per_cell": n_repeat,
        "recovery": {method: summarize_cells(data) for method, data in cells.items()},
        "dip_recovery_stress_test": dict(dip_flags),
    }


def simulate_optical(templates, rng, n_repeat):
    cells = {}
    trials = len(templates) * n_repeat
    templates = [sorted(points, key=lambda p: p["mjd"]) for points in templates]
    for amplitude in ztf_amplitudes:
        for rise, hold in ztf_rise_hold_days:
            recovered = 0
            sample_counts = []
            for points in templates:
                for _ in range(n_repeat):
                    start = rng.uniform(points[0]["mjd"] + 180, points[-1]["mjd"] - rise - hold)
                    injected = inject_event(points, ("mag",), start, rise, hold, amplitude)
                    nights = {math.floor(p["mjd"]) for p in points if start <= p["mjd"] < start + rise + hold}
                    sample_counts.append(len(nights))
                    recovered += any(
                        start - 1 <= e["split_mjd"] < start + rise + hold for e in optical_windows(injected)
                    )
            cells[amplitude, rise, hold] = {"trials": trials, "recovered": recovered,
                                          "median_in_event": median_high(sample_counts),
                                          "unsampled": sample_counts.count(0)}
    return {
        "templates": len(templates), "trials_per_template_per_cell": n_repeat,
        "recovery": summarize_cells(cells),
    }


## Pick comparison light curves with enough coverage for the simulations
def optical_templates(results, curves, pilot):
    series_by_name = {
        t["name"]: curves[t["name"]][1].get("zr")
        for t in results
        if t["stratum"] in {"ir_low_variability_comparison", "lamost_starred", "lamost_unflagged"}
    }
    pilot_comparator = pilot / "ztf/J203008.12+400055.3.csv"
    if pilot_comparator.is_file():
        series_by_name[pilot_comparator.stem] = selected_ztf(read_ztf(pilot_comparator)[0]).get("zr")

    templates, details = [], []
    for name, series in sorted(series_by_name.items()):
        if not series or series[0] < 80:
            continue
        nights, oid, points = series
        span = max(p["mjd"] for p in points) - min(p["mjd"] for p in points)
        deciles = quantiles([p["mag"] for p in points], n=10, method="inclusive")
        spread = deciles[-1] - deciles[0]
        if span < 900 or spread > 0.25 or any(optical_windows(points)):
            continue
        details.append({"name": name, "oid": oid, "nights": nights,
                        "span_days": round(span, 2), "p90_minus_p10_mag": round(spread, 3)})
        templates.append(points)
    return templates, details


def calibrate(results, curves, pilot):
    quiet = [t for t in results if t["stratum"] == "ir_low_variability_comparison"]
    comparisons = [
        t for t in results if t["stratum"] in {"ir_low_variability_comparison",
                                               "ir_dip_or_periodic_comparison", "lamost_lpv"}
    ]
    ir = []
    for target in quiet:
        visits = curves[target["name"]][0]
        if len(visits) >= 12 and visits[-1]["mjd"] - visits[0]["mjd"] >= 1800:
            ir.append(visits)
    optical, optical_details = optical_templates(results, curves, pilot)
    if not ir:
        raise ValueError("No suitable NEOWISE comparison curves for injections")
    rng = random.Random(simulation_seed)
    null = {}
    for label in sorted({t["stratum"] for t in comparisons}):
        group = [t for t in comparisons if t["stratum"] == label]
        testable_ir = [
            t for t in group
            if any(b["mjd"] - a["mjd"] <= MAX_VISIT_GAP_DAYS for a, b in pairwise(curves[t["name"]][0]))
        ]
        testable_optical = [t for t in group if any(
            s["nights"] >= 20 for s in t["ztf"].get("series", [])
        )]
        null[label] = {
            "ir_sources": len(testable_ir),
            "ir_flags": sum(bool(t["neowise"].get("events")) for t in testable_ir),
            "ir_envelope_flags": sum(any(e["outside_earlier_envelope"] for e in t["neowise"]["events"])
                                     for t in testable_ir),
            "ztf_sources_at_least_20_nights": len(testable_optical),
            "ztf_flags": sum(any(s["events"] for s in t["ztf"]["series"]) for t in testable_optical),
        }
    infrared_recovery = simulate_infrared(ir, rng, ir_repeats)
    optical_recovery = simulate_optical(optical, rng, ztf_repeats) if optical else None
    if optical_recovery:
        optical_recovery["template_series"] = optical_details
    return {
        "seed": simulation_seed, "comparison_results": null,
        "infrared": infrared_recovery, "optical_r": optical_recovery,
    }


## Test for two late visits brighter than the historical peak
def late_state_blocks(visits, cutoff, end, history_limit=None):
    earlier = [v for v in visits if v["mjd"] < cutoff]
    later = [v for v in visits if cutoff <= v["mjd"] < end]
    if len(later) < 2:
        return None
    last = later[-2:]
    if not min_block_gap_days <= last[1]["mjd"] - last[0]["mjd"] <= MAX_VISIT_GAP_DAYS:
        return None

    # Pair visits backward from the release boundary. Keep both bands in each block.
    earlier = earlier[len(earlier) % 2:]
    blocks = [(a, b) for a, b in zip(earlier[::2], earlier[1::2])
              if min_block_gap_days <= b["mjd"] - a["mjd"] <= MAX_VISIT_GAP_DAYS]
    if len(blocks) < min_history_blocks:
        return None
    if history_limit is not None:
        blocks = blocks[-history_limit:]
    blocks.append(last)
    return blocks


def late_state(visits, cutoff, end, history_limit=None):
    blocks = late_state_blocks(visits, cutoff, end, history_limit)
    if blocks is None:
        return None
    gains = []
    for i, block in enumerate(blocks):
        # Both visits must exceed the brightest visit in the other blocks.
        reference = [v for j, pair in enumerate(blocks) if i != j for v in pair]
        gains.append([min(v[b] for v in reference) - max(v[b] for v in block) for b in ("w1", "w2")])
    scores = [min(gain) for gain in gains]
    score = scores[-1]
    return {
        "historical_blocks": len(blocks) - 1,
        "late_mjd": [v["mjd"] for v in blocks[-1]],
        "w1_gain_over_peak_mag": gains[-1][0],
        "w2_gain_over_peak_mag": gains[-1][1],
        "score_mag": score,
        "p_exchangeable_blocks": sum(s >= score for s in scores) / len(scores),
    }


def saved_neowise_visits(directory):
    design = json.loads((directory / "design.json").read_text(encoding="utf-8"))
    saved = json.loads((directory / "catalog_ir_results.json").read_text(encoding="utf-8"))
    targets = design["targets"]
    size = design["batch_size"]
    batches = saved["batches"]
    if len(batches) != math.ceil(len(targets) / size) or len(saved["results"]) != len(targets):
        raise ValueError("The late-state test needs the complete saved NEOWISE search")

    # Read all saved matches, including sources that did not pass the old screen.
    for number, start in enumerate(range(0, len(targets), size), 1):
        record = batches[number - 1]
        if record["batch"] != number or record["status"] != "ok":
            raise ValueError(f"Missing or unsuccessful NEOWISE batch {number}")
        table = directory / record["file"]
        if hashlib.sha256(table.read_bytes()).hexdigest() != record["sha256"]:
            raise ValueError(f"Archive checksum differs for {table}")
        items = list(enumerate(targets[start:start + size], start + 1))
        rows = batch_matches(table, items)
        for index, target in items:
            visits, clean = wise_visits(rows.get(index, []))
            original = saved["results"][index - 1]
            if (original["input_id"], original["name"], original["visits"], original["clean_exposures"]) != (
                index, target["name"], len(visits), clean,
            ):
                raise ValueError(f"Saved visit counts differ for {target['name']}")
            yield index, target, visits


def audit_late_states(directory):
    cutoff = (release_cutoff - MJD_EPOCH).days
    end = (release_end - MJD_EPOCH).days
    placebo = (placebo_cutoff - MJD_EPOCH).days
    end_placebo = (placebo_end - MJD_EPOCH).days
    checked = []
    for index, target, visits in saved_neowise_visits(directory):
        followup = late_state(visits, cutoff, end)
        earlier = late_state(visits, placebo, end_placebo)
        matched = None
        if followup is not None and earlier is not None:
            # A longer history has more chances to contain a brighter reference visit.
            count = min(followup["historical_blocks"], earlier["historical_blocks"])
            matched = {
                "late_state": late_state(visits, cutoff, end, count)["score_mag"],
                "placebo": late_state(visits, placebo, end_placebo, count)["score_mag"],
            }
        checked.append({
            "input_id": index,
            "name": target["name"],
            "catalog": target["catalog"],
            "ir_label": target["ir_label"],
            "late_state": followup,
            "placebo": earlier,
            "matched_history_scores_mag": matched,
        })

    tested = [row for row in checked if row["late_state"] is not None]
    for row in tested:
        test = row["late_state"]
        test["p_bonferroni"] = min(1.0, test["p_exchangeable_blocks"] * len(tested))
    tested.sort(key=lambda row: -row["late_state"]["score_mag"])
    for i, row in enumerate(tested, 1):
        if i == 1 or row["late_state"]["score_mag"] != tested[i - 2]["late_state"]["score_mag"]:
            rank = i
        row["late_state"]["rank"] = rank
    return checked


def late_state_summary(rows):
    tested = sorted((r for r in rows if r["late_state"] is not None), key=lambda r: r["late_state"]["rank"])
    target = next((r for r in tested if r["name"] == spicy_3705), None)
    both = [r["matched_history_scores_mag"] for r in tested if r["matched_history_scores_mag"] is not None]
    target_scores = target["matched_history_scores_mag"] if target is not None else None
    return {
        "first_followup_date_utc": release_cutoff.date().isoformat(),
        "followup_end_exclusive_utc": release_end.date().isoformat(),
        "first_placebo_date_utc": placebo_cutoff.date().isoformat(),
        "placebo_end_exclusive_utc": placebo_end.date().isoformat(),
        "block_separation_days": [min_block_gap_days, MAX_VISIT_GAP_DAYS],
        "min_history_blocks": min_history_blocks,
        "targets": len(rows),
        "tested": len(tested),
        "tested_by_catalog": dict(Counter(row["catalog"] for row in tested)),
        "above_peak_in_both_bands": sum(r["late_state"]["score_mag"] > 0 for r in tested),
        "with_bonferroni_p_below_0_05": sum(r["late_state"]["p_bonferroni"] < 0.05 for r in tested),
        "eligible_in_both_periods": len(both),
        "matched_sample_at_or_above_spicy_3705_score": {
            period: sum(r[period] >= target_scores["late_state"] for r in both) for period in ("late_state", "placebo")
        } if target_scores is not None else None,
        "spicy_3705": target,
    }


## Forecast the last two visits from the earlier two-band light curve
def correlated_forecast(times, history, scales, timescale):
    import numpy as np

    # For an exponential correlation, Var(change) = 2 * Var(level) * (1 - correlation).
    changes = np.diff(history, axis=0)
    change_scale = -2 * np.expm1(-np.diff(times[:-2]) / timescale)
    cross_band = changes.T @ (changes / change_scale[:, None]) / len(changes)
    noise = (scales[:-3]**2 + scales[1:-2]**2) / change_scale[:, None]
    cross_band -= np.diag(noise.mean(axis=0))
    eigenvalues, axes = np.linalg.eigh(cross_band)
    # Noise can explain all the measured scatter in a quiet band.
    cross_band = (axes * np.maximum(eigenvalues, 0)) @ axes.T

    gaps = np.abs(times[:, None] - times)
    covariance = np.kron(np.exp(-gaps / timescale), cross_band)
    covariance += np.diag(scales.ravel()**2)
    past = covariance[:-4, :-4]
    future_to_past = covariance[-4:, :-4]
    # Fit one mean per band and propagate its uncertainty into the forecast.
    columns = np.tile(np.eye(2), (len(history), 1))
    solved = np.linalg.solve(past, np.column_stack((future_to_past.T, columns)))
    weights = solved[:, :4].T
    weighted_columns = solved[:, 4:]
    mean_cov = np.linalg.inv(columns.T @ weighted_columns)
    average = mean_cov @ weighted_columns.T @ history.ravel()
    remaining = np.tile(np.eye(2), (2, 1)) - weights @ columns
    center = weights @ history.ravel() + remaining @ average
    uncertainty = covariance[-4:, -4:] - weights @ future_to_past.T
    uncertainty += remaining @ mean_cov @ remaining.T
    return center, np.linalg.cholesky((uncertainty + uncertainty.T) / 2)


def forecast_inputs(rows, start, end):
    for _, target, visits in rows:
        blocks = late_state_blocks(visits, start, end)
        if blocks is not None:
            yield target, [visit for block in blocks for visit in block]


## Redo the catalog search on simulated later visits
def simulate_late_states(sample, threshold, timescale, tail_df, trials):
    import numpy as np

    rng = np.random.default_rng(null_seed)
    thresholds = np.array([0, 0.25, threshold])
    counts = np.zeros((trials, len(thresholds)), dtype=int)
    maximum = np.full(trials, -np.inf)
    observed = []
    target_tail = None
    control_counts = Counter()
    per_source = {}
    for target, visits in sample:
        times = np.array([v["mjd"] for v in visits])
        mags = np.array([[v["w1"], v["w2"]] for v in visits])
        scales = np.array([[v["w1_scale"], v["w2_scale"]] for v in visits])
        past, actual = mags[:-2], mags[-2:]
        earlier_peak = past.min(axis=0)
        measured = float(np.min(earlier_peak - actual.max(axis=0)))
        observed.append(measured)
        center, factor = correlated_forecast(times, past, scales, timescale)
        shifts = rng.standard_normal((trials, 4)) @ factor.T
        if tail_df:
            # Give both bands and both visits a shared heavy-tailed scale with the same covariance.
            shifts *= np.sqrt((tail_df - 2) / rng.chisquare(tail_df, trials))[:, None]
        predicted = (center + shifts).reshape(trials, 2, 2)
        scores = (earlier_peak - predicted.max(axis=1)).min(axis=1)
        hits = scores[:, None] >= thresholds
        hits[:, 0] = scores > 0
        counts += hits
        maximum = np.maximum(maximum, scores)
        exceedances = int(np.count_nonzero(scores >= measured))
        probability = (exceedances + 1) / (trials + 1)
        per_source[target["name"]] = {"score_mag": measured, "exceedances": exceedances,
                                      "forecast_tail": probability}
        if target["name"] == spicy_3705:
            target_tail = per_source[target["name"]]
        else:
            group = target["catalog"]
            control_counts[group, "sources"] += 1
            control_counts[group, "p_below_0_05"] += probability < 0.05

    hits = np.array(observed)[:, None] >= thresholds
    hits[:, 0] = np.array(observed) > 0
    observed_counts = hits.sum(axis=0)
    predicted_counts = np.quantile(counts, [0.025, 0.5, 0.975], axis=0, method="nearest").T
    exceeded = int(np.count_nonzero(maximum >= threshold))
    return {
        "tested": len(sample),
        "observed_max_score_mag": max(observed),
        "simulated_max_95_and_median_mag": np.quantile(maximum, [.025, .5, .975]).tolist(),
        "spicy_3705": target_tail,
        "catalogs_at_or_above_threshold": exceeded,
        "catalog_exceedance_fraction": exceeded / trials,
        "catalog_exceedance_mc95": wilson(exceeded, trials),
        "score_counts": [
            {"threshold_mag": float(level), "comparison": ">" if j == 0 else ">=",
             "observed": int(seen), "simulated": {"low_95": int(low), "median": int(mid), "high_95": int(high)}}
            for j, (level, seen, (low, mid, high)) in enumerate(zip(thresholds, observed_counts, predicted_counts))
        ],
        "forecast_checks": {
            group: {"sources": count, "p_below_0_05": control_counts[group, "p_below_0_05"]}
            for (group, key), count in control_counts.items() if key == "sources"
        },
    }, per_source


def calibrate_late_states(directory, trials):
    rows = list(saved_neowise_visits(directory))
    windows = {}
    for name, start, end in (("followup", release_cutoff, release_end), ("earlier", placebo_cutoff, placebo_end)):
        windows[name] = list(forecast_inputs(rows, (start - MJD_EPOCH).days, (end - MJD_EPOCH).days))
    target = next((v for t, v in windows["followup"] if t["name"] == spicy_3705), None)
    if target is None or not windows["earlier"]:
        raise ValueError("The calibration needs both survey windows and the SPICY 3705 light curve")
    threshold = min(min(v[b] for v in target[:-2]) - max(v[b] for v in target[-2:]) for b in ("w1", "w2"))
    results = []
    forecast_tails = {}
    for timescale, tail_df in [(days, None) for days in null_timescales_days] + [(365, null_tail_df)]:
        print("Simulating", timescale, "day correlation", "Student-t" if tail_df else "Gaussian", flush=True)
        result = {"correlation_days": timescale, "forecast_df": tail_df}
        for name, sample in windows.items():
            result[name], forecasts = simulate_late_states(sample, threshold, timescale, tail_df, trials)
            if tail_df is None and timescale == 365:
                forecast_tails[name] = forecasts
        results.append(result)
    return {"targets_in_archive": len(rows), "trials_per_model": trials, "seed": null_seed,
            "spicy_3705_score_mag": threshold,
            "windows_utc": {"followup": [release_cutoff.date().isoformat(), release_end.date().isoformat()],
                            "earlier": [placebo_cutoff.date().isoformat(), placebo_end.date().isoformat()]},
            "models": results, "per_source_365_day_gaussian": forecast_tails}


## Plot the late-state scores with the same sources in both periods
def plot_late_states(rows, output):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.ticker import AutoMinorLocator, FormatStrFormatter, LogLocator

    sample = [r["matched_history_scores_mag"] for r in rows if r["matched_history_scores_mag"] is not None]
    target = next((r["matched_history_scores_mag"] for r in rows if r["name"] == spicy_3705), None)
    fig, ax = plt.subplots(figsize=(9, 4))
    # A positive score means both late visits cleared the historical peak in both bands.
    for period, color, style, label in (
        ("late_state", "black", "-", "2022–2024 follow-up"),
        ("placebo", "0.45", "--", "2020–2022 earlier window"),
    ):
        scores = sorted(r[period] for r in sample if r[period] > 0)
        if scores:
            ax.step([0, *scores], [len(scores), *range(len(scores), 0, -1)],
                    where="pre", color=color, linestyle=style, linewidth=1.25, label=label)
    if target and target["late_state"] > 0:
        score = target["late_state"]
        number_at_least = sum(r["late_state"] >= score for r in sample)
        ax.plot(score, number_at_least, "o", color="red", markersize=4)
        ax.annotate("SPICY 3705", (score, number_at_least), xytext=(6, 8), textcoords="offset points")
    ax.set(xlabel="Smaller of W1 and W2 gains above historical peaks (mag)",
           ylabel="Sources with at least this gain",
           title=f"NEOWISE late-state test for {len(sample):,} sources", xlim=(0, None))
    if ax.lines:
        ax.set_yscale("log")
        ax.yaxis.set_major_locator(LogLocator(base=10, subs=(1, 2, 5)))
        ax.yaxis.set_major_formatter(FormatStrFormatter("%d"))
        ax.legend(frameon=False)
    ax.xaxis.set_minor_locator(AutoMinorLocator(2))
    ax.tick_params(which="both", direction="in", top=True, right=True)
    fig.tight_layout()
    fig.savefig(output, dpi=300)
    plt.close(fig)


## Run the validation and save the results
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Validate the brightening rules or test late NEOWISE states.")
    parser.add_argument("--directory", type=Path, default=validation_dir)
    parser.add_argument("--pilot", type=Path, default=pilot_dir)
    parser.add_argument("--raw", type=Path, default=raw_dir)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--catalog-search", type=Path, default=data_dir / "catalog_search")
    parser.add_argument("--late-state-plot", type=Path, metavar="PNG", help="Plot the score comparison with --late-state")
    parser.add_argument("--null-trials", type=int, default=null_trials, help="Simulated catalogs per correlation model")
    inputs = parser.add_mutually_exclusive_group()
    inputs.add_argument("--late-state", type=Path, metavar="JSON", help="Test the end of the NEOWISE mission using the saved catalog matches")
    inputs.add_argument("--late-state-null", type=Path, metavar="JSON", help="Simulate the NEOWISE search under correlated variability")
    inputs.add_argument("--download", action="store_true", help="Refresh the archive inputs before validating")
    inputs.add_argument("--selection-only", action="store_true", help="Update the target list using the saved catalogs")
    args = parser.parse_args()
    if args.late_state_plot and not args.late_state:
        parser.error("--late-state-plot needs --late-state")
    if args.late_state_null:
        if args.null_trials < 1:
            parser.error("--null-trials must be positive")
        write_json(args.late_state_null, calibrate_late_states(args.catalog_search, args.null_trials))
        print("Saved", args.late_state_null)
        raise SystemExit(0)
    if args.late_state:
        results = audit_late_states(args.catalog_search)
        summary = late_state_summary(results)
        write_json(args.late_state, {"summary": summary, "targets": results})
        if args.late_state_plot:
            plot_late_states(results, args.late_state_plot)
        print(json.dumps(summary, indent=2))
        raise SystemExit(0)
    if not 1 <= args.workers <= 6:
        parser.error("--workers must be between 1 and 6")
    if args.download or args.selection_only:
        prepare_sample(args.directory, args.raw, args.pilot, args.workers, args.selection_only)
    if args.selection_only:
        raise SystemExit(0)

    result, curves = catalog_screen(args.directory, args.pilot)
    calibration = calibrate(result, curves, args.pilot)
    path = args.directory / "validation_results.json"
    write_json(path, {"targets": result, "calibration": calibration})
    for survey in ("neowise", "ztf"):
        print(survey, dict(Counter(t[survey]["download_status"] for t in result)))
    print("Analysis saved to", path)
