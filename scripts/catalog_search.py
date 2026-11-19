## Search the same SPICY and LAMOST positions in NEOWISE and ZTF.

import argparse
import csv
import hashlib
import json
import math
import re
import shutil
import subprocess
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from itertools import pairwise
from pathlib import Path
from urllib.parse import urlencode

from lightcurves import (
    MAX_VISIT_GAP_DAYS, PRIOR_BASELINE_DAYS, infrared_events, optical_window_evaluations,
    read_ipac, read_ztf, wise_visits, write_json,
)

## Files and settings
root = Path(__file__).resolve().parents[1]
raw_dir = root / "data/raw"
search_dir = root / "data/catalog_search"
references_dir = root / "data/validation/references"
match_radius_arcsec = 2
neowise_batch_size = 70  # positions per IRSA request
NEOWISE = "https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query"
ZTF = "https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves"
WISE_FIELDS = (
    "mjd,ra,dec,scan_id,frame_num,w1mpro,w1sigmpro,w2mpro,w2sigmpro,"
    "cc_flags,ph_qual,qi_fact,saa_sep,moon_masked,nb,na,qual_frame,w1sat,w2sat"
)
RELEASE = "ztf_dr24"
OBJECT_BATCH_SIZE = 450  # number of sky positions in each catalog query
LIGHT_CURVE_BATCH_SIZE = 24  # number of ZTF object IDs in each light curve request
retry_batch_size = 6
min_observations = 6  # the window check needs at least three nights on each side

# Coordinates and row counts used to read the published tables.
oycat_pages = (0, 1, 2, 5, 6, 7, 8, 9, 10)  # Python starts page indices at zero
RA_PATTERN = re.compile(r"^\d{2}:\d{2}:\d+(?:\.\d+)?$")
DEC_PATTERN = re.compile(r"^[+\-\u2212]\d{2}:\d{2}:\d+(?:\.\d+)?$")
EXPECTED_OYCAT = {
    "2.1": 49, "2.2": 20, "2.3": 16, "2.4": 81, "2.5": 8,
    "4": 18, "6": 6, "7.1": 73, "7.2": 72, "7.3": 72, "7.4": 72, "7.5": 66,
}


## Read the target catalogs
def target_row(name, ra, dec, stratum, catalog, ir_label=None, w2_range=None, w2_median=None,
               gaia_id=None, observation_ids=(), reference=None):
    # Both catalogs and the published controls use the same columns in targets.json.
    return {
        "name": name,
        "ra": ra,
        "dec": dec,
        "stratum": stratum,
        "catalog": catalog,
        "ir_label": ir_label,
        "w2_range": w2_range,
        "w2_median": w2_median,
        "gaia_id": gaia_id,
        "observation_ids": list(observation_ids),
        "reference": reference,
    }


def rows_from_mrt(path):
    lines = path.read_text(encoding="ascii").splitlines()
    # The last dashed line is the end of the byte-by-byte column guide.
    end = max(i for i, line in enumerate(lines) if line.startswith("-" * 40))
    return [line for line in lines[end + 1 :] if line.strip()]


def catalogs(raw):
    ir_file = next(raw.glob("illuminating*_mrt.txt"))
    lamost_file = next(raw.glob("lamost*_mrt.txt"))
    ir = []
    # Illuminating Youth Table 2 lists one row per source with W2 summary statistics.
    for row in rows_from_mrt(ir_file):
        ir.append(target_row(
            name=row[:19].strip(), ra=float(row[20:30]), dec=float(row[31:41]),
            stratum="", catalog="illuminating_youth", ir_label=row[204:213].strip(),
            w2_range=float(row[91:95]), w2_median=float(row[67:72]),
        ))

    # LAMOST lists observations. Group repeats under the same Gaia source ID.
    by_gaia = defaultdict(list)
    for row in rows_from_mrt(lamost_file):
        gaia_id = row[55:74].strip()
        if gaia_id.isdecimal() and int(gaia_id) > 0:
            by_gaia[gaia_id].append(row)
    lamost = []
    for gaia_id, group in sorted(by_gaia.items()):
        coords = [(float(row[32:43]), float(row[44:54])) for row in group]
        # Use an actual observed position nearest the center of the group.
        ra, dec = min(coords, key=lambda p: sum(separation(*p, *q) for q in coords))
        row = group[coords.index((ra, dec))]
        label = "lamost_unflagged"
        if any(r[10] == "?" for r in group):
            label = "lamost_lpv"
        elif any(r[10] == "*" for r in group):
            label = "lamost_starred"
        lamost.append(target_row(
            name=row[12:31].strip(), ra=ra, dec=dec, stratum=label, catalog="lamost",
            gaia_id=gaia_id, observation_ids=tuple(r[:10].strip() for r in group),
        ))
    return ir, lamost


## Match catalog positions
def separation(ra, dec, other_ra, other_dec):
    # Great-circle separation in arcsec. Catalog coordinates start in degrees.
    ra, dec, other_ra, other_dec = map(math.radians, (ra, dec, other_ra, other_dec))
    x = math.sin((other_dec - dec) / 2) ** 2
    x += math.cos(dec) * math.cos(other_dec) * math.sin((other_ra - ra) / 2) ** 2
    return math.degrees(2 * math.asin(math.sqrt(min(1.0, max(0.0, x))))) * 3600


def read_alert_index(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, skipinitialspace=True)
        for row in reader:
            yield {
                "name": row["#Name"],
                "tns": row["TNSid"],
                "class": row["Class"],
                "comment": row["Comment"],
                "ra": float(row["RaDeg"]),
                "dec": float(row["DecDeg"]),
                "observed_tcb": row["Date"],
            }


def nearest_matches(target, catalog, radius):
    # Reject rows farther apart in declination before doing the full sky separation.
    hits = []
    for row in catalog:
        if abs(target["dec"] - row["dec"]) * 3600 > radius:
            continue
        distance = separation(target["ra"], target["dec"], row["ra"], row["dec"])
        if distance <= radius:
            hits.append({"separation_arcsec": round(distance, 3)} | row)
    return sorted(hits, key=lambda row: row["separation_arcsec"])


def read_references(directory):
    alerts = list(read_alert_index(directory / "gaia_science_alerts.csv"))
    literature = json.loads((directory / "literature_positions.json").read_text(encoding="utf-8"))
    return alerts, literature


def save_search_design(directory, design):
    # Keep the same target order so the cached input IDs still match the source positions.
    path = directory / "design.json"
    saved = json.dumps(design, indent=2) + "\n"
    if path.is_file() and path.read_text(encoding="utf-8") != saved:
        raise ValueError("Use a new --out directory for a different target list or batch size")
    path.write_text(saved, encoding="utf-8")


## Set up the IRSA batches
# Both surveys use the same catalog positions and file format for the cone search.
def search_targets(raw):
    ir, lamost = catalogs(raw)
    # Keep every Burst source and any source with a published W2 range of at least 1 mag.
    priority = [t for t in ir if t["ir_label"] == "Burst" or t["w2_range"] >= 1]
    if len(priority) != 1111 or len(lamost) != 1237:
        raise ValueError("Unexpected parent catalog sizes")
    return sorted(priority, key=lambda t: t["name"]) + lamost


def write_ipac(path, items):
    # The four header lines give names, types, units and missing-value markers.
    header_rows = [
        ("ra", "dec", "input_id"), ("double", "double", "int"),
        ("", "", ""), ("null", "null", "null"),
    ]
    with path.open("w", encoding="ascii", newline="\n") as stream:
        for ra, dec, input_id in header_rows:
            stream.write(f"|{ra:>14}|{dec:>14}|{input_id:>10}|\n")
        for input_id, target in items:
            stream.write(f" {target['ra']:14.8f} {target['dec']:14.8f} {input_id:10d} \n")


## Download one group of targets and check the matches
def download_error(error):
    message = getattr(error, "stderr", None) or str(error)
    if isinstance(message, bytes):
        message = message.decode(errors="replace")
    return message.strip()[:300]


def batch_matches(table, items):
    by_id = dict(items)
    rows = defaultdict(list)
    for row in read_ipac(table):
        index = int(row["input_id_01"])
        source = by_id[index]
        ra, dec = float(row["ra"]), float(row["dec"])
        # The archive gives the input ID back. Check the coordinates as well.
        if separation(source["ra"], source["dec"], ra, dec) > match_radius_arcsec + 0.01:
            raise ValueError(f"{table}: output row is outside its target cone")
        rows[index].append(row)
    return rows


def download_batch(directory, batch, items, curl, table, fields, stem):
    request = directory / f"input_{batch:03}.tbl"
    response = directory / f"{stem}_{batch:03}.tbl"
    payload = directory / f"{stem}_{batch:03}.partial"
    if not response.is_file():
        write_ipac(request, items)
        command = [
            curl, "--silent", "--show-error", "--fail", "--max-time", "70", "--output",
            str(payload), "--form", f"filename=@{request}", "--form", f"catalog={table}",
            "--form", "spatial=Upload", "--form", f"uradius={match_radius_arcsec}",
            "--form", "uradunits=arcsec",
            "--form", "outfmt=1", "--form", f"selcols={fields}", NEOWISE,
        ]
        try:
            subprocess.run(command, check=True, timeout=75, capture_output=True, text=True)
            rows = batch_matches(payload, items)
            payload.replace(response)
        except (ValueError, OSError, KeyError, subprocess.SubprocessError) as error:
            payload.unlink(missing_ok=True)
            return {"batch": batch, "targets": len(items), "status": "failed",
                    "error": download_error(error)}, {}
    else:
        if not request.is_file():
            raise ValueError(f"{response}: missing original input table")
        rows = batch_matches(response, items)
    return {
        "batch": batch, "targets": len(items), "status": "ok", "file": response.name,
        "request": request.name, "rows": sum(map(len, rows.values())),
        "sha256": hashlib.sha256(response.read_bytes()).hexdigest(),
    }, rows


def position_batches(directory, items, curl, size, survey, max_batches=None):
    if survey == "neowise":
        table, fields, stem = "neowiser_p1bs_psd", WISE_FIELDS, "neowise"
    else:
        table, fields, stem = "ztf_objects_dr24", "oid,ra,dec,filtercode,nobs", "objects"
    for batch, start in enumerate(range(0, len(items), size), 1):
        if max_batches and batch > max_batches:
            break
        group = items[start:start + size]
        record, rows = download_batch(directory, batch, group, curl, table, fields, stem)
        print(f"{survey} position batch {batch}: {record['status']} ({record.get('rows', 0)} rows)", flush=True)
        yield group, record, rows


## NEOWISE W1 and W2
def visit_coverage(visits):
    short_gaps = [b["mjd"] - a["mjd"] <= MAX_VISIT_GAP_DAYS for a, b in pairwise(visits)]
    return {
        "one_step": any(short_gaps),
        "two_steps": any(a and b for a, b in pairwise(short_gaps)),
        "with_prior_envelope": any(
            short_gaps[i] and visits[i]["mjd"] - visits[i - 3]["mjd"] <= PRIOR_BASELINE_DAYS
            for i in range(3, len(short_gaps))
        ),
    }


def inspect_target(index, target, batch_status, rows):
    visits, clean = wise_visits(rows)
    events = infrared_events(visits)
    return {
        "input_id": index,
        **target,
        "download_status": "no_rows" if batch_status == "ok" and not rows else batch_status,
        "raw_exposures": len(rows),
        "clean_exposures": clean,
        "visits": len(visits),
        "testable": visit_coverage(visits),
        "events": events,
        "visit_photometry": visits if events else [],
    }


## Compare each flagged source with the alert and outburst lists
def review_flags(results, references):
    alerts, literature = read_references(references)
    cohort_counts = defaultdict(Counter)
    flagged = []
    for target in results:
        counts = cohort_counts[target["catalog"]]
        counts["targets"] += 1
        counts[target["download_status"]] += 1
        for rule, testable in target["testable"].items():
            counts[f"testable_{rule}"] += testable
        events = target["events"]
        counts["flagged"] += bool(events)
        counts["flagged_one_step"] += any(event["rule"] == "one_step" for event in events)
        counts["flagged_two_steps"] += any(event["rule"] == "two_steps" for event in events)
        new_peaks = [event for event in events if event["outside_earlier_envelope"]]
        counts["above_prior_envelope"] += bool(new_peaks)
        if not events:
            continue
        gaia_matches = nearest_matches(target, alerts, 2.0)
        literature_matches = nearest_matches(target, literature, 3.0)
        has_match = bool(gaia_matches or literature_matches)
        counts["envelope_sources_with_reference_match"] += bool(new_peaks) and has_match
        counts["envelope_sources_without_reference_match"] += bool(new_peaks) and not has_match

        # The review only needs the event details. The visit data are in the full results.
        row = target.copy()
        del row["visit_photometry"]
        row["gaia_alert_matches"] = gaia_matches
        row["literature_matches"] = literature_matches
        row["ranked_event"] = max(new_peaks or events, key=lambda event: event["w2_gain_mag"])
        flagged.append(row)
    flagged.sort(key=lambda t: (
        not t["ranked_event"]["outside_earlier_envelope"], -t["ranked_event"]["w2_gain_mag"],
        t["input_id"],
    ))
    return {
        "match_radii_arcsec": {"gaia_alerts": 2, "outburst_tables": 3},
        "reference_rows": {"gaia_alerts": len(alerts), "outburst_tables": len(literature)},
        "cohorts": cohort_counts,
        "flagged_sources": flagged,
    }


def search_neowise(directory, items, references, curl, batch_size, max_batches):
    design = {"batch_size": batch_size, "targets": [target for _, target in items]}
    save_search_design(directory, design)
    batches, results = [], []
    for group, record, rows in position_batches(directory, items, curl, batch_size, "neowise", max_batches):
        batches.append(record)
        for i, target in group:
            results.append(inspect_target(i, target, record["status"], rows.get(i, [])))
    summary = {
        "design_targets": len(items), "batches": batches,
        "survey_counts": dict(Counter(t["download_status"] for t in results)),
        "results": results,
    }
    write_json(directory / "catalog_ir_results.json", summary)
    review = review_flags(results, references)
    write_json(directory / "candidate_review.json", review)
    for cohort, counts in review["cohorts"].items():
        print(cohort, dict(counts))


## ZTF g and r
def light_curve_batch(directory, oids, curl):
    # The list of object IDs makes a repeatable file name for this batch.
    key = hashlib.sha256(",".join(oids).encode("ascii")).hexdigest()[:16]
    file = directory / f"curves_{key}.csv"
    temp = file.with_suffix(".partial")
    params = [("COLLECTION", RELEASE), ("FORMAT", "CSV")] + [("ID", oid) for oid in oids]
    url = f"{ZTF}?{urlencode(params)}"
    result = {"oids": oids, "url": url}

    try:
        if not file.is_file():
            command = [
                curl, "--silent", "--show-error", "--fail", "--max-time", "50",
                "--output", str(temp), url,
            ]
            subprocess.run(command, check=True, timeout=55, capture_output=True, text=True)
        path = file if file.is_file() else temp
        series, raw_counts = read_ztf(path)
        if not raw_counts.keys() <= set(oids):
            raise ValueError("Response contains an unrequested ZTF object ID")
        missing = [oid for oid in oids if oid not in raw_counts]
        if path == temp:
            # Preserve a valid partial response and retry the missing IDs separately.
            path = directory / f"partial_{key}.csv" if missing else file
            temp.replace(path)
        result.update({
            "status": "partial" if missing else "ok",
            "file": path.name,
            "rows": sum(raw_counts.values()),
            "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            "unreturned_oids": missing,
        })
    except (OSError, ValueError, KeyError, subprocess.SubprocessError) as error:
        temp.unlink(missing_ok=True)
        return {**result, "status": "failed", "error": download_error(error), "unreturned_oids": oids}, {}

    # Screen each object and filter separately. A neighbor can have a different light curve.
    screened = {}
    for (oid, band), points in sorted(series.items()):
        windows = list(optical_window_evaluations(points))
        screened[oid] = {
            "status": "ok",
            "raw_points": raw_counts[oid],
            "band": band,
            "nights": len({math.floor(p["mjd"]) for p in points}),
            "testable": any(w["eligible_splits"] for w in windows),
            "events": [w["event"] for w in windows if w["event"] is not None],
        }
    for oid, count in raw_counts.items():
        screened.setdefault(oid, {"status": "no_clean_points", "raw_points": count,
                                  "testable": False, "events": []})
    return result, screened


## Attach the checks to the original catalog target
def result_for_target(index, target, object_rows, download_status, light_curves):
    curves = []
    for obj in object_rows:
        if obj["filtercode"] not in {"zg", "zr"} or int(obj["nobs"]) < min_observations:
            continue
        oid = obj["oid"]
        offset = separation(target["ra"], target["dec"], float(obj["ra"]), float(obj["dec"]))
        metrics = light_curves.get(oid, {"status": "failed", "testable": False, "events": []})
        curves.append({"oid": oid, "band": obj["filtercode"],
                       "offset_arcsec": round(offset, 3), **metrics})
    if download_status == "ok" and not object_rows:
        download_status = "no_objects"
    return {
        "input_id": index,
        "name": target["name"],
        "catalog": target["catalog"],
        "gaia_id": target["gaia_id"],
        "ra": target["ra"],
        "dec": target["dec"],
        "object_query_status": download_status,
        "catalog_objects": len(object_rows), "series": curves,
        "testable": any(item["testable"] for item in curves),
        "flagged": any(item["events"] for item in curves),
    }


def search_ztf(directory, items, references, curl, workers):
    design = {
        "release": RELEASE,
        "object_batch_size": OBJECT_BATCH_SIZE,
        "targets": [[index, t["name"], t["ra"], t["dec"]] for index, t in items],
    }
    save_search_design(directory, design)

    # First ask for the ZTF object IDs around each position.
    batches, matches, target_status = [], {}, {}
    for group, record, objects in position_batches(directory, items, curl, OBJECT_BATCH_SIZE, "ztf"):
        batches.append(record)
        matches.update(objects)
        target_status.update((i, record["status"]) for i, _ in group)
    write_json(directory / "object_downloads.json", batches)

    # Request each object ID once even if it matches several sources.
    oids = sorted({row["oid"] for rows in matches.values() for row in rows
                   if row["filtercode"] in {"zg", "zr"} and int(row["nobs"]) >= min_observations})
    chunks = [oids[i:i + LIGHT_CURVE_BATCH_SIZE] for i in range(0, len(oids), LIGHT_CURVE_BATCH_SIZE)]
    downloads, metrics = [], {}
    print(f"{len(oids)} g/r object IDs in {len(chunks)} light curve requests", flush=True)
    get_light_curves = partial(light_curve_batch, directory, curl=curl)
    with ThreadPoolExecutor(max_workers=workers) as pool:
        for number, (record, curves) in enumerate(pool.map(get_light_curves, chunks), 1):
            downloads.append(record)
            metrics.update(curves)
            if number % 10 == 0 or number == len(chunks):
                print(f"light curve batches: {number}/{len(chunks)}, {len(metrics)} object IDs returned", flush=True)
        missing = [oid for oid in oids if oid not in metrics]
        if missing:
            print(f"retrying {len(missing)} missing object IDs in smaller batches", flush=True)
        retry = [missing[i:i + retry_batch_size] for i in range(0, len(missing), retry_batch_size)]
        for record, curves in pool.map(get_light_curves, retry):
            downloads.append(record)
            metrics.update(curves)
    write_json(directory / "light_curve_downloads.json", downloads)

    # Finally bring the optical results back to the input rows and check for known events.
    alerts, literature = read_references(references)
    results = [result_for_target(i, t, matches.get(i, []), target_status[i], metrics) for i, t in items]
    counts = defaultdict(Counter)
    for target in results:
        cohort = counts[target["catalog"]]
        cohort["targets"] += 1
        cohort[f"object_query_{target['object_query_status']}"] += 1
        cohort["light_curve_sources_requested"] += bool(target["series"])
        cohort["sources_with_failed_light_curve_series"] += any(
            s["status"] == "failed" for s in target["series"]
        )
        cohort["testable"] += target["testable"]
        cohort["flagged"] += target["flagged"]
        if target["flagged"]:
            target["gaia_alert_matches"] = nearest_matches(target, alerts, 2.0)
            target["literature_matches"] = nearest_matches(target, literature, 3.0)
    write_json(directory / "optical_results.json", {"release": RELEASE, "cohorts": counts, "results": results})
    print(dict(counts))


## Published outburst tables
def degrees(text):
    # The PDF uses a Unicode minus for some southern declinations.
    sign = -1 if text.startswith(("-", "\u2212")) else 1
    d, m, s = map(float, text.lstrip("+-\u2212").split(":"))
    return sign * (d + m / 60 + s / 3600)


def lines(page):
    # Keep words on the same printed row together before looking for RA and Dec.
    groups = []
    words = page.extract_words(x_tolerance=1, y_tolerance=1)
    for word in sorted(words, key=lambda w: w["top"]):
        if not groups or word["top"] - groups[-1][0]["top"] > 1:
            groups.append([])
        groups[-1].append(word)
    for group in groups:
        yield [word["text"] for word in sorted(group, key=lambda w: w["x0"])]


## Read OYCAT and check each table count
def oycat(path):
    import pdfplumber

    rows = []
    with pdfplumber.open(path) as pdf:
        for index in oycat_pages:
            section = None
            for words in lines(pdf.pages[index]):
                if words[0] == "Table":
                    section = words[1].rstrip(":")
                if section not in EXPECTED_OYCAT:
                    continue
                for j in range(1, len(words) - 1):
                    if not RA_PATTERN.fullmatch(words[j]) or not DEC_PATTERN.fullmatch(words[j + 1]):
                        continue
                    status = "published_candidate" if section.startswith("7.") else "published_eruptive"
                    rows.append({
                        "reference": "OYCAT",
                        "table": section,
                        "pdf_page": index + 1,
                        "name": " ".join(words[:j]),
                        "ra": 15 * degrees(words[j]),  # hours to degrees
                        "dec": degrees(words[j + 1]),
                        "status": status,
                    })
    if Counter(row["table"] for row in rows) != EXPECTED_OYCAT:
        raise ValueError("Unexpected OYCAT section counts. Check the supplement version.")
    control = next(row for row in rows if row["name"] == "Gaia20eae")
    if separation(control["ra"], control["dec"], 291.419208, 15.129584) > 0.5:
        raise ValueError("Gaia20eae OYCAT control did not match")
    return rows


## Read the Cygnus-X candidates
def morris(path):
    from pypdf import PdfReader

    rows = []
    pdf = PdfReader(path)
    for index, table, label, n in ((4, 1, "Kryukova", 33), (8, 2, "SPICY", 35)):
        start = len(rows)
        text = pdf.pages[index].extract_text(extraction_mode="layout")
        # Each data row starts with a source ID followed by RA and Dec in degrees.
        for line in text.splitlines():
            match = re.match(r"^\s+(\d{1,6})\S*\s+(\d{3}\.\d{4})\s+([+-]?\d{2}\.\d{4})\b", line)
            if match:
                ident, ra, dec = match.groups()
                rows.append({
                    "reference": "Morris et al. 2025", "table": str(table), "pdf_page": index + 1,
                    "name": f"{label} {ident}", "ra": float(ra), "dec": float(dec),
                    "status": "published_candidate",
                })
        if len(rows) - start != n:
            raise ValueError(f"Expected {n} rows in Morris table {table}, got {len(rows) - start}")
    return rows


## Read the fixed-width SPICY long-outburst table
def long_outbursts(path):
    rows = []
    for line in path.read_text(encoding="ascii").splitlines():
        if len(line) < 157 or not line[:6].strip().isdigit():
            continue
        try:
            ra_hours = int(line[130:132]) + int(line[133:135]) / 60 + float(line[136:143]) / 3600
            ra = 15 * ra_hours
            dec = int(line[145:147]) + int(line[148:150]) / 60 + float(line[151:157]) / 3600
        except ValueError:
            continue
        if line[144] == "-":
            dec = -dec
        elif line[144] != "+":
            raise ValueError(f"Missing declination sign on {line!r}")
        rows.append({
            "reference": "Contreras Pena et al. 2025", "table": "1",
            "name": "SPICY " + line[:6].strip(), "ra": ra, "dec": dec,
            "status": "published_linear_candidate", "trend": line[107:116].strip(),
        })
    if len(rows) != 717:
        raise ValueError("Expected 717 rows in the SPICY long-outburst table")
    return rows


def build_references(directory):
    rows = oycat(directory / "oycat_tables.pdf")
    rows.extend(morris(directory / "morris_cygnus_x.pdf"))
    rows.extend(long_outbursts(directory / "oh_fuors_table1_mrt.txt"))
    write_json(directory / "literature_positions.json", rows)
    print(dict(Counter(row["reference"] for row in rows)))


## Run one search or rebuild the reference list
if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="Search the catalogs in NEOWISE or ZTF, or rebuild the published position list.")
    parser.add_argument("action", choices=("neowise", "ztf", "references"))
    parser.add_argument("--raw", type=Path, default=raw_dir, help="Folder with the SPICY and LAMOST tables")
    parser.add_argument("--references", type=Path, default=references_dir, help="Folder with the published tables")
    parser.add_argument("--out", type=Path, help="Output folder for the selected survey")
    parser.add_argument("--batch-size", type=int, default=neowise_batch_size, help="NEOWISE positions per request")
    parser.add_argument("--max-batches", type=int, help="Stop the NEOWISE run after this many batches")
    parser.add_argument("--workers", type=int, default=4, help="Concurrent ZTF light curve requests")
    args = parser.parse_args()

    if args.action == "references":
        build_references(args.references)
        raise SystemExit(0)
    if args.action == "neowise":
        if not 1 <= args.batch_size <= 75:
            parser.error("--batch-size must be between 1 and 75")
        if args.max_batches is not None and args.max_batches < 1:
            parser.error("--max-batches must be positive")
    elif not 1 <= args.workers <= 5:
        parser.error("--workers must be between 1 and 5")

    curl = shutil.which("curl.exe") or shutil.which("curl")
    if not curl:
        parser.error("curl is required to query IRSA")
    items = list(enumerate(search_targets(args.raw), 1))
    default_out = search_dir / RELEASE if args.action == "ztf" else search_dir
    out = args.out or default_out
    out.mkdir(parents=True, exist_ok=True)
    if args.action == "neowise":
        search_neowise(out, items, args.references, curl, args.batch_size, args.max_batches)
    else:
        search_ztf(out, items, args.references, curl, args.workers)
