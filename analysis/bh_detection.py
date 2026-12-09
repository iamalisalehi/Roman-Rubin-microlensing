#!/usr/bin/env python3
"""Bin detection efficiency and yield for a complete log-flat black-hole simulation.

Run with the merged population directory (the directory containing testbh.dat or
testbh.dat.colxz), and with the survey layout and configuration used for that run.
"""

import argparse
import csv
import json
from pathlib import Path

import numpy as np

import gbtds_geometry as geometry
import romanlib as roman


EDGES = {
    "mass": [3, 6, 10, 20, 30, 50, 100, 300, 1000],
    "duration": [0, 20, 40, 80, 160, 320, 640, 1280, 2560, np.inf],
    "speed": [0, 50, 100, 150, 200, 300, 450, np.inf],
    "relative_speed": [0, 50, 100, 150, 200, 300, 450, np.inf],
    "distance": [0, 1, 2, 4, 6, 8, 10, 12, 16, np.inf],
    "impact": [0, .1, .2, .4, .6, .8, 1, 1.5, 2, 3],
    "source_r": [-np.inf, 18, 20, 22, 24, 26, 28, 30, np.inf],
    "source_f146": [-np.inf, 16, 18, 20, 22, 24, 26, 28, np.inf],
    "peak_zone": [-.5, .5, 1.5, 2.5],
}
PANELS = (
    ("total",), *((key,) for key in EDGES),
    ("mass", "distance"), ("duration", "source_r"), ("duration", "source_f146"),
    ("duration", "peak_zone"), ("mass", "duration", "source_f146"),
)
SELECTIONS = ("draws", "roman", "rubin", "either", "both", "joint")
SCOPES = ("footprint", "outside", "whole_scan")
MODELS = ("full", "3–50")
COLUMNS = [
    "lon", "lat", "w_area", "Ml", "Vt", "Ds", "Dl", "struc", "vLperp",
    "tE", "u0", "t0zone", "magb_r", "blend_r", "magb_F146", "blend_F146",
    "detL", "detR", "detJ",
]


def source_magnitude(baseline, fraction):
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where((baseline < 98) & (fraction > 0) & (fraction <= 1),
                        baseline - 2.5 * np.log10(fraction), np.nan)


def bin_indices(values, edges):
    values = np.asarray(values)
    index = np.searchsorted(edges, values, side="right") - 1
    index[values == edges[-1]] = len(edges) - 2
    valid = np.isfinite(values) & (index >= 0) & (index < len(edges) - 1)
    return index.clip(0, len(edges) - 2), valid


def add_block(histograms, frame, weights, footprint):
    ml = frame.Ml.to_numpy()
    component = frame.struc.to_numpy(dtype=int)
    strata = 4 * (~footprint).astype(int) + component
    roman_detected = frame.detR.to_numpy() == 1
    rubin_detected = frame.detL.to_numpy() == 1
    selections = (np.ones(len(frame), dtype=bool), roman_detected, rubin_detected,
                  roman_detected | rubin_detected, roman_detected & rubin_detected, frame.detJ.to_numpy() == 1)
    if (roman_detected & ~footprint).any():
        raise ValueError("A Roman detection is outside the reconstructed detector footprint")
    values = {
        "total": (np.zeros(len(frame), dtype=int), np.ones(len(frame), dtype=bool)),
        "mass": ml, "duration": frame.tE, "speed": frame.vLperp, "relative_speed": frame.Vt,
        "distance": frame.Dl, "impact": frame.u0, "peak_zone": frame.t0zone,
        "source_r": source_magnitude(frame.magb_r, frame.blend_r),
        "source_f146": source_magnitude(frame.magb_F146, frame.blend_F146),
    }
    values.update({key: bin_indices(values[key], edges) for key, edges in EDGES.items()})
    squared = weights ** 2
    for panel, histogram in histograms.items():
        shape = histogram.shape[5:]
        size = np.prod(shape)
        coordinates, valid = zip(*(values[key] for key in panel), strict=True)
        index = strata * size + np.ravel_multi_index(coordinates, shape)
        valid = np.logical_and.reduce(valid)
        for model, supported in enumerate((valid, valid & (ml >= 3) & (ml <= 50))):
            for selection, detected in enumerate(selections):
                include = supported & detected
                cells = index[include]
                target = histogram[model, selection].reshape(8, 3, size)
                for moment, value in enumerate((None, weights, squared)):
                    contribution = np.bincount(cells, None if value is None else value[include], minlength=8 * size)
                    target[:, moment, :] += contribution.reshape(8, size)


def summarise(histogram, mass_means, normalisation):
    dimensions = (1, 1, 1, 4) + (1,) * (histogram.ndim - 5)
    means = mass_means.reshape(dimensions)
    counts = histogram[:, :, :, :, 0].sum(axis=3)
    first = (histogram[:, :, :, :, 1] / means).sum(axis=3)
    second = (histogram[:, :, :, :, 2] / means**2).sum(axis=3)
    for model, scale in enumerate(normalisation):
        first[model] *= scale
        second[model] *= scale**2
    return np.stack((counts, first, second), axis=-1).swapaxes(1, 2)


def row_for(values, drawn, overall, adoption):
    count, weight, second = values
    if drawn[1] > 0:
        fraction = weight / drawn[1]
        variance = ((1 - fraction)**2 * second + fraction**2 * max(drawn[2] - second, 0)) / drawn[1]**2
        error = np.sqrt(variance)
    else:
        fraction, error = np.nan, np.nan
    return {
        "draws": int(drawn[0]), "detections": int(count),
        "efficiency": fraction, "efficiency_se": error,
        "draws_neff": drawn[1]**2 / drawn[2] if drawn[2] else 0,
        "yield": weight, "yield_se": np.sqrt(second),
        "yield_neff": weight**2 / second if second else 0,
        "share_of_detections": weight / overall if overall > 0 else np.nan,
        "abundance": adoption,
    }


def write_table(output, tables, abundance):
    total = tables[("total",)]
    columns = ["model", "scope", "survey", "variables", "bins"]
    with (output / "detection.csv").open("w", newline="") as file:
        writer = csv.DictWriter(file, columns + list(row_for((0, 0, 0), (0, 0, 0), 0, abundance)))
        writer.writeheader()
        for panel, table in tables.items():
            for model, name in enumerate(MODELS):
                for scope, region in enumerate(SCOPES):
                    for flag, survey in enumerate(SELECTIONS):
                        for coordinates in np.ndindex(table.shape[3:-1]):
                            prefix = (model, scope)
                            values = table[prefix + (flag,) + coordinates]
                            drawn = table[prefix + (0,) + coordinates]
                            overall = total[prefix + (flag, 0, 1)]
                            writer.writerow(dict(model=name, scope=region, survey=survey,
                                                 variables=":".join(panel), bins=":".join(map(str, coordinates)),
                                                 **row_for(values, drawn, overall, abundance)))


def collect(directory, output, abundance):
    map_dir = directory / "files/MONTLMC/files"
    provenance = roman.load_provenance(map_dir / "run_provenance.txt")
    if (provenance.get("population") != "bh" or provenance.get("lens_mass_grid") != "log"
            or provenance.get("source_selection") != "every-star" or geometry.run_geometry(directory) != "gbtds2026"):
        raise ValueError("Expected an every-star, log-flat black-hole run with the adopted Roman detector layout")
    minimum, maximum = map(float, provenance["lens_mass_range"].split())
    if minimum > 3 or maximum < 50 or minimum < EDGES["mass"][0] or maximum > EDGES["mass"][-1]:
        raise ValueError("The simulation mass range must cover 3–50 solar masses and fit inside the analysis grid")
    tag = provenance["population_tag"]
    table_path = directory / f"test{tag}.dat"
    sightlines = roman.load_sightlines(map_dir / f"MapLMC{tag}.dat")
    galaxy = roman.run_galaxy(sightlines)
    footprint = geometry.on_detector(sightlines.lon, sightlines.lat).any(axis=1)
    foot_keys = {(round(lon, 3), round(lat, 3)) for lon, lat in
                 zip(sightlines.lon[footprint], sightlines.lat[footprint], strict=True)}
    histograms = {
        panel: np.zeros((2, len(SELECTIONS), 2, 4, 3, *(len(EDGES[key]) - 1 if key != "total" else 1 for key in panel)))
        for panel in PANELS
    }
    mass_sums = np.zeros(4)
    component_counts = np.zeros(4, dtype=int)
    print(f"Reading {roman.resolve_table(table_path)} ({sightlines.nsim.sum():,.0f} reference draws)", flush=True)
    for step, frame in enumerate(roman.iter_events(table_path, usecols=COLUMNS), start=1):
        code, keys = roman.sightline_index(frame)
        inside = np.array([key in foot_keys for key in keys])[code]
        weights = roman.event_weight(frame, sightlines, galaxy=galaxy).to_numpy()
        component = frame.struc.to_numpy(dtype=int)
        component_counts += np.bincount(component, minlength=4)
        mass_sums += np.bincount(component, frame.Ml, minlength=4)
        add_block(histograms, frame, weights, inside)
        if step % 20 == 0:
            print(f"{component_counts.sum():,} draws aggregated", flush=True)
    if component_counts.sum() != int(sightlines.nsim.sum()):
        raise ValueError("Merged table and sightline map disagree on the total simulated draws")
    mass_means = np.divide(mass_sums, component_counts, out=np.ones(4), where=component_counts > 0)
    window = (float(provenance["Tobs_days"]) - 2 * roman.T0_MARGIN_DAYS) * 86400
    base = window * roman.RATE_UNIT * abundance
    # Same log-uniform subset normalisation as y1_absolute_yield.mass_subset.
    narrower = (maximum - minimum) / (50 - 3)
    tables = {}
    for panel, hist in histograms.items():
        hist = np.concatenate((hist, hist.sum(axis=2, keepdims=True)), axis=2)
        tables[panel] = summarise(hist, mass_means, (base, base * narrower))
    print(f"Writing tables for {component_counts.sum():,} draws", flush=True)
    output.mkdir(parents=True, exist_ok=True)
    write_table(output, tables, abundance)
    (output / "metadata.json").write_text(json.dumps({
        "commit": provenance["git_commit"], "mass_range": [minimum, maximum],
        "footprint_sightlines": len(foot_keys), "footprint_area_deg2": float(sightlines.w_area[footprint].sum()),
        "event_count": int(component_counts.sum()), "abundance": abundance,
        "edges": {key: [edge if np.isfinite(edge) else str(edge) for edge in edges] for key, edges in EDGES.items()},
    }, indent=2) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, required=True, help="merged black-hole population directory")
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--abundance", type=float, default=.01, help="fraction of Galactic stellar mass in black holes")
    args = parser.parse_args()
    if not 0 < args.abundance <= 1:
        parser.error("--abundance must be in (0, 1]")
    collect(args.run, args.output, args.abundance)


if __name__ == "__main__":
    main()
