#!/usr/bin/env python3
"""Compare Roman detections in the timescale and centroid-shift parallax planes.

Each --run is a merged population directory with a detJ extract and its sibling
analysis/yields/<population>/y1_yields.{md,csv}. Output includes two figures and
weighted sample summaries. Lens light follows Lam et al. (2020), equation 11.
"""

import argparse
import ast
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter

from h5_astrometric_shift import max_shift
import plotstyle as style
from matplotlib import pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
import romanlib as roman


LABELS = {
    "bulge": "Kroupa + remnants", "besancon": "Besançon ordinary lenses",
    "ns": "Neutron stars", "bh": "Black holes",
}
MARKERS = {"bulge": "o", "besancon": "o", "ns": "^", "bh": "D"}
LINESTYLES = {"bulge": "-", "besancon": "-", "ns": (0, (5, 2)), "bh": (0, (1, 1))}
AXES = {
    "tE": r"Einstein crossing time $t_{\rm E}$ [days]",
    "piE": r"Microlensing parallax $\pi_{\rm E}$",
    "shift": r"Maximum centroid shift $\delta_{c,\max}$ [mas]",
}
COLUMNS = [
    "lon", "lat", "w_area", "struc", "Ml", "Vt", "Ds", "detR",
    "tE", "piE", "tetE", "u0", "fb1", "fLens_R",
]


def luminous_shift(u, source, lens):
    """Centroid shift in units of theta_E for the source images and luminous lens."""
    root = np.sqrt(u**2 + 4)
    # source and lens sum to unity. This form avoids a potentially large F_L/F_S.
    correction = 3 - 4 * u / (u + root)
    return u * source * (source + lens * correction) / (
        source * (u**2 + 2) + lens * u * root
    )


def peak_centroid(events):
    """Peak shift in mas in F146 along a rectilinear point-lens trajectory."""
    peak = max_shift(events)
    bright = events.fLens_R > 0
    if not bright.any():
        return peak
    sample = events.loc[bright]
    light = sample.fb1.to_numpy() + sample.fLens_R.to_numpy()
    source, lens = sample.fb1.to_numpy() / light, sample.fLens_R.to_numpy() / light
    low = sample.u0.to_numpy()
    # Adding lens light moves the unconstrained maximum inward from sqrt(2).
    # If u0 is already beyond sqrt(2), both endpoints are u0.
    high = np.maximum(low, np.sqrt(2))
    for _ in range(40):
        third = (high - low) / 3
        left, right = low + third, high - third
        rises = luminous_shift(left, source, lens) < luminous_shift(right, source, lens)
        low, high = np.where(rises, left, low), np.where(rises, high, right)
    peak[bright] = sample.tetE.to_numpy() * luminous_shift((low + high) / 2, source, lens)
    return peak


def load_population(directory):
    map_dir = directory / "files/MONTLMC/files"
    provenance = roman.load_provenance(map_dir / "run_provenance.txt")
    population, tag = provenance["population"], provenance["population_tag"]
    if population not in LABELS or not (directory / "MERGED").is_file():
        raise ValueError(f"{directory}: expected a merged ordinary-lens, NS or BH run")
    yield_dir = directory.parent / "analysis/yields" / population
    yields = pd.read_csv(yield_dir / "y1_yields.csv")
    count = yields.loc[
        (yields.population == population) & (yields.commit == provenance["git_commit"])
        & (yields.scope == "whole scan") & (yields.selection == "Roman detects"),
        "n_mc",
    ].unique().item()
    diagnostics = (yield_dir / "y1_yields.md").read_text()
    means = ast.literal_eval(re.search(r"^- mean lens mass .*: (\{.*\})$", diagnostics, re.M)[1])

    extract = directory / f"test{tag}_detJ.dat"
    map_path = map_dir / f"MapLMC{tag}.dat"
    columns = list(dict.fromkeys(COLUMNS + roman.keep_columns(extract, map_path, "every-star")))
    print(f"Reading {population} from {extract}", flush=True)
    events = roman.load_events(extract, usecols=columns, keep=lambda rows: rows.detR == 1)
    if not len(events) or len(events) != count:
        raise ValueError(f"{directory}: Roman detection count disagrees with y1")
    positive = events[["tE", "piE", "tetE", "u0", "fb1"]].to_numpy()
    if not (np.isfinite(positive) & (positive > 0)).all() or not events.fLens_R.between(0, 1).all():
        raise ValueError(f"{directory}: a Roman detection has invalid truth or flux")
    weights, _ = roman.attach_weight(events, map_path)
    weights = (weights / events.struc.map(means)).to_numpy()
    if not (np.isfinite(weights) & (weights > 0)).all():
        raise ValueError(f"{directory}: a Roman detection has no positive, finite event-rate weight")

    data = events[["tE", "piE"]].assign(shift=peak_centroid(events))
    summary = {"population": population, "n_mc": len(data), "n_eff": roman.kish_neff(weights)}
    for key in AXES:
        for percentile in (16, 50, 84):
            summary[f"{key}_p{percentile}"] = roman.weighted_quantile(data[key], weights, percentile / 100)
    print(f"{population}: {len(data):,} Roman detections, N_eff = {summary['n_eff']:,.0f}", flush=True)
    return population, (data, weights), summary


def log_edges(samples, key):
    limits = [roman.weighted_quantile(data[key], w, q) for data, w in samples.values() for q in (0.001, 0.999)]
    lo = np.floor(2 * np.log10(np.min(limits))) / 2
    hi = np.ceil(2 * np.log10(np.max(limits))) / 2
    return np.geomspace(10**lo, 10**hi, 65)


def timescale_plane(samples, output):
    x, y = (log_edges(samples, key) for key in ("tE", "piE"))
    fig = plt.figure(figsize=(7.2, 5), layout="constrained")
    grid = fig.add_gridspec(2, 2, height_ratios=(1, 3.8), width_ratios=(4, 1))
    ax = fig.add_subplot(grid[1, 0])
    top = fig.add_subplot(grid[0, 0], sharex=ax)
    side = fig.add_subplot(grid[1, 1], sharey=ax)
    legend = []
    for population, (data, weights) in samples.items():
        color, line = style.POPULATION[population], LINESTYLES[population]
        probability = weights / weights.sum()
        top.stairs(np.histogram(data.tE, x, weights=probability)[0], x, color=color, linestyle=line)
        side.stairs(np.histogram(data.piE, y, weights=probability)[0], y, orientation="horizontal",
                    color=color, linestyle=line)
        bins = np.histogram2d(data.tE, data.piE, [x, y], weights=probability)[0]
        density = gaussian_filter(bins, sigma=1)
        ranked = np.sort(density.ravel())[::-1]
        cuts = ranked[np.searchsorted(np.cumsum(ranked), np.array([0.9, 0.5]) * ranked.sum())]
        ax.contour(np.sqrt(x[1:] * x[:-1]), np.sqrt(y[1:] * y[:-1]), density.T,
                   levels=np.unique(cuts), colors=[color], linestyles=[line], linewidths=[1.0, 2.0])
        legend.append(Line2D([], [], color=color, linestyle=line, label=LABELS[population]))
    ax.set(xscale="log", yscale="log", xlim=(x[0], x[-1]), ylim=(y[0], y[-1]),
           xlabel=AXES["tE"], ylabel=AXES["piE"])
    top.tick_params(labelbottom=False)
    side.tick_params(labelleft=False)
    top.set_ylabel("Fraction\nper bin")
    side.set_xlabel("Fraction\nper bin")
    # Use the empty corner for the population key.
    key = fig.add_subplot(grid[0, 1])
    key.set_axis_off()
    key.legend(handles=legend, loc="center", frameon=False, handlelength=1.6)
    style.save_figure(fig, output / "te_pie")


def centroid_plane(samples, output):
    x, y = (log_edges(samples, key) for key in ("piE", "shift"))
    time = log_edges(samples, "tE")
    norm = LogNorm(time[0], time[-1], clip=True)
    rng = np.random.default_rng(20261209)
    fig, ax = plt.subplots(figsize=(7.2, 4.65), layout="constrained")
    for population, (data, weights) in samples.items():
        draw = rng.choice(len(data), size=1800, p=weights / weights.sum())
        events = data.iloc[draw]
        dots = ax.scatter(events.piE, events["shift"], c=events.tE, norm=norm, cmap="viridis",
                          marker=MARKERS[population], s=10, linewidths=0.25, edgecolors="#343434",
                          alpha=0.72, rasterized=True, label=LABELS[population])
    ax.set(xscale="log", yscale="log", xlim=(x[0], x[-1]), ylim=(y[0], y[-1]),
           xlabel=AXES["piE"], ylabel=AXES["shift"])
    handles = [Line2D([], [], marker=MARKERS[p], linestyle="None", markersize=5,
                      color=style.INK, label=LABELS[p]) for p in samples]
    style.legend(ax, handles=handles, loc="lower left")
    fig.colorbar(dots, ax=ax, label=AXES["tE"], pad=0.02, extend="both")
    style.save_figure(fig, output / "centroid_pie")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--run", type=Path, action="append", required=True, help="Merged population directory")
    parser.add_argument("-o", "--output", type=Path, required=True)
    args = parser.parse_args()
    samples, summary = {}, []
    for directory in args.run:
        population, data, stats = load_population(directory)
        if population in samples:
            parser.error(f"provide one run for {population}")
        samples[population] = data
        summary.append(stats)

    args.output.mkdir(parents=True, exist_ok=True)
    style.use_paper_style()
    timescale_plane(samples, args.output)
    centroid_plane(samples, args.output)
    pd.DataFrame(summary).to_csv(args.output / "summary.csv", index=False)
    print(f"Saved both parallax planes and summary.csv to {args.output}", flush=True)


if __name__ == "__main__":
    main()
