#!/usr/bin/env python3
"""Plot the detection distributions and compare mass bins at matched duration and brightness."""

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

import plotstyle as style
from matplotlib import colors, pyplot as plt
from matplotlib.patches import Rectangle
from matplotlib.ticker import NullFormatter, PercentFormatter, ScalarFormatter


LABELS = {
    "mass": r"Lens mass [$M_\odot$]",
    "duration": "Einstein crossing time [days]",
    "speed": "Heliocentric lens speed\n[km/s]",
    "relative_speed": "Lens–source speed at lens\n[km/s]",
    "distance": "Lens distance [kpc]",
    "impact": r"Impact parameter $u_0$",
    "source_r": "Unlensed source $r$ [AB mag]",
    "source_f146": "Unlensed source F146 [AB mag]",
}
LOG_AXES = {"mass", "duration"}
SURVEYS = ("roman", "rubin")
NAMES = {"roman": "Roman", "rubin": "Rubin"}
MIN_NEFF = 30


def subset(table, variables, survey, scope="footprint", model="full"):
    return table[(table.variables == variables) & (table.survey == survey)
                 & (table.scope == scope) & (table.model == model)]


def centres(edges, logarithmic):
    a, b = edges[:-1], edges[1:]
    valid = np.isfinite(a) & np.isfinite(b)
    if logarithmic:
        valid &= a > 0
    result = np.full(a.shape, np.nan)
    result[valid] = np.sqrt(a[valid] * b[valid]) if logarithmic else .5 * (a[valid] + b[valid])
    return result


def x_axis(axis, name):
    axis.set_xlabel(LABELS[name])
    if name in LOG_AXES:
        axis.set_xscale("log")
        axis.xaxis.set_major_formatter(ScalarFormatter())
        axis.xaxis.set_minor_formatter(NullFormatter())


def caption_stamp(fig, metadata):
    style.stamp(fig, f"Black holes · {metadata['commit']} · every-star event-rate weights · "
                f"Roman detector footprint {metadata['footprint_area_deg2']:.3f} deg²")


def efficiency_figure(table, edges, metadata, output):
    fig, axes = style.figure(width="double", height=5.8, nrows=3, ncols=3, layout="constrained")
    for axis, key in zip(axes.flat, LABELS):
        x = centres(edges[key], key in LOG_AXES)
        for survey in SURVEYS:
            row = subset(table, key, survey).sort_values("bin")
            valid = np.isfinite(x) & (row.draws_neff.to_numpy() >= MIN_NEFF)
            y = row.efficiency.where(valid)
            axis.errorbar(x, y, yerr=row.efficiency_se.where(valid), color=style.SURVEY[survey],
                          label=NAMES[survey], linestyle="-" if survey == "roman" else "--",
                          marker="o" if survey == "roman" else "s", markersize=3, capsize=2)
        x_axis(axis, key)
        axis.set_ylim(bottom=0)
        axis.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
    for axis in axes[:, 0]:
        axis.set_ylabel("Detected fraction")
    axes[-1, -1].axis("off")
    handles, labels = axes[0, 0].get_legend_handles_labels()
    axes[-1, -1].legend(handles, labels, loc="center", title="Same sky area")
    caption_stamp(fig, metadata)
    style.save_figure(fig, str(output / "efficiency"))


def finite_interval(edges, logarithmic):
    valid = np.isfinite(edges)
    if logarithmic:
        valid &= edges > 0
    indices = np.flatnonzero(valid)
    return edges[indices], slice(indices[0], indices[-1])


def paired_figure(table, edges, metadata, output):
    fig = plt.figure(figsize=(style.WIDTH["double"], 6.0), layout="constrained")
    grid = fig.add_gridspec(3, 2, height_ratios=(1, 1, .055))
    norm = colors.PowerNorm(gamma=.68, vmin=0, vmax=1)
    cmap = colors.LinearSegmentedColormap.from_list(
        "efficiency", ["#ffffff", "#edf3f7", "#d0e3eb", "#a9cad9", "#80acbf"]
    ).with_extremes(bad="#f3f2ef")
    for row, (survey, brightness) in enumerate(zip(SURVEYS, ("source_f146", "source_r"), strict=True)):
        colour = style.SURVEY[survey]
        for column, (x_name, y_name) in enumerate((("mass", "distance"), ("duration", brightness))):
            panel = grid[row, column].subgridspec(2, 2, width_ratios=(5, 1), height_ratios=(1, 4))
            axis = fig.add_subplot(panel[1, 0])
            top = fig.add_subplot(panel[0, 0], sharex=axis)
            side = fig.add_subplot(panel[1, 1], sharey=axis)
            selection = subset(table, f"{x_name}:{y_name}", survey).sort_values(["bin", "bin_y"])
            x_edges, x_span = finite_interval(edges[x_name], x_name in LOG_AXES)
            y_edges, y_span = finite_interval(edges[y_name], y_name in LOG_AXES)
            shape = (len(edges[x_name]) - 1, len(edges[y_name]) - 1)
            valid = selection.draws_neff >= MIN_NEFF
            z = selection.efficiency.where(valid).to_numpy().reshape(shape)[x_span, y_span].T
            plot = axis.pcolormesh(x_edges, y_edges, z, cmap=cmap, norm=norm, shading="flat",
                                   linewidth=.28, edgecolors="#d8e0e4")
            for iy, ix in zip(*np.where(~np.isfinite(z))):
                axis.add_patch(Rectangle((x_edges[ix], y_edges[iy]),
                                         x_edges[ix + 1] - x_edges[ix], y_edges[iy + 1] - y_edges[iy],
                                         facecolor="none", edgecolor="#d0d1cf", linewidth=0, hatch="//"))
            finite = z[np.isfinite(z)]
            line_styles = {.1: ":", .3: "--", .6: "-"}
            levels = [v for v in line_styles if finite.size and finite.min() < v < finite.max()]
            if levels:
                contours = axis.contour(centres(x_edges, x_name in LOG_AXES), centres(y_edges, y_name in LOG_AXES),
                                        np.ma.masked_invalid(z), levels=levels, colors=colour, linewidths=1.2,
                                        linestyles=[line_styles[v] for v in levels])
                axis.clabel(contours, fmt=lambda value: f"{100 * value:.0f}%", fontsize=6.5,
                            inline_spacing=3)
            x_axis(axis, x_name)
            axis.set_xticks([3, 10, 100, 1000] if x_name == "mass" else [20, 100, 1000])
            axis.set(xlim=(x_edges[0], x_edges[-1]), ylim=(y_edges[0], y_edges[-1]))
            axis.set_ylabel(LABELS[y_name])
            axis.grid(False)

            for marginal, name, axis_edges, span, orientation in (
                (top, x_name, x_edges, x_span, "vertical"),
                (side, y_name, y_edges, y_span, "horizontal"),
            ):
                bins = subset(table, name, survey).sort_values("bin").iloc[span]
                rate = bins.efficiency.where(bins.draws_neff >= MIN_NEFF)
                marginal.stairs(rate, axis_edges, orientation=orientation, baseline=None, color=colour)
            top.set(title=NAMES[survey], ylim=(-.03, 1.03), yticks=[0, .5, 1])
            top.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            top.tick_params(axis="x", labelbottom=False)
            side.set(xlim=(-.03, 1.03), xticks=[0, 1])
            side.xaxis.set_major_formatter(PercentFormatter(1, decimals=0))
            side.tick_params(axis="y", labelleft=False)
    bar = fig.add_subplot(grid[2, :])
    fig.colorbar(plot, cax=bar, orientation="horizontal", label="Detected fraction",
                 format=PercentFormatter(1, decimals=0), ticks=[0, .1, .3, .6, 1])
    caption_stamp(fig, metadata)
    style.save_figure(fig, str(output / "paired_efficiency"))


def yield_figure(table, edges, metadata, output):
    fig, axes = style.figure(width="double", height=2.75, nrows=1, ncols=2, layout="constrained")
    for axis, model in zip(axes, ("full", "3–50"), strict=True):
        limits = edges["mass"] if model == "full" else edges["mass"][edges["mass"] <= 50]
        for survey, scope, line, label in (
            ("roman", "footprint", "-", "Roman (footprint)"),
            ("rubin", "footprint", "-", "Rubin (footprint)"),
            ("rubin", "whole_scan", "--", "Rubin (whole scan)"),
        ):
            selection = subset(table, "mass", survey, scope, model).sort_values("bin")
            yields = selection["yield"].to_numpy(copy=True)
            # The restricted distribution includes the exact right endpoint, which the
            # common mass histogram assigns to the next bin.
            yields[len(limits) - 2] += yields[len(limits) - 1:].sum()
            axis.stairs(yields[:len(limits) - 1], limits, color=style.SURVEY[survey], linestyle=line,
                        baseline=None, label=label)
        x_axis(axis, "mass")
        axis.set_xlim(limits[0], limits[-1])
        ticks = [3, 10, 30, 100, 300, 1000] if model == "full" else [3, 6, 10, 20, 30, 50]
        ticks = [tick for tick in ticks if limits[0] <= tick <= limits[-1]]
        axis.set_xticks(ticks, labels=[str(tick) for tick in ticks])
        axis.set_ylim(bottom=0)
        lo, hi = metadata["mass_range"] if model == "full" else (3, 50)
        axis.set_title(rf"{lo:g}–{hi:g} $M_\odot$")
    axes[0].set_ylabel("Expected detections per mass bin")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, 1.005), ncols=3)
    caption_stamp(fig, metadata)
    style.save_figure(fig, str(output / "mass_yield"))


def timing_figure(table, edges, metadata, output):
    fig, axes = style.figure(width="double", height=2.65, nrows=1, ncols=2, layout="constrained")
    time_edges, span = finite_interval(edges["duration"], logarithmic=True)
    x = centres(time_edges, logarithmic=True)
    phase = ("in season", "between seasons", "outside mission")
    palette = ("#006d77", "#bb500a", "#6152a1")
    for axis, survey in zip(axes, SURVEYS, strict=True):
        rows = subset(table, "duration:peak_zone", survey)
        for zone, name, colour in zip(range(3), phase, palette, strict=True):
            part = rows[rows.bin_y == zone].sort_values("bin").iloc[span]
            valid = part.draws_neff >= MIN_NEFF
            axis.errorbar(x, part.efficiency.where(valid), yerr=part.efficiency_se.where(valid),
                          color=colour, marker="o", markersize=3, capsize=2, label=name)
        x_axis(axis, "duration")
        axis.set_ylim(bottom=0)
        axis.yaxis.set_major_formatter(PercentFormatter(1, decimals=0))
        axis.set_title(NAMES[survey])
    axes[0].set_ylabel("Detected fraction")
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", bbox_to_anchor=(.5, 1.005), ncols=3)
    caption_stamp(fig, metadata)
    style.save_figure(fig, str(output / "season_timing"))


def pooled_strata(rows, mass_bins):
    selected = rows[rows.bin.isin(mass_bins)].copy()
    selected["w_detection_sq"] = selected.yield_se**2
    return selected.groupby(["bin_y", "bin_z"]).sum(numeric_only=True)


def standardise(table, output):
    panel = "mass:duration:source_f146"
    draws = subset(table, panel, "draws")[["bins", "yield", "yield_se"]].rename(
        columns={"yield": "draw_weight", "yield_se": "draw_se"})
    comparison = []
    for survey in SURVEYS:
        detected = subset(table, panel, survey).merge(draws, on="bins", validate="one_to_one")
        detected["draw_sq"] = detected.draw_se**2
        low = pooled_strata(detected, [0, 1])
        high = pooled_strata(detected, [4, 5])
        common = np.minimum(low.draw_weight, high.draw_weight)
        for sample in (low, high):
            neff = sample.draw_weight**2 / sample.draw_sq
            common = common.where(neff >= MIN_NEFF, 0)
        overlap = common > 0
        for label, sample in (("3–10", low), ("30–100", high)):
            draws_full = sample.draw_weight.sum()
            draws_full_sq = sample.draw_sq.sum()
            marginal = sample["yield"].sum() / draws_full
            detection_sq = sample.w_detection_sq.sum()
            marginal_var = ((1 - marginal)**2 * detection_sq
                            + marginal**2 * (draws_full_sq - detection_sq)) / draws_full**2
            selected = sample[overlap]
            w = common[overlap]
            if w.empty:
                raise ValueError(f"{survey}: no populated duration and brightness strata overlap")
            fraction = selected["yield"] / selected.draw_weight
            var = ((1 - fraction)**2 * selected.w_detection_sq
                   + fraction**2 * (selected.draw_sq - selected.w_detection_sq)) / selected.draw_weight**2
            weighted = (w * fraction).sum() / w.sum()
            error = np.sqrt((w**2 * var).sum()) / w.sum()
            neff = w.sum()**2 / (w**2 * selected.draw_sq / selected.draw_weight**2).sum()
            comparison.append(dict(survey=survey, mass_range=label, marginal=marginal,
                                   marginal_se=np.sqrt(marginal_var),
                                   marginal_neff=draws_full**2 / draws_full_sq,
                                   matched=weighted, matched_se=error, matched_neff=neff, cells=len(w)))
    pd.DataFrame(comparison).to_csv(output / "mass_matched.csv", index=False)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, help="directory produced by bh_detection.py")
    args = parser.parse_args()
    output = args.directory
    metadata = json.loads((output / "metadata.json").read_text())
    edges = {key: np.asarray(value, dtype=float) for key, value in metadata["edges"].items()}
    table = pd.read_csv(output / "detection.csv", dtype={"bins": str})
    for i, name in enumerate(("bin", "bin_y", "bin_z")):
        table[name] = table.bins.str.split(":").str[i].fillna("-1").astype(int)
    style.use_paper_style()
    standardise(table, output)
    efficiency_figure(table, edges, metadata, output)
    paired_figure(table, edges, metadata, output)
    yield_figure(table, edges, metadata, output)
    timing_figure(table, edges, metadata, output)


if __name__ == "__main__":
    main()
