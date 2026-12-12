#!/usr/bin/env python3
"""Plot regional trait divergence along the temperature gradient.

usage: python3 scripts/plot_divergence.py output/seed1 [--zoom 300] [--out FILE]

Reads <run>/timeseries.csv (written by evo-sim) and saves <run>/divergence.png.
Only csv + numpy + matplotlib are used.
"""
import argparse
import csv
import os
from collections import defaultdict

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

TEXT = "#191919"
TEXT_2 = "#666666"
GRID = "#e6e6e6"
# Diverging cold -> neutral -> hot (validated: adjacent CVD dE >= 22, normal-vision dE >= 25).
DIVERGING_5 = ["#1757ac", "#6aabf1", "#5a5a5a", "#f28b8b", "#b3262a"]


def region_colors(n):
    if n == 5:
        return DIVERGING_5
    # Fallback for other region counts: interpolate along the same blue-gray-red path.
    from matplotlib.colors import LinearSegmentedColormap

    cmap = LinearSegmentedColormap.from_list("div", ["#1757ac", "#5a5a5a", "#b3262a"])
    return [cmap(i / max(n - 1, 1)) for i in range(n)]


def load(path):
    rows = defaultdict(lambda: defaultdict(list))
    with open(path, newline="") as f:
        for r in csv.DictReader(f):
            reg = r["region"]
            for k, v in r.items():
                if k == "region":
                    continue
                rows[reg][k].append(float(v) if v != "" else np.nan)
    out = {reg: {k: np.array(v) for k, v in cols.items()} for reg, cols in rows.items()}
    for cols in out.values():
        empty = cols["pop_size"] == 0
        for k, v in cols.items():
            if k.startswith("mean_") or k.endswith("_mean") or k.endswith("_sd"):
                v[empty] = np.nan
    return out


def style(ax, title, ylabel, xlabel="generation"):
    ax.set_title(title, loc="left", fontsize=11, color=TEXT, pad=8)
    ax.set_ylabel(ylabel, color=TEXT_2, fontsize=9)
    ax.set_xlabel(xlabel, color=TEXT_2, fontsize=9)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    for s in ("left", "bottom"):
        ax.spines[s].set_color("#bdbdbd")
    ax.tick_params(colors=TEXT_2, labelsize=8)


def spread_labels(ys, min_gap):
    """Nudge label y positions apart so end labels do not collide."""
    order = np.argsort(ys)
    out = np.array(ys, dtype=float)
    for a, b in zip(order[:-1], order[1:]):
        if out[b] - out[a] < min_gap:
            out[b] = out[a] + min_gap
    return out


def series_panel(ax, data, regions, colors, key, zoom=None, sd=False, temp_ref=False, fmt="{:.2f}"):
    ends = []
    for reg, c in zip(regions, colors):
        d = data[reg]
        g = d["generation"]
        m = d[key + "_mean"] if key + "_mean" in d else d[key]
        sel = np.ones_like(g, dtype=bool) if zoom is None else g <= zoom
        if sd and key + "_sd" in d:
            s = d[key + "_sd"]
            ax.fill_between(g[sel], (m - s)[sel], (m + s)[sel], color=c, alpha=0.12, linewidth=0)
        ax.plot(g[sel], m[sel], color=c, linewidth=2)
        if temp_ref:
            ax.plot(g[sel], d["temp"][sel], color=c, linewidth=1, linestyle=(0, (3, 3)), alpha=0.8)
        valid = np.where(sel & ~np.isnan(m))[0]
        if len(valid):
            ends.append((g[valid[-1]], m[valid[-1]], c))
    return ends


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("run_dir")
    ap.add_argument("--zoom", type=float, default=300, help="generations shown in the early-phase panel")
    ap.add_argument("--out", default=None)
    args = ap.parse_args()

    data = load(os.path.join(args.run_dir, "timeseries.csv"))
    regions = sorted((r for r in data if r != "all"), key=int)
    colors = region_colors(len(regions))
    temps = [data[r]["temp"][0] for r in regions]
    names = [f"T = {t + 0.0:+.2f}".replace("+0.00", "0.00") for t in temps]

    fig, axes = plt.subplots(3, 2, figsize=(13, 12), constrained_layout=True)
    fig.patch.set_facecolor("white")
    final_gen = data["all"]["generation"][-1]
    fig.suptitle(
        f"Local adaptation along a temperature gradient  ·  {os.path.basename(os.path.normpath(args.run_dir))}"
        f"  ·  {final_gen:,.0f} generations",
        x=0.01, ha="left", fontsize=13, color=TEXT,
    )

    panels = [
        (axes[0, 0], "Thermal optimum by region (mean ± sd; dashed = local temperature)",
         "thermal optimum", "thermal_opt", None, True, True, True),
        (axes[0, 1], f"Thermal optimum, first {args.zoom:.0f} generations (range expansion)",
         "thermal optimum", "thermal_opt", args.zoom, True, True, True),
        (axes[1, 0], "Population size by region", "individuals", "pop_size", None, False, False, False),
        (axes[1, 1], "Thermal breadth (σ; lower = specialist)", "σ", "thermal_breadth", None, True, False, False),
        (axes[2, 0], "Expressed genes per individual (diploid)", "genes", "mean_n_genes", None, False, False, False),
        (axes[2, 1], "Genome length (diploid, bases)", "bases", "mean_genome_length", None, False, False, False),
    ]
    for ax, title, ylabel, key, zoom, sd, tref, labels in panels:
        style(ax, title, ylabel)
        ends = series_panel(ax, data, regions, colors, key, zoom=zoom, sd=sd, temp_ref=tref)
        if ends and labels:
            lo, hi = ax.get_ylim()
            ys = spread_labels([e[1] for e in ends], (hi - lo) * 0.045)
            for (x, y, c), ly, name in zip(ends, ys, names):
                ax.plot([x], [y], marker="o", markersize=4, color=c, markeredgecolor="white",
                        markeredgewidth=1, clip_on=False, zorder=5)
                ax.annotate(name, xy=(x, ly), xytext=(8, 0), textcoords="offset points",
                            va="center", fontsize=8, color=TEXT, annotation_clip=False)
        ax.margins(x=0.0)

    # One legend for the figure (identity is never color-alone: end labels repeat it).
    handles = [plt.Line2D([], [], color=c, linewidth=2) for c in colors]
    handles.append(plt.Line2D([], [], color=TEXT_2, linewidth=1, linestyle=(0, (3, 3))))
    fig.legend(handles, [f"region {r}: {n}" for r, n in zip(regions, names)] + ["local temperature"],
               loc="outside lower center", ncol=len(regions) + 1, frameon=False, fontsize=9,
               labelcolor=TEXT)

    out = args.out or os.path.join(args.run_dir, "divergence.png")
    fig.savefig(out, dpi=130)
    print(f"saved {out}")

    # Text summary for the terminal.
    print(f"{'region':>8} {'temp':>7} {'T_opt start':>12} {'T_opt end':>10} {'N end':>7}")
    for r, t in zip(regions, temps):
        d = data[r]
        opt = d["thermal_opt_mean"]
        first = opt[~np.isnan(opt)][0]
        print(f"{r:>8} {t:>7.2f} {first:>12.3f} {opt[-1]:>10.3f} {int(d['pop_size'][-1]):>7}")


if __name__ == "__main__":
    main()
