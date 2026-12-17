"""Generate panels A (heatmap) and B (normalized Katz sensitivity) for in and out.

Run from the project directory: python 4_get_heatmap.py
Use --agreement PATH to specify the validation CSV. Optional test data are
plotted separately, with a sensitivity panel only if test agreement data exist.
Requires pandas, numpy, matplotlib and seaborn.
"""
import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import seaborn as sns
from matplotlib.ticker import PercentFormatter

T = 0.9
# The centrality export calls the Levi digraph G, the validation export calls it L.
EXPORT = {"H": "H", "P": "P", "L": "G"}
LINES = {("H", "P"): ("#23743b", "-", 2.0),
         ("H", "L"): ("#c44c19", "--", 1.5),
         ("P", "L"): ("#4455b4", "-.", 1.5)}
JOURNAL_RC = {
    "font.family": "Arial",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.size": 9,
}


def read_data(folder):
    scores = pd.read_csv(folder / "katz_centralities.csv", index_col="species")
    degrees = pd.read_csv(folder / "degrees.csv", sep=";", index_col="species")
    if not scores.index.is_unique or not degrees.index.is_unique:
        raise ValueError(f"{folder}: duplicate species names")
    if not scores.index.isin(degrees.index).all():
        raise ValueError(f"{folder}: missing degrees for one or more taxa")
    return scores.join(degrees.filter(regex="^degree_"), how="left")


def heatmap_data(df, direction):
    columns = [f"Katz_{direction}_P", f"Katz_{direction}_G", f"degree_{direction}_pangraph",
               f"Katz_{direction}_H", f"degree_{direction}_hypergraph"]
    values = df[columns].apply(pd.to_numeric)
    if not np.isfinite(values.to_numpy()).all():
        raise ValueError("Missing or nonfinite heatmap values")
    return values.sort_values(columns[0], ascending=False, kind="stable")


def curves(agreement, df, direction):
    """Check that the imported scores reproduce the three benchmark reversal counts."""
    subset = agreement[(agreement.scheme == "common_fraction") & (agreement.direction == direction)]
    i, j = np.triu_indices(len(df), 1)
    if not len(i):
        raise ValueError("At least two taxa are required")
    result = {}
    grid = None
    for first, second in LINES:
        group = subset[(subset["first"] == first) & (subset.second == second)].sort_values("parameter")
        x = group.parameter.to_numpy()
        y = group.strict_reversals.to_numpy()
        if (len(x) < 2 or not group.total_pairs.eq(len(i)).all() or
                not np.all((x > 0) & (x < 1)) or not np.all(np.diff(x) > 0) or
                not np.all((y >= 0) & (y <= len(i))) or
                (grid is not None and not np.array_equal(grid, x))):
            raise ValueError(f"Check the {direction} sensitivity grid or pair counts for {first}–{second}")
        grid = x
        marker = np.flatnonzero(np.isclose(x, T, atol=1e-12, rtol=0))
        if len(marker) != 1:
            raise ValueError("Expected one normalized benchmark at t = 0.9")
        signs = []
        for rep in (first, second):
            c = df[f"Katz_{direction}_{EXPORT[rep]}"].to_numpy()
            gap = c[i] - c[j]
            tol = 1e-12 + 1e-9 * np.maximum(abs(c[i]), abs(c[j]))
            signs.append(np.where(abs(gap) <= tol, 0, np.sign(gap)))
        count = np.count_nonzero(signs[0] * signs[1] < 0)
        if count != y[marker[0]]:
            raise ValueError(f"{direction} {first}–{second}: scores give {count} reversals, "
                             f"but agreement.csv gives {y[marker[0]]} at t=0.9. "
                             "Check normalization, precision and the network version.")
        result[first, second] = (x, 100*y/len(i), marker[0])
    return result


def draw_heatmap(fig, slot, df, direction):
    columns = slot.subgridspec(1, 5, wspace=.06)
    gray = sns.light_palette("gray", as_cmap=True)
    for k, (col, rep) in enumerate(zip(df.columns, "PLPHH")):
        ax = fig.add_subplot(columns[k])
        degree = col.startswith("degree") #mask degree columns for formatting and labeling
        fmt=".0f" if degree else ".2f" #make degrees integers and centralities floats
        symbol = r"\kappa" if degree else "c"
        label = rf"${symbol}_{{\mathcal{{{rep}}}}}^{{\mathrm{{{direction}}}}}$"
        palette, lo, hi = (gray, 1, 26) if degree else ("crest", 0, 50)
        sns.heatmap(df[[col]], ax=ax, annot=True, fmt=fmt, annot_kws={"size": 8},
                    cmap=palette, vmin=lo, vmax=hi, cbar=False, xticklabels=False,
                    yticklabels=(k == 0))
        ax.set_title(label, fontsize=11, pad=7)
        ax.set(xlabel="", ylabel="")
        ax.tick_params(axis="y", length=0, labelsize=8, labelrotation=0, pad=6)


def draw_sensitivity(ax, series):
    ax.axvline(T, color="#505860", ls=":", lw=1.1)
    names = {"H": "Hypergraph", "P": "Pangraph", "L": "Levi digraph"}
    for (first, second), (x, pct, idx) in series.items():
        color, style, width = LINES[first, second]
        ax.plot(x, pct, color=color, ls=style, lw=width, label=f"{names[first]}–{names[second]}")
        
        ax.scatter(T, pct[idx], s=28, color=color, edgecolors="white", linewidths=.6, zorder=4)
    ax.set(xlim=(0, 1), ylim=(0, max(50, np.ceil(max(v[1].max() for v in series.values())/10)*10+2)),
           xlabel=r"Normalized damping parameter $\alpha\rho(A)$",
           ylabel="Pairs with reversed order")
    ax.set_xticks([0, .2, .4, .6, .8, .9, 1])
    ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    ax.grid(axis="y", alpha=.2)
    ax.legend(ncol=3, loc="upper left", frameon=False, handlelength=2.6, fontsize=8, columnspacing=.9, handletextpad=.5)
    
    sns.despine(ax=ax)


def heatmap_plot(folder, agreement_path=None):
    data = read_data(folder)
    agreement = pd.read_csv(agreement_path) if agreement_path else None
    panels = {}
    for direction in ("out", "in"):
        df = heatmap_data(data, direction)
        panels[direction] = (df, curves(agreement, df, direction) if agreement is not None else None)
    for direction, (df, series) in panels.items():
        height = max(2.2, .205*len(df))
        extra = 3.35 if series else .7
        fig = plt.figure(figsize=(7.1, height+extra))
        grid = fig.add_gridspec(1, 1, left=.265, right=.985, bottom=(extra-.55)/(height+extra),
                                top=1-.55/(height+extra))
        draw_heatmap(fig, grid[0], df, direction)
        if series:
            fig.text(.018, 1-.31/(height+extra), "A", size=14, weight="bold")
            fig.text(.018, 2.25/(height+extra), "B", size=14, weight="bold")
            ax = fig.add_axes([.135, .52/(height+extra), .835, 1.82/(height+extra)])
            draw_sensitivity(ax, series)
        fig.savefig(folder / f"heatmap_{direction}.pdf", bbox_inches="tight", pad_inches=.08)
        plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("output_files"))
    parser.add_argument("--agreement", type=Path)
    args = parser.parse_args()
    candidates = [Path("katz_rank_validation/agreement.csv"), args.data/"agreement.csv",
                  Path("agreement.csv")]
    path = args.agreement or next((p for p in candidates if p.exists()), None)
    if path is None:
        parser.error("Supply --agreement with the path to the validation agreement.csv")
    with plt.rc_context(JOURNAL_RC):
        heatmap_plot(args.data, path)
        test = Path("test_output_files")
        if args.data == Path("output_files") and all((test/f).exists() for f in
                                                    ("katz_centralities.csv", "degrees.csv")):
            test_csv = test/"agreement.csv"
            heatmap_plot(test, test_csv if test_csv.exists() else None)


if __name__ == "__main__":
    main()
