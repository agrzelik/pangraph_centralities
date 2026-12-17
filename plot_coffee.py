"""Generate supplementary coffee-network figures from validate_katz_ranks.py outputs.

python plot_coffee.py --data katz_rank_validation --fig fig --top-n 5
Requires numpy, pandas, and matplotlib. All plotting inputs come from --data.
"""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.ticker import MaxNLocator

SCHEMES = ("common_alpha", "common_fraction")
AXES = ("Common damping, α", "Fraction of spectral threshold, α ρ(A)")
STYLES = {("H", "P"): ("#297a00", "-"), ("H", "L"): ("#cf461c", "--"),
          ("P", "L"): ("#4357af", "-.")}
REVERSED_H = "a_above_in_first_b_above_in_second"
REVERSED_P = "a_below_in_first_b_below_in_second"
STATES = ["Reversed", "Agreement", "Unresolved"]
STATE_COLORS = ["#9a031e", "#85d4c6", "#d9d9d9"]
NTAXA = 20
NPAIRS = NTAXA * (NTAXA - 1) // 2

JOURNAL_FONT = "Arial"
JOURNAL_RC = {
    "font.family": "Arial",
    "font.sans-serif": ["Arial", "Helvetica", "Liberation Sans", "DejaVu Sans"],
    "mathtext.fontset": "custom",
    "mathtext.rm": "Arial",
    "mathtext.it": "Arial:italic",
    "mathtext.bf": "Arial:bold",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
}


def save(fig, path):
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)


def benchmark_ranks(data, centralities=None):
    """Return H/P out-centrality ranks, preferring the computed Katz CSV."""
    if centralities is not None:
        candidates = [centralities]
    else:
        candidates = [
            data / "katz_centralities.csv",
            data.parent / "output_files" / "katz_centralities.csv",
            Path("output_files") / "katz_centralities.csv",
        ]

    for path in candidates:
        path = Path(path)
        if not path.exists():
            continue
        df = pd.read_csv(path)
        required = {"species", "Katz_out_H", "Katz_out_P"}
        if not required.issubset(df.columns):
            continue
        df = df[["species", "Katz_out_H", "Katz_out_P"]].copy()
        if df.species.isna().any() or df.species.duplicated().any():
            raise ValueError(f"{path}: species names must be unique and nonempty")
        if len(df) != NTAXA:
            raise ValueError(f"{path}: expected centralities for {NTAXA} taxa")
        scores = df.set_index("species").rename(columns={
            "Katz_out_H": "H",
            "Katz_out_P": "P",
        })
        if not np.isfinite(scores.to_numpy()).all():
            raise ValueError(f"{path}: expected finite Katz out-centralities")
        ranks = scores.rank(method="average", ascending=False)
        if not ranks.apply(lambda col: col.between(1, NTAXA).all()).all():
            raise ValueError(f"{path}: inconsistent ranks")
        return ranks

    # Compatibility fallback for validation workspaces that contain no centrality CSV.
    for filename in ("species_ranks.csv", "reference_settings.csv"):
        path = data / filename
        if not path.exists():
            continue
        df = pd.read_csv(path)
        if filename == "species_ranks.csv":
            df = df[(df.scheme == "common_fraction") &
                    np.isclose(df.parameter, .9, rtol=0, atol=1e-12)]
        else:
            df = df[df.rule == "manuscript"]
        df = df[(df.direction == "out") & df.representation.isin(["H", "P"])]
        if df.empty:
            continue
        ranks = df.pivot(index="species", columns="representation", values="midrank")
        if (set(ranks.columns) != {"H", "P"} or len(ranks) != NTAXA or
                not np.isfinite(df.score).all() or
                not ranks.apply(lambda col: col.between(1, NTAXA).all()).all()):
            raise ValueError(f"{path}: expected complete, finite ranks for 20 taxa in H and P")
        # A tie spanning positions k..m has midrank (k+m)/2.
        if not ranks.rank(method="average").eq(ranks).all().all():
            raise ValueError(f"{path}: inconsistent midranks")
        return ranks
    return None


def top_n(data, dest, n=5, centralities=None):
    """Plot taxa in the top n of any representation, direction, or alpha sample."""
    if not 1 <= n <= NTAXA:
        raise ValueError(f"n must be between 1 and {NTAXA}")
    rank_path = data / "species_ranks.csv"
    if not rank_path.exists():
        raise FileNotFoundError(
            f"{rank_path}: all-alpha species ranks are required to select the top-{n} union"
        )
    rank_data = pd.read_csv(rank_path)
    required = {"scheme", "direction", "representation", "parameter", "species", "score"}
    if not required.issubset(rank_data.columns):
        raise ValueError(f"{rank_path}: missing columns {sorted(required - set(rank_data.columns))}")
    if rank_data[list(required)].isna().any().any() or not np.isfinite(rank_data.score).all():
        raise ValueError(f"{rank_path}: expected complete, finite all-alpha species ranks")
    grouping = ["scheme", "direction", "representation", "parameter"]
    rank_data["rank_min"] = rank_data.groupby(grouping).score.rank(
        method="min", ascending=False
    )
    selected_species = set(rank_data.loc[rank_data.rank_min <= n, "species"])
    ranks = benchmark_ranks(data, centralities)
    if ranks is None:
        print("Leading-taxon figures skipped: supply katz_centralities.csv or "
              "species_ranks.csv/reference_settings.csv.")
        return None
    if not selected_species.issubset(ranks.index):
        missing = sorted(selected_species - set(ranks.index))
        raise ValueError(f"Benchmark centralities are missing selected taxa: {', '.join(missing)}")
    selected = ranks.loc[sorted(selected_species)].sort_values(["P", "H"], kind="stable")
    y = np.arange(len(selected))
    fig, ax = plt.subplots(figsize=(7, 1.65 + .36 * len(y)), constrained_layout=True)
    ax.hlines(y, selected.H, selected.P, color="#aab4b7", lw=1.6)
    ax.scatter(selected.H, y, marker="o", s=65, facecolors="white", edgecolors="#cf461c",
               lw=1.8, label="H  Directed hypergraph", zorder=3)
    ax.scatter(selected.P, y, marker="D", s=21, color="#297a00", label="P  Pangraph", zorder=4)
    ax.set_yticks(y)
    ax.set_yticklabels(selected.index)
    ax.invert_yaxis()
    ax.set(xlim=(.5, NTAXA+.5), xlabel="Out-centrality rank among 20 taxa (1 = highest)")
    ax.set_xticks(sorted({1, 5, 10, 15, NTAXA, n}))
    ax.grid(axis="x", alpha=.17)
    ax.legend(loc="lower left", bbox_to_anchor=(0, 1), frameon=False, ncol=2)
    save(fig, dest / f"coffee_top_{n}.pdf")
    return list(selected.index)


def pair_lookup(frame, direction):
    """Index both orientations. Values are fractions for row taxon higher in H or P."""
    table = {}
    subset = frame[(frame.direction == direction) & (frame["first"] == "H") & (frame.second == "P")]
    for row in subset.itertuples(index=False):
        a, b = row.species_a, row.species_b
        h, p = getattr(row, REVERSED_H), getattr(row, REVERSED_P)
        same, unknown = row.same_order_fraction, row.unresolved_fraction
        fractions = np.array([h, p, same, unknown])
        if (not np.isfinite(fractions).all() or fractions.min() < -1e-10
                or not np.isclose(fractions.sum(), 1, atol=1e-8, rtol=0)):
            raise ValueError(f"Invalid interval fractions for {a}, {b}")
        if (row.scheme, a, b) in table or a == b:
            raise ValueError(f"Duplicate or self pair: {a}, {b}")
        table[row.scheme, a, b] = h, p, same, unknown
        table[row.scheme, b, a] = p, h, same, unknown
    return table


def disagreements(frame, table, direction, dest):
    fig = plt.figure(figsize=(8, 5.2), constrained_layout=True)
    grid = fig.add_gridspec(2, 2, height_ratios=(3, 1))
    ymax = max(10, 10*np.ceil(frame.strict_reversals.max()/10))
    for k, (scheme, ref) in enumerate(zip(SCHEMES, (.1, .9))):
        ax = fig.add_subplot(grid[0, k])
        ax.axvline(ref, color=".55", ls=":", lw=.9)
        for (first, second), (color, style) in STYLES.items():
            g = frame[(frame.direction == direction) & (frame.scheme == scheme) &
                      (frame["first"] == first) & (frame.second == second)].sort_values("parameter")
            if g.empty or not g.total_pairs.eq(NPAIRS).all() or g.parameter.duplicated().any():
                raise ValueError(f"Invalid pair counts or grid for {scheme}, {direction}, {first}/{second}")
            ax.plot(g.parameter.to_numpy(), g.strict_reversals.to_numpy(), color=color, ls=style,
                    lw=1.8, label=f"{first}–{second}")
            marker = g[np.isclose(g.parameter, ref, rtol=0, atol=1e-12)]
            ax.scatter(marker.parameter, marker.strict_reversals, color=color, s=22, zorder=3)
        ax.set(xlabel=AXES[k], ylim=(0, ymax+2))
        ax.set_title(("A   Equal damping per step", "B   Equal fraction of threshold")[k],
                     fontsize=10, loc="left")
        ax.yaxis.set_major_locator(MaxNLocator(integer=True, nbins=5))
        ax.grid(axis="y", alpha=.2)
        if k == 0:
            ax.set_ylabel(f"Strict reversals among {NPAIRS} pairs")
            ax.legend(frameon=False, fontsize=8)
    ax = fig.add_subplot(grid[1, :])
    for y, scheme in enumerate(SCHEMES):
        h, p, same, unknown = table[scheme, "Scale", "Berry Borer"]
        left = 0
        for frac, color, label in zip((h+p, same, unknown), STATE_COLORS, STATES):
            width = 100*frac
            ax.barh(y, width, left=left, color=color, height=.60,
                    label=label if y == 0 else None)
            if width >= 4:
                ax.text(left+width/2, y, f"{width:.1f}", ha="center", va="center", fontsize=8,
                        color="white" if label == "Reversed" else "#14282b")
            left += width
    ax.set(xlim=(0, 100), xlabel="Share of tested interval length (%)")
    ax.set_yticks([0, 1])
    ax.set_yticklabels(["Common α", "Common α ρ(A)"])
    ax.invert_yaxis()
    ax.set_title("C   Scale and Berry Borer in H and P", fontsize=10, loc="left")
    ax.legend(loc="upper center", bbox_to_anchor=(.5, -.43), ncol=3, frameon=False, fontsize=8)
    fig.suptitle(f"Katz {direction}-centrality", fontsize=12)
    save(fig, dest / f"coffee_disagreement_{direction}.pdf")


def interval_table(data, dest):
    path = data / "focal_intervals.csv"
    if not path.exists():
        return
    df = pd.read_csv(path)
    df = df[(df["first"] == "H") & (df.second == "P") & (df.direction == "out")]
    keys = ["scheme", "species_a", "species_b"]
    df = df.sort_values(keys + ["lower"]).copy()
    signs = df.order_first * df.order_second
    df["state"] = signs.map({-1: "reversal", 0: "unresolved", 1: "agreement"})
    if df.state.isna().any() or not (df.upper > df.lower).all():
        raise ValueError("Invalid focal interval")
    # Keep gaps and changes of orientation, even if the category stays the same.
    changed = df[keys+["order_first", "order_second"]].ne(df[keys+["order_first", "order_second"]].shift())
    runs = (changed.any(axis=1) | df.lower.ne(df.upper.shift())).cumsum()
    merged = df.groupby(runs).agg({**dict.fromkeys(keys+["state","lower","order_first","order_second"],"first"),
                                     "upper":"last"})
    merged.rename(columns={"order_first":"H_order","order_second":"P_order"}).to_csv(
        dest/"coffee_focal_ranges.csv", index=False,
        columns=keys+["state","lower","upper","H_order","P_order"])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("katz_rank_validation"))
    parser.add_argument("--fig", type=Path, default=Path("fig"))
    parser.add_argument("--top-n", type=int, default=5, choices=range(1, NTAXA+1), metavar="N")
    parser.add_argument("--centralities", type=Path,
                        help="Katz centrality CSV (default: output_files/katz_centralities.csv)")
    args = parser.parse_args()
    args.fig.mkdir(exist_ok=True, parents=True)
    centralities = args.centralities or Path("output_files/katz_centralities.csv")
    agreement = pd.read_csv(args.data/"agreement.csv")
    pairs = pd.read_csv(args.data/"pair_robustness.csv")
    with plt.rc_context(JOURNAL_RC):
        top_n(args.data, args.fig, args.top_n, centralities)
        for direction in ("out", "in"):
            table = pair_lookup(pairs, direction)
            disagreements(agreement, table, direction, args.fig)
    interval_table(args.data, args.fig)


if __name__ == "__main__":
    main()
