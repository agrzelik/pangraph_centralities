"""Validate representation-dependent Katz ranks on the coffee-network CSVs.

Run next to 3_get_centralities.py:
    python validate_katz_ranks.py
    python validate_katz_ranks.py --focus "Scale" "Berry Borer" --steps 501

Requires numpy, scipy, pandas and matplotlib. All matrices use source rows.
H defines the fundamental taxa. Solve on full matrices, then rank only those taxa.
The CSV files and PDF figures are written to --output. Use a separate output
directory for each dataset. A fraction is a fraction of parameter interval
length, not a p-value, probability, or confidence interval.
"""
import argparse
import csv
from itertools import combinations
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.linalg import eigvals, lu_factor, lu_solve
from scipy.stats import kendalltau

FILES = {"H": "adj_matrix_hypergraph.csv", "P": "adj_matrix_pangraph.csv",
         "L": "adj_matrix_levi_pangraph.csv"}
NAMES = {"H": "Directed hypergraph", "P": "Pangraph", "L": "Levi digraph"}
DIRECTIONS = ("out", "in")
RTOL, ATOL = 1e-9, 1e-12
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


def load_matrix(path):
    # Read strings first so numeric-looking taxon names retain their identity.
    with path.open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.reader(f, delimiter=";"))
    if not rows or not rows[0]:
        raise ValueError(f"{path}: empty file")
    labels = [v.strip() for v in rows[0][1:]]
    n = len(labels)
    if (not n or len(set(labels)) != n or "" in labels or len(rows) != n+1
            or any(len(row) != n+1 for row in rows[1:])):
        raise ValueError(f"{path}: expected a square, uniquely labeled matrix with an index column")
    index = [row[0].strip() for row in rows[1:]]
    A = np.array([row[1:] for row in rows[1:]], dtype=float)
    if set(index) == set(labels):
        order = {name: i for i, name in enumerate(index)}
        A = A[[order[name] for name in labels]]
    elif index != list(map(str, range(n))):
        raise ValueError(f"{path}: row names must match columns or be the original 0-based row index")
    if not np.isfinite(A).all() or (A < 0).any():
        raise ValueError(f"{path}: expected finite, nonnegative entries")
    return labels, A


def katz(A, alpha, species_indices):
    """One LU factorization for out and in. Also bound numerical residual effects."""
    M = np.eye(len(A)) - alpha*A
    lu = lu_factor(M)
    b = np.ones(len(A))
    result = {}
    for trans, direction in enumerate(DIRECTIONS):
        x = lu_solve(lu, b, trans=trans)
        matrix = M.T if trans else M
        # A nonnegative resolvent B gives |B r| <= ||r||_inf * B 1.
        # Allow for rounding in construction of M and residual evaluation.
        roundoff = (len(x)+4)*np.finfo(float).eps * (
            (np.abs(matrix) @ np.abs(x)) + np.abs(x) + 1)
        eps = np.max(np.abs(matrix @ x - b) + 4*roundoff)
        if not np.isfinite(eps) or eps >= 1e-4 or not np.all(x > 0):
            raise ArithmeticError(f"Unreliable solve at alpha={alpha:g}; inspect conditioning")
        y = x[species_indices]
        result[direction] = (y, y/(1+eps), y/(1-eps))
    return result


def midranks(scores):
    """Rank 1 highest. Numerically indistinguishable scores share a midrank."""
    order = np.argsort(-scores, kind="stable")
    ranks = np.empty(len(scores))
    i = 0
    while i < len(scores):
        j = i + 1
        while j < len(scores) and np.isclose(scores[order[j]], scores[order[i]],
                                              rtol=RTOL, atol=ATOL):
            j += 1
        ranks[order[i:j]] = (i+1+j)/2
        i = j
    return ranks


def order_bounds(low, high, i, j):
    """+1 or -1 only if the two score enclosures are strictly separated."""
    gap = ATOL + RTOL*np.maximum(high[..., i], high[..., j])
    return ((low[..., i] > high[..., j] + gap).astype(int)
            - (low[..., j] > high[..., i] + gap).astype(int))


def trajectories(grid, matrices, scales, positions, species, scheme):
    data = {}
    rows = []
    for name, A in matrices.items():
        series = [katz(A, t*scales[name], positions[name]) for t in grid]
        for direction in DIRECTIONS:
            score, low, high = (np.stack(col) for col in zip(*(s[direction] for s in series)))
            ranks = np.array([midranks(y) for y in score])
            data[name, direction] = score, low, high, ranks
            for k, t in enumerate(grid):
                rows.extend((scheme, direction, name, t, t*scales[name], sp, value, rank)
                            for sp, value, rank in zip(species, score[k], ranks[k]))
    return data, rows


def compare(grid, data, species, scheme, focus, output):
    all_i, all_j = np.triu_indices(len(species), 1)
    weights = np.diff(grid)/(grid[-1]-grid[0])
    summaries, global_rows, focal_rows = [], [], []
    fig, axes = plt.subplots(2, 2, figsize=(11, 7.5), sharex=True, layout="constrained")
    for col, direction in enumerate(DIRECTIONS):
        for color, (first, second) in zip(["#0072B2", "#D55E00", "#009E73"], combinations(FILES, 2)):
            tau, inversion = [], []
            orders, interval_orders = [], []
            for key in (first, second):
                _, low, high, _ = data[key, direction]
                orders.append(order_bounds(low, high, all_i, all_j))
                # Every Katz score is nondecreasing in alpha for A >= 0, beta=1:
                # bound each score over [t_k,t_{k+1}] using both endpoints.
                interval_orders.append(order_bounds(low[:-1], high[1:], all_i, all_j))
            a, b = orders
            u, v = interval_orders
            reverse = a*b == -1
            for k, t in enumerate(grid):
                r = data[first, direction][3][k]
                s = data[second, direction][3][k]
                coefficient = (kendalltau(r, s).statistic if np.ptp(r) and np.ptp(s) else np.nan)
                tau.append(coefficient)
                inversion.append(reverse[k].mean())
                global_rows.append((scheme, direction, first, second, t, coefficient,
                                    int(reverse[k].sum()), int((a[k]*b[k]==1).sum()),
                                    int((a[k]*b[k]==0).sum()), len(all_i)))
            positive = weights @ ((u == 1) & (v == -1))
            negative = weights @ ((u == -1) & (v == 1))
            same = weights @ (u*v == 1)
            for q, (i, j) in enumerate(zip(all_i, all_j)):
                summaries.append((scheme, direction, first, second, species[i], species[j],
                                  positive[q], negative[q], same[q],
                                  max(0., 1-positive[q]-negative[q]-same[q]),
                                  int(reverse[:, q].sum()), len(grid),
                                  bool(np.all((u[:, q] == 1) & (v[:, q] == -1))),
                                  bool(np.all((u[:, q] == -1) & (v[:, q] == 1)))))
            label = f"{first} vs {second}"
            axes[0, col].plot(grid, tau, label=label, color=color)
            axes[1, col].plot(grid, inversion, color=color)
            if focus:
                p, q = (species.index(sp) for sp in focus)
                for k in range(len(weights)):
                    signs = [int(order_bounds(data[key, direction][1][k],
                                              data[key, direction][2][k+1], p, q))
                             for key in (first, second)]
                    focal_rows.append((scheme, direction, first, second, *focus,
                                       grid[k], grid[k+1], *signs))
        axes[0, col].set(title=f"Katz {direction}-centrality", ylim=(-1.04, 1.04))
        axes[1, col].set(ylim=(-.02, 1.02), xlabel=axis_label(scheme))
    axes[0, 0].legend()
    axes[0, 0].set_ylabel("Kendall τ-b")
    axes[1, 0].set_ylabel("Strict reversals / all species pairs")
    fig.savefig(output/f"agreement_{scheme}.pdf")
    plt.close(fig)
    return summaries, global_rows, focal_rows


def axis_label(scheme):
    return "Common numerical α" if scheme == "common_alpha" else "Common fraction of spectral threshold  (α ρ)"


def plot_focus(grid, data, species, focus, scheme, output):
    i, j = [species.index(name) for name in focus]
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), layout="constrained")
    for ax, direction in zip(axes, DIRECTIONS):
        for key in FILES:
            score = data[key, direction][0]
            gap = np.log(score[:, i]) - np.log(score[:, j])
            ax.plot(grid, gap, label=NAMES[key])
        ax.axhline(0, color="0.4", linewidth=.8)
        ax.set(title=f"Katz {direction}-centrality", xlabel=axis_label(scheme))
    axes[0].set_ylabel(f"log score ratio\n{focus[0]} / {focus[1]}")
    axes[1].legend()
    fig.savefig(output/f"focal_pair_{scheme}.pdf")
    plt.close(fig)


def references(matrices, radii, positions, species):
    rows = []
    for name, A in matrices.items():
        rho = radii[name]
        for rule in ("attached_script", "manuscript"):
            alpha = 1. if np.isclose(rho, 0) else (.1 if rule=="attached_script" else .9/rho)
            valid = alpha*rho < 1
            result = katz(A, alpha, positions[name]) if valid else None
            for direction in DIRECTIONS:
                scores = result[direction][0] if valid else np.full(len(species), np.nan)
                ranks = midranks(scores) if valid else scores
                rows.extend((rule, name, direction, rho, alpha, alpha*rho, valid, s, y, r)
                            for s, y, r in zip(species, scores, ranks))
    return rows


def save(output, name, columns, rows):
    pd.DataFrame(rows, columns=columns.split()).to_csv(output/f"{name}.csv", index=False)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--matrices", type=Path, default=Path("output_files/adjacency_edges_list_files"))
    ap.add_argument("--output", type=Path, default=Path("katz_rank_validation"))
    ap.add_argument("--steps", type=int, default=301, help="Grid points per sweep")
    ap.add_argument("--lower", type=float, default=.01, help="Lower fraction of convergence threshold")
    ap.add_argument("--upper", type=float, default=.99, help="Upper fraction of convergence threshold")
    ap.add_argument("--focus", nargs=2, metavar=("SPECIES_A", "SPECIES_B"),
                    help="Exact hypergraph column names for a prespecified species pair")
    ap.add_argument("--acyclic-scale", type=float, default=1.,
                    help="Common-alpha scale when all matrices have zero radius (no finite threshold)")
    args = ap.parse_args()
    if not (0 < args.lower < args.upper < 1 and args.steps >= 3 and
            np.isfinite(args.acyclic_scale) and args.acyclic_scale > 0):
        ap.error("Require 0 < lower < upper < 1, steps >= 3, and a positive acyclic scale.")
    labels, matrices, positions, radii = {}, {}, {}, {}
    for key, file in FILES.items():
        labels[key], matrices[key] = load_matrix(args.matrices/file)
        radii[key] = float(eigvals(matrices[key]).real.max())
    species = labels["H"]
    if len(species) < 2:
        ap.error("At least two species are needed for a rank comparison.")
    for key, names in labels.items():
        missing = set(species)-set(names)
        if missing:
            ap.error(f"{key} lacks fundamental taxa: {sorted(missing)}")
        lookup = {s: i for i, s in enumerate(names)}
        positions[key] = [lookup[s] for s in species]
    if args.focus and (len(set(args.focus)) != 2 or not set(args.focus) <= set(species)):
        ap.error(f"Choose two distinct taxa from: {', '.join(species)}")
    output = args.output
    output.mkdir(parents=True, exist_ok=True)
    if any(output.iterdir()):
        ap.error(f"Choose an empty output directory to avoid mixing results: {output}")
    all_ranks, all_summary, all_global, all_focus = [], [], [], []
    base = np.linspace(args.lower, args.upper, args.steps)
    max_rho = max(radii.values())
    scale = 1/max_rho if max_rho > 0 else args.acyclic_scale
    common = base*scale
    if common[0] <= .1 <= common[-1]:
        common = np.unique(np.append(common, .1))
    sweeps = [("common_alpha", common, dict.fromkeys(FILES, 1.))]
    if min(radii.values()) > 0:
        relative = np.unique(np.append(base, .9)) if base[0] <= .9 <= base[-1] else base
        sweeps.append(("common_fraction", relative, {k: 1/r for k, r in radii.items()}))
    else:
        print("Common-fraction sweep omitted: a zero spectral radius has no finite threshold.")
    with plt.rc_context(JOURNAL_RC):
        for scheme, grid, scales in sweeps:
            data, rows = trajectories(grid, matrices, scales, positions, species, scheme)
            all_ranks.extend(rows)
            summary, agreement, focal = compare(grid, data, species, scheme, args.focus, output)
            all_summary.extend(summary)
            all_global.extend(agreement)
            all_focus.extend(focal)
            if args.focus:
                plot_focus(grid, data, species, args.focus, scheme, output)
    save(output, "species_ranks", "scheme direction representation parameter alpha species score midrank", all_ranks)
    save(output, "pair_robustness", "scheme direction first second species_a species_b "
         "a_above_in_first_b_above_in_second a_below_in_first_b_below_in_second "
         "same_order_fraction unresolved_fraction reversed_grid_points total_grid_points "
         "first_direction_all_intervals second_direction_all_intervals", all_summary)
    save(output, "agreement", "scheme direction first second parameter kendall_tau_b "
         "strict_reversals strict_agreements tied_or_uncertain total_pairs", all_global)
    if args.focus:
        save(output, "focal_intervals", "scheme direction first second species_a species_b "
             "lower upper order_first order_second", all_focus)
    save(output, "reference_settings", "rule representation direction rho alpha alpha_rho "
         "convergent species score midrank", references(matrices, radii, positions, species))
    print(f"Results for {len(species)} fundamental taxa: {output.resolve()}")
    print("Pair robustness columns are fractions of interval length. The first two are "
          "lower bounds for the two opposite reversal directions. Unresolved includes ties "
          "and intervals too wide to separate scores; increase --steps to tighten bounds.")


if __name__ == "__main__":
    main()
