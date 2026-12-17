"""Plot Katz alpha sensitivity and pair-reversal matrices for in/out centrality.

Figures are saved to ``fig/`` with ``in``/``out`` in their filenames.
Pair-reversal matrices read validated pair intervals from
``katz_rank_validation/pair_robustness.csv``.
In-centrality sensitivity plots show three top-ranked taxa with changing
relative ranks across representations.
"""
from contextlib import ExitStack
from pathlib import Path

from matplotlib import colors
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.ticker import MaxNLocator
from matplotlib.transforms import ScaledTranslation
import numpy as np
import pandas as pd
from scipy.interpolate import PchipInterpolator
from scipy.stats import rankdata


ROOT = Path(__file__).resolve().parent
MATRIX_DIR = ROOT / "output_files" / "adjacency_edges_list_files"
OUTPUT_DIR = ROOT / "output_files" / "alpha_sensitivity"
FIG_DIR = ROOT / "fig"
PAIR_DATA_PATH = ROOT / "katz_rank_validation" / "pair_robustness.csv"

GRAPHS = {
    "Pangraph": ("adj_matrix_pangraph.csv", "#297a00"),
    "Levi graph": ("adj_matrix_levi_pangraph.csv", "#4357af"),
    "Hypergraph": ("adj_matrix_hypergraph.csv", "#cf461c"),
}

DRAW_ORDER = tuple(reversed(GRAPHS))
REPRESENTATION_MARKERS = {"Pangraph": "D", "Levi graph": "s", "Hypergraph": "^"}
DIRECTIONS = ("in", "out")
METRICS = ("rank", "normalized centrality")
ALPHA_COUNT = 20
TOP_K = 5
FOCAL_SPECIES = ("Azteca", "Scale", "Berry Borer")
KATZ_FACTOR = 0.99
REVERSED_H = "a_above_in_first_b_above_in_second"
REVERSED_P = "a_below_in_first_b_below_in_second"
DOT_SIZES = {"Pangraph": 18, "Levi graph": 24, "Hypergraph": 30}
LINE_OFFSETS_POINTS = {"Pangraph": -1, "Levi graph": 0, "Hypergraph": 1}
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


def load_adjacency(filename):
    """Load a labeled adjacency matrix and find its spectral radius."""
    frame = pd.read_csv(MATRIX_DIR / filename, sep=";", index_col=0)
    if frame.shape[0] != frame.shape[1]:
        raise ValueError(f"{filename} must contain a square adjacency matrix.")
    if not frame.index.is_unique or not frame.columns.is_unique:
        raise ValueError(f"{filename} must have unique row and column labels.")
    if set(frame.index) != set(frame.columns):
        raise ValueError(f"{filename} must have matching row and column labels.")

    frame = frame.reindex(index=frame.columns)
    matrix = frame.to_numpy(dtype=float)
    labels = list(frame.columns)
    if not np.isfinite(matrix).all():
        raise ValueError(f"{filename} contains non-finite adjacency values.")

    spectral_radius = float(np.max(np.abs(np.linalg.eigvals(matrix))))
    if not np.isfinite(spectral_radius) or spectral_radius <= 0:
        raise ValueError(f"{filename} must have a positive, finite spectral radius.")

    return matrix, labels, spectral_radius


def rank_species(centralities, labels, candidates):
    """Rank the common candidate species from highest to lowest centrality."""
    positions = {label: index for index, label in enumerate(labels)}
    candidate_values = np.array([centralities[positions[species]] for species in candidates])
    ranks = rankdata(-candidate_values, method="min")
    return dict(zip(candidates, ranks))


def measure_species(matrix, labels, alpha, candidates):
    """Measure candidate ranks and centralities normalized to the network maximum."""
    centralities = solve_centralities(matrix, alpha)
    normalized = centralities / centralities.max()
    positions = {label: index for index, label in enumerate(labels)}
    ranks = rank_species(centralities, labels, candidates)
    return {
        species: {
            "rank": ranks[species],
            "normalized centrality": normalized[positions[species]],
        }
        for species in candidates
    }


def common_fraction_coefficients(sample_count=ALPHA_COUNT):
    """Sample damping as a fraction of each representation's spectral threshold."""
    return np.unique(
        np.append(np.linspace(0, KATZ_FACTOR, sample_count + 1)[1:], .9)
    )


def orient_matrix(matrix, direction):
    """Transpose the adjacency matrix only for in-centrality."""
    return matrix if direction == "out" else matrix.T


def measure_coefficient_species(matrices, radii, coefficients, candidates):
    """Measure in- and out-centrality on the shared normalized-alpha grid."""
    results = {}
    for direction in DIRECTIONS:
        for graph_name, (matrix, labels) in matrices.items():
            oriented_matrix = orient_matrix(matrix, direction)
            results[(direction, graph_name)] = [
                measure_species(
                    oriented_matrix,
                    labels,
                    float(coefficient / radii[graph_name]),
                    candidates,
                )
                for coefficient in coefficients
            ]
    return results


def solve_centralities(matrix, alpha):
    """Solve the Katz centrality system for one adjacency matrix and alpha."""
    system = np.eye(matrix.shape[0]) - alpha * matrix
    centralities = np.linalg.solve(system, np.ones(matrix.shape[0]))
    if not np.isfinite(centralities).all():
        raise ValueError(f"Non-finite Katz centrality values at alpha={alpha}.")
    return centralities


def save_centrality_workbooks(
    matrices, radii, common_alpha_values, normalized_alpha_sample_count
):
    centralities_path = OUTPUT_DIR / "katz_centralities_all_alpha_schemes.xlsx"
    phorid_path = OUTPUT_DIR / "phorid_alpha_scenarios.xlsx"
    common_alpha_values = np.asarray(common_alpha_values, dtype=float)
    if (
        common_alpha_values.ndim != 1
        or common_alpha_values.size == 0
        or not np.isfinite(common_alpha_values).all()
        or (common_alpha_values <= 0).any()
        or any((common_alpha_values * rho >= 1).any() for rho in radii.values())
    ):
        raise ValueError(
            "Common alpha values must be finite, positive, and convergent "
            "in every representation."
        )
    if "Phorid" not in matrices["Hypergraph"][1]:
        raise ValueError("Phorid is missing from the hypergraph species.")

    fractional_coefficients = common_fraction_coefficients(
        normalized_alpha_sample_count
    )

    with pd.ExcelWriter(centralities_path, engine="openpyxl") as writer:
        for scheme in ("common_alpha", "common_fraction"):
            for graph_name, (matrix, labels) in matrices.items():
                if scheme == "common_alpha":
                    scenarios = [
                        (
                            float(alpha),
                            float(alpha * radii[graph_name]),
                            f"alpha = {alpha:.12g} (shared absolute alpha)",
                        )
                        for alpha in common_alpha_values
                    ]
                else:
                    scenarios = [
                        (
                            float(coefficient / radii[graph_name]),
                            float(coefficient),
                            f"alpha = {coefficient:.12g} / rho(A)",
                        )
                        for coefficient in fractional_coefficients
                    ]

                for direction in DIRECTIONS:
                    oriented_matrix = matrix if direction == "out" else matrix.T
                    rows = []
                    for alpha, coefficient, formula in scenarios:
                        values = solve_centralities(oriented_matrix, alpha)
                        row = {
                            "alpha absolute value": alpha,
                            "alpha coefficient": coefficient,
                            "alpha formula": formula,
                        }
                        row.update({
                            f"Centrality: {vertex}": float(value)
                            for vertex, value in zip(labels, values)
                        })
                        rows.append(row)

                    sheet_name = (
                        f"{scheme}_{graph_name.replace(' ', '_')}_{direction}"
                    )
                    pd.DataFrame(rows).to_excel(
                        writer, sheet_name=sheet_name, index=False
                    )

    phorid_rows = []
    reference_alphas = {
        graph_name: .9 / radii[graph_name]
        for graph_name in GRAPHS
    }

    species = matrices["Hypergraph"][1]

    def append_phorid_row(scenario, graph_name, direction, alpha, reference_alpha,
                          formula):
        matrix, labels = matrices[graph_name]
        oriented_matrix = matrix if direction == "out" else matrix.T
        scores = solve_centralities(oriented_matrix, alpha)
        phorid_rows.append({
            "scenario": scenario,
            "representation": graph_name,
            "direction": direction,
            "alpha absolute value": alpha,
            "alpha coefficient": alpha * radii[graph_name],
            "alpha formula": formula,
            "reference alpha absolute value": reference_alpha,
            "absolute difference from reference alpha": abs(alpha - reference_alpha),
            "Phorid centrality": float(scores[labels.index("Phorid")]),
            "Phorid rank": int(rank_species(scores, labels, species)["Phorid"]),
        })

    for graph_name in GRAPHS:
        reference_alpha = reference_alphas[graph_name]
        for direction in DIRECTIONS:
            append_phorid_row(
                "reference 0.9/rho(A)",
                graph_name,
                direction,
                reference_alpha,
                reference_alpha,
                f"alpha = 0.9 / rho(A) for {graph_name}",
            )

    for reference_graph, reference_alpha in reference_alphas.items():
        closest_common_alpha = min(
            common_alpha_values,
            key=lambda alpha: abs(alpha - reference_alpha),
        )
        for graph_name in GRAPHS:
            for direction in DIRECTIONS:
                append_phorid_row(
                    "nearest shared common alpha",
                    graph_name,
                    direction,
                    float(closest_common_alpha),
                    reference_alpha,
                    f"alpha = {closest_common_alpha:.12g} (shared absolute alpha)",
                )

    pd.DataFrame(phorid_rows).to_excel(
        phorid_path, sheet_name="Phorid", index=False, engine="openpyxl"
    )
    print(f"Saved {centralities_path}")
    print(f"Saved {phorid_path}")


def offset_transform(axis, graph_name, extra_points=0):
    offset = ScaledTranslation(
        0,
        (LINE_OFFSETS_POINTS[graph_name] + extra_points) / 72,
        axis.figure.dpi_scale_trans,
    )
    return axis.transData + offset


def set_coefficient_axis(axis):
    axis.set_xlim(0, 1)
    axis.set_xticks(np.linspace(0, 1, 6))
    axis.set_xlabel(r"Normalized damping parameter $\alpha\rho(A)$")


def set_absolute_alpha_axis(axis, alpha_max):
    axis.set_xlim(0, alpha_max * 1.02)
    axis.xaxis.set_major_locator(MaxNLocator(nbins=6))
    axis.set_xlabel(r"Damping parameter $\alpha$")


def plot_trajectory(axis, alpha_values, values, metric, **kwargs):
    if metric == "rank":
        return axis.step(alpha_values, values, where="mid", **kwargs)

    smooth_alpha = np.linspace(alpha_values[0], alpha_values[-1], 300)
    smooth_values = PchipInterpolator(alpha_values, values)(smooth_alpha)
    return axis.plot(smooth_alpha, smooth_values, **kwargs)


def initial_dot_offsets(axis, alpha, values_by_graph):
    display_y = {
        graph_name: offset_transform(axis, graph_name)
        .transform((alpha, value))[1]
        * 72
        / axis.figure.dpi
        for graph_name, value in values_by_graph.items()
    }
    ordered = sorted(display_y, key=display_y.get)
    offsets = {graph_name: 0 for graph_name in values_by_graph}

    start = 0
    while start < len(ordered):
        end = start + 1
        while end < len(ordered):
            previous = ordered[end - 1]
            current = ordered[end]
            required_gap = (
                np.sqrt(DOT_SIZES[previous])
                + np.sqrt(DOT_SIZES[current])
            ) / 2 + 2
            if display_y[current] - display_y[previous] >= required_gap:
                break
            end += 1

        cluster = ordered[start:end]
        if len(cluster) > 1:
            spacing = max(
                (
                    np.sqrt(DOT_SIZES[left])
                    + np.sqrt(DOT_SIZES[right])
                ) / 2 + 2
                for left, right in zip(cluster, cluster[1:])
            )
            center = np.mean([display_y[graph_name] for graph_name in cluster])
            for index, graph_name in enumerate(cluster):
                target = center + (index - (len(cluster) - 1) / 2) * spacing
                offsets[graph_name] = target - display_y[graph_name]
        start = end

    return offsets


def representation_handles():
    return [
        Line2D(
            [0],
            [0],
            color=GRAPHS[graph_name][1],
            marker=REPRESENTATION_MARKERS[graph_name],
            markerfacecolor="none",
            markeredgecolor=GRAPHS[graph_name][1],
            label=graph_name,
        )
        for graph_name in GRAPHS
    ]


def pair_lookup(frame, direction):
    table = {}
    subset = frame[
        (frame.direction == direction)
        & (frame["first"] == "H")
        & (frame.second == "P")
    ]
    for row in subset.itertuples(index=False):
        a, b = row.species_a, row.species_b
        h, p = getattr(row, REVERSED_H), getattr(row, REVERSED_P)
        fractions = np.array(
            [h, p, row.same_order_fraction, row.unresolved_fraction]
        )
        if (
            not np.isfinite(fractions).all()
            or fractions.min() < -1e-10
            or not np.isclose(fractions.sum(), 1, atol=1e-8, rtol=0)
        ):
            raise ValueError(f"Invalid interval fractions for {a}, {b}")
        if (row.scheme, a, b) in table or a == b:
            raise ValueError(f"Duplicate or self pair: {a}, {b}")
        table[row.scheme, a, b] = h, p
        table[row.scheme, b, a] = p, h
    return table


def pair_reversal_matrix(names, table, direction):
    """Plot H/P reversal coverage with one triangle per alpha comparison scheme."""
    short_names = {
        "Pheidole synanthropica": "P. synanthropica",
        "Pheidole protensa": "P. protensa",
        "Azya orbigera": "A. orbigera",
        "Solenopsis geminata": "S. geminata",
        "Solenopsis picea": "S. picea",
        "Wasamannia auropunctata": "W. auropunctata",
        "White Halo Fungus": "White Halo",
    }
    labels = [short_names.get(name) or name for name in names]
    pangraph_color = "#0072B2"
    hypergraph_color = "#D55E00"

    fig, ax = plt.subplots(
        figsize=(max(7.1, .65 * len(names) + 2.5),
                 max(6.45, .65 * len(names) + 2.0))
    )
    fig.subplots_adjust(left=.23, bottom=.22, right=.94, top=.81)
    ax.set_xlim(-.5, len(names) - .5)
    ax.set_ylim(len(names) - .5, -.5)

    for i, row_name in enumerate(names):
        for j, column_name in enumerate(names):
            if i == j:
                ax.add_patch(
                    Rectangle(
                        (j - .5, i - .5), 1, 1, facecolor="#E2E5E5",
                        edgecolor="#D2DADD", lw=.7
                    )
                )
                continue

            scheme = "common_alpha" if i > j else "common_fraction"
            h, p = table[scheme, row_name, column_name]
            amount = np.clip(h + p, 0, 1)
            # Use hue for which representation more often ranks the row higher.
            base_color = pangraph_color if p > h else hypergraph_color
            base = np.array(colors.to_rgb(base_color))
            fill = 1 - amount * (1 - base)
            ax.add_patch(
                Rectangle(
                    (j - .5, i - .5), 1, 1, facecolor=fill,
                    edgecolor="#D2DADD", lw=.7
                )
            )
            ax.text(
                j, i, f"{100 * amount:.1f}", ha="center", va="center",
                fontsize=8, color="white" if amount > .75 else "#192D35"
            )

    ax.set_xticks(range(len(names)))
    ax.set_xticklabels(labels, rotation=35, ha="right")
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels(labels)
    ax.tick_params(length=0)
    for spine in ax.spines.values():
        spine.set_visible(False)

    fig.text(
        .035, .955,
        f"{direction.title()}-centrality reversals among {len(names)} taxa",
        fontsize=14, weight="bold"
    )
    fig.text(
        .035, .913,
        f"Included taxa rank in any representation's top {TOP_K} at a tested α.",
        fontsize=9
    )
    fig.text(
        .035, .889,
        "Cells give the percentage of tested interval length with a confirmed H–P reversal.",
        fontsize=9
    )
    fig.text(
        .035, .856, "Below diagonal: common α      Above diagonal: common α ρ(A)",
        fontsize=10
    )
    fig.text(
        .035, .074,
        "During a reversal, the row taxon ranks higher than the column taxon in:",
        fontsize=9
    )
    fig.text(.035, .037, "■  Pangraph", color=pangraph_color, weight="bold")
    fig.text(
        .32, .037, "■  Directed hypergraph",
        color=hypergraph_color, weight="bold"
    )
    fig.savefig(
        FIG_DIR / f"pair_reversal_matrix_{direction}.pdf", bbox_inches="tight"
    )
    plt.close(fig)


def top_species_in_sweeps(sweeps):
    """Return taxa ranking in the top K in any supplied representation sweep."""
    return {
        species
        for sweep in sweeps
        for measurements in sweep
        for species, values in measurements.items()
        if values["rank"] <= TOP_K
    }


def restrict_species(results, species_names):
    """Keep the selected taxa in each set of measured sweep results."""
    return {
        key: [
            {species: measurements[species] for species in species_names}
            for measurements in sweep
        ]
        for key, sweep in results.items()
    }


def select_order_changing_species(coefficient_results, candidates):
    """Rank top taxa by disagreement across representations at shared alpha values."""
    rank_change_scores = {species: 0 for species in candidates}
    representation_sweeps = [
        coefficient_results[("in", graph_name)]
        for graph_name in GRAPHS
    ]
    for measurements_by_graph in zip(*representation_sweeps):
        for species in candidates:
            ranks = [
                measurements[species]["rank"]
                for measurements in measurements_by_graph
            ]
            rank_change_scores[species] += max(ranks) - min(ranks)

    changing_species = [
        species for species in candidates if rank_change_scores[species] > 0
    ]
    selected = sorted(
        changing_species,
        key=lambda species: -rank_change_scores[species],
    )[:3]
    if len(selected) != 3:
        raise ValueError(
            "Fewer than three top species change rank across representations "
            "in the in-centrality sweep."
        )
    return selected


def plot_species_pdf(
    absolute_alpha_values_by_graph,
    absolute_results,
    coefficient_values_by_graph,
    coefficient_results,
    species_names,
    alpha_max,
    direction,
    focal_species,
):
    """Plot rank and normalized-centrality sensitivity for one direction."""
    output_species_count = TOP_K if direction == "out" else len(species_names)
    output_path = FIG_DIR / (
        f"rank_sensitivity_to_alpha_{direction}_"
        f"top{output_species_count}_spaced.pdf"
    )
    focal_pdf_paths = {
        species: FIG_DIR
        / f"rank_sensitivity_to_alpha_{direction}_{species.replace(' ', '_')}.pdf"
        for species in focal_species
        if species in species_names
    }
    coefficient_series_by_graph = {
        graph_name: coefficient_results[(direction, graph_name)]
        for graph_name in GRAPHS
    }

    with ExitStack() as stack:
        pdf = stack.enter_context(PdfPages(output_path))
        focal_pdfs = {
            species: stack.enter_context(PdfPages(path))
            for species, path in focal_pdf_paths.items()
        }
        for species in species_names:
            figure, axes = plt.subplots(2, 2, figsize=(12, 8), squeeze=False)
            panel_data = []
            for row, metric in enumerate(METRICS):
                for column, (x_values_by_graph, series_by_graph, x_type) in enumerate(
                    (
                        (
                            absolute_alpha_values_by_graph,
                            absolute_results,
                            r"damping parameter $\alpha$",
                        ),
                        (
                            coefficient_values_by_graph,
                            coefficient_series_by_graph,
                            r"normalized damping parameter $\alpha\rho(A)$",
                        ),
                    )
                ):
                    axis = axes[row, column]
                    initial_values = {}
                    for graph_name in DRAW_ORDER:
                        graph_x_values = x_values_by_graph[graph_name]
                        values = np.array([
                            result[species][metric]
                            for result in series_by_graph[graph_name]
                        ])
                        color = GRAPHS[graph_name][1]
                        plot_trajectory(
                            axis,
                            graph_x_values,
                            values,
                            metric,
                            color=color,
                            linewidth=1.5,
                            alpha=0.4,
                            transform=(
                                axis.transData
                                if metric == "rank"
                                else offset_transform(axis, graph_name)
                            ),
                        )
                        axis.scatter(
                            graph_x_values[1:],
                            values[1:],
                            facecolors="none",
                            edgecolors=color,
                            marker=REPRESENTATION_MARKERS[graph_name],
                            s=DOT_SIZES[graph_name],
                            alpha=0.82,
                            zorder=3,
                        )
                        initial_values[graph_name] = values[0]

                    if x_type == r"damping parameter $\alpha$":
                        set_absolute_alpha_axis(axis, alpha_max)
                    else:
                        set_coefficient_axis(axis)
                    axis.set_title(f"{direction.title()} {metric} vs {x_type}")
                    axis.grid(True, alpha=0.25)
                    if metric == "rank":
                        axis.invert_yaxis()
                        axis.set_ylabel("Rank among species (1 = highest)")
                        axis.yaxis.set_major_locator(MaxNLocator(integer=True))
                    else:
                        axis.set_ylabel("Centrality / network maximum")
                        axis.set_ylim(0, 1.05)
                    panel_data.append(
                        (axis, initial_values, metric, x_values_by_graph)
                    )

            figure.suptitle(
                f"Sensitivity of Katz {direction}-centrality to damping "
                f"parameters: {species}"
            )
            figure.legend(
                handles=representation_handles(),
                loc="upper center",
                bbox_to_anchor=(0.5, 0.94),
                ncol=len(GRAPHS),
                frameon=False,
            )
            figure.tight_layout(rect=(0, 0, 1, 0.88))
            figure.canvas.draw()
            for axis, initial_values, metric, x_values_by_graph in panel_data:
                offsets = initial_dot_offsets(
                    axis,
                    x_values_by_graph[next(iter(GRAPHS))][0],
                    initial_values,
                )
                for graph_name in DRAW_ORDER:
                    axis.scatter(
                        [x_values_by_graph[graph_name][0]],
                        [initial_values[graph_name]],
                        facecolors="none",
                        edgecolors=GRAPHS[graph_name][1],
                        marker=REPRESENTATION_MARKERS[graph_name],
                        s=DOT_SIZES[graph_name],
                        alpha=0.82,
                        zorder=4,
                        transform=(
                            axis.transData
                            if metric == "rank"
                            else offset_transform(axis, graph_name, offsets[graph_name])
                        ),
                    )
            pdf.savefig(figure, bbox_inches="tight")
            if species in focal_pdfs:
                focal_pdfs[species].savefig(figure, bbox_inches="tight")
            plt.close(figure)

    print(f"Saved {output_path}")
    for path in focal_pdf_paths.values():
        print(f"Saved {path}")


def main():
    # Load representations and calculate graph-specific convergence limits.
    matrices = {}
    radii = {}
    for graph_name, (filename, _) in GRAPHS.items():
        matrix, labels, spectral_radius = load_adjacency(filename)
        matrices[graph_name] = (matrix, labels)
        radii[graph_name] = spectral_radius
        print(
            f"{graph_name}: spectral radius={spectral_radius:.8g}, "
            f"alpha max={KATZ_FACTOR / spectral_radius:.8g}"
        )

    # Build common-absolute and graph-specific alpha grids.
    maximum_alphas = {
        graph_name: KATZ_FACTOR / radii[graph_name]
        for graph_name in GRAPHS
    }
    common_max = min(maximum_alphas.values())
    print(f"Common-alpha workbook sweep maximum: {common_max:.8g}")
    common_alpha_values = np.linspace(0, common_max, ALPHA_COUNT + 1)[1:]
    print(
        f"Common-alpha workbook values: "
        f"{np.array2string(common_alpha_values, precision=8)}"
    )
    absolute_alpha_values_by_graph = {}
    absolute_interval_counts = {}
    for graph_name, maximum_alpha in maximum_alphas.items():
        interval_count = int(np.ceil(maximum_alpha / (common_max / ALPHA_COUNT)))
        absolute_interval_counts[graph_name] = interval_count
        absolute_alpha_values_by_graph[graph_name] = np.linspace(
            0, maximum_alpha, interval_count + 1
        )[1:]
    normalized_alpha_sample_count = int(round(np.mean(
        list(absolute_interval_counts.values())
    )))

    # Use hypergraph species as the common candidate set in every representation.
    candidates = matrices["Hypergraph"][1]
    coefficient_values = common_fraction_coefficients(
        normalized_alpha_sample_count
    )
    coefficient_values_by_graph = {
        graph_name: coefficient_values
        for graph_name in GRAPHS
    }
    for graph_name, (_, labels) in matrices.items():
        missing = [species for species in candidates if species not in labels]
        if missing:
            raise ValueError(
                f"{graph_name} is missing hypergraph species: {', '.join(missing)}"
            )
    # Measure both orientations over each graph's absolute-alpha sweep.
    absolute_results_by_direction = {}
    for direction in DIRECTIONS:
        results = {}
        for graph_name, (matrix, labels) in matrices.items():
            oriented_matrix = orient_matrix(matrix, direction)
            results[graph_name] = [
                measure_species(oriented_matrix, labels, alpha, candidates)
                for alpha in absolute_alpha_values_by_graph[graph_name]
            ]
        absolute_results_by_direction[direction] = results

    # Measure both orientations on the shared normalized-alpha grid.
    coefficient_results = measure_coefficient_species(
        matrices, radii, coefficient_values, candidates
    )
    # Collect taxa that enter the top five in any relevant representation sweep.
    top_species = top_species_in_sweeps([
        *coefficient_results.values(),
        *absolute_results_by_direction["out"].values(),
    ])
    species_names = [species for species in candidates if species in top_species]
    if not species_names:
        raise ValueError(f"No species ranked in the top {TOP_K} for any representation.")

    # Keep a separate top-five union for each direction's pair matrix.
    pair_species_names_by_direction = {}
    for direction in DIRECTIONS:
        direction_sweeps = [
            coefficient_results[(direction, graph_name)]
            for graph_name in GRAPHS
        ]
        direction_sweeps.extend(
            absolute_results_by_direction[direction].values()
        )
        direction_top_species = top_species_in_sweeps(direction_sweeps)
        pair_species_names_by_direction[direction] = [
            species for species in candidates if species in direction_top_species
        ]

    in_species_names = select_order_changing_species(
        coefficient_results, pair_species_names_by_direction["in"]
    )
    print(
        f"Selected top-{TOP_K} species union for coefficient sweep ({len(species_names)}): "
        + ", ".join(species_names)
    )
    print(
        "Selected in-centrality top species that change order across representations: "
        + ", ".join(in_species_names)
    )
    plot_species_names = list(dict.fromkeys(species_names + in_species_names))
    coefficient_results = restrict_species(coefficient_results, plot_species_names)
    absolute_results_by_direction = {
        direction: restrict_species(results, plot_species_names)
        for direction, results in absolute_results_by_direction.items()
    }

    # Write workbooks and create matching plots for both centrality directions.
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    save_centrality_workbooks(
        matrices, radii, common_alpha_values, normalized_alpha_sample_count
    )
    pair_data = pd.read_csv(PAIR_DATA_PATH)
    pair_tables = {
        direction: pair_lookup(pair_data, direction)
        for direction in DIRECTIONS
    }
    with plt.rc_context(JOURNAL_RC):
        for direction, names, focal_species in (
            ("out", species_names, FOCAL_SPECIES),
            ("in", in_species_names, in_species_names),
        ):
            plot_species_pdf(
                absolute_alpha_values_by_graph,
                absolute_results_by_direction[direction],
                coefficient_values_by_graph,
                coefficient_results,
                names,
                max(maximum_alphas.values()),
                direction,
                focal_species,
            )
            pair_reversal_matrix(
                pair_species_names_by_direction[direction],
                pair_tables[direction],
                direction,
            )


if __name__ == "__main__":
    main()
