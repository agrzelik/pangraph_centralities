# Pangraph centrality analysis

![License](https://img.shields.io/badge/License-BSD_3--Clause-blue.svg)
![Python](https://img.shields.io/badge/python-3.13-blue.svg)
[![DOI](https://zenodo.org/badge/1124327739.svg)](https://doi.org/10.5281/zenodo.18756769)

## Project overview
This project supports the article **[Pangraphs as models of higher order interactions](https://arxiv.org/abs/2502.10141)**. Starting with a pangraph, representing **[a coffee agroecosystem](https://www.annualreviews.org/content/journals/10.1146/annurev-ecolsys-120213-091923)**, it constructs alternative graph representations, computes Katz centrality values, and visualises them using heatmaps. This compares the structural importance of fundamental vertices according to different graph representations (hypergraph, pangraph, and pangraph's Levi graph). The program also computes the degree measures for any pangraph based on its Levi graph adjacency matrix.

---
## Installation & setup
To ensure all dependencies are compatible with Python 3.13, install the required packages using the provided `requirements.txt` file:

```bash
# Install dependencies
pip install -r requirements.txt

# Run the complete pipeline
python run_all.py
```
The key output files are: `output_files/heatmap_in.pdf`, `output_files/heatmap_out.pdf`, `output_files/katz_centralities.csv`

## Workflow & methodology

The analysis is divided into four steps:

### 1. Graph representations
The pipeline converts the initial, unweighted adjacency matrix of the pangraph's Levi graph (`files/pangraph_levi_adjacency.csv`) into three distinct edge lists:
* **hypergraph**
* **pangraph** 
* **pangraph's Levi graph** 

### 2. Adjacency matrix construction
In this step, adjacency lists are transformed into **adjacency matrices**. Here, the code computes:
* **in-degree** and **out-degree** for all fundamental vertices,
* a merged DataFrame containing structural properties for downstream analysis.

### 3. Katz centrality computation
We compute **Katz centralities** to measure the relative influence of vertices within the network. 

The calculation uses the following matrix formula:

$$C_{Katz} = (I - \alpha A^T)^{-1} \cdot \beta$$

Where:
* $I$ is the identity matrix.
* $\alpha$ is a free parameter set to 0.9 times the inversion of the leading eigenvalue.
* $A^T$ is the transposed adjacency matrix.
* $\beta$ is a free parameter set to 1. 

For an alpha-sensitivity analysis, run `python 5_plot_alpha_sensitivity.py` after generating the adjacency matrices. It selects species that rank in the top five in any representation or direction on the common alpha-coefficient sweep, or in any representation on the out-centrality absolute-alpha sweep. Direction-specific pair-reversal matrices use the union of species in the top five at any tested setting. The out-centrality sensitivity PDF covers the selected species union and is accompanied by separate PDFs for Azteca, Scale, and Berry Borer. The in-centrality sensitivity PDF shows three top species with the greatest rank disagreement across representations and has a separate PDF for each. Summary plots use the common coefficient `alpha * rho(A)` on the x-axis, which is the fraction of the allowed range `1 / rho(A)`; each representation uses `alpha = coefficient / rho(A)`. The sweep reaches a coefficient of `0.99`, below the convergence boundary. Each per-species page has four panels: rank and normalized centrality against absolute alpha, and rank and normalized centrality against the common coefficient. The absolute-alpha panels extend each representation to its own `0.99 / rho(A)` maximum. Ranks are calculated among species only, excluding representation-specific edge-nodes; rank trajectories use integer y-axis ticks and normalized centrality uses smoothed curves. Common-absolute-alpha values remain in the workbook exports and per-species panels. Figures use Arial, the Science Advances-compatible sans-serif font, custom mathtext, and embedded TrueType PDF/PS fonts. Markers have different sizes and slight transparency; representation colors are identified in a legend. Normalized-centrality curves and initial markers use small pixel-scale offsets.

Running `plot_coffee.py` generates the top-five leader plot and in/out disagreement figures. Both plotting scripts save PDFs to `fig/`; direction-specific outputs include `in` or `out` in their filenames. The alpha-sensitivity script also writes `katz_centralities_all_alpha_schemes.xlsx` with all-vertex in- and out-centralities for the common-absolute-alpha and common-fraction-of-spectral-threshold sweeps. Each worksheet corresponds to one scheme, representation, and direction; its first columns contain the absolute alpha, alpha coefficient (`alpha * rho(A)`), and formula, followed by one centrality column per vertex. `phorid_alpha_scenarios.xlsx` separately compares Phorid's centrality and species-only rank at each representation's `0.9 / rho(A)` reference alpha and at the nearest shared common-alpha value, with the alpha differences included.

### 4. Visualization & heatmap analysis
The final step produces heatmaps to facilitate comparative analysis. These visualizations allow for an intuitive comparison of vertex importance across the three graph representations.

**Visualizations:**
* **In-centralities:** Comparison of Katz in-centrality scores and vertex in-degrees across representations.
* **Out-centralities:** Comparison of Katz out-centrality scores and vertex out-degrees across representations.

[Katz Centrality Heatmap](output_files/heatmap_out.pdf)

## Input & output

**Input:** a pangraph's Levi graph adjacency matrix (csv), rows and columns represent Levi graph vertices (i.e. pangraph's fundamental vertices and panedges). Labels follow the convention (u,v) = edge from u to v. Matrix element equals one, when there is a Levi graph edge from column to row, zero when no edge is present.

**Output:** tables (csv) containing Katz centrality values for each vertex, computed for hypergraph, pangraph, pangraph’s Levi graph, heatmap visualisations (pdf).

## Execution & modes

The entire analysis pipeline can be executed directly using the `run_all.py` script, which runs the flow from initial data processing to visualization. The behavior of the underlying modules is controlled by a configuration flag: `test_run_on`. Setting this flag to **False** allows for the processing of the full-scale data described in the research article. Alternatively, switching to **True** enables an execution on a minimal dataset. The default option runs both test and full-scale examples. This test option is specifically designed for rapid code verification and includes a comprehensive suite of acceptance tests to ensure that all steps remain consistent and correct.

## Citation
 Please, cite as:
 ```
 @misc{iskrzyński2025pangraphsmodelshigherorderinteractions,
       title={Pangraphs as models of higher-order interactions}, 
       author={Mateusz Iskrzyński and Aleksandra Puchalska and Aleksandra Grzelik and Gökhan Mutlu},
       year={2025},
       eprint={2502.10141},
       archivePrefix={arXiv},
       primaryClass={physics.soc-ph},
       url={https://arxiv.org/abs/2502.10141}, 
 }
 ```
