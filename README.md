# AIBS Cortical Connectivity Analysis

A Python pipeline for discovering novel statistically significant relationships in the
[Allen Brain Connectivity Atlas](https://connectivity.brain-map.org) (AIBS) mouse connectome.
Tests three hypotheses about the canonical cortical microcircuit that have not been
systematically addressed in the existing AIBS literature.

---

## Contents

```
aibs_analysis/
├── fetch_data.py          Download AIBS connectivity data via allensdk
├── bilateral_analysis.py  Test bilateral projection asymmetry across all areas
├── graph_analysis.py      Identify inter-module broker nodes via participation coefficient
├── layer_analysis.py      Test canonical FF/FB laminar rule across cortical areas
├── run_demo.py            Run all three analyses on synthetic data (no internet needed)
├── results/               Output CSVs and figures (created on first run)
└── cache/                 allensdk download cache + output tables (created by fetch_data.py)
```

---

## Quick Start

### Demo mode (no internet required)

```bash
pip install requests pandas numpy scipy matplotlib networkx seaborn
python run_demo.py
```

This runs all three analyses on synthetic ground-truth data and writes figures and CSVs
to `results/`. Use this to verify the pipeline works before downloading real data.

### Real AIBS data

Needs Python 3.11 and allensdk (allensdk does not support 3.13):

```bash
conda create -n aibs python=3.11
conda activate aibs
pip install allensdk matplotlib scipy networkx

# 1. Download (per-experiment downloads are cached; an interrupted run resumes)
python fetch_data.py --limit 20     # quick test first
python fetch_data.py                # all ~3,000 experiments (hours)
python fetch_data.py --layer L5     # Cre lines for one source layer
python fetch_data.py --wt-only      # wild-type only

# 2. Run analyses (fetch_data.py prints these paths when it finishes)
python bilateral_analysis.py --matrix          cache/projection_long_all.csv
python graph_analysis.py     --matrix          cache/projection_matrix_all.csv
python layer_analysis.py     --terminal-matrix cache/layer_terminal_matrix_all.csv
```

---

## Dependencies

Analyses: `pandas numpy scipy matplotlib networkx` (any recent Python).
Data download: `allensdk` in a Python 3.11 environment (see Quick Start).

---

## Scripts

### `fetch_data.py` — AIBS Data Download

Uses allensdk's `MouseConnectivityCache` to download experiment metadata and
per-structure projection values (unionizes), and writes the analysis tables.
- The injection hemisphere comes from where the injection volume lies, checked
  against the injection centroid.
- The injection area is the primary injection structure.
- Projections use the non-overlapping set of 316 summary structures.
- Layers come from the CCF structure tree, not from acronym suffixes.

**Options:**

| Flag | Description |
|---|---|
| `--layer L4/L5/L6/L23` | Only experiments in that layer's Cre lines |
| `--wt-only` | Only wild-type experiments (no Cre line) |
| `--isocortex-only` | Only injections whose primary structure is isocortical |
| `--min-injection-fraction F` | Drop injections with less than fraction F inside the primary structure |
| `--exclude-midline` | Drop injections with <90% of volume in one hemisphere |
| `--limit N` | First N experiments only (testing) |
| `--cache-dir DIR` | Download cache and output folder (default: `cache/`) |

**Cre lines used for layer filtering:**

| Layer | Cre lines |
|---|---|
| L4 | `Nr5a1-Cre`, `Scnn1a-Tg3-Cre`, `Rorb-IRES2-Cre` |
| L5 | `Rbp4-Cre_KL100`, `A930038C07Rik-Tg1-Cre` |
| L6 | `Ntsr1-Cre_GN220`, `Syt6-Cre_KI148` |
| L2/3 | `Cux2-IRES-Cre`, `Rasgrf2-T2A-dCre` |

**Outputs** (`<label>` = `all`, `wt`, `cre_l5`, …):

| File | Contents | Used by |
|---|---|---|
| `experiments_<label>.csv` | One row per experiment: primary injection area, hemisphere, injection fraction, midline flag, Cre line | QC |
| `projection_long_<label>.csv` | Experiment × summary structure × hemisphere (1/2), with `is_ipsilateral` and NPV | `bilateral_analysis.py --matrix` |
| `projection_matrix_<label>.csv` | Square isocortical area × area matrix of mean ipsilateral NPV | `graph_analysis.py --matrix` |
| `layer_terminal_matrix_<label>.csv` | Experiment × ipsilateral target area: projection **density** in L1/L23/L4/L5/L6, plus `target_has_L4` | `layer_analysis.py --terminal-matrix` |
| `layer_terminal_matrix_<label>_npv.csv` | Same, but summed NPV per layer | (comparison) |
| `layer_terminal_matrix_<label>_contra[_npv].csv` | Contralateral targets | — |

Layer values are density by default: labelled volume ÷ layer volume. NPV
(total labelled volume) favours thick layers such as L5/L6 over the thin
mouse L4.

18 of the 43 isocortical areas have no layer 4: MOp, MOs, ACAd/v, PL, ILA,
ORBl/m/vl, AId/p/v, RSPv, RSPagl, RSPd, FRP, ECT and PERI. RSPd's "RSPd4"
is a stray speck of under 0.01% of its volume, so it counts as agranular;
real L4s are 4.6–20% of their area. In the density file their L4 is NaN,
and `target_has_L4` is False.

---

### `bilateral_analysis.py` — Bilateral Projection Asymmetry

Tests whether ipsilateral vs. contralateral projection strength differs significantly
across cortical areas.

**Method:**
1. For each injection experiment, compute the **asymmetry index** per target area:
   `AI = (ipsi − contra) / (ipsi + contra)`
   where AI = 0 is perfectly symmetric, AI = 1 is fully ipsilateral.
2. Permutation test (1,000 shuffles of ipsi/contra labels) per injection area.
3. Benjamini-Hochberg FDR correction at q < 0.05.

**Options:**

| Flag | Description |
|---|---|
| `--matrix FILE` | Projection matrix CSV from fetch_data.py |
| `--synthetic` | Run on synthetic data (40 areas, 8 with ground-truth ipsilateral bias) |
| `--n-perm N` | Number of permutations (default: 1000) |
| `--fdr Q` | FDR threshold (default: 0.05) |

**Output:**
- `results/bilateral_asymmetry.csv` — AI values and adjusted p-values per area
- `results/bilateral_asymmetry.png` — waterfall plot of AI + volcano plot (AI vs −log10 p)

**Hypothesis:** Limbic/prefrontal association areas (ACA, PL, ILA, RSPv) show significantly
higher ipsilateral bias than primary sensory areas (VISp, SSp, AUDp).

---

### `graph_analysis.py` — Graph Hub and Broker Analysis

Identifies cortical areas that act as inter-module brokers — areas with moderate total
connectivity but wide cross-module reach — that are overlooked by standard hub analyses.

**Method:**
1. Build a directed weighted graph from the projection matrix.
2. Detect modules using greedy modularity community detection (undirected projection).
3. For each node compute:
   - **Participation coefficient** `P_i = 1 − Σ_s (k_{is}/k_i)²` (Guimera & Amaral 2005)
     where k_i = total out-strength, k_{is} = out-strength to module s. P ∈ [0, 1].
   - **Within-module degree z-score** `WZ_i = (k_i^s − μ_s) / σ_s`
   - Standard centrality: out-degree, PageRank, betweenness, eigenvector
4. Null model: 200 random rewirings (edge-target shuffling preserving weights).
   Z-score PC against null distribution.
5. **Guimera-Amaral classification:**
   - Provincial hub: WZ ≥ 2.5, PC < 0.62
   - Connector hub:  WZ ≥ 2.5, PC ≥ 0.62
   - Kinless hub:    WZ < 2.5, PC ≥ 0.80
   - Non-hub:        WZ < 2.5, PC < 0.80

**Options:**

| Flag | Description |
|---|---|
| `--matrix FILE` | Projection matrix CSV from fetch_data.py |
| `--synthetic` | Run on 50-node synthetic modular graph with 8 broker nodes |
| `--n-null N` | Null model permutations (default: 200) |
| `--threshold T` | Edge weight threshold (prune weak connections; default: 0) |

**Output:**
- `results/graph_metrics.csv` — full table of centrality, PC, WZ, node type per area
- `results/graph_analysis.png` — Guimera-Amaral scatter (WZ vs PC), PC z-score bar chart,
  community-coloured adjacency heatmap

**Hypothesis:** Areas with high PC but moderate WZ (kinless and connector hubs) represent
under-characterised inter-module bridges whose importance for cortical communication
exceeds what degree-centric analyses reveal.

---

### `layer_analysis.py` — Canonical Laminar Circuit Test

Tests whether the canonical feedforward/feedback laminar rule (FF→L4, FB→L1/L6)
holds across cortical areas, using where projections *terminate*. Terminal layers
come from `layer_terminal_matrix_<label>.csv`.

**Method:**
1. Label each source→target pair as feedforward, feedback or lateral by comparing
   the areas' hierarchy scores. The default scores are Harris et al. 2019, from
   `harris2019_hierarchy.csv`.
2. For each experiment, compute the FF L4-fraction: L4 / all layers, summed
   over its feedforward targets. With the default density file, this is
   L4's share of the laminar density profile. Only targets that have a
   layer 4 are used, by default. Agranular targets can't receive L4 signal,
   and they sit high in the hierarchy, so including them biases the test.
   `--all-targets` turns this off.
3. One-sided Mann-Whitney (each area vs all other areas: is the FF L4-fraction
   lower?). Only areas with enough FF targets are tested. BH-FDR at q < 0.05.

Areas without a hierarchy score (AUDv, ECT, GU, PERI, SSp-un, VISC) are left out
of the FF/FB analysis. The script lists them and how many rows they account for.

**Hierarchy scores** (`harris2019_hierarchy.csv`): the 37-area scores released with
Harris et al. 2019 at github.com/AllenInstitute/MouseBrainHierarchy (`Output/`).
- `cc_tc_ct`: final cortico-cortical + thalamo-cortical + cortico-thalamic
  score, from `TCCT_CCconf_iter.xls` (default).
- `cc_only`: cortico-cortical only, from `CC_conf_iter.xls`.

Note: these scores were derived from laminar patterns in this same AIBS dataset
(see REVIEW.md on circularity).

**Options:**

| Flag | Description |
|---|---|
| `--terminal-matrix FILE` | `layer_terminal_matrix_<label>.csv` from fetch_data.py |
| `--hierarchy-csv FILE` | Other hierarchy scores (CSV with an `area` column) |
| `--hierarchy-column COL` | `cc_tc_ct` (default) or `cc_only`, or a column of your own CSV |
| `--lateral-threshold X` | Score differences ≤ X count as lateral (default 0; scores span about −0.42 to 0.39) |
| `--all-targets` | Include agranular targets (no L4) in the FF/FB test |
| `--synthetic` | Run on 20-area synthetic data (5 areas invert the canonical rule) |

**Output:**
- `results/layer_analysis.csv` — per-area layer fractions, FF L4 / FB L1 fractions, KL divergence, adjusted p-values
- `results/layer_analysis.png` — LBI heatmap (areas × layers) + KL deviation bar chart
  with significant areas highlighted

**Hypothesis:** Most areas follow the canonical rule, but a statistically significant subset
deviate — particularly in limbic and olfactory areas where the L4 granular layer is reduced
or absent in cytoarchitecture.

---

## Interpreting Results

### Bilateral asymmetry output

Areas with `p_adj < 0.05` and `AI > 0` are significantly ipsilateral-dominant. Negative AI
values indicate contralateral dominance (less common). The waterfall plot ranks all areas by
AI; the volcano plot shows statistical confidence.

### Graph analysis output

The Guimera-Amaral scatter plot is the key figure. **Connector hubs** (top-right: high WZ,
high PC) are strongly connected AND inter-modular — classic integrators. **Kinless hubs**
(bottom-right: low WZ, high PC) are the most novel: they connect broadly across modules
without being dominant within any single module. These are the under-characterised brokers.

### Layer analysis output

The LBI heatmap shows the fraction of total output per layer for each area. A canonical FF
source area should have a high L4 column. Areas with significantly elevated KL divergence
(`sig_deviation = True`) deviate from this population expectation and are candidates for
follow-up anatomical characterisation.

---

## Background and References

**Canonical cortical circuit:**
- Douglas RJ & Martin KAC (1991). A functional microcircuit for cat visual cortex. *J Physiol* 440:735–769
- Felleman DJ & Van Essen DC (1991). Distributed hierarchical processing in the primate cerebral cortex. *Cereb Cortex* 1:1–47
- Markov NT et al. (2014). A weighted and directed interareal connectivity matrix for macaque cerebral cortex. *Cereb Cortex* 24:17–36

**Allen Brain Connectivity Atlas:**
- Oh SW et al. (2014). A mesoscale connectome of the mouse brain. *Nature* 508:207–214
- Harris JA et al. (2019). Hierarchical organization of cortical and thalamic connectivity. *Nature* 575:195–202

**Network analysis methods:**
- Guimera R & Amaral LAN (2005). Functional cartography of complex metabolic networks. *Nature* 433:895–900
- Rubinov M & Sporns O (2010). Complex network measures of brain connectivity. *NeuroImage* 52:1059–1069

**Predictive coding and laminar specificity:**
- Rao RPN & Ballard DH (1999). Predictive coding in the visual cortex. *Nat Neurosci* 2:79–87
- Bastos AM et al. (2015). Visual areas exert feedforward and feedback influences through distinct frequency channels. *Neuron* 85:390–401

---

## Notes

- Data come from the public AIBS API through allensdk; no API key is required.
- `fetch_data.py` needs Python 3.11 + allensdk; the analysis scripts run on any recent Python.
- All figures are written to `results/` as PNG at 150 dpi. Set `DPI = 300` in each
  script's plot function for publication-quality output.
- For questions about the scientific context, see `CLAUDE.md` in this directory.
