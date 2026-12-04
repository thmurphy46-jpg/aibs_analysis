# CLAUDE.md — AIBS Cortical Connectivity Analysis

> **Read HANDOFF.md first: it is the current source of truth.** This file is
> the original scientific background, and parts of it are out of date
> (2026-12-04):
> - **H1:** the data contradict the claim below. Prefrontal/limbic areas are
>   the *least* ipsilateral; see REPORT.md.
> - The H1/H3 method text (label permutations, KL divergence) and the
>   REST/`requests` notes describe the old code.
> - The analysis tables are bundled in `data/`, so don't re-download. Use
>   Python 3.11 via `.venv`; see `setup_cloud.sh`.

## Project Purpose

This project provides a computational pipeline for discovering novel, statistically significant
relationships in the Allen Brain Connectivity Atlas (AIBS) mouse connectome dataset. It was
developed in collaboration with the Murphy Lab (UBC) as a companion to their cortical circuit
research program.

The overarching goal is to test whether the **canonical cortical microcircuit** — a theoretical
model of laminar information flow first formalised by Douglas & Martin (1991) and refined by
Felleman & Van Essen (1991) and Markov et al. — holds uniformly across the mouse neocortex, or
whether systematic, unreported exceptions exist that could reveal novel organisational principles.

---

## Scientific Background

### The Canonical Cortical Microcircuit

The cortex is organised in six layers (L1–L6) and processes information through a stereotyped
laminar circuit. The key empirical regularity, observed across primates and rodents, is:

- **Feedforward (FF) projections** (lower → higher hierarchy): terminate predominantly in **L4**
  (the granular input layer), with weaker input to L2/3 and L5/6
- **Feedback (FB) projections** (higher → lower hierarchy): bypass L4 and terminate in **L1
  and L6** (supragranular and infragranular layers)
- **Lateral projections** (same hierarchical level): distribute across all layers

This laminar specificity is thought to underlie the distinction between bottom-up sensory
processing and top-down contextual modulation. It is the basis for predictive coding frameworks
(Rao & Ballard 1999; Friston 2005) and the structural interpretation of gamma/alpha oscillation
directionality (Bastos et al. 2015).

### The Allen Brain Connectivity Atlas (AIBS)

The AIBS mouse connectivity atlas contains approximately 2,000+ anterograde tracer injection
experiments using adeno-associated virus (AAV) expressing EGFP, performed in C57BL/6J mice and
in transgenic Cre-driver lines. Data are registered to the Allen Common Coordinate Framework
(CCF v3; 25 µm voxel resolution).

Key features:
- **Normalised projection volume (NPV)**: Volume of fluorescent signal in each target structure,
  divided by the injection site volume, allowing cross-experiment comparisons
- **Cre-driver lines** enable layer-targeted injections:
  - L4: `Nr5a1-Cre`, `Scnn1a-Tg3-Cre`, `Rorb-IRES2-Cre`
  - L5: `Rbp4-Cre_KL100`, `A93-Tg1-Cre`
  - L6: `Ntsr1-Cre_GN220`, `Syt6-Cre_KI148`
  - L2/3: `Cux1-CreERT2`, `Rasgrf2-T2A-dCre`
- **REST API** (api.brain-map.org) provides structured access to all experiment metadata and
  projection volumes without requiring custom software beyond `requests`

### Limitations of Existing AIBS Publications

The AIBS consortium papers (Oh et al. 2014; Harris et al. 2019; Zingg et al.) characterise
broad connectivity patterns but do not systematically test:
1. Whether the FF/FB laminar rule holds for every cortical area, or whether outlier areas exist
2. Whether inter-module "broker" nodes have been correctly identified (most analyses focus on
   strong direct hubs, not on nodes that bridge functional modules)
3. Whether ipsilateral/contralateral projection ratios are systematically different between
   limbic/association and primary sensory areas in a statistically corrected framework

---

## Hypotheses Being Tested

### Hypothesis 1 — Bilateral Projection Asymmetry (`bilateral_analysis.py`)

**Claim:** Limbic and prefrontal association areas (ACA, PL, ILA, RSPv) show significantly
higher ipsilateral projection bias than primary sensory areas (VISp, SSp, AUDp) when measured
by the asymmetry index AI = (ipsi − contra) / (ipsi + contra), after FDR correction across all
cortical targets.

**Motivation:** The bilateral symmetry of primary sensory projections is well-established, but
the degree of ipsilateral dominance in higher association areas has not been tested formally
across the AIBS cohort. Known exceptions (cingulate, retrosplenial) are reported anecdotally
rather than statistically.

**Method:** Per-injection area, compute AI for every target structure. Permutation test (1,000
shuffles of ipsi/contra labels); Benjamini-Hochberg FDR at q < 0.05.

**Novel outcome if confirmed:** A quantitative map of bilateral asymmetry across the entire
neocortex; ranking of areas by asymmetry index could serve as a proxy for lateralisation of
function.

---

### Hypothesis 2 — Inter-Module Broker Nodes (`graph_analysis.py`)

**Claim:** A subset of cortical areas show significantly higher participation coefficient (PC)
than a degree-preserving null model, identifying them as inter-module "brokers" that have not
previously been highlighted because they lack the raw connection strength of classic hub nodes.

**Background:** Network analyses of the mouse connectome (Rubinov & Sporns 2010; Modha &
Singh 2010) identify hubs by weighted degree or betweenness centrality. These metrics favour
strongly connected areas (e.g. RSP, MOs, ACA). The participation coefficient (Guimera &
Amaral 2005) instead measures whether a node's connections are spread evenly across community
modules — a node with moderate total connectivity but wide inter-module reach can be more
critical for global communication than a strongly connected provincial hub.

**Method:** Community detection (greedy modularity on undirected projection), then PC = 1 −
Σ_s(k_is/k_i)² for each node. Z-score against null model (200 random rewirings preserving
in/out degree distribution). Guimera-Amaral classification (provincial hub, connector hub,
kinless hub, non-hub).

**Novel outcome if confirmed:** Identification of cortical areas that serve as functional
bridges between sensory, motor, limbic and associative modules but have been overlooked by
degree-centric analyses. These would be candidates for lesion studies or for targeted
optogenetic dissection of inter-areal communication.

---

### Hypothesis 3 — Canonical Circuit Violations (`layer_analysis.py`)

**Claim:** Most cortical areas show a population-mean laminar output pattern consistent with
the canonical FF/FB rule, but a statistically significant minority deviate — either reversing
the expected layer bias or lacking the expected L4/L1-L6 dichotomy — suggesting that the
"canonical" circuit is not universal.

**Background:** The FF/FB laminar rule is treated as universal in systems neuroscience, but it
was characterised primarily in cat and primate visual cortex. Its application to the full
mouse neocortex — including olfactory, limbic, and motor areas — has not been formally tested
at the level of individual area deviations with multiple-comparisons correction.

**Method:** For each injection area, compute laminar bias index (LBI) = fraction of total
NPV in each layer. Measure deviation from population mean via KL divergence. Permutation
test (1,000 shuffles of layer labels per area); BH-FDR at q < 0.05.

**Novel outcome if confirmed:** Identification of specific cortical areas where the canonical
circuit rule does not apply, with direct implications for predictive coding models that assume
universal laminar organisation. Such areas would be candidates for more detailed anatomical
characterisation (e.g. electron microscopy, single-cell projection mapping).

---

## Suggested Next Steps

### Immediate (run on local machine with AIBS API access)

1. **Run `fetch_data.py`** to download the full AIBS projection matrix (~2 GB cached JSON;
   ~10–20 min depending on connection). Run separately for each Cre-line group:
   ```
   python fetch_data.py               # all experiments → cache/projection_matrix_all.csv
   python fetch_data.py --layer L4    # Cre-filtered → cache/projection_matrix_cre_l4.csv
   python fetch_data.py --layer L5
   python fetch_data.py --layer L6
   ```

2. **Run all three analyses** on real data. Expect substantially higher statistical power
   than the synthetic demos (~500 injection sites vs. 20–50 synthetic nodes).

3. **Cross-validate Hypothesis 3** with published hierarchy scores: replace the synthetic
   hierarchy with the empirical hierarchy from Siegle et al. (2021) or Harris et al. (2019),
   available as supplementary tables. This converts the LBI test from a population-mean
   deviation into a direction-specific test (FF areas should have high L4 LBI, FB areas
   should have low L4 LBI).

### Short-term Extensions

4. **Human Connectome Project (HCP) cross-species validation:** The HCP multi-modal
   parcellation (MMP1.0; Glasser et al. 2016) provides analogous connectivity data for
   humans. Broker nodes identified in mouse cortex can be tested for homologous structure
   in the human connectome — a cross-species conservation test that would substantially
   strengthen any finding from AIBS alone.

5. **Functional overlay:** Correlate the structural broker/asymmetry findings with the
   Allen Brain Atlas ISH expression data or the Allen Cell Types Database (patch-clamp +
   morphology) to test whether structural broker areas have distinctive transcriptomic or
   electrophysiological signatures.

6. **Dynamic functional connectivity:** If the lab has two-photon or widefield calcium
   imaging data, the structurally-defined broker areas can be tested for elevated functional
   connectivity variance across behavioural states (sleep, locomotion, task engagement),
   which is the expected signature of a node that routes information differently depending
   on context.

7. **Mesh-level laminar analysis:** The current layer analysis uses NPV per CCF structure
   as a proxy for laminar targeting. A more precise approach would use the layer-resolved
   voxel masks in the CCF (Allen provides separate masks for L1–L6 within each area) and
   compute NPV directly within each layer mask. This avoids the assumption that Cre-line
   specificity perfectly captures layer of origin.

### Publication Strategy

If the hypotheses are confirmed, the most direct publication path is:

- **Target journal:** *eLife*, *PNAS*, *Journal of Neuroscience*, or *Cell Reports* (the
  AIBS dataset is already a known resource in the field, so the novelty lies in the analysis
  rather than the data collection)
- **Key comparison point:** Oh et al. (2014) Nature — the original AIBS connectivity paper —
  does not systematically test any of these three hypotheses
- **Data availability:** All analyses use public AIBS data; code and results can be deposited
  to Zenodo or GitHub without IRB or data-sharing considerations

---

## Technical Notes for Claude

- **API access**: The AIBS REST API (`api.brain-map.org`) is blocked by the cloud proxy in
  this Cowork session. All scripts include a `--synthetic` flag for demos. Run on a local
  machine or UBC compute cluster.
- **allensdk**: `fetch_data.py` uses allensdk's MouseConnectivityCache and needs a
  Python 3.11 environment (allensdk does not support 3.13). The analysis scripts don't
  need allensdk. The old raw-REST version was dropped: its experiment query was rejected
  by the API, and SectionDataSet has no injection hemisphere field.
- **FDR implementation**: All three scripts implement Benjamini-Hochberg FDR manually (no
  `statsmodels` dependency). The bilateral and graph analyses use permutation tests;
  the layer analysis uses a 1,000-permutation null with BH correction.
- **Output format**: All analyses write CSVs and PNGs to `results/`. The CSVs are structured
  for downstream analysis (e.g. MATLAB, R, or additional Python scripts).
- **UBC context**: This work is part of the Murphy Lab's program on cortical circuit
  organisation. It complements the lab's in vivo imaging and behavioural work by providing
  a large-scale neuroanatomical context for interpreting circuit-level findings.
