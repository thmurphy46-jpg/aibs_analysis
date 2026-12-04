# AIBS Connectivity Analysis — Handoff (updated 2026-12-04)

Read this first. It is the single source of truth for where the project
stands. Read the other documents in this order:
- **REPORT.md**: results on real data, with figures.
- **REVIEW.md**: the statistical review and what has been fixed.
- **README.md**: script reference. Parts of it are stale; see §9.
- **CLAUDE.md**: scientific background. Its hypothesis text predates the
  data; see §9.

Collaborators: Timothy Murphy (UBC) and Federico Bolaños.

---

## 1. Status in one paragraph

The pipeline downloads the Allen Mouse Connectivity Atlas via allensdk and
tests three hypotheses:
- **H1:** bilateral asymmetry;
- **H2:** inter-module "broker" areas;
- **H3:** laminar FF/FB termination.

The download code was rewritten and validated. The H3 method was corrected
(projection density, granular targets only, Harris 2019 hierarchy). All
three analyses have been run once on all 1,338 experiments with a primary
injection in isocortex.

| Hypothesis | Result |
|---|---|
| H1 | Strong and robust, but opposite to the direction written in CLAUDE.md: prefrontal/limbic areas are the *least* ipsilateral |
| H2 | Not supported; the method can't test it as written |
| H3 | Weak; only MOp deviates |

The processed tables are bundled in `data/`, so nothing needs downloading
to continue the analysis.

---

## 2. Moving the project to Claude Code on the web

Cloud sessions run on a GitHub repository, so the project must be pushed to
GitHub first.

1. **Make the project folder the repo root.** It contains this file,
   `fetch_data.py`, `data/` and so on.
2. **Create a private GitHub repo** (e.g. `aibs-connectivity`), then from
   the project folder:
   ```bash
   git init -b main
   git add -A
   git commit -m "AIBS connectivity analysis: pipeline, data tables, first results"
   git remote add origin https://github.com/<you>/aibs-connectivity.git
   git push -u origin main
   ```
   `.gitignore` already excludes the download cache, `results/`, virtual
   environments and `__pycache__`. The repo is about 23 MB; the largest file
   is `data/projection_long_all.csv.gz` at 14 MB, well under GitHub's
   limits.
3. **Open claude.ai/code**, connect GitHub if asked, and pick the repo.
4. **Configure the cloud environment** (environment settings in the web UI):
   - **Setup script:** `bash setup_cloud.sh`. It installs Python 3.11 with
     uv, installs `requirements.txt` into `.venv`, and runs the synthetic
     demo as a smoke test. It needs PyPI and GitHub access, which the
     default network setting normally allows.
   - **Network:** add `api.brain-map.org` to the allowed domains, or choose
     full access, *only if* the cloud session should run `fetch_data.py`.
     Nothing else needs that domain. An earlier cloud setup was blocked from
     it, so test with `--limit 5` before relying on it.
5. **Start a session** with the opening prompt in §11.

**Where to do what**

| Work | Where |
|---|---|
| Reanalysis, new statistics, figures, write-up | Cloud: uses `data/` |
| A full re-download (hours, ~740 MB of cache) | Local machine or UBC cluster |
| Different subsets (`--wt-only`, `--layer L5`, …) | Local, then commit the new gzipped tables to `data/` |

---

## 3. Environment

- **Python 3.11 is required.** allensdk does not support 3.12/3.13, and it
  pins pandas 1.5.3 / numpy 1.23.5.
- Use one environment for everything; `requirements.txt` holds the tested
  pins.
- **Locally on Windows:**
  ```powershell
  py -3.11 -m venv .venv; .venv\Scripts\pip install -r requirements.txt
  ```
- **With conda:**
  ```bash
  conda create -n aibs python=3.11; pip install -r requirements.txt
  ```
- On Windows consoles, set `PYTHONIOENCODING=utf-8`; the scripts print
  non-ASCII characters.
- On headless machines, set `MPLBACKEND=Agg`.

Smoke tests:
```bash
.venv/bin/python run_demo.py      # synthetic H1/H2/H3; ~1 min
.venv/bin/python make_figures.py  # rebuilds figures/ from data/; a few min
```

---

## 4. Repository map

| Path | What it is |
|---|---|
| `fetch_data.py` | Downloads data via allensdk `MouseConnectivityCache`, runs injection QC, writes every analysis table |
| `bilateral_analysis.py` | H1: per-experiment asymmetry index (AI), each area vs the rest (Mann-Whitney), BH-FDR |
| `graph_analysis.py` | H2: modules, participation coefficient, Guimera-Amaral roles. **Has known bugs; see §8** |
| `layer_analysis.py` | H3: FF/FB labels from Harris 2019 scores; feedforward L4 share on granular targets, each area vs the rest, BH-FDR |
| `make_figures.py` | Builds the 9 report figures and 3 summary CSVs in `figures/`. Includes the corrected betweenness, a strength-preserving participation null, and H1 robustness analyses |
| `run_demo.py` | Runs each script with `--synthetic` |
| `harris2019_hierarchy.csv` | Published hierarchy scores for 37 areas from Harris et al. 2019 (`cc_tc_ct` default, `cc_only`), from github.com/AllenInstitute/MouseBrainHierarchy `Output/` |
| `cre_line_classes.csv` | Cre line → majority projection class (IT / PT CT / CT / IT PT CT), from Harris 2019 `CC_TC_CT_clusters.xlsx` |
| `data/` | Bundled full-isocortex tables (§5) |
| `figures/` | Report figures and `h1_summary.csv`, `h2_summary.csv`, `h3_ff_l4_by_area.csv` |
| `REPORT.md`, `REVIEW.md` | Results; statistical review |
| `requirements.txt`, `setup_cloud.sh`, `.gitignore` | Environment |

---

## 5. Data

### Bundled tables (`data/*.csv.gz`)

These were produced on 2026-12-03 by:
```bash
python fetch_data.py --isocortex-only --cache-dir <cache>
```
They were then gzipped. pandas reads `.csv.gz` directly, and every script's
path argument accepts them.

| File | Rows / shape | Contents |
|---|---|---|
| `experiments_all` | 1,338 | One row per experiment: `injection_structure` (primary), `injection_hemisphere_id`, `injection_hemisphere_fraction`, `injection_fraction` (share of the injection inside the primary area), `midline_injection`, `centroid_agrees`, `transgenic_line` (NaN = wild type), injection x/y/z and volume |
| `projection_long_all` | experiment × 316 summary structures × hemisphere 1/2 | `is_ipsilateral`, `normalized_projection_volume`, `projection_density`; input for H1 |
| `projection_matrix_all` | 42 × 42 | Mean ipsilateral NPV, source area × target isocortical area, diagonal 0; input for H2 |
| `layer_terminal_matrix_all` | experiment × ipsilateral isocortical target | Projection **density** in L1/L23/L4/L5/L6 (NaN = layer absent), `target_has_L4`; input for H3 |
| `…_npv` | same | Summed NPV per layer instead of density |
| `…_contra`, `…_contra_npv` | same | Contralateral targets |

**Coverage:**
- 42 source areas; median 19 experiments per area. Range: AUDv 1, VISp 282.
- 129 experiments are wild type; the rest are Cre lines.
- Median `injection_fraction` 0.82; 124 experiments are below 0.5.
- QC: 2 midline injections; 6 with centroid/volume hemisphere disagreement
  (the volume is used).

### Re-fetching
Run `python fetch_data.py --help`. Useful flags: `--isocortex-only`,
`--wt-only`, `--layer L23|L4|L5|L6`, `--min-injection-fraction F`,
`--exclude-midline`, `--limit N`, `--cache-dir DIR`. Downloads are cached
per experiment, so a run can be interrupted and resumed. Expect hours and
about 740 MB for the isocortex set; more without `--isocortex-only`.

---

## 6. Conventions and decisions (and why)

| Decision | Reason |
|---|---|
| allensdk, not raw REST | The old REST query was rejected by the API, and SectionDataSet has no injection-hemisphere field |
| Primary injection structure | `injection_structures[0]` is any structure the injection touched |
| Injection hemisphere from the injection volume (CCF z < 5700 µm = left = hemisphere 1), checked against the centroid | No API field exists |
| Targets = the official non-overlapping summary structure set (id 167587189), with MDRNd/v dropped | Unionizes return every ontology level, so summing all rows counts each voxel many times. MDRNd/v sit inside MDRN |
| Hemisphere 3 (both) excluded | It would double-count |
| Layers = leaf "…, layer X" structures found by walking the CCF tree under each isocortical area; 2, 3 and 2/3 → L23; 6a and 6b → L6 | The old acronym-suffix regex mis-parsed 170 of 415 matches. Layer sums now equal the area total (417/417) |
| H3 uses projection density (labelled volume ÷ layer volume) | NPV rewards thick L5/L6 and penalises the thin mouse L4 |
| H3 FF/FB test uses only targets with an L4: 25 of 43 areas, where L4 is ≥1% of the area's volume | 18 areas are agranular (MOp, MOs, ACAd/v, PL, ILA, ORBl/m/vl, AId/p/v, RSPv, RSPagl, RSPd, FRP, ECT, PERI). With them included, their FF L4 share is 0 by construction. `--all-targets` restores the old behaviour |
| Hierarchy = Harris 2019 continuous scores; Δh > `--lateral-threshold` (default 0) gives FF/FB | The old code used a hand-coded 5-level ordinal and silently skipped unmatched acronyms. Unranked areas are AUDv, ECT, GU, PERI, SSp-un and VISC |
| H1 null = population-mean AI, not 0 | Every cortical area is ipsilaterally dominant |

The Harris 2019 method was verified by reproducing their published scores
exactly from their code:
- 9 laminar clusters → FF/FB;
- per-line confidence = 1 − |mean|;
- initial score h = ½(target mean − source mean);
- 20 iterations;
- then thalamo-cortical and cortico-thalamic connections are added.

---

## 7. Results so far (details and figures in REPORT.md)

### H1
- **Less ipsilateral** (q < 0.05): PL 0.41, ORBm 0.45, ORBvl, AId, MOs,
  ORBl, ACAv, ILA, ACAd.
- **More ipsilateral:** VISp 0.80, SSp-bfd, VISpm, RSPd 0.87.
- The population mean is 0.72.
- The pattern holds after adjusting for cell class (15 significant), with
  injection fraction ≥ 0.5 (12), and excluding the injected area (17). Wild
  type only: 4 of 16 testable areas.
- Cell class strongly affects AI: corticothalamic lines ≈ 0.92 vs IT lines
  and wild type ≈ 0.69–0.75.
- **Agrees with the old HANDOFF framing; contradicts CLAUDE.md.**

### H2
- The 42 × 42 matrix is 100% dense; values span about five orders of
  magnitude.
- Four modules: prefrontal/insular, visual+medial, somatomotor,
  auditory/temporal.
- **No brokers:**
  - the code as written finds 0;
  - a strength-preserving null finds 0 of 42 significant.
- Corrected betweenness puts TEa, ECT, MOs, VISal, SSs and MOp at the top.
  The buggy version gave SSp-un, FRP and ILA; Spearman ρ between the two
  = −0.41.
- TEa, ECT and VISal also have the highest participation (about 0.67–0.69),
  but this is only descriptive.

### H3
- Using density on granular targets, the feedforward L4 share is higher than
  feedback (0.157 vs 0.119), but L1 and L6 dominate both.
- 23 areas were testable; only MOp deviates (lower, q = 0.0003).

---

## 8. Open work, in priority order

1. **H1 regression.** Fit AI ~ area + Cre line (or class) + log injection
   volume + injection fraction. Use contrasts against the grand mean, or a
   permutation test over area labels, in place of one-vs-rest Mann-Whitney
   (whose "rest" is dominated by VISp). Pre-register the direction (now:
   prefrontal/limbic *lower*). Then add bootstrap CIs and leave-one-out
   stability for the significant areas.
2. **H1 framing and novelty.** Strong prefrontal callosal projections are
   known. Check the literature (e.g. Oh 2014, Harris 2019, Zingg 2014,
   Fenlon/Richards on callosal connectivity) and position this as a
   corrected cortex-wide ranking.
3. **H2 rebuild in `graph_analysis.py`** (only `make_figures.py` has fixes
   so far):
   - betweenness with distance = 1/w or −log w;
   - remove `rewire_null()`, which is a no-op;
   - sparsify the matrix (noise floor, or the Knox et al. 2019 voxel
     model);
   - a null that re-detects modules on every shuffled graph;
   - multiple-comparison correction for the broker calls.
   Decide whether H2 is worth pursuing; TEa/ECT is the only lead.
4. **H3 model:** a target-level mixed model (logit/beta of the L4 share,
   with target area as a random or fixed effect). Address circularity: the
   Harris scores are derived from this dataset's laminar patterns. Use a
   leave-one-area-out hierarchy, or a functional hierarchy such as Siegle
   2021 for visual areas.
5. **Synthetic generators.** Make them include the real confounds (Cre mix,
   agranular targets, unbalanced n) so the demos test the method.
6. **Docs cleanup** (§9).
7. **Optional runs:** `--wt-only`, and `--layer` subsets for cell-class
   stratified versions of H1 and H3.

---

## 9. Known stale documentation

- **CLAUDE.md:**
  - H1 claims limbic areas are *more* ipsilateral; the data say the
    opposite.
  - The method text for H1 and H3 (label permutations, KL divergence) and
    the "REST API / requests" notes describe the old code.
  - Its Cre list has typos: Cux1-CreERT2 should be Cux2-IRES-Cre, and
    A93-Tg1-Cre should be A930038C07Rik-Tg1-Cre.
  - The banner at its top points here.
- **README.md:** the fetch, layer and output sections are current. The
  "Method" text for bilateral (permutation test) and graph (the null) does
  not match the code; trust the code and this file.
- **REVIEW.md:** current. Items are marked RESOLVED/ADDRESSED where fixed.

---

## 10. Gotchas

- Windows: use `PYTHONIOENCODING=utf-8`. Some files have CRLF line endings,
  so whole-line text replacements can miss.
- `make_figures.py` calls `graph_analysis.run_graph_analysis`, which writes
  into `results/` (gitignored).
- `pandas.DataFrame.assign(self=...)` fails, because `self` clashes with the
  method argument. Name the column something else.
- allensdk rejects Python ≥ 3.12. uv's Windows trampoline can fail with
  "permission denied"; calling uv's `python.exe -m venv` directly works.
- RSPd has a stray "RSPd4" structure (<0.01% of the area); the 1% rule
  treats RSPd as agranular.

---

## 11. Opening prompt for the cloud session

```
This is the AIBS mouse connectivity analysis project. Read HANDOFF.md first
(it is the source of truth), then REPORT.md and REVIEW.md. The environment
should already be set up by setup_cloud.sh (.venv, Python 3.11); if not, run
`bash setup_cloud.sh`.

The processed full-isocortex tables are in data/ — do not re-download.
Start with open item 1 in HANDOFF.md §8: replace the H1 one-vs-rest
Mann-Whitney with a regression AI ~ area + Cre line + injection volume +
injection fraction (grand-mean contrasts, BH-FDR), report which areas
survive, add a figure to figures/, and update REPORT.md. Work on a branch
and open a PR when done.
```
