# AIBS connectivity pipeline — review before running on real data

Reviewed 2026-12-03 against the handoff bundle. Items marked **[verified]** were
checked against the live AIBS API (api.brain-map.org) or by running the code.

## 1. Demo status

| Check | Result |
|---|---|
| `bilateral_analysis.py --synthetic` | Precision 1.00 / Recall 1.00 (8/8) |
| `layer_analysis.py --synthetic` | Precision 1.00 / Recall 1.00 (5/5) |
| `graph_analysis.py --synthetic` | Precision 0.18 / Recall 0.25 (TP 2, FP 9, FN 6) |
| `run_demo.py` | **Crashes** — imports `make_synthetic_matrix` and `make_synthetic_layer_matrices`, which no longer exist |
| `fetch_data.py` | **SyntaxError** — `global CACHE` comes after `CACHE` is used in `main()` (line 349) |

The perfect synthetic scores show the code runs, not that the method is right:
each generator plants exactly the effect its test looks for, at large effect
sizes, with no Cre-line mix, no injection spread and no missing layers.

## 2. Blockers in `fetch_data.py` — RESOLVED 2026-12-03

`fetch_data.py` was rewritten on top of allensdk `MouseConnectivityCache`,
which fixes items 1–7 below. Tested on 40 real isocortical experiments and a
6-experiment Rbp4 (L5) subset, with these checks:
- Summary structures cover a median 97% of whole-brain (root) NPV, with no
  overlap. MDRNd/MDRNv sit inside MDRN in the official set and are dropped.
- The layer columns add up to their parent area's NPV in 417/417 cases. Two
  more naming quirks were found and handled: "Layer" with a capital L (MOp,
  ECT), and ACAv's ", 6a" with no "layer". Nested sub-areas (VISrll in
  SSp-bfd, VISm in RSPagl, …) are now included.
- Injection hemisphere comes from the injection volume.
  CCF z < 5700 µm = hemisphere 1 (left). Checked on 6 experiments.
- All three analysis scripts run end to end on the outputs.

The original findings are kept below for the record.

1. **The experiment query fails on the live API** [verified]. It returns
   `Data Access error`. `transgenic_line[...]` is not a SectionDataSet
   association; the working path is `specimen(donor(transgenic_lines[...]))`
   (gives 75 Rbp4-Cre_KL100 experiments).
2. **`injection_hemisphere_id` does not exist on SectionDataSet** [verified].
   The specimen's `hemisphere` is `null` too. Without it `is_ipsilateral` is
   always False/None and H1 can't run. Get the hemisphere from the injection
   centroid (`injection_x/y/z` via allensdk `get_experiments()`, or the
   `mouse_connectivity_injection_structure` service).
3. **Injection structure is `injection_structures[0]`**. That is any
   structure the injection touched, not the primary one. Use
   `stereotaxic_injections.primary_injection_structure` [verified available].
   Also filter for injection purity (fraction of injection volume inside the
   primary area), or spillover will blur area labels.
4. **Nested structures get summed** [verified]. ProjectionStructureUnionize
   returns every ontology level: root (997), grey (8), Isocortex (315), VISp
   (385), VISp1… The H1 AI sums NPV over *all* rows, so each voxel is
   counted once per ancestor level, and root/grey dominate. Fix: use only
   root (id 997) hemisphere 1 vs 2, or one fixed set of non-overlapping
   summary structures.
5. **Hemisphere 3 (= both hemispheres) is summed into the layer matrix**.
   `extract_layer_terminal_matrix` drops nothing by hemisphere, so every
   value is about 2× (ipsi + contra + their sum).
6. **The layer-acronym regex mis-parses 170 of 415 matches** [verified
   against the CCF ontology]. Examples: `CA1` → area "CA", L1; `CUL4, 5`,
   `P5`, `V3` (ventricle), `PIR1-3`, `NLOT1`, `ENTl1`, `COApl2`. Parent
   aggregates like `SSp5`, `VIS2/3`, `ACA6b` and `SS6b` are counted *on top
   of* their children. PL, ILA and RSPv have both `2` and `2/3`, so L2/3 is
   double-counted. Fix: whitelist leaf layer structures under Isocortex
   (structure tree `structure_id_path` / `st_level`), not a suffix regex.
7. Docs and code disagree on the command-line flags. HANDOFF says
   `--cache-dir`, `--long-csv`, `--terminal-matrix`; the code has
   `--out-dir` and `--matrix`. `graph_analysis.py --matrix` expects a square
   area×area matrix, but nothing produces one from the long format.

## 3. Statistical / scientific issues

### H3 (laminar) — the main problem: missing L4 makes the result predetermined

*(ADDRESSED 2026-12-03, two changes:*
- *The FF/FB test now uses only targets that have a real layer 4 (25 of 43
  areas). `--all-targets` restores the old behaviour.*
- *Layer values are now projection density (labelled volume ÷ layer
  volume), not NPV. NPV rewards thick layers such as L5/L6 and penalises
  the thin mouse L4.*

*On the 40-experiment test set, the FF L4 share went from 0.027 (NPV, all
targets) to 0.135 (density, granular targets), and FF now exceeds FB
(0.076), as the canonical rule predicts. That is only a plumbing check, not
a result.*

*Still open:*
- *Areas high in the hierarchy have few granular targets above them (most
  areas above them are agranular). The min-FF-target filter will drop them,
  so H3 can't say much about frontal and limbic sources.*
- *Each source still has a different mix of granular targets. A model at
  the level of individual target areas, with the target as a random or
  fixed effect, would remove that remaining confound.)*
In the CCF, most frontal and limbic areas have **no layer-4 structure**
[verified]: MOp, MOs, ACAd, PL, ILA, ORBl, AId, RSPv, ECT and PERI have
layers 1, 2/3, 5, 6a and 6b only. Of the HIERARCHY levels 4–5, only TEa
has L4. So the FF L4-fraction is set mostly by *which targets an area
projects to*: areas whose FF targets are agranular get FF_L4 ≈ 0 by
construction. The one-sided "less" test will flag them as "canonical
violations". Fixes:
- Restrict FF/FB targets to granular areas (that have an L4 structure),
  or model target identity explicitly.
- Better: model per-(experiment, target) L4 fraction with target area as a
  fixed/random effect, e.g. a beta or logit mixed model. Report the source
  area effect after adjusting for the target.

Other H3 issues:
- **Circularity.** Harris et al. 2019 *built* their hierarchy from laminar
  termination and Cre-line patterns. Siegle 2021 builds on it. Using that
  hierarchy to label FF/FB and then testing whether FF ends in L4 is partly
  circular. Reviewers will raise this. You need a hierarchy that is
  independent of termination patterns (e.g. functional/latency-based, or
  leave-one-area-out re-estimation), or you need to present this as a
  consistency check.
- *(RESOLVED 2026-12-03: `layer_analysis.py` now loads the published Harris
  2019 scores from `harris2019_hierarchy.csv`. It uses continuous scores, has
  an optional `--lateral-threshold`, and lists unranked areas instead of
  skipping them silently. The next two points describe the old code.)*
- **`HIERARCHY` is not Siegle 2021.** It is a hand-coded 5-level ordinal.
  Siegle's scores cover only visual areas; Harris 2019 has continuous scores
  for all 37 areas. Use those scores, and treat |Δh| below a threshold as
  "lateral". Ties now count as lateral and are silently dropped. MOp at
  level 1 is also questionable.
- **Acronym mismatch.** Many real injection acronyms (ACAd/ACAv, ORBl/m/vl,
  RSPd, SSp-ll/ul/n/tr, VISrl, VISpl, VISli, VISpor, AUDv/po, GU, VISC) are
  not in `HIERARCHY` and are silently skipped.
- **FB rule never tested.** H3 claims FF→L4 *and* FB→L1/L6, but only FF-L4
  "less" is tested. Also, mouse FF projections are already known to target
  L4 only weakly compared to primates (Harris 2019; D'Souza & Burkhalter).
  Frame the novelty carefully.
- **Cre-line source confound.** Termination pattern depends on the source
  layer and cell class (Harris 2019's central finding). Comparing areas
  without stratifying by Cre line mixes those differences into "area"
  effects.
- `MIN_FF_TARGETS = 25th percentile` is data-dependent. Choose it in
  advance and report a sensitivity analysis.

### H1 (bilateral)
- **Cre-line / cell-class confound.** IT neurons project to the other
  hemisphere; PT and CT neurons barely do. The mix of Cre lines differs a
  lot by area (VISp has dozens of Cre experiments; PL and ILA have few).
  Area differences in AI may just reflect which cell classes were labelled.
  Use wild-type only, or model `AI ~ area + Cre line (+ injection volume)`.
- **One-vs-rest Mann-Whitney.** The "rest" is weighted by how many
  experiments each area has (VISp-heavy). It is also not independent across
  areas: each area appears in every other area's reference. Use a
  regression/ANOVA with contrasts against the grand mean, or a permutation
  test over area labels.
- **The hypothesis direction is inconsistent across documents.** CLAUDE.md
  and run_demo say limbic areas are *more* ipsilateral. HANDOFF says limbic
  areas show *weaker* ipsilateral dominance. The synthetic data plants
  "more". Settle this before running, so the test isn't chosen after seeing
  the data.
- `REGION_GROUPS` overlaps (MOp; ACA/PL/ILA in two groups), and `RSP`/`ACA`
  will never match the real acronyms (RSPd/v/agl, ACAd/v).
- An AI based on NPV is sensitive to injection size and to signal near the
  injection site. At least report it alongside injection volume.

### H2 (graph)
- The current code doesn't detect brokers even on its own synthetic data
  (P = 0.18, R = 0.25).
- **Betweenness treats weight as distance.** `nx.betweenness_centrality(G,
  weight="weight")` makes *strong* projections *long* paths. Use 1/w or −log w.
- `rewire_null()` does nothing: it rewires a throw-away undirected copy.
  The null actually used shuffles targets. That keeps the degree sequences
  but makes self-loops, and duplicate edges collapse in a DiGraph. It also
  reuses communities fitted on the real graph.
- Brokers are called at `z > 1` with no multiple-comparison correction,
  OR-ed with the Guimera–Amaral class.

### Shared
- BH-FDR implementations look correct now (checked: step-up on sorted
  p-values, mapped back).
- Treat experiments, not areas, as the unit of replication, and report
  n per area. Many areas will have fewer than 5 non-Cre experiments, so a
  power analysis is essential.
- Plan bootstrap CIs on AI and FF_L4 per area. Add leave-one-experiment-out
  stability for the significant areas.

## 3b. First real-data run (2026-12-03) — see REPORT.md

- **H1:** the data settle the direction. Prefrontal and limbic areas are
  *less* ipsilateral, which agrees with HANDOFF and contradicts CLAUDE.md.
  The result holds after adjusting for cell class, filtering on injection
  purity, and excluding the injected area itself. The Cre-line regression
  is still to do.
- **H2:** the area matrix is 100% dense, so a weighted or thresholded
  approach is needed. Fixing betweenness reverses the hub ranking
  (ρ = −0.41). The participation null is circular because modules are
  fitted to the same weights. No brokers were found under either null.
- **H3:** only MOp deviates significantly.

## 4. Recommended order of work
1. ~~Move fetching to allensdk~~ — done.
2. ~~Non-overlapping structures, no hemisphere-3 double counting~~ — done.
   ~~H3 hierarchy names~~: done. Harris 2019 scores now cover 37 of the 43
   areas; AUDv, ECT, GU, PERI, SSp-un and VISC have no published score. The
   circularity concern (the scores come from this same dataset) is still open.
3. Pre-register the H1 direction, the H3 granular-target restriction or
   mixed model, and the hierarchy source.
4. Fix `run_demo.py` and the CLI flag drift. Then rebuild the synthetic
   generators to include the confounds (Cre mix, agranular targets,
   unbalanced n), so they test the method instead of only exercising the code.
5. Only then run on real data and do the power and sensitivity analyses.
