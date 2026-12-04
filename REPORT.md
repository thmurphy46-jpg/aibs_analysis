# AIBS connectivity — first results on real data (2026-12-03)

**Data.** 1,338 Allen Mouse Connectivity experiments whose primary injection
is in isocortex. They cover 42 source areas; the median area has 19
experiments (range 1 to 282, which is VISp). 129 experiments are wild type;
the rest are Cre lines. QC: 2 injections straddle the midline. For 6, the
injection centroid disagrees with where the injection volume lies; the
volume is used. The median injection has 82% of its volume inside the
primary area.

Figures and summary tables are in `figures/`. To regenerate them:
`python make_figures.py --cache-dir <cache> --label all`.

These are first-pass results. The statistical caveats in REVIEW.md still
apply; the ones that matter most are repeated below.

---

## H1 — Bilateral asymmetry

**Question.** Do some areas send more (or less) of their output to the same
hemisphere than a typical cortical area?

**Measure.** For each experiment, AI = (ipsi − contra) / (ipsi + contra).
Both totals are summed over the 314 non-overlapping summary structures.
AI = 1 means everything stays on the injected side.

**Result: the direction is the opposite of CLAUDE.md's stated hypothesis.**
Every area is ipsilaterally dominant (population mean AI = 0.72). But
**prefrontal and limbic areas are the *least* ipsilateral**, i.e. the most
bilateral. Primary sensory and medial visual areas are the *most*
ipsilateral.

![H1 by area](figures/h1a_ai_by_area.png)

| Less ipsilateral than the rest (q < 0.05) | More ipsilateral (q < 0.05) |
|---|---|
| PL 0.41, ORBm 0.45, ORBvl 0.54, AId 0.56, MOs 0.58, ORBl 0.58, ACAv 0.58, ILA 0.61, ACAd 0.66 | VISp 0.80, SSp-bfd 0.80, VISpm 0.84, RSPd 0.87 |

So HANDOFF.md's framing is the right one: primary sensory areas are *more*
ipsilaterally dominant. CLAUDE.md's claim that limbic areas show higher
ipsilateral bias is contradicted.

**Robustness**

| Check | Areas significant | Same pattern? |
|---|---|---|
| As coded (each area vs all others, BH-FDR) | 13 of 41 | — |
| Subtract each cell class's mean AI first (asterisks in the figure) | 15 | Yes: the same 9 prefrontal/limbic areas are low; VISl and VISam join the high group |
| Injections with ≥50% of volume inside the primary area | 12 | Yes (ILA drops out) |
| Leave out the injected area's own structure | 17 | Yes; more visual and RSP areas join the high group |
| Wild type only | 4 of 16 testable | MOs, ORBl, MOp low; VISp high. Too few wild-type injections for most areas |

**The cell-class confound is real**, so it must be modelled.

![AI by cell class](figures/h1b_ai_by_cell_class.png)

The Cre line decides which projection neurons are labelled, and that alone
moves AI a lot:
- CT lines (corticothalamic, e.g. Ntsr1, Syt6): median AI ≈ 0.92.
- IT lines (intratelencephalic, the ones that cross to the other hemisphere)
  and wild-type injections: ≈ 0.69–0.75.

Classes come from Harris et al.'s per-line labels; see
`cre_line_classes.csv`. Adjusting for class leaves the H1 pattern intact,
but the adjustment is crude:
- 489 experiments use Cre lines Harris didn't classify and are lumped as
  "Other Cre".
- The mix of Cre lines differs a lot between areas.

A regression of AI on area + Cre line + injection volume is the right
analysis for a paper.

**Novelty caution.** Strong callosal projections from medial prefrontal and
orbital cortex are known anatomically. The new contribution would be a
corrected, cortex-wide ranking, not the existence of the effect.

---

## H2 — Inter-module "broker" areas

**Question.** Do some areas spread their output across functional modules
more than expected ("brokers"), even though they aren't strong hubs?

**The graph.** A 42 × 42 matrix of mean ipsilateral NPV from each source area
to each target. **Every** off-diagonal entry is non-zero (100% density). Values
span about five orders of magnitude, and the weakest are likely background.

![Connectivity matrix](figures/h2a_connectivity_matrix.png)

**Modules** (greedy modularity, 4 found). These match the broad divisions in
Harris et al. 2019:
- **Prefrontal/insular:** PL, ILA, ORBl/m/vl, AId/p/v, FRP, GU, VISC, SSs
- **Visual + medial:** VISp, VISl, VISli, VISpm, VISam, VISpl, VISpor, RSPd/v/agl, ACAd/v
- **Somatomotor:** SSp-*, MOp, MOs, VISa, VISrl
- **Auditory/temporal:** AUDp/d/v/po, TEa, ECT, VISal

**Result: no evidence for brokers, and the H2 code as written can't find
them.**

1. **The pipeline's own test finds 0 brokers.** All 42 areas are "non-hubs"
   except VISrl, which is a *provincial* hub. The null shuffles which
   targets each edge goes to, and on a fully connected graph that tests
   almost nothing.
2. **A stricter null also finds none (0 of 42 at q < 0.05).** It keeps each
   area's own output weights and shuffles which targets they go to. Almost
   every area spreads its output *less* than chance. That's partly built
   in: the modules were fitted to these same weights.

   ![PC null](figures/h2c_participation_null.png)

3. **The betweenness bug changes the answer completely.** The code treats a
   strong projection as a *long* path, so its "top hubs" are weakly
   connected areas: SSp-un, FRP, ILA. Using distance = 1/weight, the top
   hubs become **TEa, ECT, MOs, VISal, SSs, MOp**. The two rankings are
   *negatively* correlated (Spearman ρ = −0.41).

   ![Betweenness](figures/h2b_betweenness_fix.png)

**What survives is descriptive, not significant.** The temporal association
areas (TEa, ECT, VISal) have the highest participation coefficients (about
0.67–0.69) *and* top the corrected betweenness. That fits a temporal
"connector" role. It is the obvious candidate if H2 is pursued, but nothing
here makes it statistically defensible yet.

**To make H2 testable:**
- Threshold or sparsify the matrix, e.g. keep connections above a noise
  floor, or use Knox et al. 2019's voxel model.
- Fix betweenness.
- Use a weight- and strength-preserving null that re-detects modules on
  each shuffled graph.
- Use per-experiment rows (or a mixed model) rather than means that combine
  1 to 282 injections per area.

---

## H3 — Laminar terminals (brief; detailed in earlier notes)

![Laminar profiles](figures/h3a_laminar_profiles.png)

- With density and targets that have an L4, feedforward projections put
  more of their signal in L4 than feedback ones: 0.157 vs 0.119 of the
  laminar profile.
- Feedback projections put more in L1 and L6.
- But **L1 and L6 dominate both directions**. In mouse, the canonical
  pattern is a shift in emphasis, not a switch.
- 23 of 42 areas had enough granular feedforward targets to test. Only
  **MOp** has a significantly lower feedforward-L4 share than the rest
  (q = 0.0003).

![FF L4 by area](figures/h3b_ff_l4_vs_hierarchy.png)

Areas high in the hierarchy (MOs, ILA, PL, ORBm, ACAv) can't be tested: too
few areas above them have an L4. The hierarchy scores are themselves derived
from this dataset's laminar patterns (Harris et al. 2019).

![Hierarchy](figures/h3c_hierarchy_granularity.png)

---

## Overall

| | Status after first real run |
|---|---|
| H1 | **Strong, robust effect in the opposite direction to CLAUDE.md's claim.** Prefrontal/limbic areas are the most bilateral. Needs a regression with Cre line before publication. |
| H2 | **Not supported as implemented.** The method needs rebuilding: sparsify, fix betweenness, better null. Temporal areas (TEa, ECT) are the lead candidate. |
| H3 | Canonical FF > FB L4 difference is present but small. One outlier (MOp). Limited by agranular targets and circularity. |
