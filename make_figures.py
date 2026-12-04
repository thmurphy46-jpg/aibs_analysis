"""
make_figures.py — report figures and summary tables for H1, H2 and H3
======================================================================
Reads the tables written by fetch_data.py and writes PNG figures plus CSV
summaries to figures/. Each hypothesis is shown two ways where it matters:
the analysis as the pipeline currently codes it, and a corrected / adjusted
version that addresses the problems listed in REVIEW.md.

Usage
-----
  python make_figures.py --cache-dir cache --label all
"""

import os
import argparse
import warnings

import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
from scipy.stats import mannwhitneyu, spearmanr

import bilateral_analysis as h1
import graph_analysis as h2
import layer_analysis as h3

warnings.filterwarnings("ignore")
HERE = os.path.dirname(os.path.abspath(__file__))

# Reference palette (dataviz skill, light mode)
BLUE, ORANGE, AQUA = "#257de0", "#f47230", "#00b894"
RED = "#ec4647"                         # diverging warm pole
GRAY, MID_GRAY = "#b4b4b4", "#8a8a8a"   # non-significant / context
INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SEQ = matplotlib.colors.LinearSegmentedColormap.from_list(
    "seq_blue", ["#f4f8fd", "#9dc8f7", "#338ced", "#1757ac", "#0e3d7e"])

plt.rcParams.update({
    "font.size": 9, "axes.titlesize": 10, "axes.titleweight": "normal",
    "axes.labelcolor": INK2, "axes.edgecolor": "#c8c8c8", "axes.linewidth": 0.8,
    "xtick.color": INK2, "ytick.color": INK2, "text.color": INK,
    "axes.spines.top": False, "axes.spines.right": False,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "axes.axisbelow": True, "legend.frameon": False, "savefig.dpi": 200,
    "figure.facecolor": "white", "axes.facecolor": "white",
})


def save(fig, out, name):
    path = os.path.join(out, name)
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print(f"  figure → {path}")


def bh(p):
    return h1.fdr_bh(np.asarray(p, dtype=float))


def boot_ci(x, n=2000, seed=0):
    x = np.asarray(x, float)
    if len(x) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    m = rng.choice(x, size=(n, len(x)), replace=True).mean(axis=1)
    return np.percentile(m, 2.5), np.percentile(m, 97.5)


def one_vs_rest(df, value, group, min_n=3):
    """Two-sided Mann-Whitney of each group vs all other rows, BH-corrected."""
    rows = []
    for g, sub in df.groupby(group):
        others = df.loc[df[group] != g, value]
        p = (mannwhitneyu(sub[value], others, alternative="two-sided").pvalue
             if len(sub) >= min_n else np.nan)
        rows.append({group: g, "n": len(sub), "mean": sub[value].mean(), "p": p})
    r = pd.DataFrame(rows).set_index(group)
    r["q"] = np.nan
    ok = r.p.notna()
    r.loc[ok, "q"] = bh(r.loc[ok, "p"].values)
    return r


# ── H1: bilateral asymmetry ───────────────────────────────────────────────────

def h1_figures(long_path, exp_path, out):
    print("\nH1 — bilateral asymmetry")
    df = h1.load_long_format(long_path)
    exps = pd.read_csv(exp_path)
    per = h1.compute_per_experiment_ai(df).merge(
        exps[["experiment_id", "transgenic_line", "injection_fraction"]],
        on="experiment_id", how="left")

    cls = pd.read_csv(os.path.join(HERE, "cre_line_classes.csv")).set_index(
        "transgenic_line")["pn_class"]
    per["pn_class"] = per.transgenic_line.map(cls)
    per.loc[per.transgenic_line.isna(), "pn_class"] = "Wild type"
    per["pn_class"] = per.pn_class.fillna("Other Cre")

    # As coded: each area vs all others, unadjusted
    raw = one_vs_rest(per, "AI", "injection_structure")
    # Adjusted: remove each projection class's mean AI first
    per["AI_adj"] = per.AI - per.groupby("pn_class").AI.transform("mean")
    adj = one_vs_rest(per, "AI_adj", "injection_structure")
    # Wild type only
    wt = per[per.pn_class == "Wild type"]
    wt_r = one_vs_rest(wt, "AI", "injection_structure")

    pop = per.AI.mean()
    summ = raw.rename(columns={"mean": "mean_AI", "p": "p_raw", "q": "q_raw"}).join(
        adj[["mean", "q"]].rename(columns={"mean": "mean_AI_class_adj", "q": "q_class_adj"})
    ).join(wt_r[["n", "mean", "q"]].rename(
        columns={"n": "n_wt", "mean": "mean_AI_wt", "q": "q_wt"}))
    ci = per.groupby("injection_structure").AI.apply(lambda x: boot_ci(x.values))
    summ["ci_lo"] = ci.map(lambda c: c[0]); summ["ci_hi"] = ci.map(lambda c: c[1])
    summ["class_mix"] = per.groupby("injection_structure").pn_class.agg(
        lambda s: ", ".join(f"{k} {v}" for k, v in s.value_counts().items()))
    summ.sort_values("mean_AI").to_csv(os.path.join(out, "h1_summary.csv"))

    # Figure H1a: per-area AI with CIs
    s = summ[summ.n >= 3].sort_values("mean_AI")
    fig, ax = plt.subplots(figsize=(6.4, 0.2 * len(s) + 1.2))
    y = np.arange(len(s))
    col = [RED if (q < 0.05 and m > pop) else BLUE if q < 0.05 else GRAY
           for q, m in zip(s.q_raw.fillna(1), s.mean_AI)]
    ax.hlines(y, s.ci_lo, s.ci_hi, color=col, lw=1.6)
    ax.scatter(s.mean_AI, y, c=col, s=26, zorder=3, edgecolor="white", linewidth=1)
    ax.axvline(pop, color=MID_GRAY, ls="--", lw=0.9)
    ax.text(pop, len(s) - 0.2, f" population mean {pop:.2f}", color=INK2, fontsize=8,
            va="bottom")
    ax.set_yticks(y); ax.set_yticklabels(s.index, fontsize=7.5)
    for yi, (n, adjq) in enumerate(zip(s.n, s.q_class_adj.fillna(1))):
        ax.text(1.005, yi, f"n={n}" + ("  *adj" if adjq < 0.05 else ""),
                transform=ax.get_yaxis_transform(), fontsize=7, color=INK2, va="center")
    ax.set_xlabel("Asymmetry index, mean ± 95% bootstrap CI  (1 = all ipsilateral)")
    ax.set_title("H1: ipsilateral bias by injected area", loc="left")
    ax.grid(axis="y", visible=False)
    handles = [plt.Line2D([], [], marker="o", ls="", color=c, label=l) for c, l in
               ((RED, "More ipsilateral than others (q<0.05)"),
                (BLUE, "Less ipsilateral than others (q<0.05)"),
                (GRAY, "Not significant"))]
    ax.legend(handles=handles, loc="lower right", fontsize=7.5)
    save(fig, out, "h1a_ai_by_area.png")

    # Figure H1b: AI by projection-neuron class of the Cre line
    order = [c for c in ["IT", "IT PT CT", "PT CT", "CT", "Wild type", "Other Cre"]
             if c in set(per.pn_class)]
    fig, ax = plt.subplots(figsize=(6.4, 3.2))
    rng = np.random.default_rng(1)
    for i, c in enumerate(order):
        v = per.loc[per.pn_class == c, "AI"].values
        ax.scatter(i + rng.uniform(-0.18, 0.18, len(v)), v, s=7, color=BLUE,
                   alpha=0.35, edgecolor="none")
        ax.hlines(np.median(v), i - 0.3, i + 0.3, color=INK, lw=1.6)
        ax.text(i, 1.03, f"n={len(v)}", ha="center", fontsize=7.5, color=INK2,
                transform=ax.get_xaxis_transform())
    ax.set_xticks(range(len(order))); ax.set_xticklabels(order)
    ax.set_ylabel("Asymmetry index (per experiment)")
    ax.set_xlabel("Projection class labelled by the Cre line (bar = median)")
    ax.set_title("H1 confound: cell class sets contralateral output", loc="left", pad=16)
    ax.grid(axis="x", visible=False)
    save(fig, out, "h1b_ai_by_cell_class.png")

    # Figure H1c: area means, all experiments vs wild type only
    both = summ.dropna(subset=["mean_AI_wt"])
    both = both[(both.n_wt >= 3)]
    if len(both) >= 3:
        fig, ax = plt.subplots(figsize=(4.2, 4.2))
        lo = min(both.mean_AI.min(), both.mean_AI_wt.min()) - 0.03
        hi = max(both.mean_AI.max(), both.mean_AI_wt.max()) + 0.03
        ax.plot([lo, hi], [lo, hi], color=MID_GRAY, ls="--", lw=0.8)
        ax.scatter(both.mean_AI_wt, both.mean_AI, s=28, color=BLUE,
                   edgecolor="white", linewidth=1, zorder=3)
        for a, r in both.iterrows():
            ax.annotate(a, (r.mean_AI_wt, r.mean_AI), fontsize=7, color=INK2,
                        xytext=(3, 2), textcoords="offset points")
        rho = spearmanr(both.mean_AI_wt, both.mean_AI).correlation
        ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
        ax.set_xlabel("Mean AI, wild-type injections only")
        ax.set_ylabel("Mean AI, all injections")
        ax.set_title(f"Area ranking with vs without Cre lines\n(areas with ≥3 wild-type; "
                     f"Spearman ρ = {rho:.2f})", loc="left")
        save(fig, out, "h1c_wildtype_vs_all.png")

    print(f"  areas tested {raw.p.notna().sum()}; significant: raw {int((raw.q < .05).sum())}, "
          f"class-adjusted {int((adj.q < .05).sum())}, wild-type only {int((wt_r.q < .05).sum())} "
          f"(of {wt_r.p.notna().sum()} testable)")
    return summ, per


# ── H2: graph brokers ─────────────────────────────────────────────────────────

def pc_strength_null(G, community, n_perm=2000, seed=0):
    """Null for the participation coefficient that keeps each node's own out-
    weights and only shuffles WHICH targets they go to. Asks: is this area's
    output spread across modules more than its own weights would give by chance?"""
    rng = np.random.default_rng(seed)
    rows = []
    for node in G.nodes:
        tg = [t for t in G.successors(node)]
        w = np.array([G[node][t]["weight"] for t in tg])
        mods = np.array([community[t] for t in tg])
        if w.sum() == 0:
            continue
        def pc_of(wv):
            k = wv.sum()
            return 1 - sum((wv[mods == m].sum() / k) ** 2 for m in np.unique(mods))
        obs = pc_of(w)
        null = np.array([pc_of(rng.permutation(w)) for _ in range(n_perm)])
        rows.append({"area": node, "PC": obs, "null_mean": null.mean(),
                     "z": (obs - null.mean()) / (null.std() + 1e-12),
                     "p_high": (np.sum(null >= obs) + 1) / (n_perm + 1)})
    r = pd.DataFrame(rows).set_index("area")
    r["q_high"] = bh(r.p_high.values)
    return r


def h2_figures(matrix_path, out):
    print("\nH2 — graph brokers")
    m = pd.read_csv(matrix_path, index_col=0)
    names, W = list(m.index), m.values
    n = len(names)
    density = (W > 0).sum() / (n * (n - 1))

    # As coded in graph_analysis.py
    coded = h2.run_graph_analysis(W, names, n_null=200, label="_report")
    G = nx.relabel_nodes(nx.from_numpy_array(W, create_using=nx.DiGraph),
                         dict(enumerate(names)))
    community = coded["community"].to_dict()

    # Corrected betweenness: strong projection = SHORT path (distance = 1/w)
    for u, v, d in G.edges(data=True):
        d["dist"] = 1.0 / d["weight"]
    btw_fix = nx.betweenness_centrality(G, weight="dist", normalized=True)
    coded["betweenness_fixed"] = pd.Series(btw_fix)
    null = pc_strength_null(G, community)
    summ = coded.join(null[["z", "p_high", "q_high"]].rename(
        columns={"z": "PC_z_strength_null"}))
    summ.to_csv(os.path.join(out, "h2_summary.csv"))

    # Figure H2a: connectivity matrix ordered by module
    order = summ.sort_values(["community", "out_strength"], ascending=[True, False]).index
    M = m.loc[order, order].values
    logM = np.log10(np.where(M > 0, M, np.nan))
    fig, ax = plt.subplots(figsize=(6.6, 5.8))
    im = ax.imshow(logM, cmap=SEQ, aspect="equal")
    ax.set_xticks(range(n)); ax.set_xticklabels(order, rotation=90, fontsize=6.5)
    ax.set_yticks(range(n)); ax.set_yticklabels(order, fontsize=6.5)
    ax.grid(False)
    edges = np.cumsum(summ.loc[order, "community"].value_counts(sort=False)
                      .reindex(sorted(summ.community.unique())).values)[:-1]
    for e in edges:
        ax.axhline(e - 0.5, color=INK, lw=0.8); ax.axvline(e - 0.5, color=INK, lw=0.8)
    cb = fig.colorbar(im, ax=ax, shrink=0.7)
    cb.set_label("log10 mean ipsilateral NPV", color=INK2)
    ax.set_xlabel("Target area"); ax.set_ylabel("Source area")
    ax.set_title(f"H2: area-to-area projection strength, grouped by detected module\n"
                 f"({n} areas, {density:.0%} of possible connections non-zero)",
                 loc="left")
    save(fig, out, "h2a_connectivity_matrix.png")

    # Figure H2b: betweenness as coded vs corrected
    fig, ax = plt.subplots(figsize=(4.6, 4.2))
    ax.scatter(summ.betweenness, summ.betweenness_fixed, s=26, color=BLUE,
               edgecolor="white", linewidth=1, zorder=3)
    top = set(summ.betweenness.nlargest(4).index) | set(summ.betweenness_fixed.nlargest(4).index)
    for a in top:
        ax.annotate(a, (summ.betweenness[a], summ.betweenness_fixed[a]), fontsize=7.5,
                    color=INK2, xytext=(3, 3), textcoords="offset points")
    rho = spearmanr(summ.betweenness, summ.betweenness_fixed).correlation
    ax.set_xlabel("Betweenness as coded (weight used as distance)")
    ax.set_ylabel("Betweenness corrected (distance = 1/weight)")
    ax.set_title(f"H2: the betweenness bug changes the hubs\n(Spearman ρ = {rho:.2f})",
                 loc="left")
    save(fig, out, "h2b_betweenness_fix.png")

    # Figure H2c: participation coefficient vs strength-preserving null
    s = summ.sort_values("PC_z_strength_null")
    fig, ax = plt.subplots(figsize=(6.0, 0.19 * len(s) + 1.2))
    y = np.arange(len(s))
    col = [RED if q < 0.05 else GRAY for q in s.q_high.fillna(1)]
    ax.barh(y, s.PC_z_strength_null, color=col, height=0.62)
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(s.index, fontsize=7)
    for yi, (pc, flag) in enumerate(zip(s.PC, s.PC_z_vs_null > 1.0)):
        ax.text(1.005, yi, f"PC {pc:.2f}" + ("  (coded: broker)" if flag else ""),
                transform=ax.get_yaxis_transform(), fontsize=6.5, color=INK2,
                va="center")
    ax.set_xlabel("Participation coefficient, z vs strength-preserving null")
    ax.set_title("H2: is an area's output spread across modules more than chance?",
                 loc="left")
    ax.grid(axis="y", visible=False)
    ax.legend(handles=[plt.Rectangle((0, 0), 1, 1, color=RED, label="Above null, q<0.05"),
                       plt.Rectangle((0, 0), 1, 1, color=GRAY, label="Not significant")],
              loc="upper left", fontsize=7.5)
    save(fig, out, "h2c_participation_null.png")

    print(f"  {n} areas, density {density:.2f}, {summ.community.nunique()} modules; "
          f"coded brokers {int((summ.PC_z_vs_null > 1).sum())}; strength-null brokers "
          f"(q<.05) {int((summ.q_high < .05).sum())}; betweenness rank ρ {rho:.2f}")
    return summ


# ── H3: laminar terminals ─────────────────────────────────────────────────────

def h3_figures(density_path, npv_path, out):
    print("\nH3 — laminar terminals")
    hier = h3.load_hierarchy()
    dens = h3.load_terminal_matrix(density_path)
    npv = h3.load_terminal_matrix(npv_path)
    L = h3.LAYERS

    def label_dir(df):
        df = df.copy()
        df["direction"] = [h3.projection_direction(hier.get(s), hier.get(t))
                           for s, t in zip(df.injection_structure, df.target_area)]
        return df

    def profile(df):
        """Mean (over experiments) normalised laminar profile per direction."""
        rows = []
        for (e, d), g in df[df.direction.isin(["feedforward", "feedback"])].groupby(
                ["experiment_id", "direction"]):
            tot = g[L].sum()
            if tot.sum() > 0:
                rows.append({"direction": d, **(tot / tot.sum()).to_dict()})
        return pd.DataFrame(rows)

    p_old = profile(label_dir(npv))
    p_new = profile(label_dir(dens[dens.target_has_L4]))

    # Figure H3a: FF vs FB laminar profile, old vs new measure
    fig, axes = plt.subplots(1, 2, figsize=(7.6, 3.1), sharey=True)
    x = np.arange(len(L))
    for ax, p, title in ((axes[0], p_old, "As before: NPV, all targets"),
                         (axes[1], p_new, "Now: density, targets with L4")):
        for d, c, mk, ls, off in (("feedforward", BLUE, "o", "-", -0.06),
                                  ("feedback", ORANGE, "s", "--", 0.06)):
            g = p[p.direction == d]
            if g.empty:
                continue
            mean = g[L].mean()
            ci = np.array([boot_ci(g[l].values) for l in L])
            ax.vlines(x + off, ci[:, 0], ci[:, 1], color=c, lw=1.4)
            ax.plot(x + off, mean, color=c, marker=mk, ms=5, lw=2, ls=ls,
                    mec="white", mew=1, label=f"{d} (n={len(g)} exps)")
        ax.set_xticks(x); ax.set_xticklabels(["L1", "L2/3", "L4", "L5", "L6"])
        ax.set_title(title, loc="left")
        ax.grid(axis="x", visible=False)
        ax.legend(fontsize=7.5, loc="upper left")
    axes[0].set_ylabel("Share of laminar signal (mean ± 95% CI)")
    fig.suptitle("H3: where feedforward vs feedback projections terminate",
                 x=0.01, ha="left", fontsize=10)
    fig.tight_layout()
    save(fig, out, "h3a_laminar_profiles.png")

    # Figure H3b: per-area FF L4 share vs source hierarchy score
    gran = dens[dens.target_has_L4]
    per = h3.compute_per_experiment_ff_l4(gran, hier)
    area = per.groupby("injection_structure").agg(
        ff_l4=("FF_L4_frac", "median"), n=("FF_L4_frac", "size"),
        n_ff_targets=("n_ff_target_areas", "first"))
    area["hier"] = area.index.map(hier)
    area.to_csv(os.path.join(out, "h3_ff_l4_by_area.csv"))
    fig, ax = plt.subplots(figsize=(5.4, 4.0))
    sz = 12 + 4 * np.sqrt(area.n)
    small = area.n_ff_targets < 5
    ax.scatter(area.hier[~small], area.ff_l4[~small], s=sz[~small], color=BLUE,
               edgecolor="white", linewidth=1, zorder=3, label="≥5 granular FF targets")
    ax.scatter(area.hier[small], area.ff_l4[small], s=sz[small], facecolor="white",
               edgecolor=BLUE, linewidth=1.2, zorder=3, label="<5 (excluded from test)")
    for a, r in area.iterrows():
        ax.annotate(a, (r.hier, r.ff_l4), fontsize=6.5, color=INK2,
                    xytext=(3, 2), textcoords="offset points")
    ax.set_xlabel("Source area hierarchy score (Harris 2019, cc_tc_ct)")
    ax.set_ylabel("Median FF L4 share (density, granular targets)")
    ax.set_title("H3: feedforward L4 share by source area\n(dot size = experiments)",
                 loc="left")
    ax.legend(fontsize=7.5, loc="best")
    save(fig, out, "h3b_ff_l4_vs_hierarchy.png")

    # Figure H3c: hierarchy scores, granular vs agranular
    h = pd.read_csv(os.path.join(HERE, "harris2019_hierarchy.csv")).sort_values("cc_tc_ct")
    granular = set(dens.loc[dens.target_has_L4, "target_area"])
    fig, ax = plt.subplots(figsize=(5.2, 0.19 * len(h) + 1.0))
    y = np.arange(len(h))
    g = h.area.isin(granular).values
    ax.barh(y[g], h.cc_tc_ct[g], color=BLUE, height=0.62, label="Has L4 (granular)")
    ax.barh(y[~g], h.cc_tc_ct[~g], facecolor="white", edgecolor=ORANGE, hatch="////",
            linewidth=1, height=0.62, label="No L4 (agranular)")
    ax.scatter(h.cc_only, y, marker="D", s=12, color=MID_GRAY, zorder=3,
               label="CC-only score")
    ax.axvline(0, color=INK2, lw=0.8)
    ax.set_yticks(y); ax.set_yticklabels(h.area, fontsize=7)
    ax.set_xlabel("Hierarchy score (higher = higher in hierarchy)")
    ax.set_title("Harris 2019 hierarchy: agranular areas sit at the top", loc="left")
    ax.grid(axis="y", visible=False)
    ax.legend(fontsize=7.5, loc="lower right")
    save(fig, out, "h3c_hierarchy_granularity.png")
    return area


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache-dir", default=os.path.join(HERE, "data"),
                    help="folder with fetch_data.py outputs (.csv or .csv.gz); "
                         "default data/, the bundled full-isocortex tables")
    ap.add_argument("--label", default="all")
    ap.add_argument("--out-dir", default=os.path.join(HERE, "figures"))
    a = ap.parse_args()
    os.makedirs(a.out_dir, exist_ok=True)

    def c(f):
        p = os.path.join(a.cache_dir, f)
        return p if os.path.exists(p) else p + ".gz"
    h1_figures(c(f"projection_long_{a.label}.csv"), c(f"experiments_{a.label}.csv"), a.out_dir)
    h2_figures(c(f"projection_matrix_{a.label}.csv"), a.out_dir)
    h3_figures(c(f"layer_terminal_matrix_{a.label}.csv"),
               c(f"layer_terminal_matrix_{a.label}_npv.csv"), a.out_dir)


if __name__ == "__main__":
    main()
