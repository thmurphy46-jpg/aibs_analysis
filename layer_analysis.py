"""
layer_analysis.py
=================
Tests whether the canonical feedforward/feedback laminar rule holds
uniformly across cortical areas, by measuring WHERE projections TERMINATE
(the terminal layer of axons), not which Cre-line source they came from.

Canonical prediction (Markov / Felleman-Van Essen):
  - Feedforward (lower → higher hierarchy): terminates in L4 (granular)
  - Feedback     (higher → lower hierarchy): terminates in L1 and L6
  - Lateral      (same level):               terminates across all layers

This script reads layer_terminal_matrix.csv produced by fetch_data.py, which
parses CCF layer-specific structure acronyms (e.g. VISp4, SSp-bfd6a) to
determine how much NPV falls in each layer of each target area.

The *source* Cre-line matrices (projection_long_cre_*.csv) are NOT used here —
those tell you where projections come FROM; we need to know where they GO.

Usage
-----
  python layer_analysis.py --synthetic
  python layer_analysis.py --terminal-matrix cache/layer_terminal_matrix.csv
"""

import os, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(__file__), "results")
os.makedirs(OUT_DIR, exist_ok=True)

LAYERS     = ["L1", "L23", "L4", "L5", "L6"]
LAYER_COLS = LAYERS   # expected columns in terminal matrix after pivot

# Cortical hierarchy scores from Harris et al. 2019 (Nature 575:195), as released
# by the authors at github.com/AllenInstitute/MouseBrainHierarchy (Output/):
#   cc_tc_ct : TCCT_CCconf_iter.xls, column 20 — final cortico-cortical +
#              thalamo-cortical + cortico-thalamic score (default)
#   cc_only  : CC_conf_iter.xls, column 20 — cortico-cortical only
# Higher score = higher in the hierarchy. 37 areas; AUDv, ECT, GU, PERI,
# SSp-un and VISC are not ranked. "Aid/Aip/Aiv" in the source were renamed
# to the CCF acronyms AId/AIp/AIv.
# CAUTION: these scores were themselves derived from laminar termination
# patterns in this same AIBS dataset, so testing the FF/FB laminar rule with
# them is partly circular (see REVIEW.md).
HIERARCHY_CSV = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                             "harris2019_hierarchy.csv")


def load_hierarchy(path: str = HIERARCHY_CSV, column: str = "cc_tc_ct") -> dict:
    """Return {area acronym: hierarchy score} from a CSV with an 'area' column."""
    h = pd.read_csv(path)
    if column not in h.columns:
        raise ValueError(f"{path} has no column '{column}' (has {list(h.columns)})")
    return dict(zip(h["area"], h[column].astype(float)))


def projection_direction(h_src, h_tgt, lateral_threshold: float = 0.0) -> str:
    """'feedforward' if the target is higher by more than the threshold,
    'feedback' if lower by more than it, 'lateral' otherwise,
    'unknown' if either area is unranked."""
    if h_src is None or h_tgt is None:
        return "unknown"
    d = h_tgt - h_src
    if d > lateral_threshold:
        return "feedforward"
    if d < -lateral_threshold:
        return "feedback"
    return "lateral"


def report_unranked(df: pd.DataFrame, hierarchy: dict):
    """Print which source/target areas have no hierarchy score (they are left
    out of the FF/FB analysis), with how many rows they account for."""
    for col, what in (("injection_structure", "Injection"), ("target_area", "Target")):
        missing = df.loc[~df[col].isin(hierarchy.keys()), col]
        if len(missing):
            counts = missing.value_counts()
            print(f"{what} areas without a hierarchy score (skipped for FF/FB, "
                  f"{len(missing)}/{len(df)} rows): "
                  + ", ".join(f"{a} ({n})" for a, n in counts.items()))


# ── Synthetic data ────────────────────────────────────────────────────────────

def make_synthetic_terminal_matrix(n_areas: int = 20, seed: int = 42):
    """
    Returns a layer_terminal_matrix-style DataFrame.
    Columns: experiment_id, injection_structure, target_area, L1, L23, L4, L5, L6.

    Ground truth:
      - Canonical areas: FF→L4 terminal bias, FB→L1+L6 terminal bias
      - 5 anomalous areas: inverted rule (FF→L6, FB→L4)
    """
    rng = np.random.default_rng(seed)
    areas = [f"Area{i:02d}" for i in range(n_areas)]
    hier  = {a: i + 1 for i, a in enumerate(areas)}
    anomalous = [f"Area{i:02d}" for i in range(3, 8)]

    rows = []
    exp_id = 2000
    for inj_area in areas:
        for rep in range(5):   # 5 experiments per area
            for tgt_area in areas:
                if tgt_area == inj_area:
                    continue
                h_src, h_tgt = hier[inj_area], hier[tgt_area]
                direction = "ff" if h_src < h_tgt else "fb" if h_src > h_tgt else "lat"
                is_anomalous = inj_area in anomalous

                # Terminal layer distribution
                base = {l: rng.lognormal(-4, 0.8) for l in LAYERS}

                if not is_anomalous:
                    if direction == "ff":
                        base["L4"]  *= 10.0  # FF terminates strongly in L4
                        base["L23"] *= 2.0
                        base["L1"]  *= 0.3
                        base["L6"]  *= 0.3
                    elif direction == "fb":
                        base["L1"]  *= 10.0  # FB terminates in L1
                        base["L6"]  *= 6.0   # and L6
                        base["L4"]  *= 0.2
                        base["L23"] *= 0.5
                else:
                    # Anomalous: inverted rule
                    if direction == "ff":
                        base["L6"]  *= 10.0
                        base["L1"]  *= 6.0
                        base["L4"]  *= 0.2
                    elif direction == "fb":
                        base["L4"]  *= 10.0
                        base["L1"]  *= 0.2
                        base["L6"]  *= 0.3

                rows.append({
                    "experiment_id":       exp_id,
                    "injection_structure": inj_area,
                    "target_area":         tgt_area,
                    **{f"{l}": max(v, 0) for l, v in base.items()},
                })
            exp_id += 1

    df = pd.DataFrame(rows)
    df["target_has_L4"] = True          # every synthetic target is granular
    df["measure"] = "synthetic"
    df.attrs["anomalous_areas"] = anomalous
    return df


# ── Load real terminal matrix ─────────────────────────────────────────────────

def load_terminal_matrix(path: str) -> pd.DataFrame:
    """
    Load layer_terminal_matrix.csv from fetch_data.py.
    Expects columns: experiment_id, injection_structure, target_area, plus
    at least some of: L1, L23, L4, L5, L6.

    Missing layer columns are filled with 0. NaN values inside existing
    columns are kept: in the density matrix NaN means the target has no such
    layer (L4 in agranular areas), which is different from 0 (layer exists,
    nothing labelled). Sums skip NaN.
    """
    df = pd.read_csv(path)
    for col in LAYERS:
        if col not in df.columns:
            df[col] = 0.0
    return df


# ── Laminar terminal analysis ─────────────────────────────────────────────────

def compute_terminal_lbi(df: pd.DataFrame) -> pd.DataFrame:
    """
    For each injection structure (source area), aggregate the NPV
    terminating in each layer across ALL target areas and experiments.

    LBI_layer = Σ_targets Σ_experiments NPV_in_layer_of_target
                / Σ_all_layers Σ_targets Σ_experiments NPV_in_layer_of_target

    Returns DataFrame: index=injection_structure, columns=LAYERS, values=fraction.

    This correctly answers: "Of all the signal this area sends out,
    what fraction lands in each cortical layer of the targets?"
    """
    agg = df.groupby("injection_structure")[LAYERS].sum()

    # Normalise each row to sum to 1
    row_totals = agg.sum(axis=1)
    lbi = agg.div(row_totals.where(row_totals > 0, np.nan), axis=0).dropna()
    return lbi


def compute_per_experiment_ff_l4(df: pd.DataFrame, hierarchy: dict,
                                 lateral_threshold: float = 0.0) -> pd.DataFrame:
    """
    For each experiment, compute the FF L4-fraction:
      FF_L4_frac = Σ_ff_targets NPV_in_L4 / Σ_ff_targets Σ_layers NPV_in_layer

    Returns DataFrame with columns: experiment_id, injection_structure, FF_L4_frac
    One row per experiment. This gives many more data points per injection area
    for a Mann-Whitney test.
    """
    def is_ff(src, tgt):
        return projection_direction(hierarchy.get(src), hierarchy.get(tgt),
                                    lateral_threshold) == "feedforward"

    # Pre-compute number of unique FF target areas per injection area
    ff_target_counts: dict = {}
    for inj_area, grp in df.groupby("injection_structure"):
        if inj_area not in hierarchy:
            ff_target_counts[inj_area] = 0
            continue
        ff_areas = grp[grp.target_area.map(lambda a: is_ff(inj_area, a))
                       ]["target_area"].nunique()
        ff_target_counts[inj_area] = int(ff_areas)

    rows = []
    for (exp_id, inj_area), grp in df.groupby(["experiment_id", "injection_structure"]):
        if inj_area not in hierarchy:
            continue
        ff_grp = grp[grp.target_area.map(lambda a: is_ff(inj_area, a))]
        if ff_grp.empty:
            continue
        total_ff = ff_grp[LAYERS].sum().sum()
        l4_ff    = ff_grp["L4"].sum() if "L4" in ff_grp.columns else 0.0
        rows.append({
            "experiment_id":       exp_id,
            "injection_structure": inj_area,
            "FF_L4_frac":          l4_ff / total_ff if total_ff > 0 else np.nan,
            "n_ff_target_areas":   ff_target_counts.get(inj_area, 0),
        })
    return pd.DataFrame(rows).dropna(subset=["FF_L4_frac"])


def compute_direction_conditional_lbi(df: pd.DataFrame, hierarchy: dict,
                                       lateral_threshold: float = 0.0) -> pd.DataFrame:
    """
    Compute terminal LBI separately for feedforward vs. feedback projections
    (conditioned on the relative hierarchy position of injection → target).

    Returns DataFrame with multiindex (injection_structure, direction)
    and columns L1, L23, L4, L5, L6.
    """
    df2 = df[["injection_structure"] + LAYERS].copy()
    df2["direction"] = [
        projection_direction(hierarchy.get(s), hierarchy.get(t), lateral_threshold)
        for s, t in zip(df.injection_structure, df.target_area)
    ]
    agg = df2.groupby(["injection_structure", "direction"])[LAYERS].sum()
    row_totals = agg.sum(axis=1)
    return agg.div(row_totals.where(row_totals > 0, np.nan), axis=0).dropna()


def compute_canonical_deviation(lbi: pd.DataFrame,
                                 lbi_ff: pd.DataFrame = None,
                                 lbi_fb: pd.DataFrame = None,
                                 per_exp_ff: pd.DataFrame = None) -> pd.DataFrame:
    """
    Test whether each area's terminal layer distribution deviates
    significantly from the population mean.

    If direction-conditional LBIs (lbi_ff, lbi_fb) are available, the test
    is performed on the FF L4-fraction and FB L1-fraction, which are the
    canonical hallmarks and much more discriminating than the aggregate LBI.
    If not, falls back to aggregate KL divergence.
    """
    all_layers = [c for c in LAYERS if c in lbi.columns]
    pop_mean   = lbi[all_layers].mean()
    pop_std    = lbi[all_layers].std()

    # Preferred test: Mann-Whitney per area vs all other areas, using
    # per-experiment FF L4-fractions (many data points, high power).
    # Fallback: aggregate KL divergence with permutation.
    from scipy.stats import mannwhitneyu

    use_per_exp = (per_exp_ff is not None and not per_exp_ff.empty
                   and "FF_L4_frac" in per_exp_ff.columns)

    area_pval = {}
    if use_per_exp:
        print("\nTest: Mann-Whitney per area vs population (per-experiment FF L4-fraction)")
        # Require at least N FF target areas so the per-experiment estimate
        # is stable (top-of-hierarchy areas have too few FF targets otherwise)
        MIN_FF_TARGETS = max(5, int(per_exp_ff["n_ff_target_areas"].quantile(0.25)))
        for area in lbi.index:
            area_rows = per_exp_ff[per_exp_ff.injection_structure == area]
            n_ff = int(area_rows["n_ff_target_areas"].iloc[0]) if len(area_rows) else 0
            grp    = area_rows["FF_L4_frac"].dropna()
            others = per_exp_ff[per_exp_ff.injection_structure != area]["FF_L4_frac"].dropna()
            if len(grp) >= 3 and len(others) >= 3 and n_ff >= MIN_FF_TARGETS:
                try:
                    # One-sided: is this area's FF→L4 fraction significantly LOWER
                    # than the rest of the population? (Anomalous areas violate
                    # the canonical FF→L4 rule by having less L4 termination.)
                    _, p = mannwhitneyu(grp.values, others.values, alternative="less")
                except Exception:
                    p = np.nan
            else:
                p = np.nan
            area_pval[area] = p
    else:
        # Fallback: one-sample permutation on aggregate KL divergence
        print("\nTest: aggregate KL divergence (permutation, fallback)")
        kl_vals = []
        for area in lbi.index:
            obs = np.clip(lbi.loc[area, all_layers].values.astype(float), 1e-10, None)
            ref = np.clip(pop_mean.values / pop_mean.values.sum(), 1e-10, None)
            kl_vals.append(float(np.sum(obs * np.log(obs / ref))))
        kl_arr = np.array(kl_vals)
        rng    = np.random.default_rng(2024)
        n_perm = 2000
        pop_mean_kl = np.mean(kl_arr)
        obs_dev     = np.abs(kl_arr - pop_mean_kl)
        perm_counts = np.zeros(len(kl_arr))
        for _ in range(n_perm):
            perm_dev = np.abs(rng.permutation(kl_arr) - pop_mean_kl)
            perm_counts += (perm_dev >= obs_dev).astype(float)
        pvals = (perm_counts + 1) / (n_perm + 1)
        area_pval = dict(zip(lbi.index, pvals))

    records = []
    for area in lbi.index:
        z = {l: ((lbi.loc[area, l] - pop_mean[l]) / pop_std[l])
             for l in all_layers if pop_std[l] > 0}
        ff_l4_val = float(lbi_ff.loc[area, "L4"]) if (
            lbi_ff is not None and area in lbi_ff.index and "L4" in lbi_ff.columns
        ) else np.nan
        fb_l1_val = float(lbi_fb.loc[area, "L1"]) if (
            lbi_fb is not None and area in lbi_fb.index and "L1" in lbi_fb.columns
        ) else np.nan
        # Always compute KL for display even when Mann-Whitney is the test
        obs = np.clip(lbi.loc[area, all_layers].values.astype(float), 1e-10, None)
        ref = np.clip(pop_mean.values / pop_mean.values.sum(), 1e-10, None)
        kl  = float(np.sum(obs * np.log(obs / ref)))
        records.append({
            "area": area,
            "KL_from_population": kl,
            "FF_L4_frac": ff_l4_val,
            "FB_L1_frac": fb_l1_val,
            **{f"{l}_frac": float(lbi.loc[area, l]) for l in all_layers},
            **{f"{l}_z": z.get(l, 0) for l in all_layers},
            "p_perm": area_pval.get(area, np.nan),
        })

    df_out = pd.DataFrame(records).set_index("area")
    # Apply BH-FDR to the p_perm values across areas with valid p-values
    valid_mask = ~df_out["p_perm"].isna()
    if valid_mask.sum() > 0:
        p_valid = df_out.loc[valid_mask, "p_perm"].values
        df_out.loc[valid_mask, "p_adj"] = fdr_bh(p_valid)
    df_out["sig_deviation"] = df_out["p_adj"] < 0.05
    return df_out


def fdr_bh(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction (step-down)."""
    n = len(pvals)
    order = np.argsort(pvals)          # ascending sort indices
    # adj in SORTED order (adj_sorted[k] = p_(k+1) * n/(k+1))
    adj_sorted = pvals[order] * n / np.arange(1, n + 1)
    # Step-down: each position gets the min of itself and all higher-rank adjs
    adj_mono = np.minimum.accumulate(adj_sorted[::-1])[::-1]
    # Map back to original order
    p_adj = np.empty(n)
    p_adj[order] = adj_mono
    return np.clip(p_adj, 0, 1)


# ── Run ───────────────────────────────────────────────────────────────────────

def run_layer_analysis(df: pd.DataFrame,
                        true_anomalous: list = None,
                        label: str = "",
                        hierarchy: dict = None,
                        lateral_threshold: float = 0.0,
                        granular_only: bool = True) -> pd.DataFrame:
    print("\n── Laminar Terminal Analysis ────────────────────────────────")
    print(f"Input: {len(df):,} rows, "
          f"{df.injection_structure.nunique()} injection areas, "
          f"{df.target_area.nunique()} target areas")
    measure = df["measure"].iloc[0] if "measure" in df.columns else "unknown"
    print(f"Layer values: {measure}"
          + ("  (per-layer fractions below are of the density profile)"
             if measure == "density" else ""))
    if measure == "npv":
        print("  NOTE: NPV favours thick layers (L5/L6) over thin L4; "
              "prefer the density matrix.")
    if hierarchy is not None:
        report_unranked(df, hierarchy)

    lbi = compute_terminal_lbi(df)
    print(f"\nMean terminal LBI (fraction of output per layer, all targets):")
    print(lbi.mean().to_string())

    # FF/FB analysis: by default only targets that HAVE a layer 4. Agranular
    # targets (MOp, MOs, ACA, PL, ILA, ORB, AI, ...) cannot receive L4 signal,
    # and they sit high in the hierarchy, so including them makes any area
    # whose FF targets are frontal look like a "violation" by construction.
    df_dir = df
    if granular_only:
        if "target_has_L4" in df.columns:
            has4 = df["target_has_L4"].astype(bool)
            df_dir = df[has4]
            dropped = sorted(df.loc[~has4, "target_area"].unique())
            print(f"\nFF/FB analysis uses targets with a layer 4 only: "
                  f"{df_dir.target_area.nunique()} targets kept, "
                  f"{len(dropped)} agranular dropped ({', '.join(dropped)})")
        else:
            print("\nWARNING: no 'target_has_L4' column (old or synthetic file); "
                  "FF/FB analysis uses all targets.")
    else:
        print("\nFF/FB analysis uses ALL targets (--all-targets), including "
              "agranular areas with no L4.")

    # Direction-conditional LBIs (much more informative than aggregate)
    lbi_ff = lbi_fb = None
    per_exp_ff = None
    if hierarchy is not None:
        df = df_dir
        dir_lbi = compute_direction_conditional_lbi(df, hierarchy, lateral_threshold)
        if "feedforward" in dir_lbi.index.get_level_values("direction"):
            lbi_ff = dir_lbi.xs("feedforward", level="direction")
            print(f"\nMean FF terminal LBI (should be L4-dominant):")
            if not lbi_ff.empty:
                print(lbi_ff.mean().to_string())
        if "feedback" in dir_lbi.index.get_level_values("direction"):
            lbi_fb = dir_lbi.xs("feedback", level="direction")
            print(f"\nMean FB terminal LBI (should be L1/L6-dominant):")
            if not lbi_fb.empty:
                print(lbi_fb.mean().to_string())

        # Per-experiment FF L4-fraction — gives many more data points per area
        # for a more powerful Mann-Whitney test
        per_exp_ff = compute_per_experiment_ff_l4(df, hierarchy, lateral_threshold)

    dev = compute_canonical_deviation(lbi, lbi_ff=lbi_ff, lbi_fb=lbi_fb,
                                       per_exp_ff=per_exp_ff)
    sig = dev[dev.sig_deviation]
    print(f"\nAreas with significant terminal layer deviation (FDR q<0.05): {len(sig)}")
    if len(sig):
        cols = ["KL_from_population", "FF_L4_frac", "FB_L1_frac"] + \
               [f"{l}_frac" for l in LAYERS if f"{l}_frac" in dev.columns] + ["p_adj"]
        print(sig[[c for c in cols if c in sig.columns]].to_string())

    if true_anomalous:
        detected = set(sig.index)
        true_set = set(true_anomalous)
        tp = detected & true_set
        fp = detected - true_set
        fn = true_set - detected
        prec = len(tp)/(len(tp)+len(fp)) if detected else 0
        rec  = len(tp)/(len(tp)+len(fn)) if true_set  else 0
        print(f"\nGround truth — TP={len(tp)} FP={len(fp)} FN={len(fn)}  "
              f"Prec={prec:.2f} Rec={rec:.2f}")

    out_path = os.path.join(OUT_DIR, f"layer_analysis{label}.csv")
    dev.to_csv(out_path)
    print(f"Results → {out_path}")
    return dev, lbi  # lbi is aggregate; lbi_ff/lbi_fb can be retrieved from compute_direction_conditional_lbi


# ── Visualisation ─────────────────────────────────────────────────────────────

def plot_layer_results(dev: pd.DataFrame, lbi: pd.DataFrame, label: str = ""):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.suptitle("Laminar Terminal Output Analysis", fontsize=14, fontweight="bold")
    avail = [l for l in LAYERS if l in lbi.columns]

    # 1. Heatmap of LBI (areas × layers)
    ax = axes[0]
    if "L4" in lbi.columns:
        lbi_sorted = lbi.sort_values("L4", ascending=False)
    else:
        lbi_sorted = lbi
    im = ax.imshow(lbi_sorted[avail].values, aspect="auto", cmap="Blues",
                   vmin=0, vmax=lbi[avail].values.max())
    ax.set_xticks(range(len(avail)))
    ax.set_xticklabels(avail, fontsize=10)
    ax.set_yticks(range(len(lbi_sorted)))
    ax.set_yticklabels(lbi_sorted.index, fontsize=7)
    ax.set_title("Terminal layer fraction per area\n(sorted by L4 fraction)", fontsize=10)
    plt.colorbar(im, ax=ax, shrink=0.6, label="Fraction of total output")

    sig_areas = set(dev[dev.sig_deviation].index)
    for ytick_i, area in enumerate(lbi_sorted.index):
        if area in sig_areas:
            ax.get_yticklabels()[ytick_i].set_color("#D95F4B")
            ax.get_yticklabels()[ytick_i].set_fontweight("bold")

    # 2. KL divergence bar plot
    ax2 = axes[1]
    dev_sorted = dev.sort_values("KL_from_population", ascending=False)
    colors = ["#D95F4B" if s else "#0055B7" for s in dev_sorted.sig_deviation]
    ax2.barh(range(len(dev_sorted)), dev_sorted.KL_from_population[::-1],
             color=colors[::-1], height=0.7)
    ax2.set_yticks(range(len(dev_sorted)))
    ax2.set_yticklabels(dev_sorted.index[::-1], fontsize=7)
    ax2.set_xlabel("KL divergence from population", fontsize=10)
    ax2.set_title("Deviation from canonical terminal layer\n(red = FDR q<0.05)", fontsize=10)

    # 3. Population-mean terminal layer profile
    ax3 = axes[2]
    mean_lbi = lbi[avail].mean()
    ax3.bar(range(len(avail)), mean_lbi.values, color="#0055B7", alpha=0.8)
    ax3.set_xticks(range(len(avail)))
    ax3.set_xticklabels(avail, fontsize=12)
    ax3.set_ylabel("Mean terminal fraction", fontsize=10)
    ax3.set_title("Population-mean terminal layer profile\n(all injection areas)", fontsize=10)
    for i, v in enumerate(mean_lbi):
        ax3.text(i, v + 0.002, f"{v:.3f}", ha="center", fontsize=9)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, f"layer_analysis{label}.png")
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure → {out_path}")


# ── Main ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic",       action="store_true")
    ap.add_argument("--terminal-matrix", default=None,
                    help="Path to layer_terminal_matrix.csv from fetch_data.py")
    ap.add_argument("--n-areas", type=int, default=20)
    ap.add_argument("--hierarchy-csv", default=HIERARCHY_CSV,
                    help="CSV with an 'area' column and score column(s) "
                         "(default: Harris et al. 2019 scores)")
    ap.add_argument("--hierarchy-column", default="cc_tc_ct",
                    help="Score column to use: cc_tc_ct (default) or cc_only")
    ap.add_argument("--lateral-threshold", type=float, default=0.0,
                    help="Score differences at or below this count as lateral, "
                         "not FF/FB (Harris scores span about -0.42 to 0.39)")
    ap.add_argument("--all-targets", action="store_true",
                    help="Include agranular targets (no L4) in the FF/FB test. "
                         "Default: only targets that have a layer 4")
    args = ap.parse_args()

    if args.synthetic or args.terminal_matrix is None:
        print("Running SYNTHETIC DEMO …")
        df = make_synthetic_terminal_matrix(n_areas=args.n_areas)
        true_anom = df.attrs.get("anomalous_areas")
        label = "_synthetic"
        # Synthetic hierarchy: Area00=bottom, Area19=top
        hier = {f"Area{i:02d}": i + 1 for i in range(args.n_areas)}
    else:
        print(f"Loading {args.terminal_matrix} …")
        df        = load_terminal_matrix(args.terminal_matrix)
        true_anom = None
        label     = ""
        hier      = load_hierarchy(args.hierarchy_csv, args.hierarchy_column)
        print(f"Hierarchy: {len(hier)} areas from {args.hierarchy_csv} "
              f"[{args.hierarchy_column}], lateral threshold {args.lateral_threshold}")

    dev, lbi = run_layer_analysis(df, true_anomalous=true_anom, label=label,
                                  hierarchy=hier,
                                  lateral_threshold=args.lateral_threshold,
                                  granular_only=not args.all_targets)
    plot_layer_results(dev, lbi, label=label)
