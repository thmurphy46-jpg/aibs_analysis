"""
bilateral_analysis.py
=====================
Tests whether mouse cortical areas show statistically significant
ipsilateral vs. contralateral projection asymmetry.

Hypothesis: Limbic/association areas (ACA, PL, IL, RSP, TEa) will show
stronger ipsilateral bias than primary sensory areas.

NOTE on directionality: primary sensory cortex (e.g. barrel cortex, SSp-bfd)
projects overwhelmingly ipsilaterally — a strongly positive AI for primary
sensory is the expected baseline, not evidence of "symmetry". The interesting
comparison is whether *limbic* areas show *more* asymmetry than primary sensory
(or in a different direction), and whether association areas have a distinctive
pattern at all. The H1 framing has been updated to reflect this.

Usage
-----
  python bilateral_analysis.py                      # real AIBS long-format data
  python bilateral_analysis.py --synthetic          # synthetic demo
  python bilateral_analysis.py --matrix cache/projection_long_all.csv
"""

import os, argparse
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT_DIR = os.path.join(os.path.dirname(__file__), "results")
os.makedirs(OUT_DIR, exist_ok=True)

# Known functional groupings (CCF acronyms)
REGION_GROUPS = {
    "Primary sensory": ["VISp", "SSp-bfd", "SSp-ll", "SSp-m", "SSp-ul", "AUDp", "MOp"],
    "Secondary sensory": ["VISam", "VISl", "VISrl", "SSs", "AUDd", "AUDv", "MOs"],
    "Association":    ["ACA", "PL", "ILA", "ORB", "RSP", "AId", "AIv", "AIp"],
    "Motor":          ["MOp", "MOs", "FRP"],
    "Limbic":         ["ACA", "PL", "ILA", "RSPv", "RSPagl", "POST", "PRE"],
    "Temporal":       ["TEa", "ECT", "PERI", "ENTl", "ENTm"],
}


# ── Synthetic data generator ──────────────────────────────────────────────────

def make_synthetic_long(n_areas: int = 40, n_experiments: int = 400,
                         seed: int = 42) -> pd.DataFrame:
    """
    Returns a long-format projection table that mimics the output of
    fetch_data.py, with real is_ipsilateral bookkeeping.

    Ground truth:
      - All areas show ipsilateral bias (realistic for mouse cortex)
      - Limbic areas (Area00–Area07) have *much stronger* ipsilateral bias
        (AI ≈ 0.9) vs. sensory areas (AI ≈ 0.5), giving a clear
        detectable difference with enough experiments per area.
    """
    rng = np.random.default_rng(seed)
    areas = [f"Area{i:02d}" for i in range(n_areas)]
    rows = []
    exp_id = 1000

    # 10 experiments per area on average (n_experiments balanced across areas)
    n_per_area = max(n_experiments // n_areas, 5)

    for area_idx, inj_area in enumerate(areas):
        is_limbic = area_idx < 8
        for rep in range(n_per_area):
            inj_hemi = rng.choice([1, 2])
            for tgt_area in areas:
                for hemi_id in [1, 2]:
                    is_ipsi = (hemi_id == inj_hemi)
                    if is_ipsi:
                        # Limbic: very strong ipsi bias; sensory: moderate ipsi
                        mu = -1.5 if is_limbic else -2.5
                    else:
                        # Limbic: almost no contra; sensory: some contra
                        mu = -5.5 if is_limbic else -3.5

                    base = rng.lognormal(mu, 1.0)
                    rows.append({
                        "experiment_id":           exp_id,
                        "injection_structure":     inj_area,
                        "injection_hemisphere_id": inj_hemi,
                        "structure_id":            hash(tgt_area) % 100000,
                        "acronym":                 tgt_area,
                        "hemisphere_id":           hemi_id,
                        "is_ipsilateral":          is_ipsi,
                        "normalized_projection_volume": max(base, 0),
                    })
            exp_id += 1

    df = pd.DataFrame(rows)
    df.attrs["limbic_areas"]  = [f"Area{i:02d}" for i in range(8)]
    df.attrs["sensory_areas"] = [f"Area{i:02d}" for i in range(8, n_areas)]
    return df


# ── Load real long-format data ────────────────────────────────────────────────

def load_long_format(path: str) -> pd.DataFrame:
    """
    Load a projection_long_*.csv produced by fetch_data.py.
    Requires columns: experiment_id, injection_structure,
                      injection_hemisphere_id, hemisphere_id,
                      is_ipsilateral, normalized_projection_volume.

    Key fix: uses the real is_ipsilateral column, never the alphabetical split.
    """
    df = pd.read_csv(path)
    required = {"experiment_id", "injection_structure", "injection_hemisphere_id",
                "hemisphere_id", "is_ipsilateral", "normalized_projection_volume"}
    missing = required - set(df.columns)
    if missing:
        raise ValueError(
            f"Long-format file is missing columns: {missing}. "
            f"Re-run fetch_data.py to regenerate it with the corrected schema."
        )
    # Exclude bilateral structures (hemisphere_id=3) from ipsi/contra comparison
    df = df[df["hemisphere_id"].isin([1, 2])].copy()
    df["is_ipsilateral"] = df["is_ipsilateral"].astype(bool)
    return df


# ── Core analysis ─────────────────────────────────────────────────────────────

def compute_per_experiment_ai(df: pd.DataFrame) -> pd.DataFrame:
    """
    For each experiment, compute the asymmetry index:
      AI = (total_ipsi_NPV - total_contra_NPV) / (total_ipsi_NPV + total_contra_NPV)

    Then returns a DataFrame with one row per (injection_structure × experiment_id).
    This preserves within-area variance for statistical testing.
    """
    grouped = df.groupby(
        ["experiment_id", "injection_structure", "is_ipsilateral"]
    )["normalized_projection_volume"].sum().reset_index()

    ipsi   = grouped[grouped.is_ipsilateral == True].rename(
        columns={"normalized_projection_volume": "ipsi_sum"})
    contra = grouped[grouped.is_ipsilateral == False].rename(
        columns={"normalized_projection_volume": "contra_sum"})

    merged = pd.merge(
        ipsi[["experiment_id", "injection_structure", "ipsi_sum"]],
        contra[["experiment_id", "injection_structure", "contra_sum"]],
        on=["experiment_id", "injection_structure"], how="outer"
    ).fillna(0)

    total = merged.ipsi_sum + merged.contra_sum
    merged["AI"] = (merged.ipsi_sum - merged.contra_sum) / total.where(total > 0, np.nan)
    return merged.dropna(subset=["AI"])


def compute_area_level_ai(per_exp: pd.DataFrame) -> pd.DataFrame:
    """
    Aggregate per-experiment AI to per-area AI.

    Test: does each area's AI distribution differ from the POPULATION mean AI?
    This is a between-areas comparison (Mann-Whitney U), not a test against 0.
    Testing against 0 is uninformative because ALL mouse cortical areas are
    ipsilaterally dominant — the null is never AI=0.

    The meaningful question is: which areas have significantly HIGHER or LOWER
    AI than a typical cortical area?
    """
    from scipy.stats import mannwhitneyu

    # Pool all per-experiment AIs for population reference
    all_ai = per_exp["AI"].dropna().values

    records = []
    for area, grp in per_exp.groupby("injection_structure"):
        ai_vals = grp.AI.values
        n = len(ai_vals)
        mean_ai = np.mean(ai_vals)
        # Compare this area's AI distribution vs all other areas
        others = per_exp.loc[per_exp.injection_structure != area, "AI"].dropna().values
        if n >= 3 and len(others) >= 3:
            try:
                _, p = mannwhitneyu(ai_vals, others, alternative="two-sided")
            except Exception:
                p = np.nan
        else:
            p = np.nan
        records.append({
            "area":       area,
            "n_exps":     n,
            "mean_AI":    mean_ai,
            "median_AI":  np.median(ai_vals),
            "std_AI":     np.std(ai_vals),
            "AI_vs_pop":  mean_ai - np.mean(all_ai),   # signed deviation from mean
            "ipsi_mean":  grp.ipsi_sum.mean(),
            "contra_mean": grp.contra_sum.mean(),
            "p_vs_pop":   p,
        })
    return pd.DataFrame(records).dropna(subset=["mean_AI"]).set_index("area")


def fdr_bh(pvals: np.ndarray) -> np.ndarray:
    """Benjamini-Hochberg FDR correction; NaN values are passed through."""
    valid = ~np.isnan(pvals)
    out = np.full_like(pvals, np.nan, dtype=float)
    if valid.sum() == 0:
        return out
    p_v = pvals[valid]
    n = len(p_v)
    order = np.argsort(p_v)              # ascending sort indices
    adj_sorted = p_v[order] * n / np.arange(1, n + 1)
    adj_mono = np.minimum.accumulate(adj_sorted[::-1])[::-1]  # step-down on sorted
    p_adj = np.empty(n)
    p_adj[order] = adj_mono
    out[valid] = np.clip(p_adj, 0, 1)
    return out


def permutation_test_ai(ai_values: np.ndarray, n_perm: int = 10_000, seed: int = 0) -> float:
    """One-sample permutation test: H0 = AI drawn from distribution with mean 0."""
    rng = np.random.default_rng(seed)
    obs = np.mean(ai_values)
    centred = ai_values - np.mean(ai_values)
    perm_means = np.array([
        np.mean(centred * rng.choice([-1, 1], size=len(centred)))
        for _ in range(n_perm)
    ])
    return float(np.mean(np.abs(perm_means) >= np.abs(obs)))


def run_bilateral_analysis(df: pd.DataFrame, label: str = "") -> pd.DataFrame:
    """
    Full bilateral asymmetry analysis on long-format projection data.
    Returns area-level DataFrame with AI, test statistics, and FDR results.
    """
    print("\n── Bilateral Asymmetry Analysis ─────────────────────────────")
    print(f"Input: {len(df):,} rows, "
          f"{df.experiment_id.nunique()} experiments, "
          f"{df.injection_structure.nunique()} injection areas")

    per_exp = compute_per_experiment_ai(df)
    area_df = compute_area_level_ai(per_exp)

    # FDR correction across areas
    area_df["p_adj"] = fdr_bh(area_df.p_vs_pop.values)
    area_df["sig"]   = area_df["p_adj"] < 0.05

    # Summary
    print(f"\nAreas analysed:          {len(area_df)}")
    print(f"Mean AI across areas:    {area_df.mean_AI.mean():.4f}  (1=fully ipsi, 0=symmetric, -1=fully contra)")
    print(f"Areas with AI significantly different from population (FDR q<0.05): {area_df.sig.sum()}")

    sig = area_df[area_df.sig].sort_values("mean_AI", ascending=False)
    if len(sig):
        print("\nSignificant areas (AI deviates from population mean):")
        print(sig[["n_exps", "mean_AI", "AI_vs_pop", "p_vs_pop", "p_adj"]].to_string())

    out_path = os.path.join(OUT_DIR, f"bilateral_asymmetry{label}.csv")
    area_df.to_csv(out_path)
    print(f"\nResults → {out_path}")
    return area_df, per_exp


# ── Visualisation ─────────────────────────────────────────────────────────────

def plot_asymmetry(area_df: pd.DataFrame, per_exp: pd.DataFrame,
                   label: str = "", known_groups: dict = None):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.suptitle("Bilateral Projection Asymmetry Index (AI)", fontsize=14, fontweight="bold")

    # 1. Waterfall of mean AI per area
    ax = axes[0]
    sorted_ai = area_df.sort_values("mean_AI")
    colors = []
    for _, row in sorted_ai.iterrows():
        if row.sig:
            colors.append("#D95F4B" if row.mean_AI > 0 else "#0055B7")
        else:
            colors.append("#AAAAAA")
    ax.barh(range(len(sorted_ai)), sorted_ai.mean_AI, color=colors, height=0.7)
    ax.axvline(0, color="black", lw=0.8, ls="--")
    ax.set_yticks(range(len(sorted_ai)))
    ax.set_yticklabels(sorted_ai.index, fontsize=7)
    ax.set_xlabel("Mean Asymmetry Index (ipsi bias →)", fontsize=10)
    ax.set_title("Per-area AI\n(red=sig. ipsi, blue=sig. contra, grey=n.s.)", fontsize=9)

    # 2. Volcano
    ax2 = axes[1]
    neg_log_p = -np.log10(np.where(area_df.p_adj > 0, area_df.p_adj, 1e-10))
    scatter_colors = ["#D95F4B" if (s and a > 0) else "#0055B7" if (s and a <= 0) else "#CCCCCC"
                      for s, a in zip(area_df.sig, area_df.mean_AI)]
    ax2.scatter(area_df.mean_AI, neg_log_p, c=scatter_colors, s=40, alpha=0.8, edgecolors="none")
    ax2.axhline(-np.log10(0.05), color="#888888", ls="--", lw=0.8, label="q=0.05")
    ax2.axvline(0, color="black", lw=0.5, ls=":")
    ax2.set_xlabel("Mean Asymmetry Index", fontsize=10)
    ax2.set_ylabel("-log₁₀(adjusted p)", fontsize=10)
    ax2.set_title("Volcano: bilateral asymmetry", fontsize=10)
    for area, row in area_df[area_df.sig].iterrows():
        ax2.annotate(area, (row.mean_AI, -np.log10(max(row.p_adj, 1e-10))),
                     fontsize=6.5, ha="center", va="bottom",
                     xytext=(0, 3), textcoords="offset points")

    # 3. Box plot: distribution of per-experiment AI by functional group
    ax3 = axes[2]
    if known_groups:
        group_data, group_labels = [], []
        for grp_name, grp_areas in known_groups.items():
            vals = per_exp[per_exp.injection_structure.isin(grp_areas)].AI.dropna()
            if len(vals) > 0:
                group_data.append(vals)
                group_labels.append(grp_name)
        if group_data:
            bp = ax3.boxplot(group_data, orientation="vertical", patch_artist=True,
                             tick_labels=group_labels, medianprops={"color": "black"})
            palette = ["#0055B7", "#FFD100", "#D95F4B", "#7BC8F6", "#4CAF50", "#FF9800"]
            for patch, color in zip(bp["boxes"], palette):
                patch.set_facecolor(color)
                patch.set_alpha(0.7)
            ax3.axhline(0, color="black", lw=0.5, ls=":")
            ax3.set_ylabel("Per-experiment AI", fontsize=10)
            ax3.set_title("AI distribution by functional group", fontsize=10)
            ax3.tick_params(axis='x', rotation=25)
    else:
        ax3.set_visible(False)

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, f"bilateral_asymmetry{label}.png")
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure → {out_path}")


# ── Main ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", action="store_true",
                    help="Use synthetic data (demo mode)")
    ap.add_argument("--matrix",   default=None,
                    help="Path to projection_long_*.csv from fetch_data.py")
    ap.add_argument("--n-areas",  type=int, default=40)
    args = ap.parse_args()

    if args.synthetic or args.matrix is None:
        print("Running in SYNTHETIC DEMO mode …")
        df      = make_synthetic_long(n_areas=args.n_areas)
        label   = "_synthetic"
        groups  = {
            "Limbic":  df.attrs["limbic_areas"],
            "Sensory": df.attrs["sensory_areas"],
        }
    else:
        print(f"Loading {args.matrix} …")
        df    = load_long_format(args.matrix)
        label = ""
        groups = REGION_GROUPS

    area_df, per_exp = run_bilateral_analysis(df, label=label)
    plot_asymmetry(area_df, per_exp, label=label, known_groups=groups)

    # Precision/recall vs ground truth (synthetic only)
    if args.synthetic or args.matrix is None:
        detected = set(area_df[area_df.sig].index)
        true_set = set(df.attrs["limbic_areas"])
        tp = detected & true_set
        fp = detected - true_set
        fn = true_set - detected
        prec = len(tp) / (len(tp) + len(fp)) if detected else 0
        rec  = len(tp) / (len(tp) + len(fn)) if true_set  else 0
        print(f"\n── Ground-truth evaluation (synthetic) ──────────────────────")
        print(f"True limbic (more asymmetric): {sorted(true_set)[:5]} …")
        print(f"Detected significant:          {sorted(detected)}")
        print(f"TP={len(tp)}  FP={len(fp)}  FN={len(fn)}")
        print(f"Precision={prec:.2f}  Recall={rec:.2f}")
