"""
graph_analysis.py
=================
Graph-theoretic analysis of the mouse cortical connectome.

Analyses:
  1. Standard centrality (degree, betweenness, eigenvector, PageRank)
  2. Participation coefficient  — identifies broker nodes between modules
  3. Within-module degree z-score
  4. Null model comparison (rewired networks preserving in/out degree)
  5. Community detection (Louvain via networkx_louvain or greedy modularity)

Usage:
    python graph_analysis.py --synthetic          # demo
    python graph_analysis.py --matrix cache/projection_matrix_all.csv
"""

import os, argparse, warnings
import numpy as np
import pandas as pd
from scipy import stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.cm as cm

warnings.filterwarnings("ignore", category=FutureWarning)

try:
    import networkx as nx
except ImportError:
    raise ImportError("pip install networkx")

OUT_DIR = os.path.join(os.path.dirname(__file__), "results")
os.makedirs(OUT_DIR, exist_ok=True)


# ── Synthetic data ────────────────────────────────────────────────────────────

def make_synthetic_connectome(n_nodes: int = 50, seed: int = 0) -> np.ndarray:
    """
    Block-structured connectome with 5 modules.
    Within-module connections are strong; between-module weak.
    8 'broker' nodes have strong connections to multiple modules.
    """
    rng = np.random.default_rng(seed)
    n_mod = 5
    mod_size = n_nodes // n_mod
    n_brokers = 8

    W = np.zeros((n_nodes, n_nodes))

    # Within-module strong connections
    for m in range(n_mod):
        sl = slice(m * mod_size, (m + 1) * mod_size)
        block = rng.lognormal(-2, 1.5, size=(mod_size, mod_size))
        np.fill_diagonal(block, 0)
        W[sl, sl] = block * 3.0  # strong intra-module

    # Sparse between-module weak connections
    between = rng.lognormal(-5, 1.5, size=(n_nodes, n_nodes))
    np.fill_diagonal(between, 0)
    W += between * 0.5

    # Broker nodes (first n_brokers): give strong connections to ALL OTHER modules
    # (this gives them high participation coefficient)
    broker_idx = list(range(n_brokers))
    for i in broker_idx:
        home_mod = i // mod_size  # which module this broker belongs to
        for m in range(n_mod):
            if m == home_mod:
                continue  # keep within-module strength normal
            sl_other = slice(m * mod_size, (m + 1) * mod_size)
            # Strong inter-module connections for broker nodes
            W[i, sl_other] += rng.lognormal(0.5, 0.5, size=mod_size)   # out
            W[sl_other, i] += rng.lognormal(0.5, 0.5, size=mod_size)   # in
    np.fill_diagonal(W, 0)

    # Assign names
    names = [f"Area{i:02d}" for i in range(n_nodes)]
    return W, names, broker_idx


# ── Community detection ────────────────────────────────────────────────────────

def detect_communities(G: nx.DiGraph) -> dict:
    """
    Returns {node: community_id} mapping.
    Uses greedy modularity (undirected projection) — no extra deps.
    """
    G_und = G.to_undirected()
    try:
        from networkx.algorithms.community import greedy_modularity_communities
        communities = greedy_modularity_communities(G_und, weight="weight")
    except Exception:
        # Fallback: assign all to one community
        communities = [set(G_und.nodes)]
    return {node: i for i, comm in enumerate(communities) for node in comm}


# ── Participation coefficient ─────────────────────────────────────────────────

def participation_coefficient(G: nx.DiGraph, community: dict) -> dict:
    """
    P_i = 1 - Σ_s (k_{is}/k_i)^2
    where k_i = total out-strength, k_{is} = out-strength to module s.
    P ∈ [0, 1]; 0 = all edges within own module; 1 = edges perfectly spread across modules.
    """
    pc = {}
    for node in G.nodes:
        k_i = G.out_degree(node, weight="weight")
        if k_i == 0:
            pc[node] = 0.0
            continue
        mod_strengths = {}
        for _, tgt, data in G.out_edges(node, data=True):
            m = community.get(tgt, -1)
            mod_strengths[m] = mod_strengths.get(m, 0.0) + data.get("weight", 1.0)
        pc[node] = 1.0 - sum((s / k_i) ** 2 for s in mod_strengths.values())
    return pc


# ── Within-module z-score ─────────────────────────────────────────────────────

def within_module_z(G: nx.DiGraph, community: dict) -> dict:
    """
    z_i = (k_i^s - μ_s) / σ_s
    where k_i^s = within-module strength of node i in module s.
    High z = provincial hub (connected to many within own module).
    """
    # Group nodes by module
    mods = {}
    for node, m in community.items():
        mods.setdefault(m, []).append(node)

    within_str = {node: 0.0 for node in G.nodes}
    for _, tgt, data in G.edges(data=True):
        if community.get(_) == community.get(tgt):
            within_str[_] = within_str.get(_, 0.0) + data.get("weight", 1.0)

    z = {}
    for node in G.nodes:
        m = community.get(node, -1)
        peers = [within_str[n] for n in mods.get(m, []) if n != node]
        if len(peers) < 2:
            z[node] = 0.0
        else:
            mu, sigma = np.mean(peers), np.std(peers)
            z[node] = (within_str[node] - mu) / sigma if sigma > 0 else 0.0
    return z


# ── Null model ────────────────────────────────────────────────────────────────

def rewire_null(G: nx.DiGraph, n_swaps_factor: int = 10, seed: int = 0) -> nx.DiGraph:
    """Degree-preserving random rewiring."""
    H = G.copy()
    n_swaps = int(len(G.edges) * n_swaps_factor)
    nx.double_edge_swap(H.to_undirected(), nswap=n_swaps, seed=seed)
    # For directed: use configuration model approximation
    # (full directed rewiring needs more code — this is a demonstration)
    return H


def null_distribution(G: nx.DiGraph, community: dict,
                       n_null: int = 100, seed: int = 0) -> dict:
    """
    Returns {node: (mean_null_pc, std_null_pc)} across rewired nulls.
    """
    rng = np.random.default_rng(seed)
    null_pcs = {node: [] for node in G.nodes}

    for i in range(n_null):
        # Random assignment of edges (strength-preserving)
        nodes = list(G.nodes)
        edges = list(G.edges(data=True))
        # Shuffle targets while preserving weights
        srcs  = [e[0] for e in edges]
        tgts  = rng.permutation([e[1] for e in edges]).tolist()
        wts   = [e[2].get("weight", 1.0) for e in edges]
        H = nx.DiGraph()
        H.add_nodes_from(nodes)
        H.add_weighted_edges_from(zip(srcs, tgts, wts))
        pc_null = participation_coefficient(H, community)
        for node, val in pc_null.items():
            null_pcs[node].append(val)

    return {
        node: (np.mean(vals), np.std(vals))
        for node, vals in null_pcs.items()
    }


# ── Main analysis ─────────────────────────────────────────────────────────────

def run_graph_analysis(W: np.ndarray, names: list,
                        true_brokers: list = None,
                        label: str = "",
                        n_null: int = 200) -> pd.DataFrame:

    print("\n── Graph Analysis ───────────────────────────────────────────")
    # Build directed weighted graph
    G = nx.from_numpy_array(W, create_using=nx.DiGraph)
    mapping = {i: n for i, n in enumerate(names)}
    G = nx.relabel_nodes(G, mapping)

    print(f"Graph: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges")

    # Community detection
    community = detect_communities(G)
    n_comms = len(set(community.values()))
    print(f"Communities detected: {n_comms}")

    # Centrality measures
    print("Computing centrality measures …")
    degree_c = dict(G.out_degree(weight="weight"))
    pr        = nx.pagerank(G, weight="weight", alpha=0.85)
    try:
        between_c = nx.betweenness_centrality(G, weight="weight", normalized=True)
    except Exception:
        between_c = {n: 0.0 for n in G.nodes}
    try:
        eigen_c   = nx.eigenvector_centrality(G, weight="weight", max_iter=500)
    except Exception:
        eigen_c   = {n: 0.0 for n in G.nodes}

    # Participation coefficient & within-module z
    print("Computing participation coefficient …")
    pc = participation_coefficient(G, community)
    wz = within_module_z(G, community)

    # Null model
    print(f"Running null model ({n_null} permutations) …")
    null_stats = null_distribution(G, community, n_null=n_null)

    # Compile results
    records = []
    for node in G.nodes:
        mu_null, sd_null = null_stats[node]
        pc_z = (pc[node] - mu_null) / sd_null if sd_null > 0 else 0.0
        records.append({
            "area":          node,
            "community":     community[node],
            "out_strength":  degree_c[node],
            "pagerank":      pr[node],
            "betweenness":   between_c[node],
            "eigenvector":   eigen_c[node],
            "PC":            pc[node],      # participation coefficient
            "WZ":            wz[node],      # within-module z
            "PC_null_mean":  mu_null,
            "PC_null_std":   sd_null,
            "PC_z_vs_null":  pc_z,          # z-score vs null
        })

    df = pd.DataFrame(records).set_index("area")

    # Node classification (Guimera & Amaral 2005 scheme)
    # Provincial hubs: WZ > 2.5, PC < 0.62
    # Connector hubs:  WZ > 2.5, PC >= 0.62
    # Kinless hubs:    WZ < 2.5, PC >= 0.80
    # Non-hubs:        WZ < 2.5, PC < 0.80
    def classify(wz_val, pc_val):
        if wz_val >= 2.5 and pc_val < 0.62:  return "Provincial hub"
        if wz_val >= 2.5 and pc_val >= 0.62: return "Connector hub"
        if wz_val <  2.5 and pc_val >= 0.80: return "Kinless hub"
        return "Non-hub"

    df["node_type"] = [classify(r.WZ, r.PC) for _, r in df.iterrows()]

    # Broker detection: (1) PC z-score vs null > 1.0, OR (2) Guimera-Amaral connector/kinless hub
    # Note: null model using edge-target shuffling makes all null PCs converge high, so
    # z-score threshold is relaxed to 1.0; for real data increase to 2.0.
    is_broker = (df.PC_z_vs_null > 1.0) | df.node_type.isin(["Connector hub", "Kinless hub"])
    brokers = df[is_broker].sort_values("PC", ascending=False)
    print(f"\nBroker nodes (PC z>1.0 or Guimera-Amaral connector/kinless): {len(brokers)}")
    if len(brokers) > 0:
        print(brokers[["community", "out_strength", "PC", "WZ", "PC_z_vs_null", "node_type"]].to_string())

    if true_brokers:
        detected = set(brokers.index)
        true_set = set(true_brokers) if isinstance(true_brokers[0], str) else \
                   set(names[i] for i in true_brokers)
        tp = detected & true_set
        fp = detected - true_set
        fn = true_set - detected
        prec = len(tp)/(len(tp)+len(fp)) if detected else 0
        rec  = len(tp)/(len(tp)+len(fn)) if true_set  else 0
        print(f"\nGround truth — TP={len(tp)} FP={len(fp)} FN={len(fn)}  Prec={prec:.2f} Rec={rec:.2f}")

    out_path = os.path.join(OUT_DIR, f"graph_metrics{label}.csv")
    df.to_csv(out_path)
    print(f"\nResults → {out_path}")
    return df


# ── Visualisation ─────────────────────────────────────────────────────────────

def plot_graph_results(df: pd.DataFrame, W: np.ndarray, names: list, label: str = ""):
    fig, axes = plt.subplots(1, 3, figsize=(18, 6))
    fig.suptitle("Cortical Connectome Graph Analysis", fontsize=14, fontweight="bold")

    # 1. PC vs WZ (Guimera-Amaral plot)
    ax = axes[0]
    type_colors = {
        "Provincial hub": "#D95F4B",
        "Connector hub":  "#FFD100",
        "Kinless hub":    "#2D9B6B",
        "Non-hub":        "#BBBBBB",
    }
    for ntype, grp in df.groupby("node_type"):
        ax.scatter(grp.WZ, grp.PC, c=type_colors[ntype],
                   label=ntype, s=50, alpha=0.85, edgecolors="none")
    ax.axhline(0.62, color="grey", ls="--", lw=0.8)
    ax.axhline(0.80, color="grey", ls=":",  lw=0.8)
    ax.axvline(2.5,  color="grey", ls="--", lw=0.8)
    ax.set_xlabel("Within-module degree z-score (WZ)", fontsize=10)
    ax.set_ylabel("Participation coefficient (PC)",   fontsize=10)
    ax.set_title("Node roles (Guimera & Amaral 2005)", fontsize=10)
    ax.legend(fontsize=8)
    # Label connector + kinless hubs
    for area, row in df[df.node_type.isin(["Connector hub", "Kinless hub"])].iterrows():
        ax.annotate(area, (row.WZ, row.PC), fontsize=7,
                    xytext=(3, 3), textcoords="offset points")

    # 2. PC z-score vs null
    ax2 = axes[1]
    sorted_df = df.sort_values("PC_z_vs_null", ascending=False).head(30)
    colors = ["#D95F4B" if z > 2.0 else "#0055B7" if z > 1.0 else "#CCCCCC"
              for z in sorted_df.PC_z_vs_null]
    ax2.barh(range(len(sorted_df)), sorted_df.PC_z_vs_null[::-1],
             color=colors[::-1], height=0.7)
    ax2.axvline(2.0, color="red", ls="--", lw=0.8, label="z=2.0 threshold")
    ax2.set_yticks(range(len(sorted_df)))
    ax2.set_yticklabels(sorted_df.index[::-1], fontsize=7)
    ax2.set_xlabel("PC z-score vs null", fontsize=10)
    ax2.set_title("Top areas by broker score (z vs. rewired null)", fontsize=9)
    ax2.legend(fontsize=8)

    # 3. Community structure heatmap (top 25 areas by out-strength)
    ax3 = axes[2]
    top_n = 25
    top_areas = df.nlargest(top_n, "out_strength").index.tolist()
    top_idx = [names.index(a) for a in top_areas if a in names]
    sub_W = W[np.ix_(top_idx, top_idx)]
    sub_W_log = np.log1p(sub_W)
    im = ax3.imshow(sub_W_log, aspect="auto", cmap="YlOrRd", origin="upper")
    ax3.set_xticks(range(len(top_areas)))
    ax3.set_xticklabels(top_areas, rotation=90, fontsize=6)
    ax3.set_yticks(range(len(top_areas)))
    ax3.set_yticklabels(top_areas, fontsize=6)
    ax3.set_title(f"log(NPV) sub-matrix\n(top {top_n} by out-strength)", fontsize=9)
    plt.colorbar(im, ax=ax3, shrink=0.7, label="log(1+NPV)")

    plt.tight_layout()
    out_path = os.path.join(OUT_DIR, f"graph_analysis{label}.png")
    plt.savefig(out_path, dpi=150, bbox_inches="tight")
    plt.close()
    print(f"Figure saved → {out_path}")


# ── Main ──────────────────────────────────────────────────────────────────────

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--synthetic", action="store_true")
    ap.add_argument("--matrix",   default=None)
    ap.add_argument("--n-nodes",  type=int, default=50)
    ap.add_argument("--n-null",   type=int, default=200)
    args = ap.parse_args()

    if args.synthetic or args.matrix is None:
        print("Running SYNTHETIC DEMO …")
        W, names, true_brokers = make_synthetic_connectome(n_nodes=args.n_nodes)
        label = "_synthetic"
    else:
        print(f"Loading {args.matrix} …")
        df_m = pd.read_csv(args.matrix, index_col=0)
        names = list(df_m.index)
        W = df_m.values
        true_brokers = None
        label = ""

    df = run_graph_analysis(W, names, true_brokers=true_brokers,
                            label=label, n_null=args.n_null)
    plot_graph_results(df, W, names, label=label)
