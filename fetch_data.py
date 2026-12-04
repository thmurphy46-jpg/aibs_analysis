"""
fetch_data.py  —  AIBS Mouse Connectivity downloader (allensdk version)
=======================================================================
Builds the analysis tables from the Allen Mouse Connectivity Atlas using
allensdk's MouseConnectivityCache. Per-experiment downloads are cached on
disk, so an interrupted run resumes where it stopped.

Requires Python 3.11 + allensdk:
    conda create -n aibs python=3.11
    conda activate aibs
    pip install allensdk matplotlib scipy networkx

What this replaces (problems in the earlier REST version):
  - The experiment query was rejected by the API ("Data Access error").
  - SectionDataSet has no injection_hemisphere_id, so ipsi/contra was unknowable.
    -> Injection hemisphere is now taken from where the injection volume is
       (is_injection unionize at root, hemisphere 1 vs 2), cross-checked
       against the injection centroid (CCF z < 5700 um = left = hemisphere 1).
  - Injection area was the first structure touched, not the primary one.
    -> Uses primary_injection_structure, plus the fraction of injection
       volume that lies inside it (injection_fraction).
  - Projection sums ran over every ontology level (root, grey, Isocortex,
    VISp, VISp1 ...), counting the same signal many times.
    -> projection_long_* only contains the non-overlapping set of 316
       "summary structures".
  - Layer parsing used an acronym-suffix regex that also caught CA1, CUL4, 5,
    V3, PIR1-3 ..., counted parent layers (SSp5, VIS2/3) on top of children,
    and summed hemisphere 3 (= 1 + 2) into the totals.
    -> Layers are taken from the structure tree: leaf structures named
       "..., layer X" whose parent is an isocortical summary area.
       Ipsilateral and contralateral matrices are written separately.

Usage
-----
  python fetch_data.py                         # all experiments
  python fetch_data.py --layer L5              # Cre lines for one source layer
  python fetch_data.py --wt-only               # wild-type (no Cre line) only
  python fetch_data.py --limit 20              # quick test on 20 experiments
  python fetch_data.py --cache-dir D:/aibs     # put the (large) cache elsewhere

Outputs (in --cache-dir, default ./cache)
-------
  experiments_<label>.csv
      experiment_id, injection_structure, injection_structure_id,
      injection_in_isocortex, injection_hemisphere_id, hemisphere_from_centroid,
      injection_hemisphere_fraction, midline_injection, injection_fraction,
      injection_volume, injection_x/y/z, transgenic_line, cre_layer_group, strain
  projection_long_<label>.csv           (bilateral_analysis.py --matrix)
      one row per experiment x summary structure x hemisphere (1, 2 only):
      experiment_id, injection_structure, injection_hemisphere_id, structure_id,
      acronym, hemisphere_id, is_ipsilateral, normalized_projection_volume,
      projection_density, transgenic_line
  projection_matrix_<label>.csv         (graph_analysis.py --matrix)
      square isocortical area x area matrix: mean ipsilateral NPV
      (rows = source area, columns = target area)
  layer_terminal_matrix_<label>.csv     (layer_analysis.py --terminal-matrix)
      ipsilateral targets: experiment_id, injection_structure, target_area,
      L1, L23, L4, L5, L6, target_has_L4, measure
      Values are projection DENSITY per layer (labelled volume / layer
      volume), so thin layers are not penalised. NaN = the target has no
      such layer (L4 in the 17 agranular areas).
  layer_terminal_matrix_<label>_npv.csv     same, summed NPV per layer
  layer_terminal_matrix_<label>_contra[_npv].csv   contralateral targets
"""

import os
import re
import sys
import argparse

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_CACHE = os.path.join(HERE, "cache")

ROOT_ID = 997
ISOCORTEX_ID = 315
SUMMARY_SET_ID = 167587189      # "Brain - Summary Structures" (316 areas)
MIDLINE_Z_UM = 5700             # CCF v3: 11400 um wide; z < midline = left
MIDLINE_FRACTION = 0.9          # < 90% of injection in one hemisphere -> flag
MIN_L4_VOLUME_FRACTION = 0.01   # L4 must be >= 1% of an area's volume to count
                                # as granular (real L4s are 4.6-20%; RSPd4 ~0%)

LAYER_CRES = {
    "L4":  ["Nr5a1-Cre", "Scnn1a-Tg3-Cre", "Rorb-IRES2-Cre"],
    "L5":  ["Rbp4-Cre_KL100", "A930038C07Rik-Tg1-Cre"],
    "L6":  ["Ntsr1-Cre_GN220", "Syt6-Cre_KI148"],
    "L23": ["Cux2-IRES-Cre", "Rasgrf2-T2A-dCre"],
}
CRE_TO_LAYER = {cre: lyr for lyr, cres in LAYER_CRES.items() for cre in cres}

LAYERS = ["L1", "L23", "L4", "L5", "L6"]
# CCF names vary: "Primary visual area, layer 4", "Primary motor area, Layer 1",
# "Ectorhinal area/Layer 1", "Anterior cingulate area, ventral part, 6a"
LAYER_NAME_RE = re.compile(r"[,/]\s*(?:layer\s*)?(1|2/3|2|3|4|5|6a|6b)$", re.IGNORECASE)
LAYER_CANON = {"1": "L1", "2": "L23", "3": "L23", "2/3": "L23",
               "4": "L4", "5": "L5", "6a": "L6", "6b": "L6"}


# ── Cache / ontology ──────────────────────────────────────────────────────────

def get_cache(cache_dir: str):
    try:
        from allensdk.core.mouse_connectivity_cache import MouseConnectivityCache
    except ImportError:
        sys.exit("allensdk is not installed. Use a Python 3.11 env:\n"
                 "  conda create -n aibs python=3.11 && conda activate aibs\n"
                 "  pip install allensdk matplotlib scipy networkx")
    os.makedirs(cache_dir, exist_ok=True)
    return MouseConnectivityCache(
        manifest_file=os.path.join(cache_dir, "manifest.json"), resolution=25)


def summary_structures(tree) -> pd.DataFrame:
    """The 316 summary structures, minus any that sit inside another member
    (MDRNd/MDRNv are inside MDRN), so the set does not overlap."""
    ss = tree.get_structures_by_set_id([SUMMARY_SET_ID])
    ids = {s["id"] for s in ss}
    keep = [s for s in ss if not any(a in ids for a in s["structure_id_path"][:-1])]
    return pd.DataFrame({
        "structure_id": [s["id"] for s in keep],
        "acronym": [s["acronym"] for s in keep],
        "in_isocortex": [ISOCORTEX_ID in s["structure_id_path"] for s in keep],
    })


def layer_structures(tree, summary: pd.DataFrame) -> pd.DataFrame:
    """Leaf layer structures inside each isocortical summary area.
    Returns structure_id -> (target_area, layer). Layers of nested sub-areas
    (e.g. VISrll inside SSp-bfd, VISm inside RSPagl) are credited to the
    enclosing summary area, so the layers add up to the area's total.
    Parent-level layer groupings such as SSp5, VIS2/3, ACA6b are never
    reached because they do not sit inside a summary area."""
    iso_areas = summary[summary.in_isocortex].set_index("structure_id")["acronym"]
    rows = []
    for area_id, area_acr in iso_areas.items():
        for node in tree.descendants([area_id])[0]:
            if node["id"] == area_id or tree.child_ids([node["id"]])[0]:
                continue                                  # leaves only
            m = LAYER_NAME_RE.search(node["name"])
            if m:
                rows.append({"structure_id": node["id"],
                             "layer_acronym": node["acronym"],
                             "target_area": area_acr,
                             "layer": LAYER_CANON[m.group(1)]})
    return pd.DataFrame(rows)


# ── Experiments ───────────────────────────────────────────────────────────────

def select_experiments(mcc, tree, layer=None, wt_only=False) -> pd.DataFrame:
    ex = pd.DataFrame(mcc.get_experiments(dataframe=False))
    if layer:
        ex = ex[ex.transgenic_line.isin(LAYER_CRES[layer])]
    elif wt_only:
        ex = ex[ex.transgenic_line.isna()]

    id_to_node = {s["id"]: s for s in tree.get_structures_by_id(
        list(ex.primary_injection_structure.dropna().astype(int).unique()))}
    out = pd.DataFrame({
        "experiment_id": ex.id.astype(int),
        "injection_structure_id": ex.primary_injection_structure.astype(int),
        "injection_structure": ex.primary_injection_structure.map(
            lambda i: id_to_node[int(i)]["acronym"]),
        "injection_in_isocortex": ex.primary_injection_structure.map(
            lambda i: ISOCORTEX_ID in id_to_node[int(i)]["structure_id_path"]),
        "hemisphere_from_centroid": np.where(ex.injection_z < MIDLINE_Z_UM, 1, 2),
        "injection_volume": ex.injection_volume,
        "injection_x": ex.injection_x,
        "injection_y": ex.injection_y,
        "injection_z": ex.injection_z,
        "transgenic_line": ex.transgenic_line,
        "cre_layer_group": ex.transgenic_line.map(CRE_TO_LAYER),
        "strain": ex.strain,
    })
    return out.sort_values("experiment_id").reset_index(drop=True)


def injection_qc(u: pd.DataFrame, inj_struct_id: int) -> dict:
    """From the is_injection rows: which hemisphere holds the injection,
    how much of it, and what fraction lies inside the primary structure."""
    inj = u[u.is_injection]
    root = inj[inj.structure_id == ROOT_ID].set_index("hemisphere_id")["projection_volume"]
    v1, v2 = float(root.get(1, 0.0)), float(root.get(2, 0.0))
    total = v1 + v2
    if total <= 0:
        return {"injection_hemisphere_id": np.nan,
                "injection_hemisphere_fraction": np.nan,
                "injection_fraction": np.nan}
    hemi = 1 if v1 >= v2 else 2
    # Unionize values for a structure already include its descendants.
    prim = inj[(inj.structure_id == inj_struct_id) & (inj.hemisphere_id == 3)]
    prim_vol = float(prim.projection_volume.sum())
    return {"injection_hemisphere_id": hemi,
            "injection_hemisphere_fraction": max(v1, v2) / total,
            "injection_fraction": prim_vol / total}


# ── Build tables ──────────────────────────────────────────────────────────────

def build_tables(mcc, experiments: pd.DataFrame, summary: pd.DataFrame,
                 layers: pd.DataFrame):
    """Loops over experiments (each download cached by allensdk) and returns
    (experiments_with_qc, projection_long, layer_long)."""
    keep_ids = set(summary.structure_id) | set(layers.structure_id)
    acr = summary.set_index("structure_id")["acronym"]
    qc_rows, proj_parts, layer_parts = [], [], []
    n = len(experiments)

    for i, exp in enumerate(experiments.itertuples(index=False), 1):
        eid = int(exp.experiment_id)
        print(f"  [{i}/{n}] experiment {eid}", end="\r", flush=True)
        try:
            u = mcc.get_experiment_structure_unionizes(eid)
        except Exception as e:                       # network hiccup etc.
            print(f"\n  WARN: experiment {eid} failed ({e}); rerun to retry")
            continue
        qc = injection_qc(u, exp.injection_structure_id)
        qc_rows.append({"experiment_id": eid, **qc})
        hemi = qc["injection_hemisphere_id"]
        if np.isnan(hemi):
            continue

        p = u[(~u.is_injection) & u.hemisphere_id.isin([1, 2])
              & u.structure_id.isin(keep_ids)]
        p = p[["structure_id", "hemisphere_id", "normalized_projection_volume",
               "projection_density", "projection_volume", "volume"]].copy()
        p["experiment_id"] = eid
        p["is_ipsilateral"] = p.hemisphere_id == hemi
        proj_parts.append(p)

    print()
    qc = pd.DataFrame(qc_rows)
    exps = experiments.merge(qc, on="experiment_id", how="inner")
    exps["midline_injection"] = exps.injection_hemisphere_fraction < MIDLINE_FRACTION
    exps["centroid_agrees"] = exps.hemisphere_from_centroid == exps.injection_hemisphere_id

    if not proj_parts:
        return exps, pd.DataFrame(), pd.DataFrame()
    allp = pd.concat(proj_parts, ignore_index=True)
    meta = exps[["experiment_id", "injection_structure", "injection_hemisphere_id",
                 "transgenic_line"]]

    proj = allp[allp.structure_id.isin(summary.structure_id)].merge(meta, on="experiment_id")
    proj["acronym"] = proj.structure_id.map(acr)

    lay = allp[allp.structure_id.isin(layers.structure_id)].merge(
        layers[["structure_id", "target_area", "layer"]], on="structure_id")
    lay = lay.merge(meta[["experiment_id", "injection_structure"]], on="experiment_id")

    proj_cols = ["experiment_id", "injection_structure", "injection_hemisphere_id",
                 "structure_id", "acronym", "hemisphere_id", "is_ipsilateral",
                 "normalized_projection_volume", "projection_density", "transgenic_line"]
    return exps, proj[proj_cols], lay


def granular_areas(lay: pd.DataFrame) -> set:
    """Target areas whose layer 4 is a real part of the area: at least
    MIN_L4_VOLUME_FRACTION of the area's layer volume, in each hemisphere.
    Gives 25 of 43 isocortical areas. The smallest true L4 is ~4.6% (VISpl).
    RSPd is excluded: its "RSPd4" is a stray speck (~0% of volume, one
    hemisphere only). Agranular areas (MOp, MOs, ACA, PL, ILA, ORB, AI,
    RSP, FRP, ECT, PERI) cannot receive any L4 signal."""
    vol = (lay.groupby(["target_area", "hemisphere_id", "layer"])["volume"].max()
           .unstack("layer", fill_value=0.0))
    l4 = vol["L4"] if "L4" in vol.columns else 0.0
    share = (l4 / vol.sum(axis=1)).groupby(level="target_area").min()
    return set(share[share >= MIN_L4_VOLUME_FRACTION].index)


def layer_matrix(lay: pd.DataFrame, ipsilateral: bool,
                 measure: str = "density") -> pd.DataFrame:
    """One row per experiment x target area; columns L1, L23, L4, L5, L6.

    measure="density": projection density of each layer
        (sum projection_volume / sum layer volume over the layer's leaf
        structures). Independent of layer thickness, so a thin L4 is not
        penalised. NaN where the target has no such layer (e.g. L4 in
        agranular areas).
    measure="npv": summed normalized projection volume in each layer.
        Thick layers (L5, L6) collect more signal just by being big.
    """
    sub = lay[(lay.is_ipsilateral == ipsilateral) & (lay.volume > 0)]
    keys = ["experiment_id", "injection_structure", "target_area", "layer"]
    if measure == "density":
        g = sub.groupby(keys)[["projection_volume", "volume"]].sum()
        val = (g.projection_volume / g.volume).unstack("layer")   # NaN = no layer
    elif measure == "npv":
        val = sub.groupby(keys)["normalized_projection_volume"].sum().unstack(
            "layer", fill_value=0.0)
    else:
        raise ValueError(measure)
    m = val.reindex(columns=LAYERS).reset_index()
    m.columns.name = None
    if measure == "npv":
        m[LAYERS] = m[LAYERS].fillna(0.0)
    m["target_has_L4"] = m.target_area.isin(granular_areas(lay))
    if measure == "density":
        # Blank out stray L4 specks (RSPd4) so "no real L4" is always NaN
        m.loc[~m.target_has_L4, "L4"] = np.nan
    m["measure"] = measure
    return m


def area_matrix(proj: pd.DataFrame, summary: pd.DataFrame) -> pd.DataFrame:
    """Square isocortical area x area matrix of mean ipsilateral NPV
    (mean over experiments whose primary injection is the source area)."""
    iso = set(summary[summary.in_isocortex].acronym)
    sub = proj[proj.is_ipsilateral & proj.acronym.isin(iso)
               & proj.injection_structure.isin(iso)]
    m = sub.groupby(["injection_structure", "acronym"])[
        "normalized_projection_volume"].mean().unstack(fill_value=0.0)
    areas = sorted(set(m.index) & set(m.columns))
    m = m.loc[areas, areas]
    np.fill_diagonal(m.values, 0.0)       # drop the local (within-area) signal
    m.index.name = "source"
    return m


# ── CLI ───────────────────────────────────────────────────────────────────────

def main():
    ap = argparse.ArgumentParser(description="Fetch AIBS Mouse Connectivity data (allensdk)")
    grp = ap.add_mutually_exclusive_group()
    grp.add_argument("--layer", choices=list(LAYER_CRES),
                     help="Only experiments in the Cre lines for this source layer")
    grp.add_argument("--wt-only", action="store_true",
                     help="Only wild-type experiments (no Cre line)")
    ap.add_argument("--cache-dir", "--out-dir", dest="cache_dir", default=DEFAULT_CACHE,
                    help=f"Download cache and output folder (default: {DEFAULT_CACHE})")
    ap.add_argument("--isocortex-only", action="store_true",
                    help="Only experiments whose primary injection is in isocortex")
    ap.add_argument("--min-injection-fraction", type=float, default=0.0,
                    help="Drop experiments with less than this fraction of the "
                         "injection inside the primary structure (e.g. 0.5)")
    ap.add_argument("--exclude-midline", action="store_true",
                    help=f"Drop injections with <{MIDLINE_FRACTION:.0%} of volume "
                         "in one hemisphere")
    ap.add_argument("--limit", type=int, default=None,
                    help="Only the first N experiments (for testing)")
    args = ap.parse_args()

    label = "wt" if args.wt_only else (f"cre_{args.layer.lower()}" if args.layer else "all")
    if args.limit:
        label += f"_n{args.limit}"
    out = args.cache_dir

    mcc = get_cache(out)
    tree = mcc.get_structure_tree()
    summary = summary_structures(tree)
    layers = layer_structures(tree, summary)
    print(f"{len(summary)} summary structures "
          f"({summary.in_isocortex.sum()} isocortical), "
          f"{len(layers)} layer structures")

    exps = select_experiments(mcc, tree, layer=args.layer, wt_only=args.wt_only)
    if args.isocortex_only:
        exps = exps[exps.injection_in_isocortex]
    if args.limit:
        exps = exps.head(args.limit)
    if exps.empty:
        sys.exit("No experiments match those filters.")
    print(f"{len(exps)} experiments selected ({label}); downloading unionizes …")

    exps, proj, lay = build_tables(mcc, exps, summary, layers)

    # Post-download QC filters (need the injection unionizes)
    drop = pd.Series(False, index=exps.index)
    if args.min_injection_fraction > 0:
        drop |= exps.injection_fraction < args.min_injection_fraction
    if args.exclude_midline:
        drop |= exps.midline_injection
    if drop.any():
        gone = set(exps.experiment_id[drop])
        print(f"QC: dropping {len(gone)} experiments")
        exps = exps[~drop]
        proj = proj[~proj.experiment_id.isin(gone)]
        lay = lay[~lay.experiment_id.isin(gone)]

    paths = {}
    paths["experiments"] = os.path.join(out, f"experiments_{label}.csv")
    exps.to_csv(paths["experiments"], index=False)
    if not proj.empty:
        paths["long"] = os.path.join(out, f"projection_long_{label}.csv")
        proj.to_csv(paths["long"], index=False)
        paths["matrix"] = os.path.join(out, f"projection_matrix_{label}.csv")
        area_matrix(proj, summary).to_csv(paths["matrix"])
        for side, ipsi in (("", True), ("_contra", False)):
            for meas, suffix in (("density", ""), ("npv", "_npv")):
                key = f"layer{side}{suffix}"
                paths[key] = os.path.join(
                    out, f"layer_terminal_matrix_{label}{side}{suffix}.csv")
                layer_matrix(lay, ipsi, meas).to_csv(paths[key], index=False)

    n_mid = int(exps.midline_injection.sum())
    n_dis = int((~exps.centroid_agrees).sum())
    print(f"\nDone: {len(exps)} experiments, {len(proj):,} projection rows")
    print(f"  midline injections (<{MIDLINE_FRACTION:.0%} one side): {n_mid}; "
          f"centroid disagrees with injection volume: {n_dis}")
    print(f"  median injection fraction in primary structure: "
          f"{exps.injection_fraction.median():.2f}")
    for k, v in paths.items():
        print(f"  {k:<19} {v}")
    if "long" in paths:
        print(f"""
Next steps:
  python bilateral_analysis.py --matrix {paths['long']}
  python graph_analysis.py     --matrix {paths['matrix']}
  python layer_analysis.py     --terminal-matrix {paths['layer']}
""")


if __name__ == "__main__":
    main()
