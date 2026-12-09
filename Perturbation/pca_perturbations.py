"""
pca_perturbations.py
--------------------
PCA metrics for the Comb_AS_C_E_M_RS perturbation study, from the RACIPE
<net>_solution.dat files only (no replicate files, no .cfg/.prs needed).

It reproduces the method of the notebook (racipe_analysis.ipynb, the
"Entropy" cell, compute_pca_metrics):

    expr = solution.dat, every column from the 3rd on  (iloc[:, 2:])
    standardise each column            (StandardScaler)
    one full PCA, n_components = min(n_states, n_columns)
    pc1_var          = variance ratio of PC1
    n_pcs_90         = number of PCs needed to reach 90 % cumulative variance
    pca_entropy      = -sum(v_i * log(v_i))
    pca_entropy_norm = pca_entropy / log(n_components)

Outputs (in the topo folder, next to the networks):
    Pert_PCA_variance.csv      one row per network: topology, n_samples,
                               PC1_variance_explained, PC2_..., ... (all
                               components, zeros kept). This is the format
                               analyze_perturbations.R looks for
                               (*_PCA_variance.csv in the topo folder).
    pca_metrics_by_network.csv pc1_var, n_pcs_90, pca_entropy, pca_entropy_norm
                               in the same shape as the notebook's
                               pca_metrics_by_folder_with_entropy.csv.

Run from the repo root:
    python Perturbation/pca_perturbations.py
or with a folder:
    python Perturbation/pca_perturbations.py Perturbation/topo_AS_C_E_M_RS_dose

CHECK 1 (extra column). In the notebook output, Comb_AS_C is reported with 32
"genes" while its .cfg lists 31, and the same +1 holds for every pair shown
(30 vs 29, 24 vs 23, 33 vs 32, 25 vs 24). That points to one non-gene column
(probably a state index) being standardised and included in the PCA. By
default this script does the same, so the numbers are comparable with the
existing figures. For every network it compares the number of expression
columns with the number of nodes in <net>_nodes.txt and prints a note when it
finds one extra. Pass --drop-extra to leave that column out instead.

CHECK 2 (reference). If the repo holds an existing *_PCA_variance.csv row for
Comb_AS_C_E_M_RS (Five_EMT_MechSens/), the metrics of Pert_orig are printed
next to it. RACIPE is stochastic, so they should be close, not identical.
"""
import glob
import os
import sys

import numpy as np
import pandas as pd
from sklearn.decomposition import PCA
from sklearn.preprocessing import StandardScaler

ORIG_NETWORK = "Comb_AS_C_E_M_RS"


def load_expression(sol_path, drop_extra, n_nodes):
    df = pd.read_csv(sol_path, sep=r"\s+", header=None)
    if df.empty:
        return None, 0
    expr = df.iloc[:, 2:].values.astype(float)
    n_cols = expr.shape[1]
    extra = n_cols - n_nodes if n_nodes else 0
    if drop_extra and extra == 1:
        expr = expr[:, 1:]          # the extra column sits first (right after Model, NumStates)
    return expr, extra


def pca_metrics(expr):
    if expr is None or len(expr) < 2 or expr.shape[1] < 2:
        return None
    data = StandardScaler().fit_transform(expr)
    n_comp = min(data.shape)
    pca = PCA(n_components=n_comp).fit(data)
    v = pca.explained_variance_ratio_
    cum = np.cumsum(v)
    n90 = n_comp if cum[-1] < 0.90 else int(np.searchsorted(cum, 0.90) + 1)
    vp = v[v > 0]
    H = float(-np.sum(vp * np.log(vp)))
    return {
        "n_states": int(expr.shape[0]), "n_columns": int(expr.shape[1]), "n_components": int(n_comp),
        "pc1_var": float(v[0]), "n_pcs_90": n90, "total_variance": float(cum[-1]),
        "pca_entropy": H, "pca_entropy_norm": float(H / np.log(n_comp)) if n_comp > 1 else 0.0,
    }, v


def reference_row():
    """Existing PCA row for the original network, if the repo has one."""
    for f in sorted(glob.glob(os.path.join("*_EMT_Mec?Sens", "*_PCA_variance.csv"))):
        d = pd.read_csv(f)
        if "topology" not in d.columns:
            continue
        r = d[d["topology"] == ORIG_NETWORK]
        if len(r):
            vc = [c for c in d.columns if c.startswith("PC") and c.endswith("_variance_explained")]
            vc = sorted(vc, key=lambda c: int(c[2:c.index("_")]))
            v = r.iloc[0][vc].astype(float).dropna().values
            p = v / v.sum()
            Hp = p[p > 0]
            H = float(-np.sum(Hp * np.log(Hp)))
            return f, {"pc1_var": float(p[0]), "n_pcs_90": int(np.searchsorted(np.cumsum(p), 0.90) + 1),
                       "pca_entropy_norm": H / np.log(len(p)) if len(p) > 1 else 0.0}
    return None, None


def main():
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    drop_extra = "--drop-extra" in sys.argv
    topodir = args[0] if args else os.path.join("Perturbation", "topo_AS_C_E_M_RS_dose")   # same RUN_TAG as generate_networks.R
    nets = sorted(os.path.basename(f)[:-len("_solution.dat")]
                  for f in glob.glob(os.path.join(topodir, "*_solution.dat")))
    nets = [n for n in nets if n.startswith("Pert_")]
    print(f"{len(nets)} networks with a <net>_solution.dat in {topodir}"
          + ("   (extra column dropped)" if drop_extra else ""))
    if not nets:
        sys.exit("nothing to do: no Pert_*_solution.dat files found")

    rows, spectra, notes = [], {}, []
    for n in nets:
        nodes_f = os.path.join(topodir, f"{n}_nodes.txt")
        n_nodes = 0
        if os.path.exists(nodes_f):
            with open(nodes_f) as fh:
                n_nodes = sum(1 for line in fh if line.strip())
        expr, extra = load_expression(os.path.join(topodir, f"{n}_solution.dat"), drop_extra, n_nodes)
        res = pca_metrics(expr)
        if res is None:
            print(f"  {n}: skipped (too few states or columns)")
            continue
        m, v = res
        m["network"] = n; m["n_nodes"] = n_nodes; m["extra_columns"] = extra
        rows.append(m); spectra[n] = v
        if extra not in (0,) and n_nodes:
            notes.append(extra)
        print(f"  {n}: {m['n_states']} states x {m['n_columns']} cols (nodes {n_nodes})  "
              f"pc1_var={m['pc1_var']:.3f}  n_pcs_90={m['n_pcs_90']}  entropy_norm={m['pca_entropy_norm']:.3f}")

    out = pd.DataFrame(rows)
    cols = ["network", "n_states", "n_nodes", "n_columns", "extra_columns", "n_components", "pc1_var", "n_pcs_90",
            "total_variance", "pca_entropy", "pca_entropy_norm"]
    out[cols].to_csv(os.path.join(topodir, "pca_metrics_by_network.csv"), index=False)

    width = max(len(v) for v in spectra.values())
    spec = pd.DataFrame({"topology": list(spectra), "n_samples": [r["n_states"] for r in rows]})
    for i in range(width):
        spec[f"PC{i + 1}_variance_explained"] = [spectra[n][i] if i < len(spectra[n]) else np.nan for n in spectra]
    spec.to_csv(os.path.join(topodir, "Pert_PCA_variance.csv"), index=False)
    print(f"\nwrote {os.path.join(topodir, 'Pert_PCA_variance.csv')} and pca_metrics_by_network.csv")

    ex = out["extra_columns"]
    if (ex == 1).any() and not drop_extra:
        print(f"\nNOTE: {int((ex == 1).sum())} of {len(out)} networks have exactly one more expression column than "
              "nodes (as in the notebook output). That column is included in the PCA here, to match the existing "
              "pipeline. Rerun with --drop-extra to leave it out and see how much it matters.")
    elif (ex != 0).any() and n_nodes:
        print("\nNOTE: the number of expression columns differs from the node count in an unexpected way for "
              f"{int((ex != 0).sum())} network(s); see the extra_columns column of pca_metrics_by_network.csv.")

    f, ref = reference_row()
    o = out[out["network"] == "Pert_orig"]
    if len(o) and ref:
        o = o.iloc[0]
        print(f"\nCHECK against {f} ({ORIG_NETWORK}):")
        for k in ["pc1_var", "n_pcs_90"]:
            print(f"  {k:18s} Pert_orig {o[k]:.4f}   existing {ref[k]:.4f}")
        print(f"  {'pca_entropy_norm':18s} Pert_orig {o['pca_entropy_norm']:.4f}   existing {ref['pca_entropy_norm']:.4f}")
    else:
        print("\n(no existing PCA row for Comb_AS_C_E_M_RS found under */*_PCA_variance.csv: no reference check)")

    print("\nmean (sd) by kind:")
    out["kind"] = out["network"].str.extract(r"Pert_([a-z]+)")[0]
    for k in ["pc1_var", "n_pcs_90", "pca_entropy_norm"]:
        g = out.groupby("kind")[k].agg(["mean", "std"])
        print("  " + k.ljust(18) + " | ".join(f"{i}: {r['mean']:.3f} ({r['std']:.3f})" for i, r in g.iterrows()))


if __name__ == "__main__":
    main()