#!/usr/bin/env python3
"""
Pre-registered ligand features for the stratified enrichment analysis.

Library module -- no CLI. The point of putting these in code, with the bin
rules fixed here and recorded in prereg/prereg_features.json, is that the
bins cannot be chosen after seeing which bins look interesting.

Two rules apply to every feature:

1. Bin edges are either absolute (written below) or quantiles of the ACTIVE
   set only, computed before any metric is evaluated. Never quantiles of the
   whole library, and never adjusted afterwards.
2. A bin is analysed only if it holds at least MIN_ACTIVES actives. Bins
   below that are merged into the adjacent bin, left to right; if the merged
   bin still falls short the feature is reported as underpowered and no
   metric is computed for it.
"""

import numpy as np
from rdkit import Chem, RDLogger
from rdkit.Chem import Crippen, Descriptors, rdMolDescriptors
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

MIN_ACTIVES = 20          # per bin; from the project notes
SCAFFOLD_CUTOFF = 0.4     # Butina Tanimoto distance cutoff, Morgan r=2 2048 bits
SCAFFOLD_RADIUS = 2
SCAFFOLD_NBITS = 2048


# ----------------------------------------------------------- scalar features

def _charge(mol):
    return float(Chem.GetFormalCharge(mol))


SCALARS = {
    # name: (callable, kind, edges)
    #   kind "absolute" -> edges are the bin boundaries, right-open
    #   kind "quantile" -> edges are quantiles of the active set
    "formal_charge":   (_charge,                                "absolute", [-0.5, 0.5]),
    "hbd":             (rdMolDescriptors.CalcNumHBD,            "absolute", [2, 4]),
    "hba":             (rdMolDescriptors.CalcNumHBA,            "absolute", [4, 7]),
    "rot_bonds":       (rdMolDescriptors.CalcNumRotatableBonds, "absolute", [4, 7]),
    "aromatic_rings":  (rdMolDescriptors.CalcNumAromaticRings,  "absolute", [2, 3]),
    "heavy_atoms":     (lambda m: float(m.GetNumHeavyAtoms()),  "quantile", [1 / 3, 2 / 3]),
    "clogp":           (Crippen.MolLogP,                        "quantile", [1 / 3, 2 / 3]),
    "tpsa":            (rdMolDescriptors.CalcTPSA,              "quantile", [1 / 3, 2 / 3]),
}

# Order is the pre-registered reporting order. Not a ranking of interest.
FEATURE_ORDER = list(SCALARS) + ["scaffold_cluster"]


def compute_scalars(smiles_list):
    """-> (dict of feature -> np.array of float, list of bad indices)"""
    vals = {k: np.full(len(smiles_list), np.nan) for k in SCALARS}
    bad = []
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            bad.append(i)
            continue
        for name, (fn, _, _) in SCALARS.items():
            try:
                vals[name][i] = float(fn(mol))
            except Exception:
                pass
    return vals, bad


def bin_edges_for(name, values, labels):
    """Resolve the pre-registered edge rule into concrete numeric edges."""
    _, kind, edges = SCALARS[name]
    if kind == "absolute":
        return [float(e) for e in edges]
    act = values[(labels == 1) & np.isfinite(values)]
    if act.size == 0:
        return []
    return [float(x) for x in np.quantile(act, edges)]


def assign_bins(values, edges, name):
    """Right-open bins: (-inf, e0), [e0, e1), ..., [e_last, inf). NaN -> None."""
    out = np.full(values.size, None, dtype=object)
    bounds = [-np.inf] + list(edges) + [np.inf]
    for b in range(len(bounds) - 1):
        lo, hi = bounds[b], bounds[b + 1]
        sel = np.isfinite(values) & (values >= lo) & (values < hi)
        if lo == -np.inf:
            tag = f"{name}<{hi:g}"
        elif hi == np.inf:
            tag = f"{name}>={lo:g}"
        else:
            tag = f"{lo:g}<={name}<{hi:g}"
        out[sel] = tag
    return out


def merge_small_bins(bin_labels, labels, order, min_actives=MIN_ACTIVES):
    """Merge left-to-right until every surviving bin has >= min_actives actives.

    Returns (new_bin_labels, new_order, ok). ok is False when even the merged
    result cannot reach the threshold, i.e. the feature is underpowered.
    """
    bin_labels = np.array(bin_labels, dtype=object)
    order = list(order)
    while len(order) > 1:
        counts = {b: int(((bin_labels == b) & (labels == 1)).sum()) for b in order}
        small = [b for b in order if counts[b] < min_actives]
        if not small:
            return bin_labels, order, True
        b = small[0]
        i = order.index(b)
        j = i + 1 if i + 1 < len(order) else i - 1
        merged = f"{order[min(i, j)]}|{order[max(i, j)]}"
        bin_labels[(bin_labels == order[i]) | (bin_labels == order[j])] = merged
        order[min(i, j)] = merged
        order.pop(max(i, j))
    n_act = int(((bin_labels == order[0]) & (labels == 1)).sum())
    return bin_labels, order, n_act >= min_actives


# -------------------------------------------------------- scaffold clustering

def scaffold_clusters(smiles_list, labels):
    """Bemis-Murcko scaffold -> Butina clusters, defined on the ACTIVES only.

    Pre-registered asymmetry, stated plainly: inactives are not assigned to a
    cluster. LIT-PCBA inactives are property-matched to the actives but share
    no scaffold series with them, so forcing them into an active's cluster
    would invent a grouping. Each active cluster is therefore compared against
    the full inactive pool, and because every metric here is normalised by the
    stratum's own baseline hit rate, the clusters stay comparable to each
    other even though their inactive pools are identical.

    Returns an object array: cluster tag for actives, None for everything else.
    """
    from rdkit.Chem import rdFingerprintGenerator
    from rdkit.ML.Cluster import Butina
    from rdkit import DataStructs

    gen = rdFingerprintGenerator.GetMorganGenerator(
        radius=SCAFFOLD_RADIUS, fpSize=SCAFFOLD_NBITS)

    idx_act = [i for i in np.flatnonzero(labels == 1)
               if isinstance(smiles_list[i], str)]
    fps, keep = [], []
    for i in idx_act:
        mol = Chem.MolFromSmiles(smiles_list[i])
        if mol is None:
            continue
        try:
            scaf = MurckoScaffold.GetScaffoldForMol(mol)
        except Exception:
            scaf = None
        if scaf is None or scaf.GetNumHeavyAtoms() == 0:
            scaf = mol            # acyclic ligand: use the whole molecule
        fps.append(gen.GetFingerprint(scaf))
        keep.append(i)

    out = np.full(len(smiles_list), None, dtype=object)
    if len(fps) < 2:
        return out

    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1 - s for s in sims)
    clusters = Butina.ClusterData(dists, len(fps), SCAFFOLD_CUTOFF,
                                  isDistData=True)
    clusters = sorted(clusters, key=len, reverse=True)
    for c, members in enumerate(clusters):
        tag = f"scaffold_c{c:02d}" if len(members) >= MIN_ACTIVES else "scaffold_other"
        for m in members:
            out[keep[m]] = tag
    return out


def describe():
    """The pre-registration, as data. Printed by 7stratify.py --dump-prereg."""
    return {
        "min_actives_per_bin": MIN_ACTIVES,
        "scaffold": {
            "scaffold": "Bemis-Murcko",
            "fingerprint": f"Morgan r={SCAFFOLD_RADIUS}, {SCAFFOLD_NBITS} bits",
            "clustering": f"Butina, Tanimoto distance cutoff {SCAFFOLD_CUTOFF}",
            "defined_on": "actives only; inactives compared as the full pool",
        },
        "features": {
            name: {"edge_rule": kind, "edges": list(edges)}
            for name, (_, kind, edges) in SCALARS.items()
        },
        "reporting_order": FEATURE_ORDER,
    }
