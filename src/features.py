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

MIN_ACTIVES = 20          # per stratum; from the project notes

# Analog clustering, for scaffold coverage and the cluster-corrected EF.
# ECFP2 means Morgan DIAMETER 2, i.e. radius 1. 4096 bits, Tanimoto >= 0.85:
# the intra-set redundancy definition from arXiv 2507.21404, so coverage, the
# cluster-corrected EF and the redundancy correction all count the same series.
ANALOG_TC = 0.85          # headline
ANALOG_TC_SENSITIVITY = 0.6
ANALOG_RADIUS = 1         # ECFP2
ANALOG_NBITS = 4096

# Superseded: Bemis-Murcko + Butina at distance 0.4. Kept only so an old
# output can be reproduced; not used by stage 7 any more.
SCAFFOLD_CUTOFF = 0.4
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

# Where each feature is used, pre-registered (susu, 2026-12-06).
#
# BINNED: stage 7 only, and only scaffold clusters. Grouping IS the question
# there -- how many distinct series does a method find -- so there is nothing
# arbitrary about the bins.
#
# MODEL: stage 8, as a regression on the per-active AUC contribution. These
# used to be binned too; binning split ~102 actives three ways, dropped any
# bin under 20 actives, and could only see a step where the real question is
# a trend. The regression uses every active at once.
BINNED = ["scaffold_cluster"]
MODEL = list(SCALARS) + ["pharm_features", "target_motif"]
FEATURE_ORDER = BINNED + MODEL


# ------------------------------------------------------- target recognition motifs

# Literature recognition motifs, written down before any LIT-PCBA file was
# downloaded. Each entry is {bin label: SMARTS}; a ligand is placed in the
# first bin it matches, else "<target>_no_motif".
#
# GUESS, flagged as such: these are the motifs the medicinal-chemistry
# literature assigns to each series, not anything derived from the data. They
# should be reviewed by someone who knows the target before the run, and once
# the run happens they are frozen.
TARGET_MOTIFS = {
    # Estradiol's 3-OH phenol is the A-ring recognition element; antagonists
    # add a basic side chain that displaces helix 12.
    # The phenol pattern is deliberately "-OH on any aromatic carbon", not
    # "-OH on an isolated benzene ring". The strict version missed every fused
    # phenol -- including estradiol's own, the thing the motif describes --
    # and fused phenols are common across ER ligands. Checked against
    # estradiol, 4-OH-tamoxifen, raloxifene, genistein and a
    # tetrahydrochrysene-type phenol; plain tamoxifen correctly does not match
    # (it has no phenol, its active metabolite does).
    "ESR1_ant": {
        "phenol_plus_basic_amine": "[OX2H]c.[NX3;H0,H1;!$(N[#6]=[O,N,S]);!$(Nc)]",
        "phenol": "[OX2H]c",
        "basic_amine_only": "[NX3;H0,H1;!$(N[#6]=[O,N,S]);!$(Nc)]",
    },
    # Type-I kinase inhibitors hydrogen-bond to the hinge with an adjacent
    # donor/acceptor pair, classically an aminopyrimidine or aminopyridine.
    "MAPK1": {
        "aminopyrimidine": "[NX3;H1,H2]c1ncccn1",
        "aminopyridine": "[NX3;H1,H2]c1ccccn1",
        "hinge_donor_acceptor": "[nX2;r6][c;r6][NX3;H1,H2]",
    },
}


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


def drop_small_bins(bin_labels, labels, order, min_actives=MIN_ACTIVES):
    """For CATEGORICAL features: drop thin bins instead of merging them.

    Merging is only meaningful between adjacent bins of an ordered feature.
    Merging unrelated categories -- "has the phenol" with "has nothing" --
    makes a bin that means nothing, so a thin category is dropped and named in
    the report instead. Returns (new_bin_labels, kept_order, dropped).
    """
    bin_labels = np.array(bin_labels, dtype=object)
    kept, dropped = [], []
    for b in order:
        n_act = int(((bin_labels == b) & (labels == 1)).sum())
        (kept if n_act >= min_actives else dropped).append(b)
    for b in dropped:
        bin_labels[bin_labels == b] = None
    return bin_labels, kept, dropped


def merge_small_bins(bin_labels, labels, order, min_actives=MIN_ACTIVES):
    """Merge left-to-right until every surviving bin has >= min_actives actives.

    For ORDERED features only. Returns (new_bin_labels, new_order, ok). ok is
    False when the result is a single bin: one bin is not a stratification, it
    is the all-ligand analysis again, and reporting it as a stratum would pad
    the table with a row that says nothing new.
    """
    bin_labels = np.array(bin_labels, dtype=object)
    order = list(order)
    while len(order) > 1:
        counts = {b: int(((bin_labels == b) & (labels == 1)).sum()) for b in order}
        small = [b for b in order if counts[b] < min_actives]
        if not small:
            return bin_labels, order, len(order) > 1
        b = small[0]
        i = order.index(b)
        j = i + 1 if i + 1 < len(order) else i - 1
        merged = f"{order[min(i, j)]}|{order[max(i, j)]}"
        bin_labels[(bin_labels == order[i]) | (bin_labels == order[j])] = merged
        order[min(i, j)] = merged
        order.pop(max(i, j))
    return bin_labels, order, False     # collapsed to one bin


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


# ------------------------------------------------- pharmacophore feature satisfaction

# RDKit SMARTS for the pharmacophore feature families a pharmit query is built
# from. Counted per ligand; the bin is how many of the QUERY's families the
# ligand can satisfy at all. A ligand that cannot present the query's donor
# can never be a hit, and this asks whether docking knows that too.
PHARM_FAMILIES = {
    "Donor": "[$([N;!H0;!$(N[#6]=[O,N,S])]),$([O,S;H1])]",
    "Acceptor": "[$([O;H0;!$(O=N)]),$([N;H0;!$(N[#6]=[O,N,S]);!$(n)]),$([nX2;r5,r6])]",
    "Aromatic": "a1aaaaa1,a1aaaa1",
    "Hydrophobe": "[C;!$(C=[O,N,S]);!$(C#N)]~[C;!$(C=[O,N,S])]~[C;!$(C=[O,N,S])]",
    "PosIonizable": "[$([NX3;H0,H1;!$(N[#6]=[O,N,S]);!$(Nc)]),$([NX4+])]",
    "NegIonizable": "[$([CX3](=O)[OX2H1]),$([CX3](=O)[OX1-]),$([SX4](=O)(=O)[OX2H1,OX1-]),$([PX4](=O)([OX2H1,OX1-]))]",
}


def _compile_family(spec):
    pats = []
    for smarts in spec.split(","):
        q = Chem.MolFromSmarts(smarts)
        if q is not None:
            pats.append(q)
    return pats


def pharm_satisfaction(smiles_list, query_families):
    """How many of the query's feature families each ligand can present.

    query_families: the families the pharmacophore query actually uses, e.g.
    ["Donor", "Aromatic", "Hydrophobe"]. This is a 2D possibility check, not a
    3D match -- geometry is pharmit's job. The point is the necessary
    condition: a ligand missing a required family cannot satisfy the query.
    """
    unknown = [f for f in query_families if f not in PHARM_FAMILIES]
    if unknown:
        raise ValueError(f"unknown pharmacophore families: {unknown}; "
                         f"known: {sorted(PHARM_FAMILIES)}")
    compiled = {f: _compile_family(PHARM_FAMILIES[f]) for f in query_families}
    out = np.full(len(smiles_list), np.nan)
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        out[i] = sum(any(mol.HasSubstructMatch(q) for q in pats)
                     for pats in compiled.values())
    return out


def motif_bins(smiles_list, target):
    """Place each ligand in the first matching pre-registered motif bin."""
    spec = TARGET_MOTIFS.get(target)
    out = np.full(len(smiles_list), None, dtype=object)
    if not spec:
        return out, False
    compiled = []
    for name, smarts in spec.items():
        parts = [Chem.MolFromSmarts(s) for s in smarts.split(".")]
        if any(p is None for p in parts):
            raise ValueError(f"bad SMARTS for motif {name!r} of {target}")
        compiled.append((name, parts))
    none_tag = f"{target}_no_motif"
    for i, smi in enumerate(smiles_list):
        mol = Chem.MolFromSmiles(smi) if isinstance(smi, str) else None
        if mol is None:
            continue
        out[i] = none_tag
        for name, parts in compiled:
            if all(mol.HasSubstructMatch(p) for p in parts):
                out[i] = name
                break
    return out, True


# ------------------------------------------------------------ analog clusters

def _morgan(mols, radius=ANALOG_RADIUS, nbits=ANALOG_NBITS):
    from rdkit.Chem import rdFingerprintGenerator
    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius, fpSize=nbits)
    return [gen.GetFingerprint(m) for m in mols]


def analog_clusters(smiles_list, labels, tc=ANALOG_TC):
    """Cluster the ACTIVES into analog series at ECFP2-4096 Tanimoto >= tc.

    No minimum size and no "other" pool: coverage counts distinct series, and
    a singleton series is a distinct series. The >= MIN_ACTIVES rule applies
    only to the per-cluster enrichment strata, where a metric needs a sample.

    Inactives are not clustered, for the reason given in PREREG.md: LIT-PCBA
    inactives are property-matched to the actives but share no series with
    them, so assigning them to an active's cluster would invent a grouping.

    Returns (tags, fps, keep) -- tags aligned to smiles_list with None for
    non-actives and unparseable SMILES, plus the fingerprints and indices of
    the clustered actives, which the template check reuses.
    """
    from rdkit.ML.Cluster import Butina
    from rdkit import DataStructs

    idx_act = [i for i in np.flatnonzero(np.asarray(labels) == 1)
               if isinstance(smiles_list[i], str)]
    mols, keep = [], []
    for i in idx_act:
        mol = Chem.MolFromSmiles(smiles_list[i])
        if mol is not None:
            mols.append(mol)
            keep.append(i)

    tags = np.full(len(smiles_list), None, dtype=object)
    if not mols:
        return tags, [], []
    fps = _morgan(mols)
    if len(fps) == 1:
        tags[keep[0]] = "cluster_00"
        return tags, fps, keep

    dists = []
    for i in range(1, len(fps)):
        sims = DataStructs.BulkTanimotoSimilarity(fps[i], fps[:i])
        dists.extend(1.0 - x for x in sims)
    clusters = Butina.ClusterData(dists, len(fps), 1.0 - tc, isDistData=True)
    for c, members in enumerate(sorted(clusters, key=len, reverse=True)):
        for m in members:
            tags[keep[m]] = f"cluster_{c:02d}"
    return tags, fps, keep


def template_analog_clusters(template_smiles, smiles_list, tags, fps, keep,
                             tc=ANALOG_TC):
    """Which clusters are analogs of the pharmacophore/receptor template.

    A cluster qualifies if it holds at least one active with Tc >= tc to the
    template. Deliberately not "the template's own cluster": the template is
    the co-crystal ligand and need not be in the actives set at all, so
    membership can be undefined, while "contains an analog of the template" is
    always defined.

    Returns (excluded_tags, nearest_tag, nearest_tc, nearest_smiles).
    """
    from rdkit import DataStructs

    mol = Chem.MolFromSmiles(template_smiles) if template_smiles else None
    if mol is None or not fps:
        return set(), None, float("nan"), None
    tfp = _morgan([mol])[0]
    sims = DataStructs.BulkTanimotoSimilarity(tfp, fps)
    excluded = {tags[keep[j]] for j, sim in enumerate(sims) if sim >= tc}
    excluded.discard(None)
    j_best = int(np.argmax(sims))
    return (excluded, tags[keep[j_best]], float(sims[j_best]),
            smiles_list[keep[j_best]])


def describe():
    """The pre-registration, as data. Printed by 7stratify.py --dump-prereg."""
    return {
        "min_actives_per_bin": MIN_ACTIVES,
        "analog_clustering": {
            "fingerprint": f"ECFP2 (Morgan radius {ANALOG_RADIUS}), "
                           f"{ANALOG_NBITS} bits",
            "clustering": f"Butina, Tanimoto >= {ANALOG_TC} (headline), "
                          f">= {ANALOG_TC_SENSITIVITY} (sensitivity)",
            "defined_on": "actives only; inactives compared as the full pool",
            "min_size": "none for coverage; MIN_ACTIVES for per-cluster strata",
            "template_exclusion": f"a cluster is excluded if it holds an active "
                                  f"with Tc >= {ANALOG_TC} to the template",
        },
        "features": {
            name: {"edge_rule": kind, "edges": list(edges)}
            for name, (_, kind, edges) in SCALARS.items()
        },
        "binned_in_stage7": BINNED,
        "regressed_in_stage8": MODEL,
        "reporting_order": FEATURE_ORDER,
        "pharm_families": sorted(PHARM_FAMILIES),
        "target_motifs": {t: list(m) for t, m in TARGET_MOTIFS.items()},
    }


# ------------------------------------------------------- ligand_id -> SMILES

ID_ALIASES = ("ligand_id", "sid", "zincid", "id", "name", "cid", "mol_id")
SMILES_ALIASES = ("smiles", "canonical_smiles", "smi")


def read_id_smiles(path):
    """Read an id -> SMILES mapping from almost any table we produce.

    Tolerant on purpose. The prepared LIT-PCBA files, the .smi files and the
    scores table all spell these columns differently and use different
    delimiters, and making the caller convert the file by hand is how a
    pipeline eats an hour at 3am. Sniffs the delimiter, finds the columns by
    alias, and if the header gives nothing away, decides which column is the
    SMILES by trying to parse it. Handles headerless files too.
    """
    path = str(path)
    with open(path) as fh:
        first = fh.readline().rstrip("\n")
    if not first:
        return {}
    delim = "\t" if "\t" in first else ("," if "," in first else None)

    def split(line):
        parts = line.rstrip("\n").split(delim) if delim else line.split()
        return [p.strip() for p in parts]

    header = split(first)
    low = [h.lower() for h in header]
    i_id = next((low.index(a) for a in ID_ALIASES if a in low), None)
    i_smi = next((low.index(a) for a in SMILES_ALIASES if a in low), None)
    has_header = i_id is not None or i_smi is not None

    out = {}
    with open(path) as fh:
        if has_header:
            fh.readline()
        for line in fh:
            if not line.strip():
                continue
            parts = split(line)
            if len(parts) < 2:
                continue
            if i_id is None or i_smi is None:
                # No usable header: of the first two fields, the one RDKit can
                # parse is the SMILES. A bare id is not a valid molecule, and a
                # SMILES is not a plausible id.
                a, b = parts[0], parts[1]
                a_ok = Chem.MolFromSmiles(a) is not None
                b_ok = Chem.MolFromSmiles(b) is not None
                if b_ok and not a_ok:
                    i_id, i_smi = 0, 1
                elif a_ok and not b_ok:
                    i_id, i_smi = 1, 0
                else:
                    continue          # ambiguous; try the next line
            if len(parts) > max(i_id, i_smi):
                out[parts[i_id]] = parts[i_smi]
    return out


def sniffed_columns(path):
    """The header fields of a table, for an error message that is actually useful."""
    try:
        with open(path) as fh:
            first = fh.readline().rstrip("\n")
    except OSError as exc:
        return f"unreadable ({exc})"
    if not first:
        return "empty file"
    delim = "\t" if "\t" in first else ("," if "," in first else None)
    parts = first.split(delim) if delim else first.split()
    kind = {"\t": "tab", ",": "comma", None: "whitespace"}[delim]
    return f"{kind}-delimited, first line: {[p.strip() for p in parts]}"


def find_smiles_mapping(target, repo_root="."):
    """id -> SMILES for a target, trying every prepared file until one works.

    Returns (mapping, description, report). An empty mapping means nothing
    worked, and `report` says what was tried and what each file looked like --
    a file that exists but carries no SMILES column is skipped, not fatal.
    That distinction is the whole point: labels.csv exists for every target but
    does not necessarily hold SMILES.

    The per-class files are merged when neither labels.csv nor screen.smi
    works, since actives.smi alone covers only part of the library.

    Every candidate is read by HEADER NAME, never by column position. The
    prepared .smi files are "<sid>\tSMILES\tlabel" with a header, which is
    the opposite column order from LIT-PCBA's own headerless
    "<SMILES> <SID>" inputs -- a positional read of a prepared file yields
    SIDs where SMILES are expected and produces nulls without raising.
    """
    from pathlib import Path as _P
    base = _P(repo_root) / "data" / "litpcba" / "prepared" / str(target)
    report = []

    singles = ["labels.csv", "screen.smi", "screen.csv", "ligands.smi"]
    for rel in singles:
        p = base / rel
        if not p.is_file():
            report.append(f"{p}: not found")
            continue
        mapping = read_id_smiles(p)
        if mapping:
            return mapping, str(p), report
        report.append(f"{p}: no id/SMILES pairs ({sniffed_columns(p)})")

    merged, used = {}, []
    for rel in ("actives.smi", "inactives.smi", "actives.csv", "inactives.csv"):
        p = base / rel
        if not p.is_file():
            continue
        part = read_id_smiles(p)
        if part:
            merged.update(part)
            used.append(p.name)
        else:
            report.append(f"{p}: no id/SMILES pairs ({sniffed_columns(p)})")
    if merged:
        return merged, f"{base} ({' + '.join(used)})", report

    for p in sorted(base.glob("*.smi")):
        if p.name in ("actives.smi", "inactives.smi", "screen.smi"):
            continue
        mapping = read_id_smiles(p)
        if mapping:
            return mapping, str(p), report
        report.append(f"{p}: no id/SMILES pairs ({sniffed_columns(p)})")
    return {}, None, report
