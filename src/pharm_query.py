#!/usr/bin/env python3
"""
Pharmacophore stage, step P2: define and document the query.

Three subcommands, all of which exist so that the query is a recorded
decision rather than a memory of what was clicked in a web UI.

  features   List the pharmacophore features of the template ligand in its
             bound pose, each with its distance to the nearest receptor
             heavy atom and its nearest polar receptor atom. This is the
             table you choose query points FROM -- pharmit's UI shows the
             same features; this gives them ids, coordinates and contact
             distances you can put in the write-up.

                 src/pharm_query.py features \
                     --ligand data/litpcba/ESR1_ant/<template>_ligand.mol2 \
                     --receptor data/litpcba/ESR1_ant/<template>_protein.mol2 \
                     -o data/pharm/ESR1_ant/features.csv

  describe   Read a pharmit session JSON (the file the UI's "Save session"
             button produces) and print the enabled query points. Use it to
             check into the repo what was actually screened.

                 src/pharm_query.py describe data/pharm/ESR1_ant/query.json

  prune      Filter an align-it .phar pharmacophore, keeping the lines
             verbatim. For the align-it fallback path: let align-it write the
             reference .phar from the template ligand, then cut it down to
             the query.

                 align-it --reference lig.sdf --pharmacophore ref.phar
                 src/pharm_query.py prune ref.phar --keep-types HDON,HACC,AROM \
                     --receptor-within 4.5 --receptor prot.mol2 -o query.phar

`prune` never writes a .phar line it did not read, because the per-line
column layout after the feature code and coordinates (alpha, normal flag,
normal vector) is not documented anywhere I could verify. Reading align-it's
own output and deleting whole lines sidesteps the format entirely.

GUESS, flagged in the output: the pharmit session JSON field names
(`points`, each with `name`/`x`/`y`/`z`/`radius`/`enabled`). `describe` reads
defensively and prints whatever it does not recognise, so the first real
session file will confirm or correct this.
"""

import argparse
import csv
import json
import math
import sys
from pathlib import Path

# RDKit feature family -> the pharmit feature type it corresponds to.
FAMILY_TO_PHARMIT = {
    "Donor": "HydrogenDonor",
    "Acceptor": "HydrogenAcceptor",
    "Aromatic": "Aromatic",
    "Hydrophobe": "Hydrophobic",
    "LumpedHydrophobe": "Hydrophobic",
    "PosIonizable": "PositiveIon",
    "NegIonizable": "NegativeIon",
}

# ... and to the align-it .phar code, for cross-referencing the two paths.
FAMILY_TO_PHAR = {
    "Donor": "HDON",
    "Acceptor": "HACC",
    "Aromatic": "AROM",
    "Hydrophobe": "LIPO",
    "LumpedHydrophobe": "LIPO",
    "PosIonizable": "POSC",
    "NegIonizable": "NEGC",
}

PHAR_CODES = ("AROM", "HDON", "HACC", "LIPO", "NEGC", "POSC", "HYBH", "HYBL",
              "EXCL")

POLAR = {"N", "O", "S"}


def parse_args():
    p = argparse.ArgumentParser(description="Define and document the "
                                            "pharmacophore query.")
    sub = p.add_subparsers(dest="cmd", required=True)

    f = sub.add_parser("features", help="Template ligand features + contacts")
    f.add_argument("--ligand", type=Path, required=True,
                   help="Template ligand in its bound pose (.sdf/.mol2/.pdb)")
    f.add_argument("--receptor", type=Path, default=None,
                   help="Receptor (.pdb/.mol2). Without it, contact distances "
                        "are left blank.")
    f.add_argument("-o", "--output", type=Path, default=None,
                   help="Write the table as CSV as well as printing it")
    f.add_argument("--contact", type=float, default=4.5,
                   help="Distance (A) within which a feature counts as "
                        "contacting the receptor (default: 4.5)")
    f.add_argument("--polar-contact", type=float, default=3.5,
                   help="Distance (A) for a donor/acceptor to count as "
                        "H-bonding to a receptor polar atom (default: 3.5)")

    d = sub.add_parser("describe", help="Summarise a pharmit session JSON")
    d.add_argument("json", type=Path)

    r = sub.add_parser("prune", help="Filter an align-it .phar")
    r.add_argument("phar", type=Path)
    r.add_argument("-o", "--output", type=Path, default=None,
                   help="Output .phar (not needed with --list)")
    r.add_argument("--keep-types", default=None,
                   help=f"Comma-separated codes to keep, from {PHAR_CODES}")
    r.add_argument("--drop-types", default=None,
                   help="Comma-separated codes to drop")
    r.add_argument("--keep-index", default=None,
                   help="Comma-separated 1-based point indices to keep "
                        "(as numbered by `prune --list`)")
    r.add_argument("--receptor", type=Path, default=None,
                   help="Receptor, for --receptor-within")
    r.add_argument("--receptor-within", type=float, default=None,
                   help="Keep only points within this distance (A) of a "
                        "receptor heavy atom")
    r.add_argument("--list", action="store_true",
                   help="Print the points with their indices and exit")
    return p.parse_args()


# ------------------------------------------------------------------ loading

def load_mol(path, sanitize=True):
    """Read a single molecule from .sdf/.mol2/.pdb. Returns an RDKit Mol."""
    from rdkit import Chem, RDLogger
    RDLogger.DisableLog("rdApp.*")

    suffix = path.suffix.lower()
    mol = None
    if suffix in (".sdf", ".sd", ".mol"):
        supplier = Chem.SDMolSupplier(str(path), sanitize=sanitize,
                                      removeHs=False)
        mol = next((m for m in supplier if m is not None), None)
    elif suffix == ".mol2":
        mol = Chem.MolFromMol2File(str(path), sanitize=sanitize,
                                   removeHs=False)
    elif suffix in (".pdb", ".ent"):
        mol = Chem.MolFromPDBFile(str(path), sanitize=sanitize,
                                  removeHs=False)
    else:
        sys.exit(f"Error: unsupported extension {suffix!r} for {path}")

    if mol is None and sanitize:
        # LIT-PCBA mol2 files carry Sybyl types RDKit sometimes rejects.
        # Reading without sanitization is enough for coordinates and
        # elements, which is all the receptor side needs.
        return load_mol(path, sanitize=False)
    if mol is None:
        sys.exit(f"Error: RDKit could not read {path}. Convert it first, "
                 f"e.g. `obabel {path} -O {path.with_suffix('.sdf')}` inside "
                 "prep.sif, and pass the .sdf.")
    return mol


def heavy_coords(mol):
    """[(element, (x, y, z))] for heavy atoms of a molecule."""
    conf = mol.GetConformer()
    out = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() <= 1:
            continue
        p = conf.GetAtomPosition(atom.GetIdx())
        out.append((atom.GetSymbol(), (p.x, p.y, p.z)))
    return out


def dist(a, b):
    return math.sqrt((a[0] - b[0]) ** 2 + (a[1] - b[1]) ** 2
                     + (a[2] - b[2]) ** 2)


def nearest(point, atoms, elements=None):
    """(distance, element) of the nearest atom, or (None, None)."""
    best, best_el = None, None
    for el, pos in atoms:
        if elements and el not in elements:
            continue
        d = dist(point, pos)
        if best is None or d < best:
            best, best_el = d, el
    return best, best_el


# ----------------------------------------------------------------- features

def cmd_features(args):
    from rdkit import RDConfig
    from rdkit.Chem import ChemicalFeatures

    if not args.ligand.is_file():
        sys.exit(f"Error: not found: {args.ligand}")
    lig = load_mol(args.ligand)
    if lig.GetNumConformers() == 0:
        sys.exit(f"Error: {args.ligand} has no 3D coordinates. The query must "
                 "come from the ligand's BOUND pose; a 2D or re-embedded "
                 "structure is in the wrong frame and the query is meaningless.")

    fdef = Path(RDConfig.RDDataDir) / "BaseFeatures.fdef"
    factory = ChemicalFeatures.BuildFeatureFactory(str(fdef))
    feats = factory.GetFeaturesForMol(lig)

    rec_atoms = []
    if args.receptor:
        if not args.receptor.is_file():
            sys.exit(f"Error: not found: {args.receptor}")
        rec = load_mol(args.receptor)
        if rec.GetNumConformers() == 0:
            sys.exit(f"Error: {args.receptor} has no coordinates")
        rec_atoms = heavy_coords(rec)

    rows = []
    for i, feat in enumerate(feats, start=1):
        fam = feat.GetFamily()
        pos = feat.GetPos()
        xyz = (pos.x, pos.y, pos.z)
        d_any, el_any = nearest(xyz, rec_atoms) if rec_atoms else (None, None)
        d_pol, el_pol = (nearest(xyz, rec_atoms, POLAR) if rec_atoms
                         else (None, None))
        contacts = (d_any is not None and d_any <= args.contact)
        hbond = (fam in ("Donor", "Acceptor") and d_pol is not None
                 and d_pol <= args.polar_contact)
        rows.append({
            "point": i,
            "rdkit_family": fam,
            "pharmit_type": FAMILY_TO_PHARMIT.get(fam, fam),
            "phar_code": FAMILY_TO_PHAR.get(fam, "?"),
            "atom_ids": " ".join(str(a) for a in feat.GetAtomIds()),
            "x": round(xyz[0], 3),
            "y": round(xyz[1], 3),
            "z": round(xyz[2], 3),
            "nearest_receptor_A": None if d_any is None else round(d_any, 2),
            "nearest_receptor_element": el_any or "",
            "nearest_polar_A": None if d_pol is None else round(d_pol, 2),
            "nearest_polar_element": el_pol or "",
            "contacts_receptor": "" if d_any is None else int(contacts),
            "polar_contact": "" if d_pol is None else int(hbond),
        })

    cols = list(rows[0].keys()) if rows else []
    widths = {c: max(len(c), *(len(str(r[c])) for r in rows)) for c in cols} \
        if rows else {}
    print(" ".join(c.ljust(widths[c]) for c in cols))
    for r in rows:
        print(" ".join(str(r[c]).ljust(widths[c]) for c in cols))

    n_contact = sum(1 for r in rows if r["contacts_receptor"] == 1)
    n_polar = sum(1 for r in rows if r["polar_contact"] == 1)
    print(f"\n{len(rows)} features on {args.ligand.name}")
    if rec_atoms:
        print(f"  {n_contact} within {args.contact} A of the receptor; "
              f"{n_polar} donor/acceptor within {args.polar_contact} A of a "
              "receptor N/O/S")
    else:
        print("  no --receptor given, so contact columns are blank")
    print("\nA query of every feature here will match almost nothing: it is "
          "the whole ligand.\nPick a small set (3-5 points is the usual "
          "working range) and record WHY in\ndocs/PHARMACOPHORE.md before you "
          "look at any enrichment number.")

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with open(args.output, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=cols)
            w.writeheader()
            w.writerows(rows)
        print(f"\nWrote {args.output}")


# ----------------------------------------------------------------- describe

def cmd_describe(args):
    if not args.json.is_file():
        sys.exit(f"Error: not found: {args.json}")
    with open(args.json) as fh:
        try:
            data = json.load(fh)
        except json.JSONDecodeError as e:
            sys.exit(f"Error: {args.json} is not valid JSON: {e}")

    if not isinstance(data, dict):
        sys.exit(f"Error: expected a JSON object in {args.json}, "
                 f"got {type(data).__name__}")

    points = data.get("points")
    if points is None:
        for key in ("pharmacophore", "query", "features"):
            if isinstance(data.get(key), list):
                points, = [data[key]]
                print(f"NOTE: no 'points' key; read {key!r} instead")
                break
    if not isinstance(points, list):
        sys.exit(f"Error: no list of query points in {args.json}. Top-level "
                 f"keys: {sorted(data)}. This is the GUESS flagged in the "
                 "docstring -- tell me the real key and I will fix it.")

    print(f"{args.json.name}: {len(points)} point(s)")
    other_keys = sorted(k for k in data if k not in ("points",))
    if other_keys:
        scalar = {k: data[k] for k in other_keys
                  if isinstance(data[k], (str, int, float, bool))
                  and len(str(data[k])) < 60}
        if scalar:
            print("  session settings:",
                  ", ".join(f"{k}={v}" for k, v in sorted(scalar.items())))
        big = [k for k in other_keys if k not in scalar]
        if big:
            print("  other keys (not shown):", ", ".join(big))

    enabled_n = 0
    print()
    hdr = ("idx", "type", "enabled", "x", "y", "z", "radius", "extras")
    print(f"{hdr[0]:>3}  {hdr[1]:<18} {hdr[2]:<7} {hdr[3]:>8} {hdr[4]:>8} "
          f"{hdr[5]:>8} {hdr[6]:>6}  {hdr[7]}")
    known = {"name", "x", "y", "z", "radius", "enabled"}
    for i, pt in enumerate(points, start=1):
        if not isinstance(pt, dict):
            print(f"{i:>3}  (not an object: {pt!r})")
            continue
        enabled = pt.get("enabled", True)
        if enabled:
            enabled_n += 1
        extras = {k: v for k, v in pt.items()
                  if k not in known and v not in (None, "", False, 0)}
        print(f"{i:>3}  {str(pt.get('name', '?')):<18} "
              f"{str(bool(enabled)):<7} "
              f"{pt.get('x', float('nan')):>8.3f} "
              f"{pt.get('y', float('nan')):>8.3f} "
              f"{pt.get('z', float('nan')):>8.3f} "
              f"{pt.get('radius', float('nan')):>6.2f}  "
              f"{extras if extras else ''}")

    print(f"\n{enabled_n} enabled point(s) -- that is the query that was "
          "screened.")
    print("Commit this JSON next to the hits file. The query is the one "
          "free parameter\nof the pharmacophore arm, and an unrecorded query "
          "makes the result unfalsifiable.")


# -------------------------------------------------------------------- prune

def read_phar(path):
    """-> [(name, [line, ...])] records, lines verbatim without the $$$$."""
    recs, name, lines = [], None, []
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            if line.strip() == "$$$$":
                recs.append((name, lines))
                name, lines = None, []
                continue
            if name is None:
                name = line.strip()
                continue
            if line.strip():
                lines.append(line)
    if name is not None or lines:
        recs.append((name, lines))
    return recs


def phar_point(line):
    """(code, (x, y, z)) from a .phar point line, or None."""
    parts = line.split()
    if len(parts) < 4:
        return None
    code = parts[0].upper()
    try:
        xyz = (float(parts[1]), float(parts[2]), float(parts[3]))
    except ValueError:
        return None
    return code, xyz


def cmd_prune(args):
    if not args.phar.is_file():
        sys.exit(f"Error: not found: {args.phar}")
    recs = read_phar(args.phar)
    if not recs:
        sys.exit(f"Error: no pharmacophore records in {args.phar}")
    if len(recs) > 1:
        print(f"NOTE: {len(recs)} records in {args.phar}; all are filtered "
              "the same way")

    if args.list:
        for name, lines in recs:
            print(f"# {name}")
            for i, line in enumerate(lines, start=1):
                pt = phar_point(line)
                tag = pt[0] if pt else "?"
                print(f"{i:>3}  {tag:<5} {line}")
        return
    if args.output is None:
        sys.exit("Error: prune needs -o/--output (or --list)")

    keep_types = ({t.strip().upper() for t in args.keep_types.split(",")}
                  if args.keep_types else None)
    drop_types = ({t.strip().upper() for t in args.drop_types.split(",")}
                  if args.drop_types else None)
    for given in (keep_types or set()) | (drop_types or set()):
        if given not in PHAR_CODES:
            sys.exit(f"Error: {given!r} is not a .phar code; expected one of "
                     f"{PHAR_CODES}")
    keep_index = ({int(i) for i in args.keep_index.split(",")}
                  if args.keep_index else None)

    rec_atoms = []
    if args.receptor_within is not None:
        if not args.receptor:
            sys.exit("Error: --receptor-within needs --receptor")
        rec_atoms = heavy_coords(load_mol(args.receptor))

    out_recs, kept_total, dropped_total = [], 0, 0
    for name, lines in recs:
        kept = []
        for i, line in enumerate(lines, start=1):
            pt = phar_point(line)
            if pt is None:
                print(f"WARNING: unparsable point line kept as is: {line!r}")
                kept.append(line)
                continue
            code, xyz = pt
            why = None
            if keep_index is not None and i not in keep_index:
                why = "not in --keep-index"
            elif keep_types is not None and code not in keep_types:
                why = f"{code} not in --keep-types"
            elif drop_types is not None and code in drop_types:
                why = f"{code} in --drop-types"
            elif rec_atoms:
                d, _ = nearest(xyz, rec_atoms)
                if d is None or d > args.receptor_within:
                    why = (f"{d:.2f} A from the receptor, over "
                           f"{args.receptor_within}")
            if why:
                dropped_total += 1
                print(f"  drop {i:>3} {code:<5} ({why})")
            else:
                kept_total += 1
                kept.append(line)
        if not kept:
            sys.exit(f"Error: every point of record {name!r} was dropped")
        out_recs.append((name, kept))

    args.output.parent.mkdir(parents=True, exist_ok=True)
    with open(args.output, "w", newline="\n") as fh:
        for name, lines in out_recs:
            fh.write(f"{name if name is not None else args.output.stem}\n")
            for line in lines:
                fh.write(line + "\n")
            fh.write("$$$$\n")

    print(f"\nkept {kept_total}, dropped {dropped_total} -> {args.output}")
    if kept_total > 6:
        print("WARNING: a query with this many points is close to the whole "
              "ligand and will match little beyond its own chemotype.")


def main():
    args = parse_args()
    {"features": cmd_features,
     "describe": cmd_describe,
     "prune": cmd_prune}[args.cmd](args)


if __name__ == "__main__":
    main()
