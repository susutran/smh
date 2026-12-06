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

  analogs    How close the template ligand is to the actives it will be
             judged on: nearest-active Tanimoto, and the list of actives
             that are template analogs. A pharmacophore drawn around one
             molecule gets a free pass on that molecule's close relatives,
             and so does the docking receptor built on the same structure,
             so this feeds the template-analog exclusion in the coverage
             metric for every method. Stage 7 computes the exclusion
             itself; this is the cross-check and the number to report. The
             analog definition is imported from src/features.py, never
             restated here.

                 src/pharm_query.py analogs \
                     --ligand data/litpcba/ESR1_ant/<template>_ligand.mol2 \
                     --actives data/litpcba/prepared/ESR1_ant/actives.smi \
                     -o data/pharm/ESR1_ant/template_analogs.csv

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

# pharmit's OWN ligand feature definitions, copied verbatim from
# pharmarec.cpp in dkoes/pharmit:latest, with its default tolerance radii.
# RDKit's BaseFeatures.fdef and pharmit do not agree, and where they differ
# pharmit wins, because pharmit is what runs the screen. The case that
# matters here: RDKit gives a neutral tertiary amine both Donor and
# PosIonizable, while pharmit's PositiveIon is `[+,...]` and its
# HydrogenDonor needs `!H0`, so pharmit gives it NOTHING. Picking such a
# point off an RDKit-only table would put a feature in the query that the
# screen never assigns.
PHARMIT_SMARTS = {
    "Aromatic": (1.1, ["a1aaaaa1", "a1aaaa1"]),
    "HydrogenDonor": (0.5, [
        "[#7!H0&!$(N-[SX4](=O)(=O)[CX4](F)(F)F)]",
        "[#8!H0&!$([OH][C,S,P]=O)]",
        "[#16!H0]"]),
    "HydrogenAcceptor": (0.5, [
        "[#7&!$([nX3])&!$([NX3]-*=[!#6])&!$([NX3]-[a])&!$([NX4])"
        "&!$(N=C([C,N])N)]",
        "[$([O])&!$([OX2](C)C=O)&!$(*(~a)~a)]"]),
    "PositiveIon": (0.75, [
        "[+,+2,+3,+4]", "[$(CC)](=N)N", "[$(C(N)(N)=N)]", "[$(n1cc[nH]c1)]"]),
    "NegativeIon": (0.75, [
        "[-,-2,-3,-4]", "C(=O)[O-,OH,OX1]", "[$([S,P](=O)[O-,OH,OX1])]",
        "c1[nH1]nnn1", "c1nn[nH1]n1", "C(=O)N[OH1,O-,OX1]",
        "C(=O)N[OH1,O-]", "CO(=N[OH1,O-])",
        "[$(N-[SX4](=O)(=O)[CX4](F)(F)F)]"]),
    # Hydrophobic is deliberately left out of the agreement check: pharmit's
    # definition is 15 patterns that merge branched terminals and whole rings
    # into single points, so a per-atom comparison against RDKit's
    # Hydrophobe would be noise rather than information.
}


def pharmit_atoms(mol, feature_type):
    """Atom indices pharmit's own SMARTS assign to `feature_type`."""
    from rdkit import Chem

    entry = PHARMIT_SMARTS.get(feature_type)
    if entry is None:
        return None
    hits = set()
    for patt in entry[1]:
        q = Chem.MolFromSmarts(patt)
        if q is None:
            continue
        for match in mol.GetSubstructMatches(q):
            hits.update(match)
    return hits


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
    f.add_argument("--reference-cif", type=Path, default=None,
                   help="mmCIF holding the ligand's chemical component "
                        "definition, e.g. data/ESR1/1XP1.cif. Its "
                        "_chem_comp_bond table is the authoritative bond "
                        "orders, so this is the best reference available.")
    f.add_argument("--reference-comp", default=None,
                   help="Component id in --reference-cif, e.g. AIH")
    f.add_argument("--reference-smiles", default=None,
                   help="Reference SMILES, if no CIF is to hand")
    f.add_argument("--no-reference", action="store_true",
                   help="Proceed with no bond-order reference. Prints a "
                        "warning on every run and should not be used for a "
                        "query that goes in the write-up.")

    d = sub.add_parser("describe", help="Summarise a pharmit session JSON")
    d.add_argument("json", type=Path)

    a = sub.add_parser("analogs",
                       help="Template ligand vs the actives: nearest-active "
                            "Tanimoto and the analog list to exclude")
    a.add_argument("--ligand", type=Path, default=None,
                   help="Template ligand (.sdf/.mol2/.pdb)")
    a.add_argument("--template-smiles", default=None,
                   help="Template SMILES, instead of --ligand. Use this if "
                        "RDKit will not sanitize the LIT-PCBA mol2.")
    a.add_argument("--reference-cif", type=Path, default=None,
                   help="mmCIF with the ligand's component definition, e.g. "
                        "data/ESR1/1XP1.cif. A wrong bond-order graph "
                        "changes the fingerprint, so the same check as "
                        "`features` applies here.")
    a.add_argument("--reference-comp", default=None,
                   help="Component id in --reference-cif, e.g. AIH")
    a.add_argument("--reference-smiles", default=None,
                   help="Reference SMILES instead of a CIF")
    a.add_argument("--no-reference", action="store_true",
                   help="Proceed unchecked (warns on every run)")
    a.add_argument("--template-id", default=None,
                   help="Name to record for the template (default: the "
                        "ligand file's stem, or the molecule's _Name)")
    a.add_argument("--actives", type=Path, required=True,
                   help="actives.smi from litpcba.py prepare, or any "
                        "id/SMILES table")
    a.add_argument("--id-col", default=None)
    a.add_argument("--smiles-col", default=None)
    a.add_argument("--threshold", type=float, default=None,
                   help="Tanimoto at or above which an active counts as a "
                        "template analog. Default: features.ANALOG_TC, the "
                        "pre-registered headline cut.")
    a.add_argument("--radius", type=int, default=None,
                   help="Morgan radius. Default: features.ANALOG_RADIUS. "
                        "Change it only to explore -- a different "
                        "fingerprint gives different similarities for the "
                        "same pair, so a threshold alone does not pin the "
                        "definition.")
    a.add_argument("--fp-size", type=int, default=None,
                   help="Morgan bit vector size. Default: "
                        "features.ANALOG_NBITS.")
    a.add_argument("-o", "--output", type=Path, default=None,
                   help="CSV of every active with its Tanimoto and flag")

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


# ------------------------------------------------- bond-order verification
#
# Why this exists: obabel warns "Failed to kekulize aromatic bonds in MOL2
# file" on LIT-PCBA's ESR1_ant mol2 files. That warning is harmless for the
# docking box (coordinates only) and for the receptor (GNINA types its own
# atoms), but a pharmacophore query is built from PERCEIVED CHEMISTRY, and
# Aromatic features come from exactly the ring perception that failed. A
# badly kekulized template silently loses or invents ring features, and the
# query looks perfectly reasonable either way. So the template's bond orders
# are checked against an authoritative reference before any feature is
# believed, and repaired from it when they disagree.

CIF_ORDER = {"sing": 1.0, "doub": 2.0, "trip": 3.0, "arom": 1.5}


def reference_from_cif(path, comp_id):
    """Build a reference molecule from an mmCIF chemical component.

    An mmCIF deposited with a structure carries `_chem_comp_atom` and
    `_chem_comp_bond` for every ligand in it, with explicit Kekule bond
    orders. That is the authority: it is what the depositor and the PDB
    agreed the molecule is, with no bond perception anywhere in the path.
    """
    from rdkit import Chem

    atoms, bonds = [], []
    headers, rows_of = [], None
    with open(path) as fh:
        for raw in fh:
            line = raw.rstrip("\n")
            s = line.strip()
            if s.startswith("_chem_comp_atom."):
                headers.append(s.split(".", 1)[1])
                rows_of = "atom"
                continue
            if s.startswith("_chem_comp_bond."):
                headers.append(s.split(".", 1)[1])
                rows_of = "bond"
                continue
            if rows_of and (s.startswith("_") or s in ("loop_", "#", "")):
                headers, rows_of = [], None
                continue
            if rows_of:
                parts = s.split()
                if len(parts) < len(headers):
                    continue
                rec = dict(zip(headers, parts))
                if rec.get("comp_id") != comp_id:
                    continue
                if rows_of == "atom":
                    atoms.append((rec.get("atom_id"),
                                  rec.get("type_symbol", "").capitalize()))
                else:
                    bonds.append((rec.get("atom_id_1"), rec.get("atom_id_2"),
                                  (rec.get("value_order") or "sing").lower()))

    if not atoms or not bonds:
        sys.exit(f"Error: no _chem_comp_atom/_chem_comp_bond rows for "
                 f"component {comp_id!r} in {path}. Component ids present "
                 "can be listed with: grep '^_chem_comp.id' -A 20 "
                 f"{path}")

    rw = Chem.RWMol()
    idx = {}
    for name, sym in atoms:
        if sym in ("", "D"):
            sym = "H"
        a = Chem.Atom(sym)
        a.SetNoImplicit(True)
        idx[name] = rw.AddAtom(a)
    for a1, a2, order in bonds:
        if a1 not in idx or a2 not in idx:
            continue
        bt = {1.0: Chem.BondType.SINGLE, 2.0: Chem.BondType.DOUBLE,
              3.0: Chem.BondType.TRIPLE,
              1.5: Chem.BondType.AROMATIC}[CIF_ORDER.get(order, 1.0)]
        rw.AddBond(idx[a1], idx[a2], bt)

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception as e:
        sys.exit(f"Error: the {comp_id} definition in {path} would not "
                 f"sanitize: {e}")
    return Chem.RemoveHs(mol)


def describe_mol(mol):
    """The handful of numbers that catch a bond-perception failure."""
    from rdkit import Chem
    from rdkit.Chem import rdMolDescriptors

    flat = Chem.RemoveHs(mol)
    ri = flat.GetRingInfo()
    arom_rings = sum(1 for r in ri.AtomRings()
                     if all(flat.GetAtomWithIdx(i).GetIsAromatic()
                            for i in r))
    return {
        "formula": rdMolDescriptors.CalcMolFormula(flat),
        "heavy_atoms": flat.GetNumHeavyAtoms(),
        "bonds": flat.GetNumBonds(),
        "rings": ri.NumRings(),
        "aromatic_rings": arom_rings,
        "aromatic_atoms": sum(1 for a in flat.GetAtoms()
                              if a.GetIsAromatic()),
        "smiles": Chem.MolToSmiles(flat),
        # Stereochemistry is deliberately excluded from the comparison. An
        # mmCIF chemical component carries chirality in its own fields, which
        # this reader does not read, while a 3D file gets stereo from
        # coordinates -- so the two legitimately differ there. Nothing about
        # a pharmacophore feature depends on it: what a kekulization failure
        # corrupts is the bond-order graph, and that is what is compared.
        "graph_smiles": Chem.MolToSmiles(flat, isomericSmiles=False),
        # Charges and H counts cleared too: this is the bare heavy-atom
        # skeleton with its bond orders. A template that differs from the
        # reference only in protonation state matches here but not above,
        # which is exactly the distinction that has to be drawn -- see
        # verify_and_repair.
        "skeleton": skeleton_smiles(flat),
        "formal_charge": Chem.GetFormalCharge(flat),
    }


def skeleton_smiles(mol):
    """Canonical SMILES of the heavy-atom graph, ignoring charge, H and stereo.

    Valence checking is skipped on purpose: with charges zeroed and hydrogen
    counts dropped, many atoms are left formally under-valent, and that is
    fine for comparing connectivity and bond orders, which is all this is
    for.
    """
    from rdkit import Chem

    rw = Chem.RWMol(mol)
    for atom in rw.GetAtoms():
        atom.SetFormalCharge(0)
        atom.SetNumExplicitHs(0)
        atom.SetNoImplicit(True)
        atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
    bare = rw.GetMol()
    try:
        Chem.SanitizeMol(bare,
                         sanitizeOps=Chem.SANITIZE_ALL ^ Chem.SANITIZE_PROPERTIES)
    except Exception:
        return None
    return Chem.MolToSmiles(bare, isomericSmiles=False)


def charge_summary(mol):
    """[(atom index, symbol, charge)] for every charged heavy atom."""
    from rdkit import Chem

    flat = Chem.RemoveHs(mol)
    return [(a.GetIdx(), a.GetSymbol(), a.GetFormalCharge())
            for a in flat.GetAtoms() if a.GetFormalCharge() != 0]


def verify_and_repair(mol, ref, label="template"):
    """Check `mol`'s perceived chemistry against `ref`; repair if it can.

    Returns (mol_to_use, report_lines, ok). `ok` is False when the two
    disagree in a way that bond-order transfer could not fix, which means
    every feature downstream is suspect.
    """
    from rdkit import Chem
    from rdkit.Chem import AllChem

    lines, ok = [], True
    got, want = describe_mol(mol), describe_mol(ref)

    lines.append(f"reference: {want['formula']}, {want['heavy_atoms']} heavy "
                 f"atoms, {want['bonds']} bonds, {want['aromatic_rings']} "
                 f"aromatic ring(s)")
    lines.append(f"{label}:  {got['formula']}, {got['heavy_atoms']} heavy "
                 f"atoms, {got['bonds']} bonds, {got['aromatic_rings']} "
                 f"aromatic ring(s)")

    if got["graph_smiles"] == want["graph_smiles"]:
        lines.append("MATCH: the perceived bond-order graph is identical to "
                     "the reference (stereochemistry is not compared; see "
                     "describe_mol). Aromatic ring features can be trusted.")
        return mol, lines, True

    # Protonation state is the one difference that must NOT be treated as an
    # error, and must NOT be "repaired" towards the reference. LIT-PCBA's
    # 1xp1_ligand.mol2 carries the pyrrolidine nitrogen as [NH+], which the
    # mmCIF component has as neutral N. The charged form is the chemically
    # right one at physiological pH, and it is the form the query needs:
    # pharmit's own ligand SMARTS make PositiveIon `[+,+2,+3,+4]` (plus
    # amidine/guanidine/imidazole) and HydrogenDonor `[#7!H0...]`, so a
    # NEUTRAL tertiary amine matches neither and the nitrogen gets no feature
    # at all. For the ESR1 antagonist motif that would throw away the point
    # the whole query rests on. So: same skeleton, different charge -> note
    # it, keep the molecule exactly as it came.
    if (got["skeleton"] is not None
            and got["skeleton"] == want["skeleton"]
            and got["formal_charge"] != want["formal_charge"]):
        lines.append(f"PROTONATION DIFFERS, skeleton identical: template "
                     f"charge {got['formal_charge']:+d}, reference "
                     f"{want['formal_charge']:+d}.")
        for idx, sym, chg in charge_summary(mol):
            lines.append(f"  template atom {idx} ({sym}) {chg:+d}")
        lines.append("Keeping the template as it came. The charged form is "
                     "correct at physiological pH, and it is the form the "
                     "query needs: pharmit's PositiveIon SMARTS is "
                     "[+,+2,+3,+4] and its HydrogenDonor is [#7!H0...], so a "
                     "neutral tertiary amine gets NEITHER feature. Do not "
                     "neutralize this towards the reference.")
        return mol, lines, True

    for key in ("formula", "heavy_atoms", "bonds", "aromatic_rings",
                "aromatic_atoms"):
        if got[key] != want[key]:
            lines.append(f"  MISMATCH {key}: {got[key]} != {want[key]}")

    # Connectivity right, bond orders wrong is the kekulization failure mode,
    # and it is repairable: take the reference's bond orders and keep the
    # crystal coordinates.
    try:
        fixed = AllChem.AssignBondOrdersFromTemplate(ref, Chem.RemoveHs(mol))
    except Exception as e:
        msg = str(e)
        lines.append(f"REPAIR FAILED ({type(e).__name__}): {msg}")
        if "matching" in msg.lower() or "substructure" in msg.lower():
            lines.append("The heavy-atom connectivity disagrees with the "
                         "reference, so this is not a kekulization problem: "
                         "it is the wrong molecule, or atoms are missing. Do "
                         "NOT build a query from this file.")
        else:
            lines.append("The file could not be made into a valid molecule "
                         "at all -- a kekulization or valence failure, which "
                         "is what the obabel mol2 warning predicts.")
            lines.append("Fix the file rather than the query: regenerate the "
                         "ligand from the reference and keep the crystal "
                         "coordinates, e.g. write the mol2 out as SDF with "
                         "obabel and pass that, or take the component's own "
                         "coordinates from the mmCIF. Then re-run this "
                         "check; it must say MATCH or REPAIRED.")
        return mol, lines, False

    after = describe_mol(fixed)
    if after["graph_smiles"] == want["graph_smiles"]:
        lines.append("REPAIRED: bond orders transferred from the reference; "
                     "coordinates untouched. Features below come from the "
                     "repaired molecule.")
        if after["aromatic_rings"] != got["aromatic_rings"]:
            lines.append(f"  aromatic rings {got['aromatic_rings']} -> "
                         f"{after['aromatic_rings']}: the original file "
                         "would have given the wrong ring features.")
        return fixed, lines, True

    lines.append("REPAIR INCOMPLETE: bond orders transferred but the result "
                 "still differs from the reference.")
    lines.append(f"  got:  {after['graph_smiles']}")
    lines.append(f"  want: {want['graph_smiles']}")
    return fixed, lines, False


def load_reference(args):
    """Build the reference molecule from whichever source was given."""
    from rdkit import Chem

    if args.reference_cif:
        if not args.reference_comp:
            sys.exit("Error: --reference-cif needs --reference-comp "
                     "(the ligand's 3-letter component id, e.g. AIH)")
        if not args.reference_cif.is_file():
            sys.exit(f"Error: not found: {args.reference_cif}")
        return reference_from_cif(args.reference_cif, args.reference_comp)
    if args.reference_smiles:
        ref = Chem.MolFromSmiles(args.reference_smiles)
        if ref is None:
            sys.exit(f"Error: unparsable --reference-smiles: "
                     f"{args.reference_smiles!r}")
        return ref
    return None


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

    # Verify the perceived chemistry BEFORE detecting any feature. Aromatic
    # features come from ring perception, which is what a kekulization
    # failure breaks, so a query built from an unverified mol2 can be wrong
    # in a way nothing downstream would reveal.
    ref = load_reference(args)
    if ref is None:
        if not args.no_reference:
            sys.exit(
                "Error: no bond-order reference given.\n"
                "LIT-PCBA's mol2 files make obabel warn 'Failed to kekulize "
                "aromatic bonds', and\naromatic query features come from "
                "exactly that perception. Pass one of:\n"
                "  --reference-cif data/ESR1/1XP1.cif --reference-comp AIH\n"
                "  --reference-smiles '<SMILES>'\n"
                "or --no-reference to proceed unchecked (not for a query "
                "that goes in the write-up).")
        print("WARNING: no bond-order reference. If this template came from "
              "a mol2, its\naromatic ring features may be wrong and nothing "
              "below will show it.\n")
    else:
        lig, report, ok = verify_and_repair(lig, ref, label="template")
        print("--- bond-order check ---")
        for line in report:
            print(line)
        print()
        if not ok:
            sys.exit("Stopping: the template's perceived chemistry does not "
                     "match the reference, so no feature below would be "
                     "trustworthy.")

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

    # Pre-compute pharmit's own atom assignments once per feature type.
    pharmit_sets = {t: pharmit_atoms(lig, t) for t in PHARMIT_SMARTS}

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
        ptype = FAMILY_TO_PHARMIT.get(fam, fam)
        # Would pharmit assign this type to these atoms? "-" where its
        # definition is not comparable per-atom (Hydrophobic).
        pset = pharmit_sets.get(ptype)
        if pset is None:
            agrees = "-"
        else:
            agrees = int(bool(set(feat.GetAtomIds()) & pset))
        rows.append({
            "point": i,
            "rdkit_family": fam,
            "pharmit_type": ptype,
            "pharmit_agrees": agrees,
            "pharmit_radius": PHARMIT_SMARTS.get(ptype, ("", ))[0] or "",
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
    disputed = [r for r in rows if r["pharmit_agrees"] == 0]
    if disputed:
        print(f"  {len(disputed)} feature(s) RDKit assigns that pharmit's own "
              "SMARTS do NOT:")
        for r in disputed:
            print(f"    point {r['point']}: {r['rdkit_family']} on atom(s) "
                  f"{r['atom_ids']} -> pharmit assigns no {r['pharmit_type']}")
        print("  Do not put those in the query: pharmit is what runs the "
              "screen, and it\n  would not place a feature there. "
              "(pharmit_agrees = '-' means its definition\n  is not "
              "comparable per atom, which is only Hydrophobic.)")

    print("\nA query of every feature here will match almost nothing: it is "
          "the whole ligand.\nPick a small set (3-5 points is the usual "
          "working range) and record WHY in\ndocs/PHARMACOPHORE.md before you "
          "look at any enrichment number.\nThe pharmit_radius column is "
          "pharmit's default tolerance for each type.")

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


# ------------------------------------------------------------------ analogs

def read_id_smiles(path, id_col=None, smiles_col=None):
    """[(id, smiles)] from a delimited table with a header."""
    with open(path, newline="") as fh:
        sample = fh.readline()
    delim = "\t" if "\t" in sample else ("," if "," in sample else None)
    with open(path, newline="") as fh:
        reader = (csv.DictReader(fh, delimiter=delim) if delim
                  else csv.DictReader(fh, delimiter=" ",
                                      skipinitialspace=True))
        header = reader.fieldnames or []
        low = {h.lower(): h for h in header}

        def pick(override, aliases, what):
            if override:
                if override not in header:
                    sys.exit(f"Error: {path} has no column {override!r} "
                             f"(has {header})")
                return override
            for al in aliases:
                if al in low:
                    return low[al]
            sys.exit(f"Error: cannot find the {what} column in {path}: "
                     f"{header}")

        i_id = pick(id_col, ("sid", "ligand_id", "id", "name", "cid"), "id")
        i_smi = pick(smiles_col, ("smiles", "canonical_smiles"), "SMILES")
        rows = []
        for row in reader:
            sid = (row.get(i_id) or "").strip()
            smi = (row.get(i_smi) or "").strip()
            if sid and smi:
                rows.append((sid, smi))
    return rows


def cmd_analogs(args):
    """How close is the template ligand to the actives it will be judged on?

    A pharmacophore built from one template gets a free pass on any active
    that is a near-analog of that template: the query was drawn around that
    molecule, so matching its close relatives is not evidence the method
    generalises. This quantifies the exposure (nearest-active Tanimoto) and
    lists the actives the evaluation should be able to exclude.

    Docking has the same exposure through its receptor template, so the
    exclusion belongs to every method's coverage metric, not just the
    pharmacophore's.
    """
    from rdkit import Chem, RDLogger, DataStructs
    from rdkit.Chem import rdFingerprintGenerator
    RDLogger.DisableLog("rdApp.*")

    # The analog definition is pre-registered, and it lives in features.py.
    # Importing it rather than restating it is deliberate: this tool and
    # stage 7 drifted apart once already (r=2/2048 at Tc 0.6 here against
    # ECFP2-4096 at Tc 0.85 there), and two copies of a threshold is how
    # that happens. If features.py is not importable, the run stops instead
    # of quietly falling back to a number of my own.
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    try:
        import features
    except ImportError as e:
        sys.exit(f"Error: cannot import src/features.py, which holds the "
                 f"pre-registered analog definition: {e}")
    radius = args.radius if args.radius is not None else features.ANALOG_RADIUS
    nbits = args.fp_size if args.fp_size is not None else features.ANALOG_NBITS
    threshold = (args.threshold if args.threshold is not None
                 else features.ANALOG_TC)
    sensitivity = getattr(features, "ANALOG_TC_SENSITIVITY", None)
    prereg = (radius == features.ANALOG_RADIUS
              and nbits == features.ANALOG_NBITS
              and threshold == features.ANALOG_TC)

    if bool(args.ligand) == bool(args.template_smiles):
        sys.exit("Error: give exactly one of --ligand or --template-smiles")

    if args.template_smiles:
        tmpl = Chem.MolFromSmiles(args.template_smiles)
        if tmpl is None:
            sys.exit(f"Error: unparsable --template-smiles: "
                     f"{args.template_smiles!r}")
        tmpl_id = args.template_id or "template"
    else:
        if not args.ligand.is_file():
            sys.exit(f"Error: not found: {args.ligand}")
        raw = load_mol(args.ligand)
        ref = load_reference(args)
        if ref is None:
            if not args.no_reference:
                sys.exit(
                    "Error: no bond-order reference given. A mis-kekulized "
                    "template changes its\nfingerprint, so every Tanimoto "
                    "below would be wrong. Pass one of:\n"
                    "  --reference-cif data/ESR1/1XP1.cif "
                    "--reference-comp AIH\n"
                    "  --reference-smiles '<SMILES>'\n"
                    "or --no-reference to proceed unchecked.")
            print("WARNING: no bond-order reference; the template's "
                  "fingerprint is unverified.\n")
        else:
            raw, report, ok = verify_and_repair(raw, ref, label="template")
            print("--- bond-order check ---")
            for line in report:
                print(line)
            print()
            if not ok:
                sys.exit("Stopping: the template's perceived chemistry does "
                         "not match the reference, so its fingerprint would "
                         "be wrong.")
        # A fingerprint needs a sanitized molecule, unlike the coordinates
        # the `features` subcommand gets away with.
        tmpl = Chem.MolFromSmiles(Chem.MolToSmiles(raw))
        if tmpl is None:
            sys.exit(f"Error: could not get a sanitized molecule out of "
                     f"{args.ligand}. Pass --template-smiles instead; the "
                     "LIT-PCBA mol2 files carry Sybyl types RDKit rejects.")
        tmpl_id = (args.template_id
                   or (raw.GetProp("_Name").strip()
                       if raw.HasProp("_Name") and raw.GetProp("_Name").strip()
                       else args.ligand.stem))

    tmpl_smiles = Chem.MolToSmiles(tmpl)

    if not args.actives.is_file():
        sys.exit(f"Error: not found: {args.actives}")
    actives = read_id_smiles(args.actives, args.id_col, args.smiles_col)
    if not actives:
        sys.exit(f"Error: no rows in {args.actives}")

    gen = rdFingerprintGenerator.GetMorganGenerator(radius=radius,
                                                    fpSize=nbits)
    tfp = gen.GetFingerprint(tmpl)

    rows, unparsable = [], 0
    for sid, smi in actives:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            unparsable += 1
            continue
        tan = DataStructs.TanimotoSimilarity(tfp, gen.GetFingerprint(mol))
        rows.append((sid, smi, tan))

    if not rows:
        sys.exit("Error: no parsable actives")

    rows.sort(key=lambda r: -r[2])
    flagged = [r for r in rows if r[2] >= threshold]
    tans = [r[2] for r in rows]
    n = len(tans)
    median = (tans[n // 2] if n % 2 else 0.5 * (tans[n // 2 - 1]
                                                + tans[n // 2]))

    print(f"template: {tmpl_id}")
    print(f"  SMILES: {tmpl_smiles}")
    print(f"actives:  {n} parsable"
          + (f" ({unparsable} unparsable, skipped)" if unparsable else ""))
    kind = "ECFP2" if radius == 1 else f"ECFP{2 * radius}"
    print(f"fingerprint: {kind} (Morgan radius {radius}), {nbits} bits"
          + ("  [pre-registered]" if prereg
             else "  [NOT the pre-registered definition]"))
    print()
    print(f"nearest-active Tanimoto: {rows[0][2]:.3f}  ({rows[0][0]})")
    print(f"median:                  {median:.3f}")
    print(f"actives at Tanimoto >= {threshold}: {len(flagged)} "
          f"({len(flagged) / n:.1%})")
    if sensitivity is not None and sensitivity != threshold:
        n_sens = sum(1 for r in rows if r[2] >= sensitivity)
        print(f"actives at Tanimoto >= {sensitivity} (sensitivity line): "
              f"{n_sens} ({n_sens / n:.1%})")
    print()
    print("top 10 nearest actives:")
    for sid, _, tan in rows[:10]:
        mark = " <- analog" if tan >= threshold else ""
        print(f"  {tan:.3f}  {sid}{mark}")
    if not prereg:
        print(f"\nWARNING: this is not the pre-registered analog definition "
              f"(features.py fixes {features.ANALOG_RADIUS}/"
              f"{features.ANALOG_NBITS} at Tc >= {features.ANALOG_TC}). "
              "Stage 7 computes the exclusion itself from those constants, so "
              "a hand-set fingerprint here is exploratory only and must not "
              "be reported as the exclusion.")

    if rows[0][2] >= 0.95:
        print("\nWARNING: the nearest active is essentially the template "
              "itself. That active must be excluded from every method's "
              "coverage metric, not only the pharmacophore's -- the docking "
              "receptor was built around the same molecule.")
    elif not flagged:
        print(f"\nNo active reaches {threshold}: the template is not a "
              "member of the active series, so template-analog exclusion "
              "changes nothing here. Worth stating in the write-up, since it "
              "makes the pharmacophore result harder rather than easier.")

    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with open(args.output, "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["ligand_id", "tanimoto_to_template", "is_analog",
                        "template_id", "template_smiles", "fingerprint",
                        "threshold", "smiles"])
            fp_desc = f"morgan_r{radius}_{nbits}"
            for sid, smi, tan in rows:
                w.writerow([sid, f"{tan:.4f}", int(tan >= threshold),
                            tmpl_id, tmpl_smiles, fp_desc, threshold, smi])
        print(f"\nWrote {args.output}")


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
     "analogs": cmd_analogs,
     "prune": cmd_prune}[args.cmd](args)


if __name__ == "__main__":
    main()
