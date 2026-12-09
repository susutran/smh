# The pharmacophore screening stage

How the pharmacophore arm of the benchmark is built, what was decided and
why, and every point where I guessed. Written 2026-12-06, before any
LIT-PCBA data was downloaded and before any enrichment number existed.

Scripts: `src/pharm_library.py`, `src/pharm_query.py`, `src/pharm_hits.py`,
`src/pharm_conformers.py`, `src/pharm_match.py`. Jobs:
`sbatch/pharm_conformers.sbatch`, `sbatch/pharm_match.sbatch`,
`sbatch/pharm_screen.sbatch`.

**REVISED 2026-12-07: the screen no longer runs pharmit.** Section 1 is kept
as the record of a decision that turned out not to work. Read **section 9**
for what actually runs.

---

## 1. Decision: run pharmit locally from the author's container

**Revised 2026-12-06, after susu asked whether pharmit could be set up the
way GNINA is.** It can, and that is now the primary path. An earlier version
of this document recommended the hosted server on the grounds that a source
build was impractical; the source build is indeed impractical, but a source
build was never necessary.

`dkoes/pharmit:latest` exists on Docker Hub (986 pulls), pushed by pharmit's
author. I pulled it and checked its contents:

- a linked binary at `/root/pharmit-code/src/Release/pharmitserver`, 83 MB,
  ELF 64-bit x86-64, not stripped;
- every shared library it needs is inside the image — boost 1.54,
  `libopenbabel.so.4`, `libjsoncpp.so.0`, `libann.so.0`, `libfcgi.so.0`,
  `libcgicc.so.5`, `libtcmalloc_minimal.so.4`;
- the full pharmit source tree, which is how several questions below got
  answered instead of guessed.

So `containers/pharmit.def` is three lines of substance: bootstrap from that
image, symlink the binary onto `PATH`. Same shape as `gnina.sif`, built with
`apptainer build --ignore-fakeroot-command`, no root and nothing compiled.

**The caveat, which is real:** the image was pushed 2016-03-10 on an Ubuntu
14.04 base. The binary runs because it is self-contained, but it is a decade
older than the hosted server. Build the database and search it with the same
binary and the two are consistent; do not mix a hit list from the container
with one from the hosted server and call them the same method. `%post` is a
symlink and nothing else on purpose — 14.04's apt repositories are gone, so
any `apt-get` in the recipe would fail the build.

### The hosted server, now the fallback

Still worth knowing, and still the faster way to *build* a query
interactively. <https://pharmit.csb.pitt.edu> takes **user-uploaded
libraries**. From its help page:

- library formats: SMILES or SDF, upload capped at 200 MB (gzip it);
- a **SMILES** library has its conformers generated server side — so the
  local conformer stage is not needed on this path;
- an SDF library is used *as given*, so it would need conformers from us;
- **guest accounts cannot create private databases** and public ones are
  capped at 10,000 conformers, which is far too small. A free account gets
  one private database of up to 1,000,000 conformers;
- a query built from a ligand **plus** a receptor is filtered by pharmit to
  the features that actually contact the protein;
- results carry an **RMSD to the query** per hit and are sortable by it, and
  "Save" downloads one SDF of all returned structures.

Using it as the screen needs a free account (guests get no private database)
and is driven by hand through the UI. With the container working, **no
account is needed**: the only reason to open the site is to build the query
interactively against the template complex and save the session JSON, and
even that can be skipped if the query is written by hand, since the JSON
schema is now known (section 5).

### Second fallback: align-it

`align-it` (the Silicos-it Pharao tool) is on bioconda, so
`conda create -n alignit -c conda-forge -c bioconda align_it` installs it
into `$HOME` with no root. It is a different method — Gaussian overlap of
pharmacophore point sets, scored by Tanimoto, not feature matching inside
tolerance spheres — so it is not a stand-in for pharmit's numbers. It is
useful for two things: a scripted, rerunnable screen if pharmit's UI becomes
the bottleneck, and a second pharmacophore method, which makes "the
pharmacophore arm did X" a claim about pharmacophores rather than about one
program. It needs a multi-conformer library, hence
`src/pharm_conformers.py`.

Everything downstream of the screen is shared: both paths end at
`src/pharm_hits.py`, which writes the one file `6evaluate.py` reads.

---

## 2. The pipeline

```
litpcba.py prepare
   └── data/litpcba/prepared/<TARGET>/screen.smi   (sid, SMILES, label)
         │
         ├── P1   pharm_conformers.py               -> *_confs.sdf
         │          REQUIRED. pharmit's dbcreate does not generate
         │          conformers; it reads the ones in the SDF.
         │
         ├── P2   pharm_query.py features            -> features.csv
         │          choose the query points on interaction grounds;
         │          build them in pharmit's UI, Save session
         │          -> data/pharm/<TARGET>/query.json
         │        pharm_query.py describe query.json  (records what was run)
         │
         ├── P3   pharmit_dbcreate.sbatch            -> out/pharm/db_<TARGET>/
         │        pharmit_dbsearch.sbatch            -> *_pharmit_hits.sdf
         │
         └── P4   pharm_hits.py                      -> out/pharm_hits_<TARGET>.csv
                    │
                    └── 6evaluate.py --pharm ...

fallback paths, same P1 conformers and the same P4 adapter:
   hosted pharmit   pharm_library.py -> library.smi.gz -> upload, screen in
                    the UI, download the hits SDF
   align-it         pharm_screen.sbatch -> *_alignit_scores.tab
```

`6evaluate.sbatch` already looks for `out/pharm_hits_<TARGET>.csv`, so P3's
output lands exactly where the evaluation stage expects it.

---

## 3. How the output joins the `scores.csv` contract

`6evaluate.py --pharm` wants a CSV with a `ligand_id` column and, optionally,
one column to rank by. `pharm_hits.py` writes exactly that, **one row per
ligand** (not per pose or conformer — a screen returns many orientations of
the same molecule, and the molecule's score is its best one).

| path | score column | direction |
|---|---|---|
| pharmit, RMSD property found | `rmsd` | lower is better |
| pharmit, no RMSD property, results saved in RMSD order | `order_rank` | lower |
| align-it | `tanimoto` | higher |
| bare id list | none | unranked set |

This resolves **PREREG.md open item 4** by observation rather than by a
choice made after seeing results: if a score is there, the screen is ranked
and gets AUC/EF/BEDROC like any other method; if it is not, `6evaluate.py`
reports only recall / precision / EF_screen and the faked metrics are simply
absent.

One thing to be explicit about in the write-up: a pharmacophore ranking is
not a ranking of the library. It is *hits ranked by match quality, then every
non-hit tied at the bottom*. `6evaluate.py` does this correctly — missing
scores go to a floor below the worst hit, and every metric is tie-aware — but
it means the pharmacophore AUC is dominated by how many actives are in the
hit set, not by their order within it. EF 1% (the pre-registered primary
metric) is the comparison that survives this; AUC for the pharmacophore arm
should be read as a courtesy number.

The prefilter arm needs no extra docking. `enrich.prefilter_rank` masks the
existing docking scores by the hit set, so `pharm+vina`, `pharm+cnnscore` and
the rest come out of the files we already have.

---

## 4. Decision: how the query is defined

**One query per target, built from the same structure the docking box was
built on, before any enrichment number is looked at.**

**Decided by susu, 2026-12-06: one co-crystal ligand, fixed up front.** Not a
consensus over several antagonist structures, and not revised after a first
screen. So the four-step rule below is now binding, and if the query is ever
changed the write-up reports both versions and which came first.

The second clause matters more than it looks. PREREG.md deliberately leaves
the pharmacophore definition unregistered, on the grounds that it is a
method-development choice. That is defensible, but it leaves the
pharmacophore arm with one continuous free parameter — which features, which
radii — that can be turned until the enrichment looks like whatever we want.
If the query is chosen after seeing EF, the pharmacophore result is
unfalsifiable and the honest write-up has to say so. So the rule is:

1. Run `pharm_query.py features` on the template complex. It lists every
   RDKit pharmacophore feature of the bound ligand with its distance to the
   nearest receptor heavy atom and to the nearest receptor N/O/S.
2. Pick the query points from that table on **interaction** grounds — the
   features making the contacts the medicinal chemistry of the target is
   known for — and write the choice and the reason into this file.
3. Build those points in pharmit's UI, save the session JSON into
   `data/pharm/<TARGET>/query.json`, commit it, and run
   `pharm_query.py describe` on it so the committed query is human-readable.
4. Screen once. If the query is later changed, the write-up reports both the
   original and the revision, and says which came first.

**The template's bond orders are verified before any feature is believed.**
Converting LIT-PCBA's ESR1_ant mol2 files, obabel warns *"Failed to kekulize
aromatic bonds in MOL2 file"*. That warning is harmless for the docking box,
which is coordinates only, and for the receptor, since GNINA types its own
atoms. It lands squarely on the pharmacophore, because Aromatic features come
from exactly the ring perception that failed, and a template with lost or
invented aromatic rings yields a query that looks entirely reasonable.

So `pharm_query.py features` and `analogs` **refuse to run without a
bond-order reference** (`--no-reference` overrides and says so on every
line of output). The reference of choice is the structure's own mmCIF: a
deposited mmCIF carries `_chem_comp_atom` and `_chem_comp_bond` with explicit
Kekulé bond orders for every ligand in it, which is authority with no bond
perception anywhere in the path, and `data/ESR1/1XP1.cif` is already in the
repo.

```
src/pharm_query.py features --ligand <template>_ligand.mol2 \
    --reference-cif data/ESR1/1XP1.cif --reference-comp AIH \
    --receptor <template>_protein.mol2
```

It compares formula, heavy atoms, bonds, aromatic rings, aromatic atoms and
the canonical bond-order graph; stereochemistry is deliberately excluded,
since a 3D file gets stereo from coordinates while the CIF carries it in
fields this reader does not read, and no pharmacophore feature depends on it.
On a mismatch it tries `AssignBondOrdersFromTemplate`, which transfers the
reference's bond orders and keeps the crystal coordinates — the exact repair
for a kekulization failure — and reports if the aromatic ring count changed.
If that cannot be made to agree, the run stops instead of emitting features.

**Checked for 1XP1/AIH, 2026-12-06:** `data/ESR1/AIH_native.sdf` matches the
`AIH` component in `data/ESR1/1XP1.cif` exactly — C28H31NO4S, 34 heavy
atoms, 38 bonds, 3 aromatic rings, 18 aromatic bonds, consistent with the
CIF's own name, 2,3-dihydro-1,4-benzoxathiin-6-ol with a 4-hydroxyphenyl and
a dimethylpyrrolidinyl-ethoxyphenyl. So that file is sound. Two caveats: it
was produced by obabel from `1XP1_receptor_ligand.pdb`, and a PDB file has no
bond orders at all, so it was a *lucky* perception rather than a safe one —
which is the argument for keeping the check. And it is **not** the file the
query will use: that is LIT-PCBA's own `1xp1_ligand.mol2`, which is a
different file and is still unchecked, because no LIT-PCBA data has been
downloaded. The check must be run on it, and it is wired to refuse rather
than to be forgotten.

**Protonation is a difference, not an error, and the charged form is the one
to keep.** LIT-PCBA's `1xp1_ligand.mol2` carries the pyrrolidine nitrogen as
`[NH+]`; the mmCIF component has it neutral. Same skeleton, same
stereochemistry. The check reports `PROTONATION DIFFERS, skeleton identical`,
names the charged atoms, and keeps the template exactly as it came — it does
**not** neutralize towards the reference, because that would be the wrong
molecule for this query.

Why it matters more than it looks, from pharmit's own `pharmarec.cpp`: its
ligand `PositiveIon` is `[+,+2,+3,+4]` (plus amidine, guanidine, imidazole)
and its `HydrogenDonor` requires `!H0`. A **neutral** tertiary amine
therefore matches *neither*, and pharmit places no feature at all on that
nitrogen. RDKit's `BaseFeatures.fdef` is looser and gives it both Donor and
PosIonizable. For the ESR1 antagonist motif, whose cationic side chain is
the point the pharmacophore rests on, building the query from the neutral
form would silently drop it.

**So the features table reports pharmit's verdict, not only RDKit's.**
`pharmit_agrees` is 0 where RDKit assigns a feature pharmit's own SMARTS do
not, and those points must stay out of the query — pharmit runs the screen.
`pharmit_radius` carries pharmit's default tolerance per type (Aromatic 1.1,
Donor 0.5, Acceptor 0.5, PositiveIon 0.75, NegativeIon 0.75, Hydrophobic
1.0). `-` means the definition is not comparable per atom, which is only
Hydrophobic: pharmit merges branched terminals and whole rings into single
points across 15 patterns.

Measured on the two forms of AIH, 2026-12-06:

| template | features | `pharmit_agrees = 0` |
|---|---|---|
| neutral (CIF / PDB-derived) | 20 | 2 — Donor and PosIonizable on the pyrrolidine N |
| protonated (as LIT-PCBA ships) | 33 | none |

**Decision: the query uses LIT-PCBA's protonated ligand as supplied, and
that nitrogen enters the query as a PositiveIon** (pharmit also makes it a
HydrogenDonor, which a query may use or not).

Two further substantive points:

**The template must be a LIT-PCBA-supplied structure, and the same one the
docking box was built on.** Corrected 2026-12-06: an earlier version of this
section implied 1XP1 was the wrong structure. It is not — the audit repo susu
found confirms 1XP1 is one of LIT-PCBA's own `ESR1_ant` templates and that
its ligand matches the corrected reference exactly. So 1XP1 is a legitimate
choice; it is simply one of several, and which one gets used has to be a
decision rather than an inheritance from the sanity check.

What still holds is the coupling. A pharmacophore query is far less forgiving
than docking about the structure it comes from: it is a set of fixed points
in the receptor's frame, and a different helix-12 conformation gives a
genuinely different query. The query and the docking box must come from the
*same* structure, or the two arms are not measuring the same site and the
comparison is meaningless. `litpcba.py` already records each target's
supplied structures as `structure_files`; pick one, record which, and use it
for both arms.

**The template's own analogs have to come out of the coverage metric.** A
query drawn around one molecule gets a free pass on that molecule's close
relatives: matching them is not evidence the method generalises. The docking
arm has exactly the same exposure, because its receptor was built around the
same co-crystal ligand, so the exclusion belongs to every method's coverage
metric and not only the pharmacophore's.

Stage 7 computes the exclusion itself, so one definition lives in one place.
`pharm_query.py analogs` is the cross-check and the reporting number: the
template's identity and SMILES, its nearest-active Tanimoto, and a CSV of
every active with `tanimoto_to_template`, an `is_analog` flag, and the
fingerprint and threshold used.

It imports the analog definition from `src/features.py` rather than
restating it — **ECFP2 (Morgan radius 1), 4096 bits, Tanimoto ≥ 0.85**, with
0.6 reported as the declared sensitivity line. That import is the fix for a
real mistake: this tool first shipped with its own copy of the numbers
(r=2/2048 at Tc 0.6, matching a Murcko+Butina scheme PREREG.md had already
dropped) and would have produced a different `is_analog` column from the one
the metric uses. Two copies of a threshold is how that happens. `--radius`,
`--fp-size` and `--threshold` still override, and then the output says in two
places that it is not the pre-registered definition.

Why 0.85 and not 0.6: arXiv 2507.21404 uses the two cuts for two different
jobs — Tc ≥ 0.6 for analog *leakage between* train and validation splits,
Tc ≥ 0.85 for analog *redundancy within* a set. This is intra-set
redundancy, so 0.85 is the matching definition.

**Expect the pharmacophore arm to lose, and say so in advance.** A query
derived from one co-crystal ligand encodes one binding mode of one chemotype.
LIT-PCBA actives are a diverse confirmatory-screen set, so most of them will
not satisfy it, and recall will be low while precision may be high. That is a
real and reportable result — "a single-structure pharmacophore buys you a
small, clean hit set; docking buys you a ranked whole library" — but only if
it is predicted beforehand rather than explained afterwards. The alternative
design, a consensus query over several known antagonist co-crystals, is a
different experiment; if we want it, it must be decided now, not after seeing
that one query did badly.

---

## 5. What the container settled, and what is still a guess

Pulling the image meant reading pharmit's own source, which turned three of
the original guesses into facts.

**Settled:**

1. **The SD property is `rmsd`** — or `sim` for a shape query, where *higher*
   is better. From `PharmerQuery.cpp`, `outputMols`:
   `const char* dataname = "rmsd"; if (params.isshape) dataname = "sim";`.
   `pharm_hits.py` detects both and sets the direction accordingly; getting
   that direction backwards would invert the entire screen, so it is a table
   in the code and a fixture test, not a flag.
2. **The bulk SDF is NOT sorted.** `outputMols` is commented "write out all
   results in sdf format - NOT sorted" and sorts by database location. So
   `--rank-from-order` is wrong for a local `dbsearch` run and is valid only
   for an SDF saved from the web UI with the sidebar sorted. It now warns.
3. **The session JSON schema** is a top-level `points` list whose entries
   carry `name` (the feature type), `x`, `y`, `z`, `radius`, `enabled`,
   `vector_on`, `svector`, `minsize`, `maxsize` — exactly what
   `pharm_query.py describe` assumed, confirmed in `pharmarec.cpp` around
   line 300. One oddity worth knowing: the optional/not-present handling
   reads `jpnt["required"]` after testing `isMember("requirement")`, so
   per-point requirement flags probably do not take effect in this build.
   Keep every query point required.
4. **`dbcreate` does not generate conformers.** It iterates
   `mol.NumConformers()` over the input SDF (`pharmerdb.cpp`). So
   `pharm_conformers.py` is on the primary path, not just the align-it
   fallback. `-reduceconfs` only trims; it never adds.

**Still guesses:**

5. **Whether hit names survive the round trip.** Conformers are written with
   the ligand id as the title, so hits should come back titled with the
   LIT-PCBA SID. `pharm_hits.py --labels` checks every returned id against
   the screening set and warns; `--id-regex` strips a suffix if one appears.
6. **The `.phar` per-line column layout** beyond `CODE x y z`. Not verifiable
   from any source I could read. `pharm_query.py prune` therefore never
   writes a line it did not read: let align-it generate the reference
   `.phar` from the template ligand (`align-it --reference lig.sdf
   --pharmacophore ref.phar`), then prune whole lines out of it.
7. **The align-it binary name and whether the bioconda build runs on the
   cluster's glibc.** `pharm_screen.sbatch` fails with an explicit message
   rather than guessing; set `SMH_ALIGNIT` to the path.
8. **Conformers per molecule.** 20, pruned at 0.5 Å RMS, is a working
   default, not a measured one. Run the `--limit 100` timing job before
   committing to an array — and note this number now drives both the database
   size and the screen cost.
9. **Whether a 2016 binary and today's hosted server agree.** Feature
   definitions may have drifted. Not a problem as long as one of them is used
   throughout, which is why the container is the primary path.

## 6. Wiring

`sbatch/6evaluate.sbatch` now reads the score column off the hits CSV header
(`rmsd`/`order_rank` → direction `lower`, `sim`/`tanimoto` → `higher`, a
single-column file → unranked set) instead of hardcoding one, so a ranked
hits file is no longer silently scored as a set. Applied at susu's go-ahead,
2026-12-06.

---

## 7. The ESR1_ant query, fixed 2026-12-06

Run on LIT-PCBA's own `1xp1_ligand.mol2`, the bond-order check passed:
`PROTONATION DIFFERS, skeleton identical`, charge +1 on the pyrrolidine N,
33 features, **none disputed** by pharmit's SMARTS. Full table in
`data/pharm/ESR1_ant/features.csv`.

Assigning the three polar features to subpockets (resolved against
`data/ESR1/AIH_native.sdf`, which shares the coordinates; the phenol fused to
the sulfur-containing ring is the benzoxathiin-6-ol, the other is the pendant
4-hydroxyphenyl):

| feature | coordinates | contact | subpocket |
|---|---|---|---|
| pyrrolidinium N⁺ | 32.600, −4.042, 20.300 | O at 2.70 Å | Asp351 — the antagonist salt bridge |
| benzoxathiin-6-ol O (A-ring phenol) | 25.010, −0.983, 26.658 | O at 2.72 Å | Glu353 carboxylate |
| 4-hydroxyphenyl O | 36.036, 2.308, 28.108 | N at 2.79 Å | His524 |

That is the textbook ER antagonist triad at textbook distances, which is
independent evidence that the template and its coordinates are sound.

**The query is three points:**

| # | pharmit type | x, y, z | radius |
|---|---|---|---|
| 1 | `PositiveIon` | 32.600, −4.042, 20.300 | 0.75 |
| 2 | `HydrogenDonor` | 25.010, −0.983, 26.658 | 0.50 |
| 3 | `Aromatic` | 27.530, −1.565, 27.631 | 1.10 |

Radii are pharmit's own defaults for those types. Inter-point distances:
1↔2 10.36 Å, 1↔3 9.25 Å, 2↔3 2.76 Å.

**Why these three, on interaction grounds, before any enrichment number:**

- The **PositiveIon** is the one feature that distinguishes an antagonist
  from an agonist. The cationic side chain reaching Asp351 is what displaces
  helix 12; `ESR1_ant` is an antagonist set, so this is the feature the label
  is about. Nothing else in the ligand carries that information.
- The **A-ring phenol donor** is the most conserved interaction in the
  receptor: every ER ligand from estradiol onward puts a phenol or equivalent
  on Glu353/Arg394. Omitting it would let the query match anything with a
  basic amine in roughly the right place.
- The **Aromatic** point holds the other two in register. Two points alone
  fix a distance but not a geometry, and a flexible amine-plus-hydroxyl chain
  would satisfy them in conformations that have nothing to do with the
  pocket. It is placed on the A-ring, not the other two rings, because the
  A-ring is the part of the scaffold that is conserved across ER chemotypes.

**Deliberately excluded**, and this is the substantive choice: the His524
phenol donor at 36.036, 2.308, 28.108. It is a real, well-formed contact at
2.79 Å, and adding it would make a four-point query that is more faithful to
*this* ligand. It is left out because it is faithful to this ligand rather
than to the class: it requires a second hydroxyl at a specific point, which
raloxifene has and tamoxifen and most of the diverse LIT-PCBA actives do not.
The three-point query is the SERM pharmacophore; the four-point query is
compound 15's pharmacophore.

Per the rule in section 4, this query is screened once. If it is later
revised, the write-up reports both and which came first.

---

## 8. Prior work this arm overlaps

Found 2026-12-06, after the stage was built. Both should be cited, and the
second changes how the result has to be framed.

- **Flynn et al., PharmacoForge, *Frontiers in Bioinformatics* 2025.** From
  the Koes group — pharmit's own authors — and it already does the
  pharmacophore-prefilter-then-GNINA-dock cascade. So `pharm+vina`,
  `pharm+cnnscore` and the rest are not a novel design; they are a
  reimplementation of a published one.
- **PharmacoNet, *Chemical Science* 2024.** Already compares pharmacophore
  screening against docking on LIT-PCBA, which is this project's primary
  comparison on this project's benchmark.

What this does *not* undermine: nothing here was a claim of novelty. The
project is a retrospective benchmark for a class, and the honest framing is
that it reproduces a published comparison on a published benchmark with a
pre-registered analysis — which is a legitimate thing to do and more than
most reimplementations bother with. The pre-registration, the
template-analog-excluded coverage metric, and the tie-aware treatment of an
unranked hit set are where this adds anything.

What it *does* undermine: any sentence of the form "we propose" or "we
introduce" about the cascade. Write it as a replication, name both papers in
the introduction, and compare the numbers to theirs if the targets overlap.
Being asked "isn't this PharmacoForge?" in a viva and having the citation
ready is a much better position than not having noticed.

---

## 9. REVISED 2026-12-07: the screen is `pharm_match.py`, not pharmit

### What happened

`pharmitserver -cmd dbcreate` aborts with SIGABRT (exit 134) and prints
nothing. Established by `containers/pharmit_smoke.sh` on cc-login1:

- It aborts on the full 5,580-record chunk **and** on a 5-molecule,
  78-line input, so the input data is not the cause.
- It aborts on the NFS repo filesystem **and** on node-local `/tmp`, so the
  filesystem is not the cause.
- The same binary, same invocation, prints its own usage error
  ("Need to specify location of database directory to be created") when
  `-dbdir` is omitted. So the binary runs, dynamic linking is fine, and
  argument parsing works.

That leaves the 2016 binary itself or the environment it runs in on a modern
kernel. Candidates never ruled out: host environment variables leaking into
the container, OpenBabel 2.3.2 plugin resolution, and
`libtcmalloc_minimal`'s interaction with a modern kernel's memory layout.

### The judgment call

Stopped. Chasing it further is a bet on a ten-year-old binary with no
upstream support, inside a 48-hour budget, with every alternative path
already written. One diagnostic command is left for susu to run if they want
the answer for the write-up (section 9.4), but nothing depends on it.

### 9.1 What `pharm_match.py` is

An independent implementation of a pharmit-style pharmacophore search, in
RDKit, running in the `prep.sif` that already works. It reads the same
pharmit-format query JSON and writes the same `ligand_id,rmsd` CSV, so
`pharm_hits.py` and `6evaluate.py` are unchanged.

It reimplements, using pharmit's own published definitions:

- **features** are the SMARTS matches from pharmit's `pharmarec.cpp`,
  already transcribed verbatim in `pharm_query.py`'s `PHARMIT_SMARTS`, each
  positioned at the centroid of its matched atoms;
- **acceptance** is pharmit's criterion, not a global RMSD cutoff: a
  molecule matches when some assignment of its features to the query points,
  one per point and of that point's type, can be rigidly superposed so that
  **every** matched feature lands inside its own query point's tolerance
  radius (Aromatic 1.1, Donor/Acceptor 0.5, ion 0.75 A);
- **the score** is the RMSD of that superposition, lower better, the same
  quantity pharmit writes into its `rmsd` SD property;
- **conformers** are searched independently and each molecule keeps its best,
  so the stage still depends on `pharm_conformers.py`.

The search is exhaustive over feature tuples with an exact distance-geometry
prefilter (`|d_ij(mol) - d_ij(query)| <= r_i + r_j`, which can never reject a
tuple that would have passed). For a 3-point query that is not an
approximation: three non-collinear points determine the superposition, so
there is nothing to search beyond the choice of tuple. No heuristic, no
random restarts, no optimiser. Superposition is Kabsch with the reflection
corrected, so an enantiomer cannot match by mirroring.

### 9.2 What it does NOT have, and the cost

- **It is not pharmit, and the write-up must not call it pharmit.** The
  honest sentence is: "an independent implementation of a pharmit-style
  three-point pharmacophore search, using pharmit's published feature
  definitions and tolerance radii". Citing pharmit for the definitions is
  correct; citing it for the software is not.
- No triplet-index database. That is pharmit's speed optimisation, not a
  difference in result, and it does not matter here: the ESR1_ant library
  (~3,900 ligands x 20 conformers) screens in under a minute.
- No feature direction vectors. Irrelevant for this query, which sets
  `vector_on: 0` on every point, but the script warns loudly if a query ever
  turns one on.
- No shape constraints and no exclusion spheres. Neither is in our query.
- `Hydrophobic` query points are refused. pharmit merges rings and branched
  terminals into single points across fifteen patterns, and a point placed on
  one of those would not mean the same thing here. Our query has none.
- Numbers from this and numbers from pharmit's hosted server must never be
  pooled.

### 9.3 Controls, all passing (`src/tests/test_pharm_match.py`)

Run with `python3 src/tests/test_pharm_match.py`. No cluster needed.

1. **Tautology check.** The template ligand in its crystal coordinates
   matches its own query at **0.0001 A**. Weak, but a broken matcher fails it.
2. **Positive control, the real one.** Raloxifene (**0.13 A**) and
   4-hydroxytamoxifen (**0.23 A**), both generated from SMILES with no
   knowledge of the crystal frame, match. These are known ER antagonists
   carrying the same cation/phenol/aryl triad, so this is evidence the
   matcher finds the motif rather than the template file.
3. **Negative control.** Benzene, a phenol-ether with no cation, and two
   molecules whose features are held too close together are all rejected.

**WITHDRAWN 2026-12-08 -- do not write this up.** This paragraph used to say
that `Oc1ccc(cc1)CCOCC[NH+]1CCCC1`, written as a negative control, matched at
**0.70 A** and correctly so, since its chain reaches 10.4 A; and that a
three-point query is therefore a motif rather than a shape, which put the
arm's precision ceiling on the query and not the implementation. The real
pharmit binary was run on this same query on 2026-12-08 and **rejects that
molecule**. The 0.70 A match came from superposing by unweighted RMSD; under
pharmit's 1/r^2-weighted objective no placement puts all three features
inside their own radii. See section 9.4. The precision-ceiling prediction of
section 4 may well be right, but this measurement does not support it, and
the molecule is back in `NEGATIVE`.

### 9.3b pharm_match validated against the real pharmit binary

The superposition objective was corrected on 2026-12-08 after the real
pharmit binary was made to run (section 9.4). On the same query and the same
library, patched `pharm_match.py` agrees with pharmit to **2e-4 A on every
molecule tested, hits and misses alike**: raloxifene 0.1484 against 0.1483,
4-hydroxytamoxifen 0.2423 against 0.2421, and the same rejections. The
before-and-after table, and the fidelity audit against the 2016 source that
ships inside the image, are in the project files as `PHARMIT_FIX.md`.
`--unweighted-superposition` reproduces the pre-2026-12-08 behaviour exactly.
The write-up may cite this agreement. It must still not pool the two hit
lists, and the method is still described as an independent implementation.

### 9.4 SOLVED 2026-12-08: the abort is pharmit's own `abort()`

The SIGABRT is not the kernel, not the filesystem, not the data and not
apptainer. It is a deliberate guard in pharmit. Resolved by running the
binary against its own 2014 loader in a cloud container, reproducing the
abort on a five-molecule file, and resolving the crash address:

```
addr2line -fipe pharmitserver 0x567027
_ZN22PharmerDatabaseCreator16addMolToDatabaseERN9OpenBabel5OBMolElRKSs
    at /root/pharmit-code/src/Release/../pharmerdb.cpp:439
```

`pharmerdb.cpp`, `PharmerDatabaseCreator::addMolToDatabase`:

```cpp
unsigned nc = mol.NumConformers();
mol.AddHydrogens();
...
if (mol.NumConformers() != (int) nc)
{
    //there was a bug in openbabel that blew away conformers when adding
    //hydrogens, make sure we're using afixed version
    abort();
}
```

The image ships OpenBabel 2.3.2 from Ubuntu 14.04, which has that bug, so
`dbcreate` aborts on **any input with more than one conformer per record**,
silently, by design. The author built against a patched OpenBabel.

**The fix is data prep, not debugging: give pharmit one conformer per
record.** For a real multi-conformer screen, flatten the library with
`src/pharm_flatten.py` so every conformer is its own record under a unique
`sid|cNN` name, and group on the part before the `|` afterwards. Verified end
to end in the container: `dbcreate` on 1,046 conformers in 23 s single
threaded, `dbsearch` in 0.01 s, hits carrying the usual `<rmsd>` property.
Paste-ready cluster commands, with a stop condition, are in the project files
as `PHARMIT_FIX.md`.

Two cautions. `dbcreate` still requires the dbdir **not** to exist. And a
flattened database loses pharmit's grouping of conformers under one molecule,
so its `NumResults` counts orientations of conformers, not ligands.

### 9.5 Wiring

```
pharm_conformers.py  ->  out/pharm/<T>_confs_*.sdf
pharm_match.py       ->  out/pharm_hits_<T>.csv   (ligand_id,rmsd)
6evaluate.sbatch     ->  reads the header, picks direction `lower`
```

`sbatch/6evaluate.sbatch` already recognises an `rmsd` column, so nothing
downstream changes. `pharm_hits.py` is still the right tool if the hosted
pharmit server is ever used instead; it is not needed on this path, because
`pharm_match.py` writes the contract directly.

---

## PKM2 query (fixed 2026-12-09, BEFORE any PKM2 screen was run)

**This target is EXPLORATORY and outside `PREREG.md`.** It was chosen after the
ESR1_ant and MAPK1 results were known. Nothing here is pre-registered; it is recorded
in advance so that the query cannot be revised after seeing an enrichment number.

### Template

**4G1N, co-crystal ligand NZT**
(`O=C(c1ccc(NS(=O)(=O)c2cccc3cccnc23)cc1)N1CCN(c2cnccn2)CC1`), a quinoline-8-sulfonamide
anilide with a pyrazinyl-piperazine amide. Chosen by susu on documented grounds — the
structure the literature treats as this LIT-PCBA target's reference — and **fixed before
any similarity number was computed.** `3gqy`/DZG was only the alphabetical default
`litpcba_receptor.sh` falls back to and was not chosen on the basis of any result.

Bond orders were repaired from the SMILES reference before feature perception
(C24H22N6O3S, 34 heavy atoms, 38 bonds, 4 aromatic rings on both sides; coordinates
untouched). This matters because obabel reports "Failed to kekulize aromatic bonds" on
LIT-PCBA's MOL2, and aromatic-feature perception is exactly what that would corrupt.

### Selection rule, stated as a rule rather than a judgement

> Take every pharmit-assignable hydrogen-bond feature whose nearest receptor N/O/S is
> within 3.5 A, plus one Aromatic ring: the most buried ring that does not already carry
> a selected feature and is not the scaffold linker.

Applied to `out/pharm/PKM2_features.csv` that yields exactly four points:

| point | type | atom role | x, y, z | nearest polar | radius |
|---|---|---|---|---|---|
| 1  | HydrogenDonor    | sulfonamide N-H       | 1.986, -16.538, 48.225 | 2.71 A to O | 0.5 |
| 3  | HydrogenAcceptor | sulfonyl oxygen       | -0.573, -16.965, 48.359 | 2.41 A to N | 0.5 |
| 8  | HydrogenAcceptor | quinoline ring N      | 2.636, -17.587, 45.386 | 3.30 A to O | 0.5 |
| 11 | Aromatic         | quinoline benzo ring  | 0.253, -16.647, 44.477 | 4.08 A (contact) | 1.1 |

Radii are pharmit's defaults for each type, unscaled.

### Why each rejected feature was rejected

- **point 2 (Donor, atom 8): HARD EXCLUSION.** RDKit assigns it; pharmit's own SMARTS do
  not, and pharmit's definitions are what the screen implements.
- **points 6, 7, 9 (pyrazine ring and its two N):** no receptor contact at all (4.8 to
  8.4 A). This is the solubilising tail pointing at solvent. Features there would encode
  formulation chemistry, not recognition.
- **point 5 (amide carbonyl O):** contacts the receptor at 3.37 A but its nearest polar
  partner is 4.06 A away, so it is not making a hydrogen bond. It would have been the
  single best point for *spreading* the query geometrically (8.97 A from point 11) and was
  rejected anyway, because spreading the query is not an interaction argument.
- **point 4 (the second sulfonyl oxygen):** redundant with point 3. Both oxygens of one
  sulfonyl; constraining both over-determines the sulfonamide's rotation.
- **point 10 (quinoline pyridine ring):** its centroid lies on the same ring as the
  already-selected quinoline N (point 8).
- **point 12 (central phenyl):** the scaffold linker. Its position mainly encodes
  molecular length, and this project's principal finding is that scoring is confounded
  with molecular size, so length is the last thing to build into a query.
- **points 13-17 (hydrophobes and lumped hydrophobes):** each sits on an aromatic ring
  already represented, or on a ring excluded above.

### Two limitations, recorded now

1. **The contact column is ONE-SIDED.** LIT-PCBA's `4g1n_protein.mol2` contains a single
   518-residue protomer, and PKM2's activator site lies at the A-A' subunit interface, so
   every feature pointing toward the absent partner chain reads as solvent-exposed when it
   is not. All nine PKM2 structures LIT-PCBA distributes are single protomers
   (513-520 residues). The query is points on the ligand, so the screen itself is
   unaffected; only this selection step is.
   **No docking score should ever be computed in this box.**
2. **This query is spatially COMPACT and should therefore be permissive.** Maximum
   pairwise distance 4.42 A, against 10.4 A for the ESR1_ant query. That is a property of
   the molecule — PKM2's buried half is small and all its hydrogen bonding is around the
   sulfonamide — not a choice. **Prediction recorded in advance: a higher raw hit rate
   than ESR1_ant's 19 of 3,916.** The question to ask of the result is whether actives are
   enriched among the hits, not whether the hit list is short.

### Pre-specified variant, so it is not a later discretionary choice

If a sensitivity run is wanted, the one to run is **the same query with point 8 disabled**
(three points: donor, sulfonyl acceptor, aromatic), which is the closest analogue of the
ESR1_ant query's shape. Any other variant is a new query and must be reported as one.
