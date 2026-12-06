# The pharmacophore screening stage

How the pharmacophore arm of the benchmark is built, what was decided and
why, and every point where I guessed. Written 2026-12-06, before any
LIT-PCBA data was downloaded and before any enrichment number existed.

Scripts: `src/pharm_library.py`, `src/pharm_query.py`, `src/pharm_hits.py`,
`src/pharm_conformers.py`. Jobs: `sbatch/pharm_conformers.sbatch`,
`sbatch/pharm_screen.sbatch`.

---

## 1. Decision: hosted pharmit, not a local build

**Do not build `pharmitserver` from source.** Its README wants apt packages
(`liblemon-dev`, `libann-dev`, `bmagic`, `libcgicc-dev`, `libboost-all-dev`,
`fcgi2`) plus OpenBabel and smina built from source, against a CMake setup
that expects an Ubuntu layout. On a cluster with no root that is days of
work, with a real chance of never linking, and it is not the project.

The hosted server at <https://pharmit.csb.pitt.edu> takes **user-uploaded
libraries**, which is the fact that makes this cheap. From its help page:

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

So: **susu needs a free pharmit account** (one private database), and the
screen is driven through the web UI. That is manual, which is the cost of
this choice. Provenance is recovered by committing three files per target:
the uploaded library's `manifest.json` (with its sha256), the saved session
JSON (the query), and the downloaded hits SDF.

### Fallback: align-it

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
         ├── P1   pharm_library.py                  -> library.smi.gz
         │          upload as a PRIVATE pharmit library
         │
         ├── P1b  pharm_conformers.py               -> *_confs.sdf
         │          (align-it path only)
         │
         ├── P2   pharm_query.py features            -> features.csv
         │          choose query points; build them in pharmit's UI;
         │          Save session -> data/pharm/<TARGET>/query.json
         │        pharm_query.py describe query.json  (records what was run)
         │
         ├── P2b  pharm_screen.sbatch                -> *_alignit_scores.tab
         │          (align-it path only)
         │
         └── P3   pharm_hits.py                      -> out/pharm_hits_<TARGET>.csv
                    │
                    └── 6evaluate.py --pharm ...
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

Two substantive points that follow:

**The template must be the LIT-PCBA-supplied structure, not 1XP1.** The
redock sanity check used 1XP1 and passed at 0.73 Å, which establishes that
the docking setup works — it does not establish that 1XP1 is the right
conformation for `ESR1_ant`. A pharmacophore query is far less forgiving
about this than docking is: it is a set of fixed points in the receptor's
frame, and an agonist-bound helix-12 conformation gives a genuinely different
query from an antagonist-bound one. The query and the docking box must come
from the *same* structure, or the two arms are not measuring the same site
and the comparison is meaningless. LIT-PCBA ships a protein and co-crystal
ligand per target (`litpcba.py` already records them as `structure_files`);
use those.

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

## 5. Everything I guessed

Each of these is marked in the code at the place it matters.

1. **The SD property pharmit writes the query RMSD into.** Undocumented.
   `pharm_hits.py --list-props` prints the properties on the first record of
   the downloaded SDF; pass the right one to `--rmsd-prop`. If there is none,
   `--rank-from-order` uses file order, which is a valid ranking *only* if
   the results were sorted by RMSD before saving.
2. **The pharmit session JSON schema.** `pharm_query.py describe` assumes a
   top-level `points` list whose entries have `name`, `x`, `y`, `z`, `radius`
   and `enabled`. It reads defensively, prints any key it does not recognise,
   and tells you what the top-level keys actually were if the guess is wrong.
3. **Whether pharmit's hit names survive the round trip.** The library is
   uploaded as `<SMILES>\t<sid>`, so hits should come back titled with the
   LIT-PCBA SID. `pharm_hits.py --labels` checks every returned id against
   the screening set and warns if any is unknown; `--id-regex` strips a
   suffix if pharmit appends a conformer index.
4. **The `.phar` per-line column layout** beyond `CODE x y z`. Not verifiable
   from any source I could read. `pharm_query.py prune` therefore never
   writes a line it did not read: let align-it generate the reference
   `.phar` from the template ligand (`align-it --reference lig.sdf
   --pharmacophore ref.phar`), then prune whole lines out of it.
5. **The align-it binary name and whether the bioconda build runs on the
   cluster's glibc.** `pharm_screen.sbatch` fails with an explicit message
   rather than guessing; set `SMH_ALIGNIT` to the path.
6. **Conformers per molecule for the align-it path.** 20, pruned at 0.5 Å
   RMS, is a working default, not a measured one. Run the `--limit 100`
   timing job before committing to an array.
7. **How big the private pharmit database gets.** 10k ligands at pharmit's
   own conformer settings against a 1,000,000 conformer cap should fit with
   room, but the cap is per account and shared across targets. Check the
   number pharmit reports after the first upload before uploading a second
   target.

## 6. One wiring change still needed

`sbatch/6evaluate.sbatch` line 67 is a TODO: it passes `--pharm` but not
`--pharm-score-col`, so a ranked hits file would be evaluated as an unranked
set. The fix is to read the score column off the hits CSV header
(`rmsd`/`order_rank` → direction `lower`, `tanimoto` → `higher`, absent →
unranked) instead of hardcoding one. I have not applied it, because it edits
an existing pipeline stage and susu may be restructuring the pipeline.
