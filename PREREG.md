# Pre-registration: stratified enrichment analysis

Status: **DRAFT — not yet locked.** Confirm or change the lists below, then
commit this file together with `src/features.py` and the output of
`src/7stratify.py --dump-prereg`. That commit is the pre-registration. After
it, do not change `features.py`, and do not look at any stratified result
before it exists.

Written 2026-12-06, before any LIT-PCBA data was downloaded, so nothing here
can have been chosen with results in view.

## Primary analysis (not stratified)

Fixed in advance:

- **Metrics**: ROC AUC, EF at 0.5%, 1% and 5%, BEDROC with α = 20.
- **Primary metric for the headline comparison**: EF 1%. AUC is reported for
  every method but is not the primary metric — it weights the whole list,
  and a screen only ever buys the top of it.
- **Uncertainty**: stratified bootstrap, 2000 replicates, seed 61453,
  95% percentile intervals. Actives and inactives are resampled separately so
  the baseline hit rate is held fixed.
- **Method comparison**: paired bootstrap on the same ligands, reporting the
  difference in each metric with a 95% interval. A difference counts as real
  only if its interval excludes zero. No p-values.
- **Baseline method for all differences**: Vina (`minimizedAffinity`).
- **Methods**: `vina`, `cnnscore`, `cnnaffinity`, `cnn_vs`, the pharmacophore
  screen alone, and pharmacophore-prefilter-then-dock for each of the four.
- **Per-ligand score**: the best pose's value for that score, taken
  independently per score. (So the Vina row and the CNNscore row may come
  from different poses of the same ligand. That is what a prospective screen
  ranking by one score would do.)
- **Ligands with no pose**: ranked last, not dropped. `--failed drop` is a
  sensitivity check only, and if the two disagree, both get reported.
- **Ties**: every metric is tie-aware and reports the expectation over
  orderings within a tie block, so an unranked pharmacophore hit list is
  scored honestly rather than by whatever order the file happened to be in.

## Stratification features

Nine features, fixed. Bins are right-open. Absolute edges are written out;
quantile edges are terciles **of the active set only**, computed before any
metric is evaluated.

| Feature | Edge rule | Bins |
|---|---|---|
| `formal_charge` | absolute | < 0, neutral, > 0 |
| `hbd` | absolute | 0–1, 2–3, ≥ 4 |
| `hba` | absolute | 0–3, 4–6, ≥ 7 |
| `rot_bonds` | absolute | 0–3, 4–6, ≥ 7 |
| `aromatic_rings` | absolute | 0–1, 2, ≥ 3 |
| `heavy_atoms` | active terciles | 3 bins |
| `clogp` (Crippen) | active terciles | 3 bins |
| `tpsa` | active terciles | 3 bins |
| `scaffold_cluster` | Bemis–Murcko scaffold, Morgan r=2/2048, Butina at Tanimoto distance 0.4 | clusters with ≥ 20 actives, rest pooled as `scaffold_other` |

Rules that go with them:

- A bin is analysed only with **≥ 20 actives and ≥ 20 inactives**. Bins below
  that are merged with the neighbour to their right (left, for the last bin);
  if the merged bin still falls short, the feature is reported as underpowered
  and no metric is computed for it.
- **Stratum definition**: a bin's actives are compared against *that bin's
  inactives*, with the ranking recomputed inside the stratum. This preserves
  LIT-PCBA's property matching. Comparing a bin's actives against the whole
  inactive pool would let any property shared by the bin's actives and its
  inactives masquerade as enrichment.
- **Scaffold clusters are the one stated exception**: inactives are not
  clustered, because LIT-PCBA inactives are property-matched but share no
  scaffold series with the actives, so assigning them to an active's cluster
  would invent a grouping. Each cluster is compared against the full inactive
  pool. Because every metric is normalised by the stratum's own baseline hit
  rate, clusters remain comparable to each other.
- **This analysis is exploratory**, and is labelled as such in the write-up.
  Point estimates with bootstrap CIs, no hypothesis tests. With 9 features ×
  ~3 bins × 4 methods, any test would need a multiplicity correction that
  ~100–300 actives cannot support. A bin is called interesting only when its
  interval does not overlap the all-ligand interval for the same method.
- **Expectation on record**: because LIT-PCBA actives and inactives are
  property-matched, the property features (`hbd`, `hba`, `clogp`, `tpsa`,
  `heavy_atoms`, `rot_bonds`) are expected to show *little* dependence. If a
  large effect appears there, the first hypothesis is a leak in the matching
  or in the subsampling, not chemistry. `formal_charge` and
  `scaffold_cluster` are the two where a real effect is plausible.

## Things deliberately NOT pre-registered

Because they are not analysis choices: the targets finally used, the inactive
subsample size, the receptor template, the docking box, GNINA exhaustiveness,
and the pharmacophore definition. Each of those is decided on
method-development grounds and recorded with the run, not with the statistics.

## Open, needs a decision before locking

1. **Is EF 1% the right primary metric** given ~100 actives for ESR1_ant?
   At 100 actives in a 10k library, the 1% cut is 100 ligands and EF 1% is
   capped at 100 — fine. At 300 actives in a 10k library the cap is ~33. Both
   workable; just stating the ceiling matters, and the code prints it.
2. **BEDROC α = 20** is the literature default (80% of the weight in the top
   8%). With a 10k library that is the top 800 ligands, which is far more than
   anyone would buy. α = 100 (top ~1.6%) may match the real use better. Pick
   one now; reporting both post hoc defeats the point.
3. **`cnn_vs`** (CNNscore × CNNaffinity) is in the code because GNINA emits
   it. The project question names three scores. Keep it as a fourth method or
   drop it?
4. **Pharmacophore score column**: if pharmit gives a usable per-hit score
   (RMSD to the query), the screen is ranked and gets AUC/BEDROC too.
   Otherwise it is a set and only recall / precision / EF_screen are defined.
   Which it will be is unknown until the screen runs.
