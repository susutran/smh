# Pre-registration: motif-enrichment analysis

Status: **LOCKED 2026-12-06** by susu, except for item 1 under "Still open"
below, which depends on what pharmit returns and cannot bias anything.
Commit this file together with `src/features.py` and the output of
`src/7stratify.py --dump-prereg`. That commit is the pre-registration. After
it, do not change `features.py`, and do not look at any stratified result
before it exists.

Written 2026-12-06, before any LIT-PCBA data was downloaded, so nothing here
can have been chosen with results in view.

## Primary analysis (not stratified)

Fixed in advance:

- **Metrics**: ROC AUC, EF at 0.5%, 1% and 5%, BEDROC with **α = 100**.
- **Primary metric for the headline comparison**: **BEDROC (α = 100)**, which
  concentrates ~80% of its weight in the top ~1.6% of the list. Chosen over
  EF 1% because its value does not depend on the active/inactive ratio, so it
  is comparable across targets with very different active counts.
- **Reported alongside, not as the headline**: EF at 0.5%, 1% and 5%, always
  printed next to the ceiling that the target's active ratio imposes (EF 1% is
  capped near 100 for ESR1_ant and near 33 for MAPK1 at 10k inactives, so the
  raw numbers are not comparable between targets). AUC is reported for every
  method but weights the whole list, and a screen only ever buys the top.
- **Uncertainty**: stratified bootstrap, 2000 replicates, seed 61453,
  95% percentile intervals. Actives and inactives are resampled separately so
  the baseline hit rate is held fixed.
- **Method comparison**: paired bootstrap on the same ligands, reporting the
  difference in each metric with a 95% interval. A difference counts as real
  only if its interval excludes zero. No p-values.
- **Baseline method for all differences**: Vina (`minimizedAffinity`).
- **Methods in the headline comparison**: `vina`, `cnnscore`, `cnnaffinity`,
  the pharmacophore screen alone, and pharmacophore-prefilter-then-dock for
  each of the three.
- **`cnn_vs` (CNNscore × CNNaffinity) is secondary.** It is still computed and
  still appears in every output table, but it is out of the headline
  comparison: the project question names three scores, and a product of two of
  them is a fourth thing that would otherwise invite reading whichever of the
  four looked best. It gets one sentence in the write-up, not a column in the
  main figure.
- **Per-ligand score**: the best pose's value for that score, taken
  independently per score. (So the Vina row and the CNNscore row may come
  from different poses of the same ligand. That is what a prospective screen
  ranking by one score would do.) This is not an optimisation to be collapsed
  later: gnina orders poses by CNNscore, so pose 1 is routinely not the best
  Vina pose.
- **Vina's score is unbounded in both directions.** `minimizedAffinity` is a
  Vina-style energy after local minimization, so a clashing pose scores
  positive (+11 to +33 in the ESR1_ant redock). Lower is better; no part of
  the evaluation assumes a negative-only range. Score orientation is a plain
  negation, and the SD property names are confirmed from a real gnina v1.3.1
  run rather than assumed.
- **Ligands with no pose**: ranked last, not dropped. `--failed drop` is a
  sensitivity check only, and if the two disagree, both get reported.
- **Ties**: every metric is tie-aware and reports the expectation over
  orderings within a tie block, so an unranked pharmacophore hit list is
  scored honestly rather than by whatever order the file happened to be in.

## Primary result: do the methods find chemically relevant motifs?

The headline is **scaffold coverage**: how many distinct active scaffold
series each method pulls into its top 1%, against the total number of series
among the actives and against the most a perfect ranking could reach at that
cut. EF cannot see the difference between forty actives from one series and
twenty from six; for this question the second is the better answer, and the
fixture contains two methods with identical EF 1% and coverage 0.2 vs 1.0.

Reported with it, one stratum per scaffold cluster: BEDROC (α = 100) and
EF 1% with bootstrap CIs.

Alongside it, **a regression, not bins** (stage 8). Every active gets u, the
fraction of inactives it outranks. By the Mann-Whitney identity mean(u) is
exactly the AUC, so u decomposes the metric already being reported. We
regress u on the ligand's chemical features across all actives at once, and a
coefficient is read in AUC units per 1 SD of the feature. Bootstrap over
actives, 2000 replicates, 95% percentile intervals, no p-values.

Why not bins for these: ~102 actives split three ways is ~34 a bin, anything
under 20 actives gets dropped, the cut points (cLogP terciles) are not
chemical boundaries, and a bin can only show a step where the question is a
trend. The regression uses every active. (susu, 2026-12-06.)

## Stratification features

Two tiers, fixed. Bins are right-open. Absolute edges are written out;
quantile edges are terciles **of the active set only**, computed before any
metric is evaluated.

**BINNED (stage 7) — one feature, because there the grouping *is* the question:**

| Feature | Rule |
|---|---|
| `scaffold_cluster` | Bemis–Murcko scaffold, Morgan r=2/2048, Butina at Tanimoto distance 0.4; clusters with ≥ 20 actives, rest pooled as `scaffold_other` |

**REGRESSED (stage 8) — predictors of the per-active AUC contribution:**

| Feature | Rule |
|---|---|
| `pharm_features` | how many of the pharmacophore query's feature families (Donor / Acceptor / Aromatic / Hydrophobe / PosIonizable / NegIonizable) a ligand can present at all — a 2D necessary condition, not a 3D match; entered as a count |
| `target_motif` | the target's literature recognition motif as SMARTS, declared in `features.TARGET_MOTIFS` before any data was downloaded. ESR1_ant: phenol + basic amine, phenol alone, basic amine alone, none. Entered as dummies with the largest bin as the reference level. **Reviewed and confirmed by susu, 2026-12-06 — frozen.** |
| `formal_charge` | motif-adjacent for ESR1 antagonists, where the basic side chain is part of the recognition element |

and the bulk properties, which are a falsification check rather than a result:

`hbd`, `hba`, `rot_bonds`, `aromatic_rings`, `heavy_atoms`, `clogp`
(Crippen), `tpsa`.

LIT-PCBA property-matches its actives and inactives, so these are expected to
show **little** dependence. A large effect in a SECONDARY feature is evidence
of a leak in that matching or in our subsampling, not evidence of chemistry.
That is the whole reason they are still computed.

Rules that go with them:

- A scaffold cluster is analysed only with **≥ 20 actives**; thinner clusters
  are pooled into `scaffold_other`. If fewer than two clusters survive, the
  coverage result is reported as weak rather than as a finding.
- In the regression: a feature that is constant across the actives is dropped
  and named. If the design matrix is rank-deficient, the joint fit is **not
  identified** and is not reported at all — only the univariate column. The
  condition number is printed so collinear joint coefficients can be
  distrusted on sight.
- Motif dummies need ≥ 5 actives in a level; thinner levels are not entered.
- **Stratum definition**: a bin's actives are compared against *that bin's
  inactives*, with the ranking recomputed inside the stratum. This preserves
  LIT-PCBA's property matching. Comparing a bin's actives against the whole
  inactive pool would let any property shared by the bin's actives and its
  inactives masquerade as enrichment.
- **Scaffold clusters**: inactives are not
  clustered, because LIT-PCBA inactives are property-matched but share no
  scaffold series with the actives, so assigning them to an active's cluster
  would invent a grouping. Each cluster is compared against the full inactive
  pool. Because every metric is normalised by the stratum's own baseline hit
  rate, clusters remain comparable to each other.
- **This analysis is exploratory**, and is labelled as such in the write-up.
  Point estimates with bootstrap CIs, no hypothesis tests. With 11 features ×
  ~3 bins × up to 8 methods, any test would need a multiplicity correction
  that ~100 actives cannot support. A bin is called interesting only when its
  interval does not overlap the all-ligand interval for the same method. The
  coverage comparison is the one result stated as a finding.
- **Expectation on record**: with ~102 actives for ESR1_ant, few scaffold
  clusters will clear 20 actives — possibly only two. If so, the coverage
  result is weak, and that is a property of the target's active count, not a
  finding about any method. Saying so now stops it from being reported later
  as though it were a result.

## Dataset redundancy (added 2026-12-06, after arXiv 2507.21404)

The redundancy paper's train/validation leakage findings do not apply here --
we use the full active and inactive sets and never the authors' split -- but
three things do, and one threatens the headline.

**Fixed now:**

- **Exact-duplicate removal.** Done upstream: `litpcba.py prepare` collapses
  duplicate canonical SMILES within each class, keeps the lowest id by string
  sort, and writes every dropped id with its survivor to
  `dropped_duplicates.tsv`, with the counts and the rule in `manifest.json`
  (data thread, commit 6f83882). Duplicate actives are perfectly correlated
  and inflate EF at small cuts. Stage 5 will warn if duplicates survive into
  the scores table anyway.

  The paper's intra-set redundancy counts (15 actives, 2,945 inactives) are
  for its *training* split and are cited here only as motivation. Our own
  counts come from the inventory when it runs; no data is downloaded yet.
- **Every claim is relative, on one identical ligand set.** No comparison to
  published absolute EF or AUC values for LIT-PCBA, by anyone, including the
  LIT-PCBA authors. Our numbers answer "which of these methods did better on
  this exact set", and nothing else.
- **Cluster-corrected EF, reported beside the raw EF.** One hit counted per
  cluster:
  `EF_cluster = (clusters_found_in_cut / k) / (clusters_total / n)`
  where k is the cut size. This is the same quantity as the scaffold-coverage
  headline, expressed in EF units, so the two sections report one measure and
  not two.
- **Template-analog-cluster-excluded coverage.** The pharmacophore query is
  built from the co-crystal template ligand, so if the actives include a
  redundant analog series around that template, the query is being scored on a
  set tilted in its favour.

  Rule, fixed now rather than after seeing the numbers: a cluster is a
  *template-analog cluster* if it contains at least one active with
  ECFP2-4096 Tc >= 0.85 to the template ligand. Coverage is reported twice,
  always: over all clusters, and with every template-analog cluster removed.
  The output names the excluded clusters, the template's nearest active and
  that Tc.

  This is deliberately not "the template's own cluster". The template need not
  be in the actives set at all -- it is the co-crystal ligand -- so cluster
  membership may be undefined, and a tilted series is a set of analogs of the
  template rather than one molecule. If no cluster qualifies, the excluded
  number equals the raw number and the output says so explicitly; that is an
  outcome, not a missing result.

  The excluded number is what any pharmacophore-vs-docking claim rests on.

  **Noted, because it cuts both ways:** the receptor is the co-crystal
  structure of that same template ligand, so docking is tilted toward
  template-like actives too, through an induced-fit pocket rather than through
  a query. Excluding template-analog clusters therefore removes a shared
  advantage, not just the pharmacophore's. It also shrinks an already small
  cluster set, and with ~102 actives it may leave too few clusters to compare.
  If that happens, the honest report is that the comparison cannot be made on
  this target, not a number computed on one surviving cluster.

- **Structures carrying both labels are dropped**, before docking, from both
  classes, with their ids written to `<scores>.both_class.txt`
  (`5collect.py --both-class drop`, the default). In LIT-PCBA the same compound
  can come out of different assay records with opposite outcomes, so the label
  is contradictory rather than informative. Keeping it as active rewards a
  method for ranking it high; keeping it as inactive punishes the same
  behaviour. Either choice injects an arbitrary direction into every metric,
  and for ESR1_ant 8 such structures are ~9% of the 88 unique actives --
  easily enough to move EF at a 1% cut. Dropping is the only option that picks
  no direction. `--both-class active` and `--both-class inactive` exist for a
  sensitivity check; if they disagree with the headline, both get reported.

**Final prepared counts, 2026-12-06** (canonical RDKit matching, subsample
seed 20261206, ambiguous labels dropped from both classes; raw figures match
the published values exactly):

| target | raw actives | -dupes | -ambiguous | **usable actives** | inactives used | from unique |
|---|---|---|---|---|---|---|
| ESR1_ant | 102 | -14 | -8 | **80** | **3,836** (all) | 3,844 |
| MAPK1 | 308 | -0 | -6 | **302** | **10,000** (subsampled) | 61,688 |

ESR1_ant needs no subsampling at all -- its whole inactive set fits under the
10,000 cap -- so for that target the subsample seed is not even in play, which
is one arbitrary choice fewer.

The audit paper's Table 1 gives 88 actives for ESR1_ant and 308 for MAPK1,
matching our pre-ambiguity *unique* active counts exactly. Its inactive counts
(3,820 and 61,567) do not match ours (3,844 and 61,688), and we do not know
what accounts for the gap -- canonical and raw-string matching agree exactly
here, so canonicalization does not explain it. Cite our own manifest numbers
and state the active-count agreement; leave the inactive discrepancy as
unexplained rather than guessing.

**EF ceilings, and why BEDROC is still the headline.** The cut size is
`ceil(0.01 * n)`, which is what the code does, so with these counts ESR1_ant's
1% cut is **40** of 3,916 ligands and EF 1% is capped at **49.0**; MAPK1's is
**104** of 10,302 against 302 actives, capped at **34.1**. Those are 1.4x apart,
not the ~3x an earlier draft of this document claimed, so the
"not comparable across targets" argument for BEDROC is weaker than stated and
is corrected here.

The stronger argument, which stands: at a 40-ligand cut each single active
crossing the boundary moves EF 1% by **1.22** units out of a 49.0 ceiling. EF
1% on ESR1_ant is an integer count of 0-40 actives wearing a decimal, and a
metric that can take only forty-one values is a poor instrument for a
comparison between eight methods. On MAPK1 the same step is 0.33 of 34.1, so
this is an ESR1_ant problem specifically -- and ESR1_ant is the chosen target. BEDROC (α = 100) reads the whole early part of the
ranking instead of one arbitrary cut.

**Every EF number is reported beside its own target's ceiling**, which
`6evaluate.py` already prints. The active-to-inactive ratio differs between
targets -- 1:48 for ESR1_ant, 1:33 for MAPK1 -- because ESR1_ant has fewer
inactives than the cap. We are deliberately **not** equalizing it: matching
MAPK1 to 1:48 would mean ~14,500 inactives and 45% more docking, and the
project's question is the comparison between methods *within* a target, where
the ratio cancels. The consequence, stated rather than hidden: a cross-target
EF comparison is not like-for-like and no claim will rest on one.

**Template-analog result for ESR1_ant, 2026-12-06: a null.** The 1xp1 template
(raloxifene-like, kept in its physiological +1 form) has a nearest-active ECFP2
Tanimoto of 0.286 and a median of 0.123. **Zero** actives reach 0.85, and zero
reach the 0.6 sensitivity line. So no cluster qualifies as template-analog, the
exclusion changes nothing on this target, and corrected coverage equals raw
coverage. Stage 7 reports that in the headline block rather than printing two
identical columns.

Two things follow, and both are recorded here **before** any screening result
exists:

- **This makes the pharmacophore arm harder, not easier.** The query is built
  from a chemotype that is absent from the active set, so low recall is the
  expected outcome and is not evidence that pharmacophore screening does not
  work. If the pharmacophore arm underperforms docking on this target, the
  first explanation is the template, not the method.
- **The null is 2D only.** It rules out an analog confound as ECFP2 measures
  it. It does not establish that no active resembles the template in shape or
  in pharmacophoric arrangement -- and the docking receptor is still the pocket
  conformation that this template induced. So the claim is "no 2D analog
  confound", not "no template confound". A shape-level check would need 3D
  overlays we are not doing.

The same check must be run for MAPK1 if that target is added: a null on one
target implies nothing about the other.

**Stated as a limitation, not fixed:**

- With ~102 actives, few clusters clear 20 actives, possibly two. Coverage over
  two clusters takes three values. That is a weak instrument and is reported as
  such; it is not evidence of equivalence between methods.
- The paper concludes LIT-PCBA "does not measure a model's ability to recover
  novel chemotypes". Our headline is a chemotype-recovery measure, so the
  framing is deliberately narrower: **which method recovers more of the
  chemotypes present in this set.** Never that any method recovers novel
  chemotypes.

**Clustering threshold, settled 2026-12-06.** ECFP2-4096 Tc >= 0.85 is the
headline, with Tc >= 0.6 reported as a sensitivity line, and both are declared
here rather than chosen later. The paper uses two thresholds for two different
things: Tc >= 0.6 for analog *leakage* between its train and validation splits
(the 323 ALDH1 pairs), and Tc >= 0.85 or MCS >= 0.9 for analog *redundancy
within* a set. We are correcting intra-set redundancy among the actives, so
0.85 is the matching definition; 0.6 would merge genuinely distinct series and
understate chemotype coverage. (I had mis-attributed 0.6 to the redundancy
analysis; corrected by the data thread.)

Scaffold coverage in the code currently clusters Bemis-Murcko scaffolds with
Butina at Tanimoto distance 0.4, which is a third definition. It will be moved
onto the ECFP2-4096 Tc >= 0.85 clustering so that coverage, the
cluster-corrected EF and the redundancy correction all count the same series.

## Compute cost as a reported result (added 2026-12-07)

susu's original goal was cutting compute and making the pipeline accessible,
so cost is reported beside every enrichment number rather than mentioned in
prose. Definitions are fixed here, before any score is seen, because "cost per
active" can be made to say almost anything if the denominator is chosen
afterwards.

**Fixed experimental budget first.** Cost is always reported *at a fixed number
of compounds carried forward*, B, never optimised over B. Pre-registered
budgets: **B = 40** (ESR1_ant's 1% cut) and **B = 100**. Without this, a method
that returns one active for one second of compute looks infinitely efficient.

For each method and each B:

- `actives_at_B` -- actives in the top B of that method's ranking
- `series_at_B` -- distinct analog clusters among them (the coverage numerator)
- `gpu_seconds`, `cpu_seconds` -- compute to produce that ranking
- **`gpu_s_per_active` = gpu_seconds / actives_at_B**
- **`gpu_s_per_series` = gpu_seconds / series_at_B**

**GPU-seconds and CPU-seconds are never added together.** They are different
resources at different prices and availability, and summing them would hide
the whole point: the pharmacophore screen is CPU-only. GPU-seconds is the
headline, because it is the scarce resource on a shared cluster; CPU-seconds is
reported beside it. No conversion factor is used anywhere.

**What is counted.** The accounting starts from prepared 3D ligands. Conformer
generation and receptor prep are reported separately as one-time costs, and
flagged as shared between the two arms rather than charged to either. Stated
plainly so the cascade's saving cannot be inflated by charging ligand prep to
the docking arm alone.

**Cost model per method**, with n = ligands docked and t = measured
seconds/ligand:

| method | gpu_seconds | cpu_seconds |
|---|---|---|
| dock everything | n x t | 0 |
| pharmacophore alone | 0 | screen wall-clock x cores |
| pharmacophore then dock | n_hits x t | screen wall-clock x cores |

**The cascade result is a trade-off, not a ratio.** Its compute saving is
deterministic once `n_hits` is known, but what that saving costs in enrichment
is uncertain. So it is reported as the paired change in BEDROC and EF against
docking everything, with its bootstrap CI, set against the point-valued change
in GPU-seconds. A single "efficiency" number that divides one by the other is
not reported, because it would hide which half carries the uncertainty.

**Hardware is part of the number.** The measured seconds/ligand is recorded
with the GPU model it came from, and cost comparisons are only claimed between
methods measured on the same hardware.

**Measured inputs** (to be filled from the real runs, not estimated):
GNINA 5.26 s/ligand; the pharmacophore screen is CPU-only and runs in minutes.

## Things deliberately NOT pre-registered

Because they are not analysis choices: the targets finally used, the inactive
subsample size, the receptor template, the docking box, GNINA exhaustiveness,
and the pharmacophore definition. Each of those is decided on
method-development grounds and recorded with the run, not with the statistics.

## Still open

1. **Pharmacophore score column**: if pharmit gives a usable per-hit score
   (RMSD to the query), the screen is ranked and gets AUC and BEDROC too.
   Otherwise it is a set and only recall / precision / EF_screen are defined.
   Which it will be is unknown until the screen runs, and the code already
   handles both without faking the first, so leaving this open biases nothing.

## Scope

ESR1_ant only. No Boltz. (susu, 2026-12-06.)

## Decision log

- 2026-12-06, susu: the four ESR1_ant motif groups are confirmed and frozen —
  phenol + basic amine, phenol alone, basic amine alone, neither. The phenol
  anchors the ligand between Glu353 and Arg394, as estradiol's 3-OH does; the
  basic amine is the antagonist arm that blocks helix 12. The split separates
  ligands by which half of that mechanism they carry, which is what makes the
  groups predictive rather than descriptive. Known limitation, accepted: this
  is a 2D substructure test, so it asks whether a group is present, not
  whether it can reach the right place. Tightening it would mean guessing
  geometry, which is the docking's job.

- 2026-12-06, susu: BEDROC α = 100 is the headline metric; EF 1% is reported
  alongside with its ceiling shown, not as the headline; `cnn_vs` is dropped
  from the headline comparison but still computed and tabulated. Decided
  before any LIT-PCBA data was downloaded.
- 2026-12-06, susu: the project is steered toward the pharmacophore side. The
  question is whether the methods find chemically relevant motifs, framed as
  structure-to-*enrichment* — LIT-PCBA has binary labels and no potencies, so
  SAR in the literal sense is not available in this data. The stratified
  analysis becomes the primary result and the all-ligand GNINA comparison
  stays intact but secondary.
- 2026-12-06, susu: scope is ESR1_ant only, no Boltz.
- 2026-12-06, susu: the chemical-property features move from bins to a
  regression on the per-active AUC contribution (stage 8). Scaffold clusters
  stay binned. Reason: binning ~102 actives three ways discards most of the
  power and can only detect a step, not a trend.
- 2026-12-06: the ESR1 phenol SMARTS was corrected from "-OH on an isolated
  benzene ring" to "-OH on any aromatic carbon" (`[OX2H]c`). The strict
  version missed every fused phenol, **including estradiol's own** — the
  thing the motif is meant to describe — and fused phenols are common across
  ER ligands. Verified against estradiol, 4-OH-tamoxifen, raloxifene,
  genistein and a tetrahydrochrysene-type phenol; plain tamoxifen correctly
  does not match. This is a bug fix to a pattern that did not do what this
  document said it did, made before any real data existed. Revert it if the
  chemistry judgement goes the other way.
- 2026-12-06: as a consequence of the direction change, the feature list was
  reorganised, and scaffold coverage was added as the headline metric. **This
  edit was made before any LIT-PCBA file was downloaded and before any metric
  had ever been computed on real data** — the only runs so far are on the
  synthetic fixture. Nothing here could have been chosen with results in
  view. No further edits to `features.py` after the data lands.
