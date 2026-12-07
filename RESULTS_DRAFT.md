# Results (draft)

Working draft for the ESR1_ant arm. Every number below is from a committed
script and a logged run; the commit that produced each is named in the
reproducibility note at the end.

Analyses are labelled **pre-registered** (declared in `PREREG.md` before any
LIT-PCBA file was downloaded and before any metric ran on real data) or
**unplanned** (devised after seeing results). Confidence intervals are 95%
percentile bootstrap intervals, 2,000 replicates, seed 61453. No multiplicity
correction is applied anywhere, and none was pre-registered: `PREREG.md`
states that this analysis is exploratory, reports point estimates with
bootstrap intervals rather than hypothesis tests, and that ~80 actives cannot
support a correction. Intervals excluding zero are therefore descriptive, not
significance tests.

`[GAP: MAPK1]` and `[GAP: pharmacophore arm]` mark sections not yet runnable.

## 1. Data and docking

The ESR1_ant set was taken from the full LIT-PCBA archive (not the
AVE-unbiased archive). Raw counts reproduce the published figures exactly:
102 actives and 4,948 inactives. Preparation removed 14 duplicate actives and
1,104 duplicate inactives on canonical RDKit SMILES, then dropped the 8
structures appearing in both the active and inactive files, since a
contradictory label is not evidence either way and keeping such a structure as
active rewards exactly the behaviour that keeping it as inactive punishes. The
prepared set is **80 actives and 3,836 inactives**, 3,916 ligands in total, a
baseline hit rate of 2.043%. No inactive subsampling was needed at this size,
so the subsampling seed does not affect this target.

Conformer generation failed for 2 of the 3,916 ligands. Both are inactives
(SIDs 144207089 and 144211746), both rigid bridged polycyclic cages — a
morphinan-type and a chlorinated norbornene — which is the known failure mode
of distance-geometry embedding rather than bad input. **All 80 actives were
docked.** The two failures are retained in the ranking with a missing score
placed below every scored ligand, so no denominator changes; dropping them
instead is a sensitivity option and is not used here.

Docking used GNINA v1.3.1 against the LIT-PCBA receptor structure, with
`--autobox_ligand`, `num_modes 9`, `exhaustiveness 8` and seed 61453, pinned
identically across all chunks. Re-docking the co-crystal ligand into that
receptor gives 0.717 Å RMSD for the top-ranked pose, so the pose search and
receptor preparation are sound before any scoring claim is made. Per-ligand
scores are the best pose **for each score independently**: GNINA orders poses
by CNNscore, so pose 1 is routinely not the best Vina pose, and collapsing to
pose 1 would silently change three of the four columns.

Measured cost: 22,436 GPU-seconds for 3,914 docked ligands, **5.73 s per
ligand** on one H100 MIG 1g.20gb slice, within 9% of the 5.26 s/ligand timing
probe. `[GAP: full cost table, stage 9]`

## 2. Enrichment of the four GNINA scores (pre-registered)

| score | ROC AUC | EF 1% | EF 5% | BEDROC α=100 |
|---|---|---|---|---|
| Vina (`minimizedAffinity`) | 0.679 [0.608, 0.745] | 3.67 [0.00, 8.57] | 3.00 [1.50, 4.50] | 0.092 [0.029, 0.172] |
| CNNscore | 0.582 [0.510, 0.655] | 8.57 [3.67, 14.69] | 4.00 [2.50, 5.75] | 0.178 [0.083, 0.282] |
| CNNaffinity | **0.776** [0.724, 0.820] | 6.12 [1.22, 11.01] | 5.00 [3.00, 6.74] | 0.157 [0.071, 0.251] |
| CNN_VS (secondary) | 0.695 [0.626, 0.758] | **14.69** [8.57, 22.03] | **5.49** [3.50, 7.24] | **0.301** [0.186, 0.415] |

At this active ratio the attainable maxima are EF1% = 49.0 and EF5% = 20.0, so
the best EF1% observed is 30% of what a perfect ranking would give and the best
EF5% is 27%. Every EF figure must be read against its ceiling; absolute EF
values are not comparable to published figures computed on different ligand
sets.

The 1% cut is `ceil(0.01 × 3916)` = 40 ligands, so one active crossing the
boundary moves EF1% by 1.224 and the metric takes only 41 distinct values on
this target. Vina's EF1% of 3.67 is exactly 3 actives in the top 40, and its
interval reaches 0.000 because a bootstrap replicate can draw none of those
three. This is why `PREREG.md` nominates BEDROC α=100 rather than EF1% as the
headline: BEDROC is continuous, and it does not depend on the active ratio, so
it remains comparable if a second target is added.

## 3. The pre-registered headline comparison has no winner (pre-registered)

Paired bootstrap differences against Vina, each replicate resampling the same
ligands for both methods, so the comparison is not read off overlapping
marginal intervals:

| vs Vina | ΔBEDROC α=100 | ΔAUC | ΔEF 1% |
|---|---|---|---|
| CNNscore | +0.086 [−0.032, …] | −0.097 [−0.193, +0.001] | +4.89 [−2.45, +12.24] |
| CNNaffinity | +0.064 [−0.052, …] | **+0.097 [+0.040, +0.157]** | +2.45 [−4.89, +8.57] |
| CNN_VS | **+0.208 [+0.077, …]** | +0.015 [−0.065, +0.100] | **+11.01 [+3.67, +18.39]** |

On the pre-registered headline metric, only one arm separates from the Vina
baseline, and it is CNN_VS. Neither CNNscore nor CNNaffinity is distinguishable
from the 2010 empirical scoring function they were intended to improve on:
their ΔBEDROC intervals both contain zero. **The headline comparison therefore
has no winner among the scores pre-registered for it.**

CNN_VS was pre-registered as a secondary score before any ranking existed, on
the grounds that it is a composite of the two CNN heads rather than an
independent quantity. It then outperformed all three headline scores on early
enrichment and on BEDROC. It is reported here at its pre-registered rank:
promoting it after seeing the result would make the pre-registration
decorative, and the finding is worth more stated honestly as an unplanned one.

Two limits on that paragraph. First, all three differences are measured against
Vina, the weakest arm, so CNN_VS clearing that bar is not the same as CNN_VS
beating CNNaffinity. `[GAP: paired comparison against CNNaffinity as baseline]`
Second, AUC and BEDROC genuinely disagree here: CNNaffinity has the only
significant ΔAUC and no BEDROC separation at all, while CNN_VS is the reverse.
Each has its own significant paired interval in its own direction, which is a
double dissociation rather than a choice of winner — **CNNaffinity ranks the
whole library best, CNN_VS concentrates actives at the top.** No mechanism is
offered for this; 80 actives do not support one.

## 4. The methods do not find the target's recognition motifs (pre-registered)

The pre-registered question was whether enrichment depends on chemically
relevant motifs. Each active was assigned to one of four frozen groups —
phenol and basic amine, phenol alone, basic amine alone, neither — chosen
because estradiol's 3-OH phenol anchors between Glu353 and Arg394 and the basic
side chain is the antagonist arm that displaces helix 12. The SMARTS were
declared before the data were downloaded.

The groups are badly unbalanced: **68 of 80 actives match neither motif**, 7
carry a basic amine alone, 5 a phenol alone, and none carries both. This was
checked for a pattern-matching bug, since one error in the phenol SMARTS had
already been found and fixed. It is not a bug: the unmatched actives include
chemotypes with nothing for either pattern to miss — bis(4-chlorophenyl)
sulfone (`Clc1ccc(cc1)S(=O)(=O)c2ccc(Cl)cc2`) has no aromatic hydroxyl and no
nitrogen at all. Heteroaryl nitrogens are excluded from the basic-amine pattern
by construction, which correctly excludes the weakly basic pyridines and the
permanently cationic imidazoliums present in this set.

Each active's rank was then decomposed: active *i* contributes
*u<sub>i</sub>*, the fraction of inactives it outranks, and the mean of *u* is
exactly the ROC AUC by the Mann-Whitney identity. Regressing *u* on the
pre-registered features across all 80 actives gives coefficients in AUC units
per standard deviation. The reconstructed AUCs match Section 2 exactly, which
verifies the decomposition.

**The pre-registered primary features are null.** The pharmacophore-family
count and the motif dummies are at or near zero for all four scores, with one
exception: for CNN_VS, carrying a phenol is associated with
**+0.053 [+0.014, +0.082]** AUC units, and it is the only coefficient in the
entire table that survives the joint fit as well (+0.070 [+0.007, +0.117]).
With 80 actives and 11 features the joint fit is thin and the univariate column
is the one to read.

So the answer to the project's own question, on this target, is that these
scores do not preferentially recover the literature recognition motifs — with
the single exception of a phenol effect for the secondary score. A null is the
result here, not a failure to find one, and it is reportable as a result only
because the features were frozen in advance.

## 5. The actives differ from the inactives in size, and part of the enrichment follows from that (unplanned)

**This section is unplanned.** It was devised after seeing Section 4, where the
*demoted* bulk properties turned out to carry the strongest signal: for Vina,
aromatic rings +0.144 [+0.074, +0.213], heavy atoms +0.101 [+0.000, +0.200] and
cLogP +0.072 [+0.011, +0.145]; for CNNaffinity, aromatic rings
+0.124 [+0.086, +0.170], heavy atoms +0.124 [+0.079, +0.170] and cLogP
+0.080 [+0.048, +0.147]. The pre-registration's primary/secondary split is
inverted by the result, and the ordering above is reported as pre-registered
rather than rearranged to put the winners first.

Two further measurements were made. First, the actives and inactives were
compared on each property directly, which the rank regression never does
because it fits actives only. Standardised mean differences, actives minus
inactives:

| property | actives | inactives | SMD |
|---|---|---|---|
| aromatic rings | 1.94 | 1.14 | **+0.87** |
| heavy atoms | 22.30 | 17.77 | **+0.69** |
| cLogP | 2.88 | 1.69 | **+0.65** |
| formal charge, HBD, HBA, rotatable bonds, TPSA | — | — | ≤ 0.14 |

The difference is specific to size, aromaticity and lipophilicity, not
diffuse. Second, each score's association with each property was measured
separately *within the actives* and *within the inactives*. Within the
inactive pool no binding is involved, so an association there is a property of
the scoring function. Heavy atoms, Spearman ρ (actives / inactives): Vina
+0.451 / +0.744; CNNaffinity +0.511 / +0.801; CNNscore −0.344 / −0.422;
CNN_VS −0.059 / +0.114.

Both conditions for a property-driven confound therefore hold for Vina and
CNNaffinity: the classes differ on a property, and the score responds to that
property on molecules where nothing is binding. Neither fact is sufficient on
its own — both are distributional, and neither shows that holding the property
constant reduces the enrichment. That conditional analysis was run separately:
the library was cut into quantile strata of the property, AUC was computed
within each stratum against that stratum's own inactives, and the strata were
pooled weighted by active count, with raw-minus-matched paired on each
bootstrap replicate.

Holding **heavy atom count** constant:

| score | raw AUC | size-matched AUC | raw − matched |
|---|---|---|---|
| Vina | 0.679 | 0.573 [0.502, 0.639] | **+0.106 [+0.010, +0.201]** |
| CNNscore | 0.582 | 0.659 [0.590, 0.723] | −0.077 [−0.176, +0.021] |
| CNNaffinity | 0.776 | 0.685 [0.618, 0.745] | **+0.090 [+0.013, +0.175]** |
| CNN_VS | 0.695 | 0.683 [0.616, 0.748] | +0.012 [−0.085, +0.109] |

So **holding heavy atom count constant removes roughly a tenth of an AUC from
Vina and from CNNaffinity**, and CNNaffinity's headline 0.776 falls to 0.685.
Stratifying on aromatic rings and on cLogP gives point estimates in the same
direction for both scores (+0.087 and +0.042 for aromatic rings, +0.033 and
+0.048 for cLogP) but no interval excludes zero, so those two properties are
consistent with the same effect and underpowered, and no claim rests on them.

One coherence check is worth recording. The sign of each score's measured size
dependence predicts the sign of its matched-AUC change, for all four scores:
the two scores with positive size dependence lose AUC when size is held
constant, CNNscore — whose size dependence is negative — gains (point estimate
−0.077, interval containing zero), and CNN_VS, whose size dependence is near
zero, barely moves. The CNNscore direction is reported as a consistent
direction only; its interval contains zero and it supports no claim on its own.
Four signs agreeing with an independently measured quantity is nonetheless
evidence that the mechanism is the stated one rather than an artifact of the
stratification.

### What this does and does not support

The matched estimate is computed only where the two classes overlap in the
stratifying property, and that is a minority of the actives: 44 of 80 sit in
the top heavy-atom stratum, 53 of 80 in the top stratum for aromatic rings and
for cLogP, and 4 actives fall in a stratum too thin to use and are excluded
altogether. The caveat belongs in the text, in this form:

> The matched estimate is a coarsened control computed on the region where the
> two classes overlap in the stratifying property. Fifty-five per cent of the
> actives fall in the open-ended top heavy-atom stratum, within which
> substantial residual variation in size remains, so the correction is partial.
> Partial correction biases the estimated confound downward, so +0.106 is a
> conservative figure for the overlapping region, and the figure for the set as
> a whole is not estimated here.

The claim that follows is therefore: part of Vina's and CNNaffinity's measured
enrichment on ESR1_ant is attributable to a size difference between the classes
rather than to molecular recognition, demonstrated on the overlapping region
and conservative there. The claim that does *not* follow is a figure for how
much of the whole result is confounded.

A related corollary should be resisted. CNN_VS is the one arm whose enrichment
is not exposed to this confound, and it is also the arm that wins the headline
comparison — but its size neutrality is arithmetic, not a property of the
score. CNN_VS is a composite of CNNscore and CNNaffinity, whose size
dependences have opposite signs (−0.344 and +0.511 within the actives), and
CNN_VS lands between them at −0.059. A composite of two size-dependent scores
cannot be size-independent by construction; the near-zero is a cancellation
whose location depends on this target's size distribution and would not be
expected to recur. The defensible statement is that on ESR1_ant CNN_VS's size
dependence cancels, which is a fact about this dataset and not a reason to
prefer the score.

## 6. Chemotype coverage and dataset redundancy (pre-registered)

The pre-registered primary metric was the number of distinct active chemical
series a method pulls into its top 1%, on the reasoning that EF cannot
distinguish 40 actives from one series from 20 actives across six. Series were
defined by ECFP2-4096 Tanimoto ≥ 0.85 with Tc ≥ 0.60 as a declared sensitivity
line.

**The metric is degenerate on this target.** The 80 actives fall into 79
clusters at Tc 0.85 — so exactly one cluster holds two actives and 78 are
singletons — and 68 clusters at Tc 0.60. The number of series found equals the
number of actives found in every row, so coverage is EF1% under another name
here and cannot carry the comparison. For the record, series in the top 1% at
Tc 0.85: Vina 3, CNNscore 7, CNNaffinity 5, CNN_VS 12, of 79.

The degeneracy is itself a result. Tc 0.85 is a near-duplicate threshold rather
than a series threshold — measured on known analog pairs under the same
fingerprint, estradiol and estrone score 0.741 and a single added methyl scores
0.765, so two obvious congeners count as distinct series — and exact duplicates
were already removed during preparation. But 68 distinct series among 80
actives even at the looser Tc 0.60 cut is a substantive finding:
**ESR1_ant's actives contain essentially no analog redundancy.** The published
criticism that LIT-PCBA's redundancy inflates retrospective performance does
not bite on this target's active set. Note the narrower framing this forces:
the metric measures which method recovers more of the chemotypes *present in
this set*, never novel chemotypes.

The pharmacophore query and the docking receptor both derive from the same
co-crystal template, which would favour template-like actives in both arms, so
coverage was also to be reported with template-analog series excluded. On
ESR1_ant no series qualifies: the template ligand's nearest active is at ECFP2
Tanimoto **0.286**, the median is 0.123, and no active reaches either 0.85 or
0.60. Corrected coverage equals raw coverage and the exclusion changes nothing
on this target. Two consequences were recorded before any screening result
existed: the query comes from a chemotype absent from the actives, so low
pharmacophore recall is expected and the template is the first explanation to
consider if the pharmacophore arm underperforms; and the null is **2D only** —
it does not establish shape or pharmacophoric dissimilarity, and the receptor
remains the conformation that template induced. The claim is "no 2D analog
confound", not "no template confound". `[GAP: pharmacophore arm]`

## 7. Limitations

- **A premise of the pre-registration could not be sourced.** `PREREG.md`
  demotes the bulk physicochemical properties to a falsification check on the
  reasoning that LIT-PCBA property-matches its actives and inactives. No
  primary statement that LIT-PCBA matches property *distributions* on named
  properties could be found; the available description says physicochemical
  differences were kept within the same range, and the dataset's unbiasing
  step operates on ECFP4 structural similarity between training and validation
  splits, not on property distributions. This work also uses the full archive,
  not the AVE-unbiased one, so that step is absent from these data regardless.
  Section 5 is therefore worded as *these properties differ between the two
  classes on this target*, not as a failure of a matching procedure, and the
  demotion rationale is recorded as an assumption that did not survive
  checking.
- One active in 80 is worth 1.224 EF1% units, and the 1% cut admits 40
  ligands. Every early-enrichment figure here is coarse-grained by that.
- Per-cluster enrichment could not be computed: no series reaches the
  pre-registered minimum of 20 actives, which was anticipated in `PREREG.md`
  from the active count and is a property of the target, not a finding.
- The motif analysis tests 2D substructure presence, not whether a group can
  reach its partner in the bound pose.
- CNNscore and CNNaffinity are taken from different poses of the same ligand,
  by design, so the contrast between them is not a controlled comparison of the
  two heads on one pose.
- Results are from one target, one receptor structure and one docking
  configuration. `[GAP: MAPK1]`
- All intervals are uncorrected for multiplicity, as pre-registered. Roughly
  17 of the 44 univariate intervals in Section 4 exclude zero, far more than
  chance, so the overall pattern is not an artifact of multiple looks; but no
  single borderline interval is claimed.

## 8. Reproducibility

Every figure above comes from a committed script run on a logged input, with
fixed seeds: 20261206 for preparation, 61453 for docking and for every
bootstrap. `PREREG.md` carries the pre-registration and a dated decision log,
including the two places where an earlier analysis decision of ours was wrong
and was corrected rather than dropped.

| section | script | commit |
|---|---|---|
| 1 | `src/litpcba.py`, `src/5collect.py` | `acfbd0b`, `6c36fe0` |
| 2, 3 | `src/6evaluate.py`, `src/enrich.py` | `24287e3` |
| 4 | `src/8rankmodel.py`, `src/features.py` | `0ee1b1a` |
| 5 | `src/8b_sizebias.py`, `src/8e_matchedauc.py` | `77255d7`, `053a933` |
| 6 | `src/7stratify.py`, `src/pharm_query.py` | `0ee1b1a`, `53a4242` |
