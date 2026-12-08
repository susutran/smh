#!/usr/bin/env python3
"""
Enrichment metrics for retrospective virtual-screening benchmarks.

Library module -- no CLI. Imported by 6evaluate.py and 7stratify.py.

Everything here operates on two arrays: a score per ligand and a binary label
per ligand (1 = active, 0 = inactive). Scores are always treated as
"higher is better"; flip Vina affinities before you get here (see
to_higher_is_better).

Numpy only, deliberately. The cluster containers have rdkit/pandas but
sklearn is not guaranteed, and roc_auc_score is three lines of rank algebra.

Conventions
-----------
Ties: all metrics use average ranks, so a block of identical scores
contributes its expected value rather than whatever the sort order happened
to be. This matters a lot for pharmacophore screens, where every hit can
share one score.

Confidence intervals: stratified bootstrap -- actives and inactives are
resampled separately, so the active/inactive ratio (and therefore the
baseline hit rate every metric is normalised against) is held fixed. Default
2000 replicates, percentile interval, fixed seed.
"""

import numpy as np

SEED = 61453          # same seed as the GNINA runs, for no deeper reason
N_BOOT = 2000
EF_FRACTIONS = (0.005, 0.01, 0.05)
BEDROC_ALPHA = 100.0  # ~80% of the weight in the top 1.6%; see PREREG.md.
                      # NOT the Truchon & Bayly default of 20 (top 8% = 800 of
                      # a 10k library, far more than anyone would ever buy).


# ---------------------------------------------------------------- score prep

def to_higher_is_better(scores, direction):
    """Normalise score orientation. direction is 'higher' or 'lower'."""
    scores = np.asarray(scores, dtype=float)
    if direction == "higher":
        return scores
    if direction == "lower":
        return -scores
    raise ValueError(f"direction must be 'higher' or 'lower', got {direction!r}")


def average_ranks(scores):
    """Ranks 1..n with ties averaged, best score = rank 1."""
    scores = np.asarray(scores, dtype=float)
    n = scores.size
    order = np.argsort(-scores, kind="stable")
    ranks = np.empty(n, dtype=float)
    sorted_scores = scores[order]
    i = 0
    while i < n:
        j = i
        while j + 1 < n and sorted_scores[j + 1] == sorted_scores[i]:
            j += 1
        ranks[order[i:j + 1]] = 0.5 * ((i + 1) + (j + 1))
        i = j + 1
    return ranks


def count_boundary_ties(scores, k):
    """How many ligands share the score sitting at cut position k.

    A large number here means EF at that cut is sensitive to sort order, and
    the tie-averaged value we report is an expectation, not a single ranking's
    result. Worth printing rather than hiding.
    """
    scores = np.asarray(scores, dtype=float)
    if k <= 0 or k >= scores.size:
        return 0
    cut = np.sort(scores)[::-1][k - 1]
    return int((scores == cut).sum())


# ------------------------------------------------------------------- metrics

def auc(scores, labels):
    """ROC AUC by the rank-sum (Mann-Whitney) identity. Ties count 0.5."""
    labels = np.asarray(labels).astype(bool)
    n_act, n_inact = int(labels.sum()), int((~labels).sum())
    if n_act == 0 or n_inact == 0:
        return np.nan
    r = average_ranks(scores)
    # average_ranks: rank 1 = best. Mann-Whitney wants ascending ranks.
    r_asc = scores.size + 1 - r
    return (r_asc[labels].sum() - n_act * (n_act + 1) / 2) / (n_act * n_inact)


def ef(scores, labels, fraction):
    """Enrichment factor at the top `fraction` of the ranked list.

    EF = (actives in cut / size of cut) / (actives overall / n).
    Tie-aware: a ligand tied across the cut boundary contributes the
    proportion of its tie block that falls inside the cut.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(bool)
    n = scores.size
    n_act = int(labels.sum())
    if n == 0 or n_act == 0:
        return np.nan
    k = int(np.ceil(fraction * n))
    if k < 1:
        return np.nan

    order = np.argsort(-scores, kind="stable")
    s_sorted, l_sorted = scores[order], labels[order]
    cut_score = s_sorted[k - 1]

    above = s_sorted > cut_score
    n_above = int(above.sum())
    act_above = int(l_sorted[above].sum())

    at = s_sorted == cut_score
    n_at = int(at.sum())
    act_at = int(l_sorted[at].sum())
    slots = k - n_above                      # how many of the tie block fit
    frac_of_block = slots / n_at if n_at else 0.0

    act_in_cut = act_above + act_at * frac_of_block
    return (act_in_cut / k) / (n_act / n)


def ef_max(labels, fraction):
    """Ceiling for EF at this fraction, i.e. a perfect ranking's value.

    Report it next to EF. EF1% = 20 means something very different when the
    ceiling is 100 than when it is 21.
    """
    labels = np.asarray(labels).astype(bool)
    n, n_act = labels.size, int(labels.sum())
    if n == 0 or n_act == 0:
        return np.nan
    k = int(np.ceil(fraction * n))
    return (min(k, n_act) / k) / (n_act / n)


def bedroc(scores, labels, alpha=BEDROC_ALPHA):
    """BEDROC (Truchon & Bayly 2007), exponential early-recognition weight.

    Ties are handled by expectation over the orderings of each tie block, not
    by plugging the average rank into the exponential. The two differ: exp is
    convex, so the average-rank shortcut understates a tie block badly. A
    fully tied list scores ~0 under the shortcut and ~the random-ranking value
    here, and the latter is right -- no information is no information, not
    anti-enrichment.
    """
    labels = np.asarray(labels).astype(bool)
    scores = np.asarray(scores, dtype=float)
    n = labels.size
    n_act = int(labels.sum())
    if n_act == 0 or n_act == n:
        return np.nan
    ra = n_act / n

    order = np.argsort(-scores, kind="stable")
    s_sorted, l_sorted = scores[order], labels[order]
    total = 0.0
    i = 0
    while i < n:
        j = i
        while j + 1 < n and s_sorted[j + 1] == s_sorted[i]:
            j += 1
        pos = np.arange(i + 1, j + 2, dtype=float)       # 1-based ranks
        w = np.exp(-alpha * pos / n).mean()              # expected weight
        total += int(l_sorted[i:j + 1].sum()) * w
        i = j + 1

    rie_num = total / n_act
    rie_den = ((1 - np.exp(-alpha)) / (np.exp(alpha / n) - 1)) / n
    rie = rie_num / rie_den
    f = ra * np.sinh(alpha / 2) / (np.cosh(alpha / 2) - np.cosh(alpha / 2 - alpha * ra))
    return rie * f + 1 / (1 - np.exp(alpha * (1 - ra)))


def all_metrics(scores, labels, fractions=EF_FRACTIONS, alpha=BEDROC_ALPHA):
    out = {"auc": auc(scores, labels), "bedroc": bedroc(scores, labels, alpha)}
    for frac in fractions:
        tag = f"{frac * 100:g}"
        out[f"ef{tag}"] = ef(scores, labels, frac)
        out[f"ef{tag}_max"] = ef_max(labels, frac)
    return out


# ------------------------------------------------------- binary (unranked) screen

def binary_screen_metrics(is_hit, labels):
    """Metrics for a screen that returns a set, not a ranking.

    A pharmacophore search with no usable score cannot produce an AUC or a
    BEDROC: there is no ranking inside the hit list and none at all outside
    it. Pretending otherwise (e.g. hits=1, misses=0 fed to AUC) gives a number
    that is really just a function of the hit rate. So report the quantities
    that are actually defined.
    """
    is_hit = np.asarray(is_hit).astype(bool)
    labels = np.asarray(labels).astype(bool)
    n, n_act, n_hit = labels.size, int(labels.sum()), int(is_hit.sum())
    act_hit = int((is_hit & labels).sum())
    base = n_act / n if n else np.nan
    return {
        "n_hits": n_hit,
        "hit_fraction": n_hit / n if n else np.nan,
        "actives_retrieved": act_hit,
        "recall": act_hit / n_act if n_act else np.nan,
        "precision": act_hit / n_hit if n_hit else np.nan,
        "ef_screen": (act_hit / n_hit) / base if n_hit and base else np.nan,
    }


# ------------------------------------------------------------------ bootstrap

def bootstrap_ci(fn, scores, labels, n_boot=N_BOOT, seed=SEED, alpha=0.05):
    """Stratified percentile CI for any metric fn(scores, labels) -> float.

    Returns (point, lo, hi, n_valid). Actives and inactives are resampled
    separately so the class ratio stays fixed.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(bool)
    point = fn(scores, labels)
    idx_a = np.flatnonzero(labels)
    idx_i = np.flatnonzero(~labels)
    if idx_a.size < 2 or idx_i.size < 2:
        return point, np.nan, np.nan, 0

    rng = np.random.default_rng(seed)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        pick = np.concatenate([
            rng.choice(idx_a, idx_a.size, replace=True),
            rng.choice(idx_i, idx_i.size, replace=True),
        ])
        vals[b] = fn(scores[pick], labels[pick])
    vals = vals[np.isfinite(vals)]
    if vals.size < n_boot // 2:
        return point, np.nan, np.nan, int(vals.size)
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, float(lo), float(hi), int(vals.size)


def bootstrap_delta_ci(fn, scores_a, scores_b, labels,
                       n_boot=N_BOOT, seed=SEED, alpha=0.05):
    """CI for metric(A) - metric(B) on the SAME ligands (paired bootstrap).

    This is the comparison that matters -- "is CNNscore better than Vina here"
    -- and it must be paired. Two independent CIs that overlap do not tell you
    the difference is uncertain, because both methods see the same ligands and
    their errors are strongly correlated.
    """
    labels = np.asarray(labels).astype(bool)
    sa = np.asarray(scores_a, dtype=float)
    sb = np.asarray(scores_b, dtype=float)
    point = fn(sa, labels) - fn(sb, labels)
    idx_a = np.flatnonzero(labels)
    idx_i = np.flatnonzero(~labels)
    if idx_a.size < 2 or idx_i.size < 2:
        return point, np.nan, np.nan, 0

    rng = np.random.default_rng(seed)
    vals = np.empty(n_boot, dtype=float)
    for b in range(n_boot):
        pick = np.concatenate([
            rng.choice(idx_a, idx_a.size, replace=True),
            rng.choice(idx_i, idx_i.size, replace=True),
        ])
        vals[b] = fn(sa[pick], labels[pick]) - fn(sb[pick], labels[pick])
    vals = vals[np.isfinite(vals)]
    if vals.size < n_boot // 2:
        return point, np.nan, np.nan, int(vals.size)
    lo, hi = np.percentile(vals, [100 * alpha / 2, 100 * (1 - alpha / 2)])
    return point, float(lo), float(hi), int(vals.size)


# ---------------------------------------------------------- combined ranking

def prefilter_rank(is_hit, dock_scores, miss_value=None):
    """Score for "pharmacophore prefilter, then dock the survivors".

    Hits keep their docking score; everything the pharmacophore rejected is
    pushed below every hit. That is what the pipeline actually does -- a
    rejected ligand is never docked, so it can never be picked - and it keeps
    the metrics defined on the full library, so prefilter+dock is comparable
    to docking everything.

    Within the rejected block all ligands tie, and the tie-aware metrics above
    treat that block as the expectation over its orderings, which is the right
    answer for "we have no information about these".
    """
    is_hit = np.asarray(is_hit).astype(bool)
    dock = np.asarray(dock_scores, dtype=float)
    out = np.where(is_hit, dock, np.nan)
    finite = dock[is_hit & np.isfinite(dock)]
    floor = (finite.min() - 1.0) if finite.size else 0.0
    if miss_value is not None:
        floor = miss_value
    out[~is_hit] = floor
    out[np.isnan(out)] = floor          # hits that failed to dock
    return out


# -------------------------------------------------- motif / scaffold coverage

def cluster_coverage(scores, labels, cluster_tags, fraction=0.01,
                     exclude=()):
    """How many distinct active series a method pulls into its top `fraction`.

    This is the "does it find chemically relevant motifs" measure, and it is
    not EF. A method that returns 40 actives from one scaffold series has
    found one motif; a method that returns 20 across six series has found six,
    and for a real screen the second is worth more.

    Returns a dict:
        clusters_total      distinct clusters among all actives
        clusters_found      distinct clusters among the actives in the cut
        clusters_possible   most a perfect ranking could reach at this cut
        coverage            clusters_found / clusters_total
        coverage_vs_best    clusters_found / clusters_possible
        actives_in_cut      for context -- coverage without this is unreadable

    `exclude` drops cluster tags from both the numerator and the denominator,
    for the template-analog correction: those series are not evidence about a
    method, because both the query and the receptor came from the template.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(bool)
    tags = np.asarray(cluster_tags, dtype=object)
    n = scores.size
    k = int(np.ceil(fraction * n))

    exclude = set(exclude)
    all_tags = {t for t, a in zip(tags, labels)
                if a and t is not None and t not in exclude}
    # TIE HANDLING, corrected 2026-12-08. A stable argsort resolves a tie
    # block by position in the input, and the scores table lists every active
    # before every inactive, so an UNRANKED method (one hit set, one tie
    # block) was handed actives to fill the cut and scored as the best method
    # in the table. The 1% cut is 40 ligands; a 19-hit screen got its 19 hits
    # plus 21 actives for free, reported as 21 series found. Nothing about
    # that number came from the method.
    #
    # So the cut is now only the ligands STRICTLY above the boundary score.
    # `clusters_found` is therefore a lower bound and can never be inflated
    # by input order. `clusters_found_max` is the opposite bound -- the
    # remaining slots filled from the tie block to maximise distinct series --
    # so the ambiguity is visible rather than silently resolved. With
    # continuous scores there are no boundary ties, both bounds coincide and
    # every previously reported docking number is unchanged.
    srt = np.sort(scores)[::-1]
    boundary = srt[k - 1] if k else np.inf
    strict = np.flatnonzero(scores > boundary)
    tied = np.flatnonzero(scores == boundary)
    slots = max(k - strict.size, 0)

    # The boundary group is only ambiguous when it does not fit in the
    # remaining slots. When it fits (the usual case for continuous scores,
    # where it is a single ligand), it is simply in the cut and there is
    # nothing to resolve.
    if tied.size <= slots:
        strict = np.concatenate([strict, tied])
        tied = np.empty(0, dtype=int)
        slots = max(k - strict.size, 0)

    found = {tags[i] for i in strict
             if labels[i] and tags[i] is not None and tags[i] not in exclude}
    # upper bound: take distinct new series from the tie block first
    tie_series, tie_extra = [], 0
    for i in tied:
        if labels[i] and tags[i] is not None and tags[i] not in exclude:
            if tags[i] not in found and tags[i] not in tie_series:
                tie_series.append(tags[i])
            else:
                tie_extra += 1
    found_max = len(found) + min(len(tie_series), slots)

    n_act_cut = int(labels[strict].sum())
    possible = min(k, len(all_tags))
    return {
        "clusters_total": len(all_tags),
        "clusters_found": len(found),
        "clusters_found_max": found_max,
        "clusters_possible": possible,
        "coverage": len(found) / len(all_tags) if all_tags else np.nan,
        "coverage_vs_best": len(found) / possible if possible else np.nan,
        "actives_in_cut": n_act_cut,
        "clusters_excluded": len(exclude),
        "boundary_ties": int(tied.size),
        "cut_requested": k,
        "cut_strict": int(strict.size),
        "ef_cluster": ((len(found) / k) / (len(all_tags) / n)
                       if all_tags and k else np.nan),
    }


# ------------------------------------------- per-active decomposition of AUC

def active_auc_contributions(scores, labels):
    """Per-active share of the AUC: fraction of inactives each active beats.

    u_i = (inactives ranked below active i) / n_inactives, ties counting 0.5.
    By the Mann-Whitney identity mean(u) == auc(scores, labels) exactly, so
    this is a decomposition of the global metric, not a new one. That is what
    makes it worth regressing on: a coefficient says how much of the AUC a
    feature moves, in the AUC's own units.

    Returns (u, idx_actives) with u aligned to idx_actives.
    """
    scores = np.asarray(scores, dtype=float)
    labels = np.asarray(labels).astype(bool)
    idx_a = np.flatnonzero(labels)
    inact = scores[~labels]
    n_i = inact.size
    if n_i == 0 or idx_a.size == 0:
        return np.full(idx_a.size, np.nan), idx_a
    order = np.sort(inact)
    below = np.searchsorted(order, scores[idx_a], side="left")
    equal = np.searchsorted(order, scores[idx_a], side="right") - below
    return (below + 0.5 * equal) / n_i, idx_a
