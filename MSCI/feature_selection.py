from pathlib import PurePosixPath

import numpy as np
import pandas as pd
from sklearn.ensemble import ExtraTreesClassifier


def screen_candidates(audit):
    """Visit prevalence = fraction of samples with raw relative abundance > 0."""
    matched = audit.filter(regex=r"_exact_match$")
    prev = audit[["baseline_prevalence", "followup_prevalence"]]
    if (not audit.columns.is_unique or audit.model_column.duplicated().any()
            or matched.shape[1] != 5 or not matched.isin([True, False]).all().all()
            or not ((prev >= 0) & (prev <= 1)).all().all()):
        raise ValueError("Expected unique species IDs, five binary match flags and prevalence fractions.")
    name = audit.feature
    named = name.str.startswith("s__", na=False) & ~name.str.contains(
        r"unknown|unclassified|sp\d|uncultured", case=False, na=True)
    return audit.loc[named & matched.all(axis=1) & prev.gt(0.25).all(axis=1), ["model_column", "feature"]]


def starting_panel(candidates, core, visit_records, single_records):
    pool = set(candidates.model_column)
    cols = [c for c in visit_records if c in pool]
    if len(pool) != 27 or len(cols) != 27 or len(set(core)) != 10 or len(core) != 10 or not set(core) <= pool:
        raise ValueError("Expected 27 candidate columns and a ten-species core from that pool.")
    if visit_records.subject_id.isna().any():
        raise ValueError("Repeated records require participant IDs.")
    records = pd.concat([visit_records, single_records], ignore_index=True)
    x = records[cols].to_numpy(dtype=float)
    y = records.label.to_numpy()
    if not np.isfinite(x).all() or not np.isin(y, [0, 1]).all():
        raise ValueError("Diagnostic records need complete species coordinates and binary labels.")
    x = np.round(x - x.mean(axis=1, keepdims=True), 10)
    weights = np.r_[1 / visit_records.subject_id.map(visit_records.subject_id.value_counts()), np.ones(len(single_records))]
    for source in (np.arange(len(visit_records)), np.arange(len(visit_records), len(y))):
        for label in (0, 1):
            rows = source[y[source] == label]
            if not len(rows):
                raise ValueError("Both classes are required in each record group.")
            weights[rows] *= 0.25 / weights[rows].sum()
    forest = ExtraTreesClassifier(n_estimators=100, max_depth=4, min_samples_leaf=10,
                                  max_features=0.7, random_state=20261031, n_jobs=1)
    forest.fit(x, y, sample_weight=weights * len(y))
    a, b = x[:len(visit_records)], x[len(visit_records):]
    pooled_sd = np.sqrt((a.var(axis=0) + b.var(axis=0)) / 2)
    difference = np.abs(a.mean(axis=0) - b.mean(axis=0)) / np.maximum(pooled_sd, 1e-8)
    priority = dict(zip(cols, forest.feature_importances_ / (1 + difference)))
    extras = sorted(pool.difference(core), key=lambda c: (-priority[c], c))
    return list(core) + extras[:5]


def retained_panel(candidates, start, expansion_trials, expansion_designs, swap_trials, swap_designs,
                   *, auc_column="auc", tie_break_column="tie_break_auc"):
    """Rank eligible expansions by the two supplied columns, then rank substitutions by AUC."""
    allowed = expansion_trials.eligible
    if not allowed.isin([True, False]).all() or not allowed.any():
        raise ValueError("Expansion trials need at least one eligible configuration.")
    best = expansion_trials.loc[allowed.astype(bool)].sort_values(
        [auc_column, tie_break_column], ascending=False, kind="stable").iloc[0]
    source = PurePosixPath(str(best.source).replace("\\", "/"))
    config = source.stem.removesuffix("_predictions")
    changes = {name: (add, drop) for name, add, drop, _, _ in expansion_designs[source.parent.name]}
    add, drop = changes[config]
    expanded = [c for c in start if c not in drop]
    expanded.extend(c for c in add if c not in expanded)

    plans = {name: panel for name, _, _, _, panel in swap_designs}
    if expanded != plans["reference"]:
        raise ValueError("Expansion and substitution records refer to different panels.")
    winner = swap_trials.loc[swap_trials[auc_column].idxmax(), "config"]
    final = list(plans[winner])
    if len(final) != 16 or len(set(final)) != 16 or not set(final) <= set(candidates.model_column):
        raise ValueError("Retained panel must contain 16 distinct members of the screened pool.")
    return final
