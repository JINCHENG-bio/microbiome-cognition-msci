import argparse

import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

from msci import CUTOFF


TIS = ("baseline", "followup", "incident", "2020", "2022")


def _records(records):
    rows = records.dropna(subset=["label"]).copy()
    column = "MSCI" if "MSCI" in rows else "score"
    rows["score"] = rows[column].astype(float)
    if rows.empty or rows[["task", "subject_id"]].isna().any().any():
        raise ValueError("Observed outcomes require a task and participant ID.")
    if rows.duplicated(["task", "subject_id"]).any():
        raise ValueError("Each participant may occur only once per task.")
    if not (rows.label.isin([0, 1]).all() and rows.score.between(0, 1).all()):
        raise ValueError("Supply binary labels and finite MSCI values in [0, 1].")
    return rows


def select_cutoff(records):
    """Maximize the equally weighted mean Youden index across the five TIS outcomes."""
    data = _records(records.loc[records.task.isin(TIS)])
    if set(data.task) != set(TIS):
        raise ValueError(f"Threshold development requires all five TIS outcomes: {TIS}")
    cutoffs = np.unique(data.score)
    cutoffs = np.append(cutoffs, np.nextafter(cutoffs[-1], np.inf))
    indices = []
    for task in TIS:
        rows = data.loc[data.task == task]
        cases = np.sort(rows.loc[rows.label == 1, "score"])
        controls = np.sort(rows.loc[rows.label == 0, "score"])
        if not len(cases) or not len(controls):
            raise ValueError(f"{task} needs cases and controls for threshold selection.")
        sensitivity = (len(cases) - np.searchsorted(cases, cutoffs)) / len(cases)
        specificity = np.searchsorted(controls, cutoffs) / len(controls)
        indices.append(sensitivity + specificity - 1)
    mean_j = np.mean(indices, axis=0)
    tied = cutoffs[np.isclose(mean_j, mean_j.max(), rtol=0, atol=1e-14)]
    return float(min(tied, key=lambda cutoff: (abs(cutoff - 0.5), cutoff)))


def auc_interval(y, s, repeats=2000, seed=20261022):
    """Percentile interval from class-stratified resampling of the fitted scores."""
    y, s = np.asarray(y, float), np.asarray(s, float)
    ok = np.isfinite(y) & np.isfinite(s)
    y, s = y[ok], s[ok]
    if len(np.unique(y)) < 2:
        return np.nan, np.nan
    rng = np.random.default_rng(seed)
    values = []
    groups = [np.flatnonzero(y == label) for label in (0, 1)]
    if repeats == 20000:
        positive, negative = s[y == 1], s[y == 0]
        ip = rng.integers(len(positive), size=(repeats, len(positive)))
        inn = rng.integers(len(negative), size=(repeats, len(negative)))
        u = (positive[:, None] > negative).astype(float) + 0.5 * (
            positive[:, None] == negative
        )
        values = np.empty(repeats)
        for start in range(0, repeats, 500):
            values[start : start + 500] = u[
                ip[start : start + 500, :, None], inn[start : start + 500, None, :]
            ].mean(axis=(1, 2))
    else:
        for _ in range(repeats):
            idx = np.r_[
                rng.choice(groups[0], len(groups[0]), replace=True),
                rng.choice(groups[1], len(groups[1]), replace=True),
            ]
            values.append(roc_auc_score(y[idx], s[idx]))
    return tuple(np.quantile(values, [0.025, 0.975]))


def evaluate(records, cutoff=CUTOFF):
    """Return per-task discrimination and classification at the supplied cutoff."""
    if not np.isfinite(cutoff):
        raise ValueError("A finite cutoff is required.")
    output = []
    for task, group in _records(records).groupby("task", sort=False):
        y, s = group.label.to_numpy(), group.score.to_numpy()
        case, control = y == 1, y == 0
        high = s >= cutoff
        auc = lo = hi = np.nan
        if case.any() and control.any():
            auc = roc_auc_score(y, s)
            if task == "composite" or str(task).endswith("_longitudinal"):
                lo, hi = auc_interval(y, s, repeats=20000, seed=2026102102)
            else:
                lo, hi = auc_interval(y, s)
        output.append(dict(task=task, n=len(y), cases=int(case.sum()), AUC=auc,
                           AUC_low=lo, AUC_high=hi,
                           sensitivity=high[case].mean() if case.any() else np.nan,
                           specificity=(~high[control]).mean() if control.any() else np.nan))
    return pd.DataFrame(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores")
    parser.add_argument("output")
    parser.add_argument("--development-scores", metavar="CSV",
                        help="Reproduce cutoff selection from the five TIS development outcomes.")
    args = parser.parse_args()
    read_options = {"dtype": {"subject_id": str}, "float_precision": "round_trip"}
    records = pd.read_csv(args.scores, **read_options)
    cutoff = CUTOFF
    if args.development_scores:
        development = pd.read_csv(args.development_scores, **read_options)
        cutoff = select_cutoff(development)
    print(f"MSCI cutoff: {cutoff!r}")
    evaluate(records, cutoff).to_csv(args.output, index=False)
