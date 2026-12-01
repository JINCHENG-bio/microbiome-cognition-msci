import numpy as np
import pandas as pd
from sklearn.ensemble import RandomForestClassifier


# Order matters: the first ten species form the core panel.
SPECIES = {
    "feature_280": "Bacteroides ovatus",
    "feature_124": "Fusicatenibacter saccharivorans",
    "feature_166": "Ruminococcus_E bromii_B",
    "feature_136": "Mediterraneibacter faecis",
    "feature_138": "Mediterraneibacter torques",
    "feature_228": "Faecalibacterium prausnitzii_D",
    "feature_320": "Bilophila wadsworthia",
    "feature_143": "Roseburia hominis",
    "feature_259": "Phascolarctobacterium faecium",
    "feature_274": "Bacteroides caccae",
    "feature_255": "Ruthenibacterium lactatiformans",
    "feature_312": "Alistipes putredinis",
    "feature_283": "Bacteroides uniformis",
    "feature_263": "Dialister invisus",
    "feature_148": "Ruminococcus_B gnavus",
    "feature_282": "Bacteroides thetaiotaomicron",
}
# Five equally weighted TIS outcomes, maximum mean Youden index; compare without rounding.
CUTOFF = 0.44675850478984613


def _features(table):
    table = table.rename(columns={species: key for key, species in SPECIES.items()})
    if not table.columns.is_unique:
        raise ValueError("Supply each species once, by name or feature ID.")
    return table


def _coordinates(table, n_species):
    cols = list(SPECIES)[:n_species]
    x = table.loc[:, cols].to_numpy(dtype=float)
    if not np.isfinite(x).all():
        raise ValueError("Species coordinates must be finite.")
    return np.round(x - x.mean(axis=1, keepdims=True), 10)


def _task(table, outcome):
    records = table.loc[table[outcome].notna()].copy()
    if not records[outcome].isin([0, 1]).all():
        raise ValueError(f"{outcome} must be 0, 1 or missing.")
    records["label"] = records[outcome].astype(int)
    return records


def _participant_weights(records):
    ids = records["subject_id"]
    if ids.isna().any():
        raise ValueError("Training records require subject_id.")
    return 1.0 / ids.value_counts().loc[ids].to_numpy(dtype=float)


def _fit(table, weights, n_species, seed, depth=6, leaves=32, min_leaf=4, balanced=True):
    if set(table.label) != {0, 1}:
        raise ValueError("Both outcome classes are required in each training task.")
    forest = RandomForestClassifier(
        n_estimators=100, max_features=0.7, max_depth=depth, max_leaf_nodes=leaves,
        min_samples_leaf=min_leaf, class_weight="balanced" if balanced else None,
        random_state=seed, n_jobs=1,
    )
    return forest.fit(_coordinates(table, n_species), table.label, sample_weight=weights.copy())


def fit_msci(baseline, followup, diagnostic_training):
    """Fit the five component forests using the published species panels and weights."""
    baseline, followup, diagnostic_training = map(_features, (baseline, followup, diagnostic_training))
    incident = _task(baseline, "I")
    diagnostic = _task(pd.concat([baseline, followup], ignore_index=True), "D")
    future = pd.concat([_task(followup, label) for label in ("F2020", "F2022")], ignore_index=True)
    d_weights = _participant_weights(diagnostic)
    f_weights = _participant_weights(future)

    # Visit records and diagnostic_training each contribute half the D2 weight, split equally by class.
    if not diagnostic_training["label"].isin([0, 1]).all():
        raise ValueError("The D2 diagnostic training table requires binary labels.")
    combined = pd.concat([diagnostic, diagnostic_training], ignore_index=True)
    weights = np.r_[d_weights, np.ones(len(diagnostic_training))]
    labels = combined["label"].to_numpy()
    for source in (np.arange(len(diagnostic)), np.arange(len(diagnostic), len(combined))):
        for label in (0, 1):
            rows = source[labels[source] == label]
            if not len(rows):
                raise ValueError("Both diagnostic data sources must contain both classes.")
            weights[rows] *= 0.25 / weights[rows].sum()
    weights *= len(combined)
    return {
        "I": _fit(incident, _participant_weights(incident), 10, 20261010),
        "D1": _fit(diagnostic, d_weights, 10, 20261011),
        "D2": _fit(combined, weights, 16, 20261031, depth=4, leaves=16, min_leaf=10, balanced=False),
        "F1": _fit(future, f_weights, 10, 20261012),
        "F2": _fit(future, f_weights, 16, 20261023, depth=3, leaves=16, min_leaf=6),
    }


def predict_msci(model, samples):
    """Score one row per sample, preserving the input index."""
    table = _features(samples)
    core, panel = _coordinates(table, 10), _coordinates(table, 16)
    incident = model["I"].predict_proba(core)[:, 1]
    diagnostic = 0.70 * model["D1"].predict_proba(core)[:, 1] + 0.30 * model["D2"].predict_proba(panel)[:, 1]
    future = 0.65 * model["F1"].predict_proba(core)[:, 1] + 0.35 * model["F2"].predict_proba(panel)[:, 1]
    score = 0.275 * incident + 0.50 * diagnostic + 0.225 * future
    return pd.DataFrame({"MSCI": score, "high_risk": score >= CUTOFF}, index=samples.index)
