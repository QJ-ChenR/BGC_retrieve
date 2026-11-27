"""HDBSCAN on verified cosine distances with explicit noise-aware evaluation.

The estimator uses scikit-learn's min_samples convention (including the point
itself). Native -1 labels remain noise. Singleton replacement is a separate
evaluation convention, never a claim that HDBSCAN discovered singleton clusters.
"""

from __future__ import annotations

from numbers import Integral

import numpy as np

from clustering_common import score_partition


SCORE_NAMES = ("homogeneity", "completeness", "v_measure", "ari", "ami")


def _distance_matrix(distances, *, minimum_count=2):
    values = np.asarray(distances)
    if values.dtype.kind not in "biuf":
        raise ValueError("Cosine distances must be a real numeric matrix")
    values = np.asarray(values, dtype=np.float64)
    if (values.ndim != 2 or values.shape[0] != values.shape[1]
            or len(values) < minimum_count):
        raise ValueError(f"Expected an N x N cosine matrix with N >= {minimum_count}")
    if not np.isfinite(values).all() or np.any(values < 0) or np.any(values > 2):
        raise ValueError("Cosine distances must be finite and lie in [0, 2]")
    if not np.allclose(values, values.T, atol=1e-12, rtol=0):
        raise ValueError("Cosine distance matrix must be symmetric")
    if np.any(np.diag(values) != 0):
        raise ValueError("Cosine distance matrix must have a zero diagonal")
    return values


def canonical_density_labels(labels, count=None):
    """Renumber assigned clusters by first occurrence without changing noise."""
    values = np.asarray(labels)
    if (values.ndim != 1 or not len(values)
            or (count is not None and values.shape != (count,))
            or not np.issubdtype(values.dtype, np.integer)
            or np.any(values < -1)):
        raise ValueError("Density labels must be integers >= -1 covering every sample")
    mapping = {}
    return np.array([
        -1 if label == -1 else mapping.setdefault(label, len(mapping))
        for label in values.tolist()
    ], dtype=np.int64)


def fit_hdbscan(distances, *, min_cluster_size, min_samples, cluster_selection_method):
    """Fit on actual pairwise distances, preserving the caller's input array."""
    from sklearn.cluster import HDBSCAN

    values = _distance_matrix(distances)
    count = len(values)
    for name, value, minimum in (("min_cluster_size", min_cluster_size, 2),
                                 ("min_samples", min_samples, 1)):
        if isinstance(value, bool) or not isinstance(value, Integral) or not minimum <= value <= count:
            raise ValueError(f"{name} must be an integer in [{minimum}, {count}]")
    if cluster_selection_method not in {"eom", "leaf"}:
        raise ValueError("cluster_selection_method must be 'eom' or 'leaf'")
    estimator = HDBSCAN(
        min_cluster_size=int(min_cluster_size), min_samples=int(min_samples),
        metric="precomputed", algorithm="brute", copy=True, n_jobs=1,
        alpha=1.0, cluster_selection_epsilon=0.0, allow_single_cluster=False,
        cluster_selection_method=cluster_selection_method,
    ).fit(values)
    labels = canonical_density_labels(estimator.labels_, count)
    probabilities = np.asarray(estimator.probabilities_, dtype=np.float64)
    if (probabilities.shape != (count,) or not np.isfinite(probabilities).all()
            or np.any(probabilities < 0) or np.any(probabilities > 1)
            or np.any(probabilities[labels == -1] != 0)):
        raise ValueError("HDBSCAN returned invalid membership strengths or nonzero noise strengths")
    return {"labels": labels, "probabilities": probabilities.copy()}


def score_density_partition(labels_true, labels, distances):
    """Return full-cohort and assigned-only scores plus evaluation labels.

    Full-cohort scores replace each noise point with its own singleton. Report
    their cluster count separately from the number of native density clusters.
    Assigned-only scores are conditional on coverage and cannot replace the
    full-cohort comparison. An all-noise result is valid, with no assigned score.
    """
    values = _distance_matrix(distances, minimum_count=1)
    truth = list(labels_true)
    count = len(truth)
    if count != len(values):
        raise ValueError("Truth labels and distances must cover the same samples")
    native = canonical_density_labels(labels, count)
    assigned_mask = native >= 0
    assigned_count = int(np.count_nonzero(assigned_mask))
    noise_count = count - assigned_count
    native_count = len(np.unique(native[assigned_mask]))
    evaluation = native.copy()
    evaluation[~assigned_mask] = np.arange(native_count, native_count + noise_count)
    full = score_partition(truth, evaluation, values)
    metrics = {
        "sample_count": count, "true_gcf_count": len(set(truth)), "coverage": 1.0,
        "assigned_count": assigned_count, "assigned_fraction": assigned_count / count,
        "noise_count": noise_count, "noise_fraction": noise_count / count,
        "native_n_clusters": native_count, "evaluation_n_clusters": full["n_clusters"],
        **{f"full_{key}": full[key] for key in SCORE_NAMES},
    }
    if assigned_count:
        indices = np.flatnonzero(assigned_mask)
        assigned = score_partition([truth[i] for i in indices], native[indices],
                                   values[np.ix_(indices, indices)])
        metrics.update({f"assigned_{key}": assigned[key] for key in SCORE_NAMES})
        metrics.update({
            "assigned_true_gcf_count": assigned["true_gcf_count"],
            "assigned_silhouette_cosine": assigned["silhouette_cosine"],
            "assigned_silhouette_reason": assigned["silhouette_reason"],
            "assigned_score_reason": "",
        })
    else:
        reason = "undefined: no samples assigned to density clusters"
        metrics.update({f"assigned_{key}": None for key in SCORE_NAMES})
        metrics.update({
            "assigned_true_gcf_count": 0, "assigned_silhouette_cosine": None,
            "assigned_silhouette_reason": reason, "assigned_score_reason": reason,
        })
    return metrics, evaluation
