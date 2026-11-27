"""Fuse complete, verified native protein/DNA bundles without model inference.

``alpha`` is the DNA *cosine-distance weight*.  Scaling the separately
unit-normalized blocks by square roots makes concatenation implement that
weight exactly in real arithmetic.  The parent distance matrices are reused to
preserve the original clustering geometry, including exact endpoint ties.
"""

from collections.abc import Mapping
from copy import deepcopy
import math
from numbers import Integral, Real
import re

import numpy as np

from clustering_common import cosine_distances
from pca_transform import normalized_projection


GEOMETRY_ATOL = 1e-12
_SOURCE_SHA256 = re.compile(r"[0-9a-fA-F]{64}\Z")
_CONTEXT_KEYS = (
    "prepared_metadata_sha256",
    "annotation_context",
    "annotation_context_scope",
    "annotation_context_datasets",
)


def _sequence(bundle, name, role):
    value = bundle.get(name)
    if isinstance(value, (str, bytes, Mapping)) or value is None:
        raise ValueError(f"{role} bundle requires a sequence of {name}")
    try:
        return list(value)
    except TypeError as exc:
        raise ValueError(f"{role} bundle requires a sequence of {name}") from exc


def _real_matrix(value, name, role):
    try:
        matrix = np.asarray(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{role} {name} must be a real numeric matrix") from exc
    if matrix.dtype.kind not in "iuf" or matrix.ndim != 2:
        raise ValueError(f"{role} {name} must be a real numeric matrix")
    matrix = np.array(matrix, dtype=np.float64, copy=True)
    if not np.isfinite(matrix).all():
        raise ValueError(f"{role} {name} contains nonfinite values")
    return matrix


def _validate_bundle(bundle, routes, role):
    """Check internal alignment before comparing the two complete cohorts."""
    if not isinstance(bundle, Mapping):
        raise ValueError(f"{role} bundle must be a mapping")
    dataset = bundle.get("dataset")
    if not isinstance(dataset, str) or not dataset.strip():
        raise ValueError(f"{role} bundle requires a dataset")
    route = bundle.get("route")
    if not isinstance(route, str) or route not in routes:
        raise ValueError(f"{role} route must be one of {', '.join(sorted(routes))}")

    ids = _sequence(bundle, "ids", role)
    if not ids or any(not isinstance(value, str) or not value.strip() for value in ids):
        raise ValueError(f"{role} sample IDs must be nonempty strings")
    if len(set(ids)) != len(ids):
        raise ValueError(f"{role} sample IDs must be unique")
    rows = _sequence(bundle, "rows", role)
    labels = _sequence(bundle, "labels", role)
    source_indices = _sequence(bundle, "source_row_indices", role)
    count = len(ids)
    if any(len(values) != count for values in (rows, labels, source_indices)):
        raise ValueError(f"{role} IDs, rows, labels and source row indices must align")
    if (any(isinstance(index, (bool, np.bool_)) or not isinstance(index, Integral)
            for index in source_indices)
            or sorted(source_indices) != list(range(count))):
        raise ValueError(f"{role} source row indices must cover each native row exactly once")
    for index, (sample_id, row, label) in enumerate(zip(ids, rows, labels)):
        if not isinstance(row, Mapping):
            raise ValueError(f"{role} row {index} must be a mapping")
        if row.get("sample_id") != sample_id or row.get("dataset") != dataset:
            raise ValueError(f"{role} row {index} sample ID/dataset is not aligned")
        if not isinstance(label, str) or not label.strip() or row.get("gcf_raw") != label:
            raise ValueError(f"{role} row {index} raw GCF label is not aligned")
        original_id = row.get("original_bgc_id")
        if not isinstance(original_id, str) or not original_id.strip():
            raise ValueError(f"{role} row {index} requires original_bgc_id")
        source_sha = row.get("source_sha256")
        if not isinstance(source_sha, str) or not _SOURCE_SHA256.fullmatch(source_sha):
            raise ValueError(f"{role} row {index} requires a valid source_sha256")

    vectors = _real_matrix(bundle.get("vectors"), "vectors", role)
    if vectors.shape[0] != count or vectors.shape[1] < 1:
        raise ValueError(f"{role} vector shape does not match the complete cohort")
    unit, recomputed_distances = cosine_distances(vectors)
    distances = _real_matrix(bundle.get("distances"), "distances", role)
    if distances.shape != (count, count):
        raise ValueError(f"{role} distance shape does not match the complete cohort")
    if (np.any(distances < 0.0) or np.any(distances > 2.0)
            or np.any(np.diag(distances) != 0.0)
            or not np.allclose(distances, distances.T, atol=GEOMETRY_ATOL, rtol=0)):
        raise ValueError(f"{role} distances must be symmetric cosine distances with zero diagonal")
    if not np.allclose(distances, recomputed_distances, atol=GEOMETRY_ATOL, rtol=0):
        raise ValueError(f"{role} distances do not match its aligned vectors")

    provenance = bundle.get("provenance")
    if not isinstance(provenance, Mapping):
        raise ValueError(f"{role} bundle requires provenance")
    expected = {"dataset": dataset, "route": route, "input_count": count,
                "dimension": vectors.shape[1], "coverage": 1.0}
    for key, value in expected.items():
        if key in provenance and provenance[key] != value:
            raise ValueError(f"{role} provenance {key} disagrees with the bundle")
    condition = bundle.get("condition", provenance.get("condition", "raw"))
    if not isinstance(condition, str) or condition not in {"raw", "centered_only"}:
        raise ValueError(f"{role} condition must be raw or centered_only")
    if "condition" in provenance and provenance["condition"] != condition:
        raise ValueError(f"{role} provenance condition disagrees with the bundle")
    return {"dataset": dataset, "route": route, "ids": ids, "rows": rows,
            "labels": labels, "source_row_indices": [int(i) for i in source_indices],
            "vectors": vectors, "unit": unit, "distances": distances,
            "condition": condition, "provenance": provenance}


def center_bundle(bundle):
    """Center one complete native dataset/route exactly as the older baseline.

    The common loader already returns float64 unit vectors. Their supplied
    values are averaged directly along the sample axis, without another L2
    normalization before mean subtraction. ``normalized_projection`` then
    rejects zero/near-zero residual rows and normalizes all remaining rows as
    one condition; no sample is dropped. Inputs and provenance remain unchanged.
    """
    checked = _validate_bundle(bundle, {"esm2", "mac", "dna_full"}, "Centering")
    if checked["condition"] != "raw" or "centering_mean" in bundle:
        raise ValueError("Centering requires raw input; a bundle cannot be centered twice")
    values = checked["vectors"]
    norms = np.linalg.norm(values, axis=1)
    if not np.allclose(norms, 1., rtol=0, atol=GEOMETRY_ATOL):
        raise ValueError("Centering requires the existing unit vectors from the native loader")
    if np.all(values == values[0]):
        raise ValueError("Cosine is undefined after centering an all-constant sample matrix; "
                         "no rows were dropped")
    mean = values.mean(axis=0)
    residual = values - mean
    unit, distances = normalized_projection(residual)
    residual_norms = np.linalg.norm(residual, axis=1)
    provenance = deepcopy(dict(checked["provenance"]))
    provenance.update({
        "condition": "centered_only",
        "preprocessing": "Per-dataset, per-route mean subtraction from existing unit vectors "
                         "in float64, followed by row L2 normalization; no PCA, whitening "
                         "or feature standardization",
        "centering": {
            "fit_scope": "separate full unlabeled dataset/route; transductive",
            "input_condition": "raw", "sample_axis": 0,
            "input_count": len(checked["ids"]), "dimension": values.shape[1],
            "source_sample_ids": list(checked["ids"]),
            "source_row_indices": list(checked["source_row_indices"]),
            "source_artifact_sha256": deepcopy(provenance.get("artifact_sha256", {})),
            "mean": mean.tolist(),
            "residual_norm_range": [float(residual_norms.min()), float(residual_norms.max())],
            "normalization_before_mean": "none; use supplied native unit vectors unchanged",
            "zero_vector_policy": "fail the whole condition on zero/near-zero residual rows; "
                                  "no samples dropped",
        },
    })
    result = deepcopy(dict(bundle))
    result.update(vectors=unit, distances=distances, condition="centered_only",
                  centering_mean=mean.copy(), provenance=provenance)
    return result


def fuse_bundles(protein_bundle, dna_bundle, alpha):
    """Return an independent common-style bundle of weighted concatenated vectors.

    Inputs are complete bundles from ``clustering_common.load_feature_bundle``.
    Protein must be ``esm2`` or ``mac``; DNA must be ``dna_full``.  Every sample,
    source hash and raw label must match.  DNA is reindexed to the protein order;
    no intersection, filtering, reduction or inference is performed. Both
    parents must share ``raw`` or ``centered_only`` preprocessing; centering is
    performed separately beforehand by ``center_bundle``, never on the concat.

    The output vectors are FP64 ``[sqrt(1-alpha)*unit(p), sqrt(alpha)*unit(d)]``.
    Output distances are ``(1-alpha)*Dp + alpha*Dd``, copied exactly from the
    relevant parent at 0/1 and checked against explicit concatenation at 1e-12.
    Both blocks remain present, including a zero block at each endpoint.

    ``source_row_indices`` retains the protein native row mapping for existing
    common consumers.  ``protein_source_row_indices`` and
    ``dna_source_row_indices`` identify both native exports in output order;
    ``dna_bundle_row_indices`` identifies the DNA input-bundle permutation.
    All output arrays/rows/provenance are independent of both input bundles.
    """
    if (isinstance(alpha, (bool, np.bool_)) or not isinstance(alpha, Real)
            or not 0.0 <= alpha <= 1.0 or not math.isfinite(alpha)):
        raise ValueError("alpha must be a finite real DNA weight in [0, 1]")
    alpha = float(alpha)
    protein = _validate_bundle(protein_bundle, {"esm2", "mac"}, "Protein")
    dna = _validate_bundle(dna_bundle, {"dna_full"}, "DNA")
    if protein["dataset"] != dna["dataset"]:
        raise ValueError("Protein and DNA datasets must match")
    if protein["condition"] != dna["condition"]:
        raise ValueError("Protein and DNA conditions must match; raw and centered_only cannot be mixed")
    protein_ids, dna_ids = set(protein["ids"]), set(dna["ids"])
    if protein_ids != dna_ids:
        raise ValueError("Protein and DNA must contain the same complete sample ID set "
                         f"(DNA missing {len(protein_ids - dna_ids)}, "
                         f"DNA extra {len(dna_ids - protein_ids)}); no intersection is allowed")
    dna_by_id = {sample_id: index for index, sample_id in enumerate(dna["ids"])}
    dna_order = [dna_by_id[sample_id] for sample_id in protein["ids"]]
    for protein_row, dna_index in zip(protein["rows"], dna_order):
        dna_row = dna["rows"][dna_index]
        for field in ("source_sha256", "gcf_raw", "original_bgc_id"):
            if protein_row[field] != dna_row[field]:
                raise ValueError(f"Protein/DNA {field} differs for {protein_row['sample_id']}")

    context = {}
    for key in _CONTEXT_KEYS:
        protein_prov, dna_prov = protein["provenance"], dna["provenance"]
        if key in protein_prov and key in dna_prov and protein_prov[key] != dna_prov[key]:
            raise ValueError(f"Protein/DNA provenance {key} differs")
        if key in protein_prov or key in dna_prov:
            context[key] = deepcopy(protein_prov[key] if key in protein_prov else dna_prov[key])

    protein_scale, dna_scale = math.sqrt(1.0 - alpha), math.sqrt(alpha)
    vectors = np.concatenate((protein_scale * protein["unit"],
                              dna_scale * dna["unit"][dna_order]), axis=1)
    aligned_dna_distances = dna["distances"][np.ix_(dna_order, dna_order)]
    if alpha == 0.0:
        distances = protein["distances"].copy()
    elif alpha == 1.0:
        distances = aligned_dna_distances.copy()
    else:
        distances = (1.0 - alpha) * protein["distances"] + alpha * aligned_dna_distances
    _, explicit_distances = cosine_distances(vectors)
    max_distance_error = float(np.max(np.abs(distances - explicit_distances)))
    if not np.allclose(distances, explicit_distances, atol=GEOMETRY_ATOL, rtol=0):
        raise ValueError("Weighted parent distances disagree with concatenated cosine distances "
                         f"(max absolute error {max_distance_error:.3g})")

    route = f"{protein['route']}_dna"
    count, dimension = vectors.shape
    provenance = {
        "dataset": protein["dataset"], "route": route, "input_count": count,
        "dimension": dimension, "coverage": 1.0, "alpha": alpha,
        "condition": protein["condition"],
        "protein_route": protein["route"], "dna_route": dna["route"],
        "protein_dimension": protein["unit"].shape[1],
        "dna_dimension": dna["unit"].shape[1],
        "block_scales": {"protein": protein_scale, "dna": dna_scale},
        "cosine_weights": {"protein": 1.0 - alpha, "dna": alpha},
        "vector_formula": "concat(sqrt(1-alpha)*unit(protein), sqrt(alpha)*unit(dna))",
        "distance_formula": "(1-alpha)*cosine_distance(protein) + alpha*cosine_distance(dna)",
        "normalization": "Separate per-sample L2 normalization in float64 before concatenation",
        "preprocessing": ("raw; no centering or dimensionality reduction"
                          if protein["condition"] == "raw" else
                          "centered_only; each parent dataset/route mean-subtracted separately "
                          "and row L2 normalized before concatenation; no dimensionality reduction"),
        "alignment": "Strict complete ID sets; DNA reordered to protein bundle order",
        "endpoint_distances": "Exact copies of parent distances at alpha=0/1",
        "concatenation_distance_max_abs_error": max_distance_error,
        "geometry_atol": GEOMETRY_ATOL,
        "parents": {"protein": deepcopy(protein["provenance"]),
                    "dna": deepcopy(dna["provenance"])},
        **context,
    }
    return {
        "dataset": protein["dataset"], "route": route, "alpha": alpha,
        "condition": protein["condition"],
        "ids": list(protein["ids"]), "rows": deepcopy(protein["rows"]),
        "labels": list(protein["labels"]), "vectors": vectors, "distances": distances,
        "source_row_indices": list(protein["source_row_indices"]),
        "protein_source_row_indices": list(protein["source_row_indices"]),
        "dna_source_row_indices": [dna["source_row_indices"][index] for index in dna_order],
        "dna_bundle_row_indices": list(dna_order), "provenance": provenance,
    }
