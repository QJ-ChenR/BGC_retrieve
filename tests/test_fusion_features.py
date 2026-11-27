"""Identity-safe protein/DNA fusion and its exact distance interpretation."""

from copy import deepcopy
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from clustering_common import cosine_distances
from fusion_features import center_bundle, fuse_bundles
from pca_transform import normalized_projection


def bundle(route, vectors):
    unit, distances = cosine_distances(vectors)
    count = len(unit)
    ids = [f"sample_{index}" for index in range(count)]
    # Preserve the raw non-breaking space: normalization would change labels.
    labels = ["family\u00a0", "family\u00a0", "other", "third"][:count]
    rows = [{"dataset": "Dataset_H_Test", "sample_id": sample_id,
             "original_bgc_id": f"original_{index}", "source_sha256": f"{index + 1:064x}",
             "gcf_raw": label, "archive_relpath": f"family/{index}.gbk",
             "annotation_status": "needs_review"}
            for index, (sample_id, label) in enumerate(zip(ids, labels))]
    return {"dataset": "Dataset_H_Test", "route": route, "ids": ids, "rows": rows,
            "labels": labels, "vectors": unit, "distances": distances,
            "source_row_indices": list(range(count)),
            "provenance": {"dataset": "Dataset_H_Test", "route": route,
                           "input_count": count, "dimension": unit.shape[1], "coverage": 1.0,
                           "artifact_sha256": {"embeddings.npy": f"{route}_artifact"}}}


def pair():
    protein = bundle("esm2", [[1., 0.], [0., 1.], [-1., 0.], [1., 1.]])
    dna = bundle("dna_full", [[1., 1., 0.], [1., -1., 0.], [0., 1., 1.], [0., 0., 1.]])
    protein["source_row_indices"] = [3, 1, 0, 2]
    dna["source_row_indices"] = [2, 0, 3, 1]
    return protein, dna


def reorder(value, order):
    result = deepcopy(value)
    for field in ("ids", "rows", "labels", "source_row_indices"):
        result[field] = [result[field][index] for index in order]
    result["vectors"] = result["vectors"][order].copy()
    result["distances"] = result["distances"][np.ix_(order, order)].copy()
    return result


class FusionGeometryTests(unittest.TestCase):
    def test_different_dimensions_and_unbalanced_input_norms_use_cosine_weights(self):
        protein, dna = pair()
        # Common bundles are unit vectors; defensively support arbitrary nonzero
        # scales without letting the wider DNA block or magnitude control alpha.
        protein["vectors"] *= np.array([1., 2., 4., 8.])[:, None]
        dna["vectors"] *= np.array([100., .25, 3., 7.])[:, None]
        actual = fuse_bundles(protein, dna, .2)
        self.assertEqual(actual["vectors"].shape, (4, 5))
        self.assertEqual(actual["vectors"].dtype, np.float64)
        p_unit, _ = cosine_distances(protein["vectors"])
        d_unit, _ = cosine_distances(dna["vectors"])
        np.testing.assert_allclose(actual["vectors"][:, :2], np.sqrt(.8) * p_unit,
                                   rtol=0, atol=1e-15)
        np.testing.assert_allclose(actual["vectors"][:, 2:], np.sqrt(.2) * d_unit,
                                   rtol=0, atol=1e-15)
        np.testing.assert_allclose(np.linalg.norm(actual["vectors"], axis=1), 1.,
                                   rtol=0, atol=1e-15)
        expected = .8 * protein["distances"] + .2 * dna["distances"]
        np.testing.assert_array_equal(actual["distances"], expected)
        _, explicit = cosine_distances(actual["vectors"])
        np.testing.assert_allclose(actual["distances"], explicit, rtol=0, atol=1e-12)
        # Scaling the blocks by .8 and .2 would produce squared distance weights.
        _, wrong = cosine_distances(np.concatenate((.8 * p_unit, .2 * d_unit), axis=1))
        self.assertGreater(np.max(np.abs(wrong - expected)), .05)

    def test_shuffled_dna_is_aligned_by_id_with_both_original_row_mappings(self):
        protein, dna = pair()
        expected = fuse_bundles(protein, dna, .3)
        actual = fuse_bundles(protein, reorder(dna, [2, 0, 3, 1]), .3)
        self.assertEqual(actual["ids"], protein["ids"])
        self.assertEqual(actual["rows"], protein["rows"])
        self.assertEqual(actual["labels"], protein["labels"])
        self.assertEqual(actual["source_row_indices"], [3, 1, 0, 2])
        self.assertEqual(actual["protein_source_row_indices"], [3, 1, 0, 2])
        self.assertEqual(actual["dna_source_row_indices"], [2, 0, 3, 1])
        self.assertEqual(actual["dna_bundle_row_indices"], [1, 3, 0, 2])
        np.testing.assert_array_equal(actual["vectors"], expected["vectors"])
        np.testing.assert_array_equal(actual["distances"], expected["distances"])

    def test_endpoints_copy_parent_distances_exactly_even_at_roundoff_ties(self):
        protein, dna = pair()
        # Tiny valid differences must survive the endpoint path, rather than
        # perturbing downstream linkage ties through a fresh matrix multiply.
        protein["distances"][0, 1] += 2e-13
        protein["distances"][1, 0] += 2e-13
        dna["distances"][0, 1] -= 2e-13
        dna["distances"][1, 0] -= 2e-13
        shuffled = reorder(dna, [3, 0, 2, 1])
        for alpha, expected in ((0., protein["distances"]), (1., dna["distances"])):
            with self.subTest(alpha=alpha):
                actual = fuse_bundles(protein, shuffled, alpha)
                np.testing.assert_array_equal(actual["distances"], expected)
                self.assertEqual(actual["vectors"].shape, (4, 5))
                zero_block = actual["vectors"][:, 2:] if alpha == 0 else actual["vectors"][:, :2]
                np.testing.assert_array_equal(zero_block, np.zeros_like(zero_block))

    def test_mac_route_and_provenance_preserve_review_context(self):
        protein, dna = pair()
        protein["route"] = protein["provenance"]["route"] = "mac"
        context = {"annotation_status": "needs_review", "annotation_complete": False,
                   "unresolved_asdomain_count": 2, "unresolved_sample_ids": ["sample_3"],
                   "review_policy": "retain"}
        for value in (protein, dna):
            value["provenance"].update({"annotation_context": deepcopy(context),
                "annotation_context_scope": "entire prepared cohort, not only this dataset/route",
                "annotation_context_datasets": ["Dataset_G_Test", "Dataset_H_Test"],
                "prepared_metadata_sha256": "f" * 64})
        actual = fuse_bundles(protein, dna, .25)
        self.assertEqual(actual["route"], "mac_dna")
        self.assertEqual(actual["alpha"], .25)
        self.assertEqual(actual["provenance"]["annotation_context"], context)
        self.assertEqual(actual["provenance"]["annotation_context_datasets"],
                         ["Dataset_G_Test", "Dataset_H_Test"])
        self.assertEqual(actual["provenance"]["parents"],
                         {"protein": protein["provenance"], "dna": dna["provenance"]})
        self.assertEqual(actual["provenance"]["cosine_weights"], {"protein": .75, "dna": .25})
        self.assertIn("sqrt(alpha)", actual["provenance"]["vector_formula"])
        self.assertLessEqual(actual["provenance"]["concatenation_distance_max_abs_error"], 1e-12)

    def test_inputs_are_not_mutated_and_outputs_do_not_alias_them(self):
        protein, dna = pair()
        before = deepcopy((protein, dna))
        for value in (protein, dna):
            value["vectors"].flags.writeable = False
            value["distances"].flags.writeable = False
        actual = fuse_bundles(protein, dna, .4)
        actual["vectors"][0, 0] = 17
        actual["distances"][0, 1] = 17
        actual["rows"][0]["gcf_raw"] = "changed"
        actual["provenance"]["parents"]["protein"]["artifact_sha256"]["embeddings.npy"] = "changed"
        actual["ids"][0] = "changed"
        actual["labels"][0] = "changed"
        actual["source_row_indices"][0] = -1
        for value, original in zip((protein, dna), before):
            for key in value:
                if key in ("vectors", "distances"):
                    np.testing.assert_array_equal(value[key], original[key])
                else:
                    self.assertEqual(value[key], original[key])


class FusionValidationTests(unittest.TestCase):
    def test_invalid_alpha_values(self):
        protein, dna = pair()
        for alpha in (-.01, 1.01, 10 ** 1000, float("nan"), float("inf"), -float("inf"),
                      True, np.bool_(False), "0.5", .5 + 0j, None, np.array(.5)):
            with self.subTest(alpha=alpha), self.assertRaisesRegex(ValueError, "alpha"):
                fuse_bundles(protein, dna, alpha)

    def test_id_sets_must_be_complete_without_silent_intersection(self):
        protein, dna = pair()
        replaced = deepcopy(dna)
        replaced["ids"][3] = replaced["rows"][3]["sample_id"] = "extra_sample"
        with self.assertRaisesRegex(ValueError, "complete sample ID set"):
            fuse_bundles(protein, replaced, .5)
        # An internally valid smaller bundle still cannot drop a protein sample.
        missing = bundle("dna_full", dna["vectors"][:3])
        with self.assertRaisesRegex(ValueError, "complete sample ID set"):
            fuse_bundles(protein, missing, .5)
        duplicate = deepcopy(dna)
        duplicate["ids"][3] = duplicate["ids"][0]
        with self.assertRaisesRegex(ValueError, "unique"):
            fuse_bundles(protein, duplicate, .5)

    def test_conflicting_source_hashes_raw_labels_and_original_ids_are_rejected(self):
        for field, replacement in (("source_sha256", "a" * 64), ("gcf_raw", "family "),
                                   ("original_bgc_id", "different_original")):
            protein, dna = pair()
            dna["rows"][0][field] = replacement
            if field == "gcf_raw":
                dna["labels"][0] = replacement
            with self.subTest(field=field), self.assertRaisesRegex(ValueError, field):
                fuse_bundles(protein, dna, .5)

    def test_dataset_and_route_contract(self):
        protein, dna = pair()
        wrong_dataset = deepcopy(dna)
        wrong_dataset["dataset"] = wrong_dataset["provenance"]["dataset"] = "Dataset_B_Test"
        for row in wrong_dataset["rows"]:
            row["dataset"] = "Dataset_B_Test"
        with self.assertRaisesRegex(ValueError, "datasets must match"):
            fuse_bundles(protein, wrong_dataset, .5)
        for role, route in (("protein", "dna_full"), ("protein", "esm2_dna"),
                            ("dna", "esm2"), ("dna", "dna_window")):
            bad_protein, bad_dna = pair()
            (bad_protein if role == "protein" else bad_dna)["route"] = route
            with self.subTest(role=role, route=route), self.assertRaisesRegex(ValueError, "route"):
                fuse_bundles(bad_protein, bad_dna, .5)

    def test_internally_misaligned_or_invalid_row_metadata_is_rejected(self):
        mutations = {
            "sample ID": lambda d: d["rows"][0].update(sample_id="different"),
            "row dataset": lambda d: d["rows"][0].update(dataset="different"),
            "raw label": lambda d: d["labels"].__setitem__(0, "different"),
            "invalid SHA": lambda d: d["rows"][0].update(source_sha256="not_a_sha"),
            "missing SHA": lambda d: d["rows"][0].pop("source_sha256"),
            "missing row": lambda d: d["rows"].pop(),
            "duplicate source row": lambda d: d.update(source_row_indices=[0, 1, 1, 3]),
            "missing source row": lambda d: d.update(source_row_indices=[0, 1, 2, 4]),
            "bool source row": lambda d: d.update(source_row_indices=[False, 1, 2, 3]),
            "wrong dimension metadata": lambda d: d["provenance"].update(dimension=999),
            "incomplete coverage": lambda d: d["provenance"].update(coverage=.9),
        }
        for name, mutate in mutations.items():
            protein, dna = pair()
            mutate(dna)
            with self.subTest(name=name), self.assertRaises(ValueError):
                fuse_bundles(protein, dna, .5)

    def test_nonfinite_zero_complex_and_malformed_vectors_are_rejected(self):
        invalid = (np.zeros((4, 3)), np.full((4, 3), np.nan), np.full((4, 3), np.inf),
                   np.ones((4, 3), dtype=complex), np.ones((4, 3), dtype=bool),
                   np.ones((3, 3)), np.ones(4), np.empty((4, 0)))
        for vectors in invalid:
            protein, dna = pair()
            dna["vectors"] = vectors
            with self.subTest(shape=vectors.shape, dtype=vectors.dtype), self.assertRaises(ValueError):
                fuse_bundles(protein, dna, .5)

    def test_invalid_or_stale_parent_distances_are_rejected(self):
        protein, dna = pair()
        asymmetric = dna["distances"].copy()
        asymmetric[0, 1] += .1
        stale = dna["distances"].copy()
        stale[0, 1] = stale[1, 0] = .1
        for matrix in (np.eye(4), np.ones((3, 3)), np.full((4, 4), np.nan),
                       np.full((4, 4), -.1), asymmetric, stale,
                       dna["distances"].astype(complex)):
            bad = deepcopy(dna)
            bad["distances"] = matrix
            with self.subTest(shape=matrix.shape), self.assertRaises(ValueError):
                fuse_bundles(protein, bad, .5)

    def test_annotation_context_is_never_silently_lost_or_conflicted(self):
        protein, dna = pair()
        context = {"annotation_complete": False, "unresolved_sample_ids": ["sample_3"]}
        dna["provenance"]["annotation_context"] = deepcopy(context)
        actual = fuse_bundles(protein, dna, .5)
        self.assertEqual(actual["provenance"]["annotation_context"], context)
        actual["provenance"]["annotation_context"]["unresolved_sample_ids"].clear()
        self.assertEqual(dna["provenance"]["annotation_context"], context)
        protein["provenance"]["annotation_context"] = {"annotation_complete": True}
        with self.assertRaisesRegex(ValueError, "annotation_context"):
            fuse_bundles(protein, dna, .5)


class CenteredFusionTests(unittest.TestCase):
    def test_mean_is_per_coordinate_across_samples_and_matches_existing_projection(self):
        for route in ("esm2", "mac", "dna_full"):
            with self.subTest(route=route):
                source = bundle(route, [[1., 0.], [0., 1.], [-1., 0.]])
                actual = center_bundle(source)
                np.testing.assert_array_equal(actual["centering_mean"], [0., 1. / 3.])
                residual = source["vectors"] - np.array([0., 1. / 3.])
                expected_unit, expected_distances = normalized_projection(residual)
                np.testing.assert_array_equal(actual["vectors"], expected_unit)
                np.testing.assert_array_equal(actual["distances"], expected_distances)
                self.assertEqual(actual["vectors"].shape, source["vectors"].shape)
                self.assertEqual(actual["condition"], "centered_only")
                self.assertEqual(actual["route"], route)
                self.assertEqual(actual["provenance"]["centering"]["sample_axis"], 0)

    def test_mean_uses_supplied_float64_unit_values_without_another_normalization(self):
        source, _ = pair()
        epsilon = np.finfo(np.float64).eps
        source["vectors"] *= np.array([1. + 4 * epsilon, 1. - 3 * epsilon,
                                       1. + 2 * epsilon, 1. - epsilon])[:, None]
        expected_mean = source["vectors"].mean(axis=0)
        normalized_again, _ = cosine_distances(source["vectors"])
        self.assertFalse(np.array_equal(expected_mean, normalized_again.mean(axis=0)))
        actual = center_bundle(source)
        np.testing.assert_array_equal(actual["centering_mean"], expected_mean)
        expected_unit, expected_distances = normalized_projection(source["vectors"] - expected_mean)
        np.testing.assert_array_equal(actual["vectors"], expected_unit)
        np.testing.assert_array_equal(actual["distances"], expected_distances)

    def test_centering_retains_source_identity_and_context_without_mutation_or_aliasing(self):
        source, _ = pair()
        source["provenance"]["annotation_context"] = {
            "annotation_complete": False, "unresolved_sample_ids": ["sample_3"]}
        original = deepcopy(source)
        source["vectors"].flags.writeable = False
        source["distances"].flags.writeable = False
        actual = center_bundle(source)
        for key in ("ids", "rows", "labels", "source_row_indices"):
            self.assertEqual(actual[key], source[key])
        provenance = actual["provenance"]
        self.assertEqual(provenance["artifact_sha256"], source["provenance"]["artifact_sha256"])
        self.assertEqual(provenance["annotation_context"], source["provenance"]["annotation_context"])
        self.assertEqual(provenance["centering"]["source_sample_ids"], source["ids"])
        self.assertEqual(provenance["centering"]["source_row_indices"], source["source_row_indices"])
        self.assertEqual(provenance["centering"]["mean"], actual["centering_mean"].tolist())
        actual["vectors"][0, 0] = 17
        actual["distances"][0, 1] = 17
        actual["centering_mean"][0] = 17
        actual["ids"][0] = "changed"
        actual["rows"][0]["gcf_raw"] = "changed"
        actual["labels"][0] = "changed"
        actual["source_row_indices"][0] = -1
        provenance["artifact_sha256"]["embeddings.npy"] = "changed"
        provenance["annotation_context"]["unresolved_sample_ids"].clear()
        for key in original:
            if key in ("vectors", "distances"):
                np.testing.assert_array_equal(source[key], original[key])
            else:
                self.assertEqual(source[key], original[key])

    def test_centered_parents_fuse_with_exact_endpoints_and_centered_provenance(self):
        protein, dna = [center_bundle(value) for value in pair()]
        shuffled = reorder(dna, [2, 0, 3, 1])
        for alpha in (0., .25, .5, 1.):
            with self.subTest(alpha=alpha):
                actual = fuse_bundles(protein, shuffled, alpha)
                expected = ((1. - alpha) * protein["distances"] + alpha * dna["distances"])
                np.testing.assert_array_equal(actual["distances"], expected)
                self.assertEqual(actual["condition"], "centered_only")
                self.assertEqual(actual["provenance"]["condition"], "centered_only")
                self.assertIn("each parent", actual["provenance"]["preprocessing"])
                for parent in ("protein", "dna"):
                    self.assertEqual(actual["provenance"]["parents"][parent]["condition"], "centered_only")
                self.assertEqual(actual["ids"], protein["ids"])
                self.assertEqual(actual["dna_source_row_indices"], dna["source_row_indices"])

    def test_mixed_or_conflicting_preprocessing_conditions_are_rejected(self):
        protein, dna = pair()
        for left, right in ((center_bundle(protein), dna), (protein, center_bundle(dna))):
            with self.assertRaisesRegex(ValueError, "conditions must match"):
                fuse_bundles(left, right, .5)
        conflicting = deepcopy(protein)
        conflicting["condition"] = "raw"
        conflicting["provenance"]["condition"] = "centered_only"
        with self.assertRaisesRegex(ValueError, "condition disagrees"):
            fuse_bundles(conflicting, dna, .5)
        unsupported = deepcopy(protein)
        unsupported["condition"] = "pca95"
        with self.assertRaisesRegex(ValueError, "condition must be"):
            fuse_bundles(unsupported, dna, .5)

    def test_zero_and_near_zero_residuals_fail_the_whole_condition(self):
        fixtures = (
            bundle("esm2", [[1., 2., 3.]] * 3),
            bundle("mac", [[1., 0.], [1., 1e-8], [1., -1e-8]]),
            bundle("dna_full", [[1., 1e-30], [1., 1e-8], [1., -1e-8]]),
        )
        near_zero = fixtures[-1]["vectors"] - fixtures[-1]["vectors"].mean(axis=0)
        self.assertGreater(np.linalg.norm(near_zero[0]), 0.)
        for source in fixtures:
            original = deepcopy(source)
            with self.subTest(route=source["route"]), self.assertRaisesRegex(ValueError, "no rows were dropped"):
                center_bundle(source)
            np.testing.assert_array_equal(source["vectors"], original["vectors"])
            self.assertEqual(source["ids"], original["ids"])
            self.assertNotIn("condition", source)

    def test_double_centering_and_nonunit_raw_inputs_are_rejected(self):
        source, _ = pair()
        centered = center_bundle(source)
        with self.assertRaisesRegex(ValueError, "cannot be centered twice"):
            center_bundle(centered)
        # Do not silently repair missing condition labels on an existing transform.
        centered.pop("condition")
        centered["provenance"].pop("condition")
        with self.assertRaisesRegex(ValueError, "cannot be centered twice"):
            center_bundle(centered)
        source["vectors"] *= 2.
        with self.assertRaisesRegex(ValueError, "existing unit vectors"):
            center_bundle(source)

    def test_raw_default_and_explicit_condition_preserve_previous_geometry(self):
        protein, dna = pair()
        default = fuse_bundles(protein, dna, .3)
        for source in (protein, dna):
            source["condition"] = source["provenance"]["condition"] = "raw"
        explicit = fuse_bundles(protein, dna, .3)
        np.testing.assert_array_equal(default["vectors"], explicit["vectors"])
        np.testing.assert_array_equal(default["distances"], explicit["distances"])
        np.testing.assert_array_equal(explicit["distances"], .7 * protein["distances"] + .3 * dna["distances"])
        self.assertEqual(default["condition"], "raw")
        self.assertEqual(explicit["provenance"]["preprocessing"], "raw; no centering or dimensionality reduction")


if __name__ == "__main__":
    unittest.main()
