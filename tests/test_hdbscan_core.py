"""Verify real precomputed fitting and full-cohort evaluation of rejected points."""

from pathlib import Path
import sys
import unittest
from unittest import mock

import numpy as np
from sklearn.cluster import HDBSCAN
from sklearn.metrics import adjusted_rand_score, homogeneity_completeness_v_measure

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import hdbscan_core as core


def separated_distances():
    # Two dense triples plus a point far from both, expressed as distances.
    matrix = np.full((7, 7), 1.5)
    matrix[:3, :3] = [[0, .01, .02], [.01, 0, .015], [.02, .015, 0]]
    matrix[3:6, 3:6] = [[0, .03, .02], [.03, 0, .025], [.02, .025, 0]]
    matrix[6, :6] = matrix[:6, 6] = 1.9
    np.fill_diagonal(matrix, 0)
    return matrix


class HDBSCANFitTests(unittest.TestCase):
    def test_real_precomputed_fit_preserves_geometry_and_matches_reference(self):
        distances = separated_distances()
        before = distances.copy()
        distances.flags.writeable = False
        actual = core.fit_hdbscan(distances, min_cluster_size=2, min_samples=2,
                                  cluster_selection_method="eom")
        reference = HDBSCAN(min_cluster_size=2, min_samples=2, metric="precomputed",
                            algorithm="brute", copy=True).fit(before.copy())
        np.testing.assert_array_equal(distances, before)
        np.testing.assert_array_equal(actual["labels"],
                                      core.canonical_density_labels(reference.labels_))
        np.testing.assert_array_equal(actual["probabilities"], reference.probabilities_)
        self.assertEqual(actual["labels"].dtype, np.int64)
        self.assertEqual(actual["probabilities"].dtype, np.float64)
        np.testing.assert_array_equal(actual["labels"][:6], [0, 0, 0, 1, 1, 1])
        self.assertEqual(actual["labels"][6], -1)
        self.assertEqual(actual["probabilities"][6], 0)

    def test_eom_and_leaf_accept_repeated_zero_distance_points(self):
        distances = np.array([[0., 0., 1., 1.], [0., 0., 1., 1.],
                              [1., 1., 0., 0.], [1., 1., 0., 0.]])
        for method in ("eom", "leaf"):
            with self.subTest(method=method):
                result = core.fit_hdbscan(distances, min_cluster_size=2, min_samples=2,
                                         cluster_selection_method=method)
                np.testing.assert_array_equal(result["labels"], [0, 0, 1, 1])
                self.assertTrue(np.isfinite(result["probabilities"]).all())

    def test_invalid_distance_matrices_and_parameter_ranges_are_rejected(self):
        valid = separated_distances()
        asymmetric = valid.copy()
        asymmetric[0, 1] = .2
        nonzero_diagonal = valid.copy()
        nonzero_diagonal[0, 0] = .01
        bad_distances = (np.zeros((2, 3)), np.zeros((1, 1)), np.full((2, 2), np.nan),
                         np.array([[0, -1], [-1, 0]]), np.array([[0, 3], [3, 0]]),
                         asymmetric, nonzero_diagonal, valid.astype(complex))
        for distances in bad_distances:
            with self.subTest(distances=distances):
                with self.assertRaises(ValueError):
                    core.fit_hdbscan(distances, min_cluster_size=2, min_samples=2,
                                     cluster_selection_method="eom")
        for key, value in (("min_cluster_size", 1), ("min_cluster_size", 8),
                           ("min_cluster_size", True), ("min_samples", 0),
                           ("min_samples", 8), ("min_samples", 2.5),
                           ("cluster_selection_method", "unknown")):
            kwargs = dict(min_cluster_size=2, min_samples=2, cluster_selection_method="eom")
            kwargs[key] = value
            with self.subTest(kwargs=kwargs), self.assertRaises(ValueError):
                core.fit_hdbscan(valid, **kwargs)

    def test_invalid_estimator_labels_and_membership_strengths_are_rejected(self):
        for labels, probabilities in (([-2, 0], [0., 1.]), ([-3, 0], [0., 1.]),
                                      ([-1, 0], [.1, 1.]), ([0, 1], [np.nan, 1.]),
                                      ([0, 1], [0., 1.1]), ([0, 1], [1.])):
            fitted = mock.Mock(labels_=np.array(labels), probabilities_=np.array(probabilities))
            with mock.patch("sklearn.cluster.HDBSCAN") as estimator:
                estimator.return_value.fit.return_value = fitted
                with self.subTest(labels=labels, probabilities=probabilities), self.assertRaises(ValueError):
                    core.fit_hdbscan([[0, 1], [1, 0]], min_cluster_size=2, min_samples=1,
                                     cluster_selection_method="eom")


class DensityScoringTests(unittest.TestCase):
    def setUp(self):
        self.distances = np.full((6, 6), .8)
        np.fill_diagonal(self.distances, 0)
        self.truth = ["a", "a", "b", "b", "c", "c"]

    def test_mixed_noise_remains_native_and_gets_distinct_evaluation_singletons(self):
        labels = np.array([7, 7, -1, -1, 12, 12])
        original = labels.copy()
        metrics, evaluation = core.score_density_partition(self.truth, labels, self.distances)
        np.testing.assert_array_equal(labels, original)
        np.testing.assert_array_equal(evaluation, [0, 0, 2, 3, 1, 1])
        self.assertEqual(metrics["native_n_clusters"], 2)
        self.assertEqual(metrics["evaluation_n_clusters"], 4)
        self.assertEqual(metrics["coverage"], 1)
        self.assertEqual(metrics["assigned_count"], 4)
        self.assertAlmostEqual(metrics["assigned_fraction"], 4 / 6)
        self.assertAlmostEqual(metrics["noise_fraction"], 2 / 6)
        self.assertEqual(metrics["assigned_v_measure"], 1)
        self.assertEqual(metrics["assigned_ari"], 1)
        self.assertLess(metrics["full_v_measure"], 1)
        h, c, v = homogeneity_completeness_v_measure(self.truth, evaluation)
        self.assertEqual(metrics["full_homogeneity"], h)
        self.assertEqual(metrics["full_completeness"], c)
        self.assertEqual(metrics["full_v_measure"], v)
        self.assertEqual(metrics["full_ari"], adjusted_rand_score(self.truth, evaluation))

    def test_all_noise_is_valid_and_assigned_scores_are_explicitly_undefined(self):
        metrics, evaluation = core.score_density_partition(self.truth, [-1] * 6, self.distances)
        np.testing.assert_array_equal(evaluation, np.arange(6))
        self.assertEqual(metrics["native_n_clusters"], 0)
        self.assertEqual(metrics["evaluation_n_clusters"], 6)
        self.assertEqual(metrics["noise_count"], 6)
        self.assertEqual(metrics["noise_fraction"], 1)
        self.assertEqual(metrics["assigned_fraction"], 0)
        for key in core.SCORE_NAMES:
            self.assertIsNone(metrics[f"assigned_{key}"])
        self.assertIsNone(metrics["assigned_silhouette_cosine"])
        self.assertIn("no samples assigned", metrics["assigned_score_reason"])
        self.assertEqual(metrics["full_ari"], 0)

    def test_no_noise_preserves_full_cohort_scores_and_count(self):
        metrics, evaluation = core.score_density_partition(self.truth, [9, 9, 3, 3, 20, 20],
                                                           self.distances)
        np.testing.assert_array_equal(evaluation, [0, 0, 1, 1, 2, 2])
        self.assertEqual(metrics["native_n_clusters"], 3)
        self.assertEqual(metrics["evaluation_n_clusters"], 3)
        self.assertEqual(metrics["assigned_fraction"], 1)
        self.assertEqual(metrics["noise_count"], 0)
        for key in core.SCORE_NAMES:
            self.assertEqual(metrics[f"full_{key}"], metrics[f"assigned_{key}"])
        self.assertEqual(metrics["full_v_measure"], 1)

    def test_single_assigned_cluster_has_no_silhouette(self):
        metrics, _ = core.score_density_partition(self.truth, [4, 4, 4, 4, -1, -1],
                                                  self.distances)
        self.assertEqual(metrics["native_n_clusters"], 1)
        self.assertIsNone(metrics["assigned_silhouette_cosine"])
        self.assertIn("requires 2", metrics["assigned_silhouette_reason"])
        self.assertEqual(metrics["assigned_score_reason"], "")

    def test_invalid_labels_or_coverage_do_not_silently_drop_samples(self):
        for labels in ([0, 0], [-2] * 6, [0.] * 6, [True] * 6):
            with self.subTest(labels=labels), self.assertRaises(ValueError):
                core.score_density_partition(self.truth, labels, self.distances)
        with self.assertRaises(ValueError):
            core.score_density_partition(self.truth[:-1], [0] * 6, self.distances)


if __name__ == "__main__":
    unittest.main()
