"""Exercise complete-cohort HDBSCAN outputs and transform/parameter failures."""

from collections import defaultdict
import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cluster_hdbscan as pipeline
import clustering_common as common
from pca_transform import fit_pca, normalized_projection


class HDBSCANPipelineTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="hdbscan-pipeline-test-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.cohort = self.root / "cohort.tsv"
        self.cohort.write_text("synthetic cohort provenance fixture\n", encoding="utf-8")

    def bundle(self, values=None):
        if values is None:
            values = np.random.default_rng(71).normal(size=(12, 5))
        unit, distances = common.cosine_distances(values)
        count = len(unit)
        rows = [{"sample_id": f"bgc_{i:02d}", "original_bgc_id": f"original_{i}",
                 "gcf_raw": "family\u00a0" if i < count // 2 else "second",
                 "dataset": "Dataset_H_Reclassification", "source_sha256": f"{i:064x}"}
                for i in range(count)]
        context = {"annotation_status": "needs_review", "annotation_complete": False,
                   "unresolved_asdomain_count": 2, "unresolved_sample_ids": [rows[0]["sample_id"]],
                   "review_policy": "retain"}
        return {"dataset": rows[0]["dataset"], "route": "esm2", "rows": rows,
                "ids": [r["sample_id"] for r in rows], "labels": [r["gcf_raw"] for r in rows],
                "vectors": unit, "distances": distances,
                "source_row_indices": list(reversed(range(count))),
                "provenance": {"dataset": rows[0]["dataset"], "route": "esm2",
                               "artifact_sha256": {}, "annotation_context": context,
                               "prepared_metadata_sha256": "a" * 64}}

    def args(self, *, conditions=("raw", "centered_only", "pca95"), output="results",
             sizes=(2,), samples=(2,), methods=("eom", "leaf")):
        return pipeline.build_parser().parse_args([
            "--cohort", str(self.cohort), "--output", str(self.root / output),
            "--datasets", "H", "--routes", "esm2", "--no-plots",
            "--conditions", *conditions, "--min-cluster-sizes", *map(str, sizes),
            "--min-samples", *map(str, samples), "--selection-methods", *methods,
        ])

    def run_bundle(self, bundle, args):
        with mock.patch.object(pipeline.common, "load_inputs", return_value=[bundle]), \
                contextlib.redirect_stdout(io.StringIO()):
            return pipeline.run(args)

    def test_three_spaces_match_existing_pca_and_preserve_complete_membership_provenance(self):
        bundle = self.bundle()
        output = self.run_bundle(bundle, self.args())
        directory = output / bundle["dataset"] / bundle["route"]
        fit = fit_pca(bundle["vectors"])
        selected = int(np.searchsorted(np.cumsum(fit["explained_variance_ratio"]), .95)) + 1
        expected = {
            "raw": (bundle["vectors"], bundle["distances"]),
            "centered_only": normalized_projection(bundle["vectors"] - fit["mean"]),
            "pca95": normalized_projection(fit["scores"][:, :selected]),
        }
        conditions = common.read_tsv(output / "conditions.tsv")
        self.assertEqual({r["condition"] for r in conditions}, set(expected))
        self.assertEqual(int(next(r for r in conditions if r["condition"] == "pca95")["n_components"]), selected)
        self.assertGreaterEqual(fit["explained_variance_ratio"][:selected].sum(), .95)
        self.assertLess(fit["explained_variance_ratio"][:selected - 1].sum(), .95)
        for name, (unit, distances) in expected.items():
            np.testing.assert_array_equal(np.load(directory / name / "unit_vectors.npy"), unit)
            np.testing.assert_array_equal(np.load(directory / name / "cosine_distances.npy"), distances)
            assignments = common.read_tsv(directory / name / "clusters.tsv")
            by_run = defaultdict(list)
            for row in assignments:
                by_run[row["run_id"]].append(row)
            self.assertEqual(len(by_run), 2)
            for members in by_run.values():
                self.assertEqual([r["sample_id"] for r in members], bundle["ids"])
                self.assertEqual([r["gcf_raw"] for r in members], bundle["labels"])
                noise = [r for r in members if int(r["cluster_id"]) == -1]
                self.assertEqual(len({r["evaluation_cluster_id"] for r in noise}), len(noise))
                self.assertTrue(all(int(r["is_noise"]) == 1 and float(r["membership_strength"]) == 0 for r in noise))
                self.assertFalse({r["evaluation_cluster_id"] for r in noise} &
                                 {r["evaluation_cluster_id"] for r in members if int(r["cluster_id"]) >= 0})
        metrics = common.read_tsv(output / "metrics.tsv")
        self.assertEqual(len(metrics), 6)
        self.assertTrue(all(int(r["sample_count"]) == len(bundle["ids"]) and float(r["coverage"]) == 1
                            for r in metrics))
        metadata = common.read_json(output / "metadata.json")
        self.assertEqual(metadata["status"], "complete")
        self.assertEqual(metadata["inputs"][0], bundle["provenance"])
        self.assertEqual(metadata["cohort"]["sha256"], common.file_sha256(self.cohort))
        for name in ("cluster_hdbscan.py", "hdbscan_core.py", "pca_transform.py"):
            self.assertEqual(metadata["source_sha256"][name],
                             common.file_sha256(Path(pipeline.__file__).with_name(name)))
        for relative, digest in metadata["artifact_sha256"].items():
            self.assertEqual(common.file_sha256(output / relative), digest)
        self.assertIn("needs_review", (output / "summary.md").read_text())

    def test_all_noise_remains_complete_with_distinct_evaluation_labels_and_empty_subset_scores(self):
        bundle = self.bundle()
        count = len(bundle["ids"])
        result = {"labels": np.full(count, -1, dtype=np.int64), "probabilities": np.zeros(count)}
        with mock.patch.object(pipeline, "fit_hdbscan", return_value=result):
            output = self.run_bundle(bundle, self.args(conditions=("raw",), methods=("eom",)))
        self.assertEqual(common.read_json(output / "metadata.json")["status"], "complete")
        metric = common.read_tsv(output / "metrics.tsv")[0]
        self.assertEqual(int(metric["native_n_clusters"]), 0)
        self.assertEqual(int(metric["evaluation_n_clusters"]), count)
        self.assertEqual(float(metric["assigned_fraction"]), 0)
        self.assertEqual(metric["assigned_v_measure"], "")
        self.assertIn("no samples assigned", metric["assigned_score_reason"])
        rows = common.read_tsv(output / bundle["dataset"] / bundle["route"] / "raw/clusters.tsv")
        self.assertTrue(all(r["cluster_id"] == "-1" for r in rows))
        self.assertEqual(len({r["evaluation_cluster_id"] for r in rows}), count)

    def test_zero_centering_and_zero_rank_fail_conditions_without_dropping_raw_samples(self):
        bundle = self.bundle(np.tile([1., 0., 0.], (8, 1)))
        output = self.run_bundle(bundle, self.args(methods=("eom",)))
        metadata = common.read_json(output / "metadata.json")
        self.assertEqual(metadata["status"], "complete_with_condition_failures")
        conditions = {r["condition"]: r for r in common.read_tsv(output / "conditions.tsv")}
        self.assertEqual(conditions["raw"]["status"], "complete")
        self.assertEqual(conditions["centered_only"]["status"], "failed")
        self.assertEqual(conditions["pca95"]["status"], "failed")
        self.assertIn("no rows were dropped", conditions["centered_only"]["reason"])
        metrics = common.read_tsv(output / "metrics.tsv")
        self.assertEqual(len(metrics), 1)
        self.assertEqual(int(metrics[0]["sample_count"]), 8)

    def test_raw_only_never_fits_pca(self):
        bundle = self.bundle()
        with mock.patch.object(pipeline, "fit_pca", side_effect=AssertionError("SVD not requested")) as fit:
            output = self.run_bundle(bundle, self.args(conditions=("raw",), methods=("eom",)))
        fit.assert_not_called()
        directory = output / bundle["dataset"] / bundle["route"]
        self.assertFalse((directory / "mean.npy").exists())
        self.assertFalse((directory / "transform.npz").exists())

    def test_pca_solver_failure_does_not_discard_centering(self):
        with mock.patch.object(pipeline, "fit_pca", side_effect=np.linalg.LinAlgError("synthetic SVD failure")):
            output = self.run_bundle(self.bundle(), self.args(methods=("eom",)))
        conditions = {r["condition"]: r for r in common.read_tsv(output / "conditions.tsv")}
        self.assertEqual(conditions["centered_only"]["status"], "complete")
        self.assertEqual(conditions["pca95"]["status"], "failed")
        self.assertIn("synthetic SVD failure", conditions["pca95"]["reason"])
        self.assertEqual({r["condition"] for r in common.read_tsv(output / "metrics.tsv")},
                         {"raw", "centered_only"})

    def test_oversized_parameters_are_skipped_and_all_skipped_has_explicit_status(self):
        bundle = self.bundle()
        partial = self.run_bundle(bundle, self.args(conditions=("raw",), sizes=(2, 99),
                                                   methods=("eom",), output="partial"))
        records = common.read_tsv(partial / "runs.tsv")
        self.assertEqual([r["status"] for r in records], ["complete", "skipped"])
        self.assertEqual(records[1]["min_cluster_size"], "99")
        self.assertIn("no clamping", records[1]["reason"])
        skipped = self.run_bundle(bundle, self.args(conditions=("raw",), samples=(99,),
                                                   methods=("eom",), output="all_skipped"))
        self.assertEqual(common.read_json(skipped / "metadata.json")["status"], "no_completed_runs")
        self.assertEqual(common.read_json(skipped / "status.json")["status"], "no_completed_runs")
        self.assertEqual(common.read_tsv(skipped / "metrics.tsv"), [])

    def test_invalid_or_duplicate_parameters_fail_before_loading_or_output_creation(self):
        for name, value in (("min_cluster_sizes", [1]), ("min_cluster_sizes", [2, 2]),
                            ("min_samples", [0]), ("min_samples", [2, 2]),
                            ("conditions", ["raw", "raw"]), ("conditions", ["umap"]),
                            ("selection_methods", ["eom", "eom"])):
            args = self.args()
            setattr(args, name, value)
            with mock.patch.object(pipeline.common, "load_inputs") as loader:
                with self.subTest(name=name, value=value), self.assertRaises(ValueError):
                    pipeline.run(args)
                loader.assert_not_called()
            self.assertFalse(args.output.exists())

    def test_existing_output_is_rejected_without_overwriting_report(self):
        bundle = self.bundle()
        args = self.args(conditions=("raw",), methods=("eom",))
        output = self.run_bundle(bundle, args)
        original = (output / "summary.md").read_bytes()
        with self.assertRaisesRegex(ValueError, "already exists"):
            self.run_bundle(bundle, args)
        self.assertEqual((output / "summary.md").read_bytes(), original)


if __name__ == "__main__":
    unittest.main()
