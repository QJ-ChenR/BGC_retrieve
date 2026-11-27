"""Feature/label identity and numerical safeguards shared by both baselines."""

import argparse
import csv
import json
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import clustering_common as common
import pilot_features as pilot


class ClusteringInputTests(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory(prefix="clustering-input-test-")
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name)
        self.dataset = "Dataset_B_Divergent"
        self.directory = self.root / self.dataset / "esm2"
        self.directory.mkdir(parents=True)
        self.rows = [
            {"sample_id": "bgc_a", "source_sha256": "a" * 64,
             "dataset": self.dataset, "gcf_raw": "family\u00a0", "original_bgc_id": "original_a"},
            {"sample_id": "bgc_b", "source_sha256": "b" * 64,
             "dataset": self.dataset, "gcf_raw": "neg_b", "original_bgc_id": "original_b"},
        ]
        # Matrix rows differ from canonical IDs, and TSV physical order differs from matrix order.
        np.save(self.directory / "embeddings.npy", np.array([[0, 1], [1, 0]], dtype=np.float32))
        self.save_tsv("bgc_ids.tsv", ["row", "bgc_id", "token_count"],
                      [[1, "bgc_a", 4], [0, "bgc_b", 5]])
        self.save_tsv("failures.tsv", ["bgc_id", "source", "stage", "error"], [])
        self.metadata = {
            "format": "bgc_vectors_v1", "status": "complete", "route": "esm",
            "count": 2, "dimension": 2, "dtype": "float32", "normalization": "l2",
            "excluded_count": 0, "upstream_excluded_count": 0, "input": {"input_count": 2},
            "saved_cache": {"sha256": "c" * 64},
            "records": {row["sample_id"]: {"bgc_id": row["sample_id"],
                                           "source_sha256": row["source_sha256"],
                                           "source": "/server/path/not/present/locally.gbk"}
                        for row in self.rows},
        }
        self.save_metadata()

    def save_tsv(self, name, fields, records):
        with (self.directory / name).open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter="\t")
            writer.writerow(fields)
            writer.writerows(records)

    def save_metadata(self):
        (self.directory / "metadata.json").write_text(json.dumps(self.metadata), encoding="utf-8")

    def load(self):
        return common.load_feature_bundle(self.directory, list(reversed(self.rows)), self.dataset, "esm2")

    def test_align_by_explicit_row_then_sample_id_preserve_raw_unicode(self):
        bundle = self.load()
        self.assertEqual(bundle["ids"], ["bgc_a", "bgc_b"])
        self.assertEqual(bundle["source_row_indices"], [1, 0])
        np.testing.assert_array_equal(bundle["vectors"], np.eye(2))
        self.assertEqual(bundle["labels"], ["family\u00a0", "neg_b"])

    def test_missing_id_duplicate_id_and_duplicate_matrix_row_fail(self):
        cases = [ [[1, "bgc_a", 4]], [[0, "bgc_a", 4], [1, "bgc_a", 5]],
                  [[0, "bgc_a", 4], [0, "bgc_b", 5]] ]
        for rows in cases:
            with self.subTest(rows=rows):
                self.save_tsv("bgc_ids.tsv", ["row", "bgc_id", "token_count"], rows)
                with self.assertRaises(ValueError):
                    self.load()

    def test_partial_status_or_failure_records_are_not_silently_intersected(self):
        self.metadata["status"] = "complete_with_exclusions"
        self.save_metadata()
        with self.assertRaisesRegex(ValueError, "incomplete"):
            self.load()
        self.metadata["status"] = "complete"
        self.save_metadata()
        self.save_tsv("failures.tsv", ["bgc_id", "source", "stage", "error"],
                      [["bgc_a", "path", "encoding", "OOM"]])
        with self.assertRaisesRegex(ValueError, "failure records"):
            self.load()

    def test_hash_mismatch_rejected(self):
        self.metadata["records"]["bgc_a"]["source_sha256"] = "0" * 64
        self.save_metadata()
        with self.assertRaisesRegex(ValueError, "hash mismatch"):
            self.load()

    def test_nan_zero_or_unnormalized_vectors_rejected(self):
        for matrix in (np.array([[1, 0], [np.nan, 0]]), np.zeros((2, 2)), 2 * np.eye(2)):
            with self.subTest(matrix=matrix.tolist()):
                np.save(self.directory / "embeddings.npy", matrix.astype(np.float32))
                with self.assertRaises(ValueError):
                    self.load()

    def test_extraction_run_hash_mismatch_rejected(self):
        (self.root / "run.json").write_text(json.dumps({"steps": {
            self.dataset + "/esm2": {"status": "complete", "validation": {"artifact_sha256": {}}}
        }}))
        args = argparse.Namespace(features_root=self.root, datasets=["B"], routes=["esm2"],
                                  cohort=self.root / "elsewhere" / "cohort.tsv",
                                  output=self.root.parent / (self.root.name + "-results"))
        with mock.patch.object(common, "load_cohort", return_value=self.rows):
            with self.assertRaisesRegex(ValueError, "extraction validation"):
                common.load_inputs(args)


class ClusteringMathTests(unittest.TestCase):
    def test_cosine_geometry_preserved_without_projection(self):
        unit, distance = common.cosine_distances([[2, 0], [0, 3], [-4, 0]])
        np.testing.assert_allclose(np.linalg.norm(unit, axis=1), 1)
        np.testing.assert_array_equal(distance, [[0, 1, 2], [1, 0, 1], [2, 1, 0]])
        with self.assertRaisesRegex(ValueError, "zero"):
            common.cosine_distances([[0, 0], [1, 1]])

    def test_perfect_partition_and_undefined_silhouettes(self):
        _, distance = common.cosine_distances([[1, 0], [1, .01], [0, 1], [.01, 1]])
        result = common.score_partition(["a", "a", "b", "b"], [0, 0, 1, 1], distance)
        self.assertEqual(result["ari"], 1)
        self.assertEqual(result["v_measure"], 1)
        self.assertEqual(result["coverage"], 1)
        self.assertGreater(result["silhouette_cosine"], .9)
        for membership in ([0, 0, 0, 0], [0, 1, 2, 3]):
            result = common.score_partition(["a", "a", "b", "b"], membership, distance)
            self.assertIsNone(result["silhouette_cosine"])
        with self.assertRaisesRegex(ValueError, "every sample"):
            common.score_partition(["a", "a", "b", "b"], [-1, 0, 1, 2], distance)


class ReconstructedClusteringTests(unittest.TestCase):
    """Exercise the clustering boundary; prepared internals have their own suite."""

    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="reconstructed-clustering-test-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.prepared = self.root / "prepared"
        self.prepared.mkdir()
        self.cohort = self.prepared / "cohort.tsv"
        self.cohort.write_text("dataset\tsample_id\n", encoding="utf-8")
        self.context = {"annotation_status": "needs_review", "annotation_complete": False,
                        "unresolved_asdomain_count": 2, "unresolved_sample_ids": ["bgc_review"],
                        "review_policy": "retain"}
        self.metadata = {"format": pilot.RECONSTRUCTED_SCHEMA, "status": "complete",
                         "datasets": [common.DATASETS["G"], common.DATASETS["H"]], **self.context}
        self.metadata_path = self.prepared / "metadata.json"
        self.metadata_path.write_text(json.dumps(self.metadata), encoding="utf-8")
        self.state = {"format": "bgc_reconstructed_feature_run_v1", "status": "complete",
                      "datasets": self.metadata["datasets"], **self.context,
                      "config": {**self.context,
                                 "prepared_metadata_sha256": common.file_sha256(self.metadata_path)}}

    def test_gh_choices_preserve_be_defaults(self):
        parser = argparse.ArgumentParser()
        common.add_common_arguments(parser, default_output="unused")
        self.assertEqual(parser.parse_args([]).datasets, ["B", "E"])
        self.assertEqual(parser.parse_args(["--datasets", "G", "H"]).datasets, ["G", "H"])

    def test_coordinate_only_or_missing_h_metadata_rejected(self):
        self.metadata_path.write_text(json.dumps({"format": pilot.REPAIRED_SCHEMA}), encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "requires the reconstructed"):
            common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)
        self.metadata_path.unlink()
        with self.assertRaisesRegex(ValueError, "requires the reconstructed"):
            common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)

    def test_review_context_uses_portable_validator_and_rejects_run_mismatch(self):
        with mock.patch.object(pilot, "load_prepared", return_value=(self.prepared, self.metadata, [])) as loader:
            provenance = common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)
            loader.assert_called_once_with(self.prepared)
            self.assertEqual(provenance["annotation_context"], self.context)
            self.assertEqual(provenance["annotation_context_datasets"], self.metadata["datasets"])
            self.assertIn("entire prepared cohort", provenance["annotation_context_scope"])
            self.state["config"]["prepared_metadata_sha256"] = "0" * 64
            with self.assertRaisesRegex(ValueError, "review/provenance differs"):
                common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)
            self.state["config"]["prepared_metadata_sha256"] = common.file_sha256(self.metadata_path)
            self.state["annotation_complete"] = True
            with self.assertRaisesRegex(ValueError, "review/provenance differs"):
                common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)

    def test_prepared_validation_failure_is_not_bypassed(self):
        with mock.patch.object(pilot, "load_prepared", side_effect=ValueError("Prepared input changed")):
            with self.assertRaisesRegex(ValueError, "Prepared input changed"):
                common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], self.state)

    def test_missing_or_incomplete_extraction_record_rejected(self):
        with mock.patch.object(pilot, "load_prepared", return_value=(self.prepared, self.metadata, [])):
            for state in (None, {**self.state, "status": "running"}):
                with self.subTest(state=state):
                    with self.assertRaisesRegex(ValueError, "complete extraction run.json"):
                        common.reconstructed_provenance(self.cohort, [common.DATASETS["H"]], state)

    def test_review_context_reaches_feature_provenance_without_excluding_sample(self):
        features = self.root / "features"
        features.mkdir()
        dataset = common.DATASETS["H"]
        artifact_hashes = {"embeddings.npy": "verified"}
        state = {**self.state, "steps": {dataset + "/esm2": {
            "status": "complete", "validation": {"artifact_sha256": artifact_hashes}}}}
        (features / "run.json").write_text(json.dumps(state), encoding="utf-8")
        rows = [{"dataset": dataset, "sample_id": "bgc_review"}]
        bundle = {"route": "esm2", "ids": ["bgc_review"], "rows": rows,
                  "provenance": {"artifact_sha256": artifact_hashes}}
        args = argparse.Namespace(features_root=features, datasets=["H"], routes=["esm2"],
                                  cohort=self.cohort, output=self.root / "result")
        with mock.patch.object(common, "load_cohort", return_value=rows), \
                mock.patch.object(common, "load_feature_bundle", return_value=bundle), \
                mock.patch.object(pilot, "load_prepared", return_value=(self.prepared, self.metadata, rows)):
            loaded = common.load_inputs(args)
        self.assertEqual(loaded[0]["ids"], ["bgc_review"])
        self.assertEqual(loaded[0]["provenance"]["annotation_context"], self.context)
        self.assertTrue(loaded[0]["provenance"]["extraction_run_verified"])


if __name__ == "__main__":
    unittest.main()
