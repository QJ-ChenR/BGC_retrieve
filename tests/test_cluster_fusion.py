"""Small complete-cohort integration checks for the raw fusion experiment."""

import contextlib
import io
from pathlib import Path
import sys
import tempfile
import unittest
from unittest import mock

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import cluster_fusion as pipeline
import clustering_common as common


class FusionPipelineTests(unittest.TestCase):
    def setUp(self):
        temporary = tempfile.TemporaryDirectory(prefix="fusion-pipeline-test-")
        self.addCleanup(temporary.cleanup)
        self.root = Path(temporary.name)
        self.cohort = self.root / "cohort.tsv"
        self.cohort.write_text("synthetic complete cohort\n", encoding="utf-8")
        self.reference = self.root / "references.tsv"
        common.write_tsv(self.reference, [
            dict(dataset=common.DATASETS["B"], route=route, condition="raw",
                 average_v_measure=0., full_v_measure=0., min_cluster_size=2,
                 min_samples=2, cluster_selection_method="eom")
            for route in ("esm2", "mac", "dna_full")])

    def bundle(self, route="esm2", values=None, labels=None):
        if values is None:
            seed, dimension = {"esm2": (17, 5), "mac": (29, 4), "dna_full": (31, 3)}[route]
            values = np.random.default_rng(seed).normal(size=(10, dimension))
        unit, _ = common.cosine_distances(values)
        exported = unit.astype(np.float32)
        unit, distances = common.cosine_distances(exported)
        count = len(unit)
        if labels is None:
            labels = ["family\u00a0" if i < count // 2 else "second" for i in range(count)]
        rows = [dict(dataset=common.DATASETS["B"], sample_id=f"bgc_{i:02d}",
                     original_bgc_id=f"original_{i}", source_sha256=f"{i:064x}",
                     archive_relpath=f"source_{i}.gbk", gcf_raw=labels[i])
                for i in range(count)]
        directory = self.root / "features" / route
        directory.mkdir(parents=True)
        indices = list(reversed(range(count)))
        np.save(directory / "embeddings.npy", exported[::-1])
        common.write_tsv(directory / "bgc_ids.tsv", [
            dict(row=indices[i], bgc_id=r["sample_id"], token_count=1)
            for i, r in enumerate(rows)])
        common.write_json(directory / "metadata.json", dict(route=route, count=count))
        common.write_tsv(directory / "failures.tsv", [], ("bgc_id", "source", "stage", "error"))
        return dict(dataset=common.DATASETS["B"], route=route, rows=rows,
                    ids=[r["sample_id"] for r in rows], labels=list(labels),
                    vectors=unit, distances=distances, source_row_indices=indices,
                    provenance=dict(dataset=common.DATASETS["B"], route=route,
                                    input_count=count, dimension=unit.shape[1], coverage=1.,
                                    feature_directory=str(directory), token_cache_sha256="a" * 64,
                                    artifact_sha256={name: common.file_sha256(directory / name)
                                                     for name in common.ARTIFACTS}))

    def args(self):
        return pipeline.build_parser().parse_args([
            "--datasets", "B", "--be-cohort", str(self.cohort),
            "--reference-table", str(self.reference), "--output", str(self.root / "results")])

    def test_complete_experiment_preserves_endpoints_primary_deltas_and_provenance(self):
        bundles = [self.bundle(route) for route in ("esm2", "mac", "dna_full")]
        originals = {b["route"]: (b["vectors"].copy(), b["distances"].copy()) for b in bundles}
        args = self.args()
        output = common.create_output(args.output)
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.analyze(output, args, bundles, references=None)
        metrics = common.read_tsv(output / "metrics.tsv")
        self.assertEqual(len(metrics), 30)  # Three parents and two routes at six weights, two methods.
        self.assertTrue(all(int(r["sample_count"]) == 10 and float(r["coverage"]) == 1 for r in metrics))
        self.assertEqual({r["condition"] for r in metrics}, {"raw"})
        parents = {(r["route"], r["method"]): r for r in metrics if r["kind"] == "baseline"}
        for row in metrics:
            directory = output / row["result_directory"]
            samples = common.read_tsv(directory / "samples.tsv")
            self.assertEqual([r["sample_id"] for r in samples], bundles[0]["ids"])
            self.assertEqual([r["gcf_raw"] for r in samples], bundles[0]["labels"])
            self.assertEqual([r["source_sha256"] for r in samples],
                             [r["source_sha256"] for r in bundles[0]["rows"]])
            source_field = "source_feature_row" if row["kind"] == "baseline" else "protein_source_feature_row"
            self.assertEqual([int(r[source_field]) for r in samples], list(reversed(range(10))))
            members = common.read_tsv(directory / row["method"] / "clusters.tsv")
            self.assertEqual([r["sample_id"] for r in members], bundles[0]["ids"])
            if row["kind"] == "fusion":
                self.assertEqual([int(r["dna_source_feature_row"]) for r in samples], list(reversed(range(10))))
                weight = float(row["dna_weight"])
                if weight in (0., 1.):
                    route = row["route"].removesuffix("_dna") if weight == 0 else "dna_full"
                    parent = parents[(route, row["method"])]
                    parent_dir = output / parent["result_directory"]
                    np.testing.assert_array_equal(np.load(directory / "cosine_distances.npy"),
                                                  np.load(parent_dir / "cosine_distances.npy"))
                    parent_members = common.read_tsv(parent_dir / row["method"] / "clusters.tsv")
                    self.assertEqual(members, parent_members)
                    for name in ("v_measure", "ari", "noise_count"):
                        self.assertEqual(row[name], parent[name])
        equal = common.read_tsv(output / "equal_weight_comparison.tsv")
        self.assertEqual(len(equal), 4)
        self.assertTrue(all(float(r["dna_weight"]) == .5 for r in equal))
        for row in equal:
            protein = parents[(row["protein_route"], row["method"])]
            dna = parents[("dna_full", row["method"])]
            best = max(float(parents[(r, row["method"])]["v_measure"]) for r in ("esm2", "mac", "dna_full"))
            for field, expected in (
                    ("delta_v_protein", float(row["v_measure"]) - float(protein["v_measure"])),
                    ("delta_v_dna", float(row["v_measure"]) - float(dna["v_measure"])),
                    ("delta_v_best_single", float(row["v_measure"]) - best),
                    ("delta_ari_protein", float(row["ari"]) - float(protein["ari"]))):
                self.assertAlmostEqual(float(row[field]), expected, places=14)
        validation = common.read_json(output / "validation.json")
        self.assertEqual(len(validation["endpoint_checks"]), 8)
        self.assertTrue(all(r["status"] == "verified" for r in validation["endpoint_checks"]))
        metadata = common.read_json(output / "metadata.json")
        self.assertEqual(metadata["completed_partitions"], 30)
        self.assertEqual(metadata["parameters"]["primary_dna_weight"], .5)
        self.assertEqual(metadata["inputs"], [b["provenance"] for b in bundles])
        self.assertEqual(common.read_json(output / "status.json")["status"], "complete")
        for relative, digest in metadata["artifact_sha256"].items():
            self.assertEqual(common.file_sha256(output / relative), digest)
        for name in ("cluster_fusion.py", "fusion_features.py", "hdbscan_core.py", "cluster_average.py"):
            self.assertEqual(metadata["source_sha256"][name],
                             common.file_sha256(Path(pipeline.__file__).with_name(name)))
        for bundle in bundles:
            before_unit, before_distances = originals[bundle["route"]]
            np.testing.assert_array_equal(bundle["vectors"], before_unit)
            np.testing.assert_array_equal(bundle["distances"], before_distances)

    def test_tied_merge_heights_choose_nearest_count_then_lower_threshold(self):
        # A square has simultaneous first merges: attainable K are 4, 2, 1.
        # With three true families, K=4 and K=2 tie; the lower cut must win.
        bundle = self.bundle(values=[[1., 0.], [0., 1.], [-1., 0.], [0., -1.]],
                             labels=["A", "A", "B", "C"])
        output = self.root / "tied"
        directory = output / "esm2"
        metrics, memberships = pipeline.measure(directory, bundle, output, kind="baseline")
        average = metrics[0]
        self.assertEqual(average["n_clusters"], 4)
        self.assertEqual(average["family_count_error"], 1)
        self.assertEqual(average["threshold"], 0.)
        self.assertEqual(average["run_id"], "cut_0000")
        np.testing.assert_array_equal(memberships["average"], np.arange(4))
        tree = np.load(directory / "average/linkage.npy")
        self.assertEqual(tree.shape, (3, 4))
        np.testing.assert_array_equal(tree[:, 2], [1., 1., 1.5])
        cuts = common.read_tsv(directory / "average/cuts.tsv")
        self.assertEqual([int(r["n_clusters"]) for r in cuts], [4, 2, 1])
        self.assertEqual([float(r["threshold"]) for r in cuts], [0., 1., 1.5])
        self.assertEqual([r["selected"] for r in cuts], ["True", "False", "False"])

    def test_centered_fusion_compares_centered_parents_and_tracks_raw_effect_separately(self):
        bundles = [self.bundle(route) for route in ('esm2', 'mac', 'dna_full')]
        args = self.args()
        raw = common.create_output(self.root / 'raw')
        common.write_json(raw / 'protocol.json', dict(condition='raw', dna_weights=args.dna_weights,
                                                     primary_dna_weight=.5, hdbscan=pipeline.HDBSCAN))
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.analyze(raw, args, bundles, references=None)
        raw_hash = common.file_sha256(raw / 'metadata.json')
        args.condition = 'centered_only'
        args.raw_fusion_reference = raw
        centered = common.create_output(self.root / 'centered')
        with contextlib.redirect_stdout(io.StringIO()):
            pipeline.analyze(centered, args, bundles, references=None)
        rows = common.read_tsv(centered / 'metrics.tsv')
        self.assertEqual(len(rows), 30)
        self.assertEqual({r['condition'] for r in rows}, {'centered_only'})
        for bundle in bundles:
            directory = centered / bundle['dataset'] / bundle['route']
            mean = bundle['vectors'].mean(axis=0)
            residual = bundle['vectors'] - mean
            unit = residual / np.linalg.norm(residual, axis=1)[:, None]
            np.testing.assert_array_equal(np.load(directory / 'centering_mean.npy'), mean)
            np.testing.assert_allclose(np.load(directory / 'unit_vectors.npy'), unit, atol=1e-14, rtol=0)
        effects = common.read_tsv(centered / 'centering_effect.tsv')
        self.assertEqual(len(effects), 30)
        raw_metrics = common.read_tsv(raw / 'metrics.tsv')
        key = lambda r: (r['route'], r['method'], r['dna_weight'])
        raw_by_key = {key(r): r for r in raw_metrics}
        for row in effects:
            previous = raw_by_key[key(row)]
            self.assertAlmostEqual(float(row['delta_v_centering']),
                                   float(row['v_measure']) - float(previous['v_measure']), places=14)
        parents = {(r['route'],r['method']):r for r in rows if r['kind']=='baseline'}
        for row in common.read_tsv(centered / 'fusion_comparison.tsv'):
            parent = parents[(row['protein_route'],row['method'])]
            self.assertAlmostEqual(float(row['delta_v_protein']),
                                   float(row['v_measure'])-float(parent['v_measure']), places=14)
        self.assertEqual(common.file_sha256(raw / 'metadata.json'),raw_hash)
        meta = common.read_json(centered / 'metadata.json')
        self.assertEqual(meta['parameters']['condition'],'centered_only')
        self.assertEqual(meta['raw_fusion_reference']['matched_partitions'],30)
        self.assertEqual(len(common.read_json(centered/'validation.json')['endpoint_checks']),8)
        for rel, digest in meta['artifact_sha256'].items():
            self.assertEqual(common.file_sha256(centered/rel),digest)
        # A modified source-ID sidecar must not be accepted merely because metrics match.
        sample_path = raw / bundles[0]['dataset'] / 'esm2/samples.tsv'
        sample_path.write_text(sample_path.read_text() + '\n',encoding='utf-8')
        with self.assertRaisesRegex(ValueError,'sample hash'):
            pipeline.compare_raw_reference([], bundles, raw)

    def test_raw_reference_option_rejected_for_raw_run_before_creating_output(self):
        args = self.args()
        args.raw_fusion_reference = self.root / 'reference'
        with mock.patch.object(pipeline,'load_bundles') as loader:
            with self.assertRaisesRegex(ValueError,'only for centered_only'):
                pipeline.run(args)
            loader.assert_not_called()
        self.assertFalse(args.output.exists())

    def test_noise_is_preserved_and_each_noise_sample_has_its_own_evaluation_label(self):
        bundle = self.bundle()
        native = np.array([0, 0, -1, 1, 1, -1, -1, 2, 2, -1])
        fitted = dict(labels=native, probabilities=np.where(native < 0, 0., .8))
        output = self.root / "noise"
        directory = output / "esm2"
        with mock.patch.object(pipeline, "fit_hdbscan", return_value=fitted):
            metrics, memberships = pipeline.measure(directory, bundle, output, kind="baseline")
        np.testing.assert_array_equal(memberships["hdbscan"], native)
        rows = common.read_tsv(directory / "hdbscan/clusters.tsv")
        self.assertEqual([int(r["cluster_id"]) for r in rows], native.tolist())
        noise = [r for r in rows if r["is_noise"] == "1"]
        assigned = [r for r in rows if r["is_noise"] == "0"]
        self.assertEqual(len(noise), 4)
        self.assertEqual(len({r["evaluation_cluster_id"] for r in noise}), 4)
        self.assertFalse({r["evaluation_cluster_id"] for r in noise} &
                         {r["evaluation_cluster_id"] for r in assigned})
        self.assertTrue(all(float(r["membership_strength"]) == 0. for r in noise))
        density = metrics[1]
        self.assertEqual(density["native_n_clusters"], 3)
        self.assertEqual(density["evaluation_n_clusters"], 7)
        evaluation = np.array([int(r["evaluation_cluster_id"]) for r in rows])
        independently_scored = common.score_partition(bundle["labels"], evaluation, bundle["distances"])
        self.assertEqual(density["v_measure"], independently_scored["v_measure"])
        self.assertEqual(density["v_measure"], density["full_v_measure"])

    def test_invalid_weights_fail_before_loading_references_or_creating_output(self):
        for weights in ([], [0., .5, 1., .5], [0., .5, 1., float("nan")],
                        [0., .5, 1., float("inf")], [-.01, .5, 1.], [0., .5, 1.01],
                        [.5, 1.], [0., 1.], [0., .5]):
            with self.subTest(weights=weights):
                args = self.args()
                args.dna_weights = weights
                with mock.patch.object(pipeline, "load_bundles") as loader, \
                        mock.patch.object(pipeline.common, "read_tsv") as read:
                    with self.assertRaises(ValueError):
                        pipeline.run(args)
                    loader.assert_not_called()
                    read.assert_not_called()
                self.assertFalse(args.output.exists())

    def test_existing_output_is_rejected_before_reading_inputs_and_preserves_content(self):
        args = self.args()
        args.output.mkdir()
        sentinel = args.output / "summary.md"
        sentinel.write_text("existing report\n", encoding="utf-8")
        with mock.patch.object(pipeline, "load_bundles") as loader, \
                mock.patch.object(pipeline.common, "read_tsv") as read:
            with self.assertRaisesRegex(ValueError, "already exists"):
                pipeline.run(args)
            loader.assert_not_called()
            read.assert_not_called()
        self.assertEqual(sentinel.read_text(), "existing report\n")
        self.assertEqual(list(args.output.iterdir()), [sentinel])

    def test_clustering_failure_is_recorded_and_partial_results_are_not_complete(self):
        bundles = [self.bundle(route) for route in ("esm2", "mac", "dna_full")]
        args = self.args()
        with mock.patch.object(pipeline, "load_bundles", return_value=bundles), \
                mock.patch.object(pipeline, "fit_hdbscan", side_effect=RuntimeError("synthetic density failure")):
            with self.assertRaisesRegex(RuntimeError, "synthetic density failure"):
                pipeline.run(args)
        status = common.read_json(args.output / "status.json")
        self.assertEqual(status["status"], "failed")
        self.assertIn("synthetic density failure", status["error"])
        self.assertTrue((args.output / "protocol.json").is_file())
        self.assertFalse((args.output / "metadata.json").exists())
        self.assertFalse((args.output / "equal_weight_comparison.tsv").exists())


if __name__ == "__main__":
    unittest.main()
