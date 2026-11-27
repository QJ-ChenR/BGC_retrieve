#!/usr/bin/env python3
"""HDBSCAN on raw, centered-only and PCA95 cosine distances of native BGC vectors.

All parameter settings and all samples are retained. Native noise labels (-1)
remain distinct from evaluation-only singleton assignments. No label-informed
cluster-count matching, dimension search, UMAP or model inference is performed.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
from itertools import product
import json
from pathlib import Path

import numpy as np

import clustering_common as common
from hdbscan_core import fit_hdbscan, score_density_partition
from pca_transform import fit_pca, normalized_projection, plan_dimensions


CONDITIONS = ("raw", "centered_only", "pca95")
VARIANCE_TARGET = .95
CONDITION_FIELDS = ("dataset", "route", "condition", "n_components", "retained_variance",
                    "variance_target", "status", "reason")
RUN_FIELDS = ("dataset", "route", "condition", "n_components", "retained_variance",
              "run_id", "min_cluster_size", "min_samples", "cluster_selection_method")
ASSIGNMENT_FIELDS = ("run_id", "row", "sample_id", "original_bgc_id", "gcf_raw",
                     "cluster_id", "evaluation_cluster_id", "is_noise", "membership_strength")


def prepare_conditions(bundle, requested):
    """Reuse the average/PCA geometry, without passing family labels to transforms.

    A failed transform invalidates that entire condition. Centering is computed
    independently of the SVD so an unrelated PCA failure cannot discard it.
    """
    if not requested or len(set(requested)) != len(requested) or set(requested) - set(CONDITIONS):
        raise ValueError("Choose unique conditions from raw, centered_only, pca95")
    values = bundle["vectors"]
    mean = values.mean(axis=0) if set(requested) - {"raw"} else None
    fit, ready, records = None, [], []
    for name in requested:
        record = {"dataset": bundle["dataset"], "route": bundle["route"], "condition": name,
                  "n_components": int(values.shape[1]) if name != "pca95" else None,
                  "retained_variance": None if name == "raw" else 1.0 if name == "centered_only" else None,
                  "variance_target": VARIANCE_TARGET if name == "pca95" else None,
                  "status": "complete", "reason": ""}
        try:
            if name == "raw":
                unit, distances = values, bundle["distances"]
            elif name == "centered_only":
                unit, distances = normalized_projection(values - mean)
            else:
                fit = fit_pca(values)
                plans, _ = plan_dimensions(fit, [], [VARIANCE_TARGET])
                plan = next(p for p in plans if "variance:0.95" in p["selectors"])
                record.update({key: plan[key] for key in ("n_components", "retained_variance")})
                unit, distances = normalized_projection(fit["scores"][:, :plan["n_components"]])
        except (ValueError, np.linalg.LinAlgError) as exc:
            record.update(status="failed", reason=str(exc))
        else:
            ready.append({"record": record, "vectors": unit, "distances": distances})
        records.append(record)
    return ready, records, mean, fit


def validate_arguments(args):
    for name, values, minimum in (("min-cluster-sizes", args.min_cluster_sizes, 2),
                                  ("min-samples", args.min_samples, 1)):
        if not values or any(v < minimum for v in values) or len(set(values)) != len(values):
            raise ValueError(f"--{name} requires unique integers >= {minimum}")
    for name, values, choices in (("conditions", args.conditions, CONDITIONS),
                                  ("selection-methods", args.selection_methods, ("eom", "leaf"))):
        if not values or len(set(values)) != len(values) or set(values) - set(choices):
            raise ValueError(f"--{name} requires unique values from {choices}")


def annotation_notes(bundles):
    lines, seen = [], set()
    for bundle in bundles:
        context = bundle["provenance"].get("annotation_context", {})
        signature = json.dumps(context, sort_keys=True)
        if not context or context.get("annotation_complete") or signature in seen:
            continue
        seen.add(signature)
        names = {r["sample_id"]: r["original_bgc_id"] for b in bundles for r in b["rows"]}
        ids = ", ".join(f"{names.get(key, key)} ({key})" for key in context["unresolved_sample_ids"])
        lines += [f"来源准备队列注释状态：**{context['annotation_status']}**；仍有 "
                  f"{context['unresolved_asdomain_count']} 条未解决的 aSDomain，相关样本：{ids}。",
                  f"记录范围是整个准备队列；按 `{context['review_policy']}` 策略保留，"
                  "运行完成不代表注释缺口已经解决。", ""]
    return lines


def make_report(metrics, conditions, runs, baselines, bundles):
    lines = ["# HDBSCAN：原始、仅中心化与 PCA95 cosine", "",
             "仅比较请求的 raw、centered_only、pca95 条件；每个数据集和模型分别处理，所有成功设置保留完整样本。",
             "PCA 与已有 average 实验一致：原生单位向量在 FP64 中重新归一化，中心化/full SVD，"
             "保留至少 95% 方差所需的最少主成分，再逐行 L2 后计算 cosine；无 whitening 或特征标准化。",
             "HDBSCAN 直接读取完整 cosine 距离矩阵，不将距离矩阵的行误当成新特征。", "",
             "参数属于 sklearn.cluster.HDBSCAN：min_samples 包含自身，"
             "因此默认 2/3/6 对应 contrib hdbscan 的 1/2/5；具体运行值见参数表。",
             "全部请求设置均报告，不按最大 V 或最近真实 GCF 数选择参数；未使用 UMAP。", "",
             "## 噪声与评分", "",
             "clusters.tsv 保留原生 cluster_id=-1；evaluation_cluster_id 把每个噪声样本独立映射为 singleton，仅用于完整队列评分。",
             "full_* 是上述约定下的全队列指标；assigned_* 仅评价被接纳的子集，必须与 assigned_fraction 一起阅读。",
             "coverage=1 表示输入未丢失，不表示全部样本被分入密度簇。native_n_clusters 不含噪声；"
             "evaluation_n_clusters 包含评价用单例，不是算法发现的家族数。",
             "全噪声是有效结果，assigned 指标为空；一个簇时 silhouette 也未定义。"
             "membership_strength 是成员归属强度，不是属于真实 GCF 的概率。",
             "噪声单例化可能提高 V，应同时查看 ARI、覆盖率及下面的全 singleton 基线。",
             "旧 average 汇总用真实家族数辅助选切点，本报告没有对应的真值辅助选择；"
             "二者并列时需注明选择口径。", ""]
    lines += annotation_notes(bundles)
    lines += ["## 全 singleton 评价基线", "",
              "| 数据集 | 模型 | 样本 | 真值 GCF | V | ARI |",
              "| --- | --- | ---: | ---: | ---: | ---: |"]
    for row in baselines:
        lines.append(f"| {row['dataset']} | {row['route']} | {row['sample_count']} | "
                     f"{row['true_gcf_count']} | {row['v_measure']:.4f} | {row['ari']:.4f} |")
    lines += ["", "## 全部完成设置", "",
              "| 数据集 | 模型 | 条件 / 维数 | min_cluster_size | min_samples | 提取 | 密度簇数 | 噪声比例 | 全队列 V | 全队列 ARI | 已分配子集 V |",
              "| --- | --- | --- | ---: | ---: | --- | ---: | ---: | ---: | ---: | ---: |"]
    for row in metrics:
        assigned = "—" if row["assigned_v_measure"] is None else f"{row['assigned_v_measure']:.4f}"
        lines.append(f"| {row['dataset']} | {row['route']} | {row['condition']} / {row['n_components']} | "
                     f"{row['min_cluster_size']} | {row['min_samples']} | {row['cluster_selection_method']} | "
                     f"{row['native_n_clusters']} | {row['noise_fraction']:.3f} | {row['full_v_measure']:.4f} | "
                     f"{row['full_ari']:.4f} | {assigned} |")
    failed = sum(r["status"] == "failed" for r in conditions)
    skipped = sum(r["status"] == "skipped" for r in runs)
    lines += ["", f"完成 {len(metrics)} 个参数设置；{failed} 个变换条件失败，{skipped} 个参数设置因样本规模而跳过。",
              "失败变换不删除样本；超出样本数的参数不自动缩小；原因见 conditions.tsv 和 runs.tsv。",
              "PCA 对整个无标签队列拟合，属于传导式分析；训练重叠尚未排查。",
              "[完整指标](metrics.tsv) · [变换状态](conditions.tsv) · [参数状态](runs.tsv) · "
              "[来源与校验值](metadata.json)", ""]
    return "\n".join(lines)


def plot_coverage(output, metrics):
    """Display every setting's coverage/score tradeoff, without embedding projections."""
    if not metrics:
        return
    import matplotlib
    matplotlib.use("Agg")
    from matplotlib import pyplot as plt

    datasets = list(dict.fromkeys(r["dataset"] for r in metrics))
    routes = list(dict.fromkeys(r["route"] for r in metrics))
    fig, axes = plt.subplots(len(datasets), len(routes), squeeze=False,
                             figsize=(5 * len(routes), 3.8 * len(datasets)))
    colors = {"raw": "#64748b", "centered_only": "#c56b15", "pca95": "#2563eb"}
    for i, dataset in enumerate(datasets):
        for j, route in enumerate(routes):
            ax = axes[i, j]
            for condition in CONDITIONS:
                selected = [r for r in metrics if (r["dataset"], r["route"], r["condition"])
                            == (dataset, route, condition)]
                for method, marker in (("eom", "o"), ("leaf", "x")):
                    group = [r for r in selected if r["cluster_selection_method"] == method]
                    if group:
                        ax.scatter([r["assigned_fraction"] for r in group],
                                   [r["full_v_measure"] for r in group], color=colors[condition],
                                   marker=marker, alpha=.65, label=f"{condition}/{method}")
            ax.set(title=f"{dataset.split('_')[1]} / {route}", xlabel="Fraction assigned to density clusters",
                   ylabel="Full-cohort V (each noise point a singleton)", xlim=(-.02, 1.02), ylim=(-.02, 1.02))
            ax.grid(alpha=.2)
            if ax.get_legend_handles_labels()[0]:
                ax.legend(fontsize=7)
    fig.suptitle("HDBSCAN: all requested settings\nNo selection by V or true GCF count", fontsize=11)
    fig.tight_layout()
    for suffix in ("png", "svg"):
        fig.savefig(output / f"coverage_vs_v_measure.{suffix}", dpi=180, bbox_inches="tight")
    plt.close(fig)


def analyze(output, args, bundles):
    metrics, conditions, runs, baselines, fits = [], [], [], [], []
    metric_fields = list(RUN_FIELDS)
    for bundle in bundles:
        dataset, route = bundle["dataset"], bundle["route"]
        count = len(bundle["ids"])
        directory = output / dataset / route
        directory.mkdir(parents=True)
        common.write_tsv(directory / "bgc_ids.tsv", [
            {"row": i, "bgc_id": key, "source_feature_row": bundle["source_row_indices"][i]}
            for i, key in enumerate(bundle["ids"])])
        common.write_tsv(directory / "samples.tsv", [
            {"row": i, "source_feature_row": bundle["source_row_indices"][i], **row}
            for i, row in enumerate(bundle["rows"])])
        baselines.append({"dataset": dataset, "route": route,
                          "policy": "every input sample is an independent singleton",
                          **common.score_partition(bundle["labels"], np.arange(count), bundle["distances"])})
        # Obtain the complete field schema even when every transform/parameter is skipped.
        schema, _ = score_density_partition(bundle["labels"], np.full(count, -1), bundle["distances"])
        metric_fields = list(dict.fromkeys([*metric_fields, *schema]))
        ready, records, mean, fit = prepare_conditions(bundle, args.conditions)
        conditions.extend(records)
        if mean is not None:
            np.save(directory / "mean.npy", mean, allow_pickle=False)
        if fit is not None:
            np.savez(directory / "transform.npz", **{key: fit[key] for key in
                     ("mean", "components", "singular_values", "explained_variance", "explained_variance_ratio")})
            fits.append({"dataset": dataset, "route": route, **{k: v for k, v in fit.items()
                         if k not in ("mean", "components", "singular_values", "explained_variance",
                                      "explained_variance_ratio", "scores")}})
        for condition in ready:
            descriptor = condition["record"]
            target = directory / descriptor["condition"]
            target.mkdir()
            np.save(target / "unit_vectors.npy", condition["vectors"], allow_pickle=False)
            np.save(target / "cosine_distances.npy", condition["distances"], allow_pickle=False)
            local_metrics, assignments = [], []
            for size, samples, method in product(args.min_cluster_sizes, args.min_samples, args.selection_methods):
                run_id = f"mcs_{size:04d}_ms_{samples:04d}_{method}"
                record = {k: descriptor[k] for k in ("dataset", "route", "condition", "n_components", "retained_variance")}
                record.update(run_id=run_id, min_cluster_size=size, min_samples=samples,
                              cluster_selection_method=method)
                if size > count or samples > count:
                    runs.append({**record, "status": "skipped",
                                 "reason": f"min_cluster_size or min_samples exceeds sample_count={count}; no clamping"})
                    continue
                try:
                    result = fit_hdbscan(condition["distances"], min_cluster_size=size,
                                         min_samples=samples, cluster_selection_method=method)
                    scores, evaluation = score_density_partition(bundle["labels"], result["labels"], condition["distances"])
                except Exception as exc:
                    raise RuntimeError(f"{dataset}/{route}/{descriptor['condition']}/{run_id}: {exc}") from exc
                local_metrics.append({**record, **scores})
                runs.append({**record, "status": "complete", "reason": ""})
                for i, row in enumerate(bundle["rows"]):
                    assignments.append({"run_id": run_id, "row": i, "sample_id": row["sample_id"],
                                        "original_bgc_id": row["original_bgc_id"], "gcf_raw": row["gcf_raw"],
                                        "cluster_id": int(result["labels"][i]),
                                        "evaluation_cluster_id": int(evaluation[i]),
                                        "is_noise": int(result["labels"][i] == -1),
                                        "membership_strength": float(result["probabilities"][i])})
            common.write_tsv(target / "clusters.tsv", assignments, ASSIGNMENT_FIELDS)
            common.write_tsv(target / "metrics.tsv", local_metrics, metric_fields)
            common.write_json(target / "metadata.json", {
                **descriptor, "status": "complete" if local_metrics else "no_completed_runs",
                "completed_runs": len(local_metrics), "sample_count": count,
                "array_row_mapping": "../bgc_ids.tsv", "sample_provenance": "../samples.tsv",
                "clustering_space": descriptor["condition"] + " row-normalized cosine distances",
                "selection_policy": "all requested parameter settings; no true-label selection",
            })
            metrics.extend(local_metrics)
            print(f"{dataset}/{route}/{descriptor['condition']}: {count} samples, "
                  f"{len(local_metrics)} completed settings", flush=True)
    common.write_tsv(output / "metrics.tsv", metrics, metric_fields)
    common.write_tsv(output / "conditions.tsv", conditions, CONDITION_FIELDS)
    common.write_tsv(output / "runs.tsv", runs, (*RUN_FIELDS, "status", "reason"))
    common.write_tsv(output / "singleton_baselines.tsv", baselines)
    (output / "summary.md").write_text(make_report(metrics, conditions, runs, baselines, bundles), encoding="utf-8")
    if not args.no_plots:
        plot_coverage(output, metrics)
    status = ("no_completed_runs" if not metrics else "complete_with_condition_failures"
              if any(r["status"] == "failed" for r in conditions) else "complete")
    provenance = common.source_provenance()
    for name in ("cluster_hdbscan.py", "hdbscan_core.py", "pca_transform.py",
                 "prepare_reconstructed_features.py", "prepare_repaired_features.py"):
        provenance["source_sha256"][name] = common.file_sha256(Path(__file__).with_name(name))
    common.write_json(output / "metadata.json", {
        "format": "bgc_hdbscan_v1", "status": status,
        "finished_at_utc": datetime.now(timezone.utc).isoformat(),
        "arguments": {k: str(v) if isinstance(v, Path) else v for k, v in vars(args).items()},
        "cohort": {"path": str(args.cohort.expanduser().resolve()), "sha256": common.file_sha256(args.cohort)},
        "inputs": [b["provenance"] for b in bundles], "pca_fits": fits,
        "completed_conditions": sum(r["status"] == "complete" for r in conditions),
        "failed_conditions": sum(r["status"] == "failed" for r in conditions),
        "completed_runs": len(metrics), "skipped_runs": sum(r["status"] == "skipped" for r in runs),
        "parameters": {
            "estimator": "sklearn.cluster.HDBSCAN", "metric": "precomputed cosine", "algorithm": "brute",
            "copy": True, "n_jobs": 1, "alpha": 1.0, "cluster_selection_epsilon": 0.0,
            "allow_single_cluster": False, "min_samples_convention": "includes self; contrib equivalent is value minus one",
            "input_order": "ascending stable sample_id; no label-based ordering",
            "transform": "same normalized raw / centered-only / centered full-SVD PCA95 cosine as average analysis",
            "pca_variance_target": VARIANCE_TARGET, "whiten": False, "feature_standardization": False,
            "fit_scope": "separate full unlabeled dataset/route; transductive",
            "zero_vector_policy": "fail entire condition; no samples dropped",
            "noise_policy": "retain native -1; separate evaluation labels give each noise point its own singleton",
            "membership_strength": "within-cluster strength, not calibrated GCF correctness probability",
            "selection_policy": "all requested parameters; no maximum-V or nearest-true-GCF selection",
            "umap_runs": 0, "leiden_runs": 0,
        },
        "artifact_sha256": {p.relative_to(output).as_posix(): common.file_sha256(p)
                            for p in sorted(output.rglob("*")) if p.is_file() and p.name != "status.json"
                            and not any(part.startswith(".") for part in p.relative_to(output).parts)},
        **provenance,
    })
    (output / "status.json").write_text(json.dumps({"status": status}, indent=2) + "\n", encoding="utf-8")


def run(args):
    validate_arguments(args)
    bundles = common.load_inputs(args)
    if not bundles or any(len(b["ids"]) < 2 for b in bundles):
        raise ValueError("HDBSCAN requires at least two samples per dataset")
    output = common.create_output(args.output)
    try:
        analyze(output, args, bundles)
    except Exception as exc:
        (output / "status.json").write_text(json.dumps({"status": "failed", "error": str(exc)}, indent=2) + "\n")
        raise
    return output


def build_parser():
    parser = argparse.ArgumentParser(description=__doc__)
    common.add_common_arguments(parser, default_output="data/processed/clustering_hdbscan_v1")
    parser.add_argument("--conditions", nargs="+", choices=CONDITIONS, default=list(CONDITIONS))
    parser.add_argument("--min-cluster-sizes", type=int, nargs="+", default=[2, 3, 5])
    parser.add_argument("--min-samples", type=int, nargs="+", default=[2, 3, 6],
                        help="sklearn convention: includes self; default 2/3/6 equals contrib 1/2/5")
    parser.add_argument("--selection-methods", nargs="+", choices=("eom", "leaf"), default=["eom", "leaf"])
    return parser


def main(argv=None):
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        output = run(args)
    except (ValueError, OSError, KeyError, RuntimeError, ImportError, AssertionError) as exc:
        parser.exit(1, f"HDBSCAN analysis failed: {exc}\n")
    status = common.read_json(output / "status.json")["status"]
    if status == "no_completed_runs":
        parser.exit(1, f"No HDBSCAN setting completed; see {output / 'summary.md'}\n")
    print(f"Saved HDBSCAN analysis ({status}) to {output}")


if __name__ == "__main__":
    main()
