#!/usr/bin/env python3
"""Compare frozen protein + DNA concatenation with matched native baselines.

Use raw cosine or separately centered and re-normalized modalities. Average-linkage reuses the
nearest-true-family-count diagnostic cut; HDBSCAN uses fixed 2/2/EOM parameters.
Every requested DNA weight is reported, with 0.5 designated the primary result.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import json
from pathlib import Path

import numpy as np

import clustering_common as common
from cluster_average import build_average_linkage, cut_average_linkage, threshold_grid
from cluster_pca_average import choose_matched_cut
from cluster_hdbscan import annotation_notes
from fusion_features import center_bundle, fuse_bundles
from hdbscan_core import fit_hdbscan, score_density_partition, canonical_density_labels

DEFAULT_ALPHAS = (0., .01, .1, .25, .5, 1.)
HDBSCAN = dict(min_cluster_size=2, min_samples=2, cluster_selection_method="eom")


def load_bundles(args):
    if len(set(args.datasets)) != len(args.datasets):
        raise ValueError("Repeated datasets are not allowed")
    bundles = []
    for codes, features, cohort in ((('B', 'E'), args.be_features, args.be_cohort),
                                     (('G', 'H'), args.gh_features, args.gh_cohort)):
        selected = [code for code in args.datasets if code in codes]
        if selected:
            bundles.extend(common.load_inputs(argparse.Namespace(
                datasets=selected, routes=['esm2', 'mac', 'dna_full'],
                features_root=features, cohort=cohort, output=args.output)))
    return bundles


def measure(directory, bundle, output, *, kind, alpha=None):
    """Reuse both clusterers and scoring rules; save full tree and selected rows."""
    directory.mkdir(parents=True)
    ids, truth, distances = bundle['ids'], bundle['labels'], bundle['distances']
    n = len(ids)
    np.save(directory / 'unit_vectors.npy', bundle['vectors'], allow_pickle=False)
    np.save(directory / 'cosine_distances.npy', distances, allow_pickle=False)
    if 'centering_mean' in bundle:
        np.save(directory / 'centering_mean.npy', bundle['centering_mean'], allow_pickle=False)
    common.write_tsv(directory / 'samples.tsv', [
        {'row': i, **row,
         'source_feature_row': bundle['source_row_indices'][i] if kind == 'baseline' else None,
         'protein_source_feature_row': bundle['protein_source_row_indices'][i] if kind == 'fusion' else None,
         'dna_source_feature_row': bundle['dna_source_row_indices'][i] if kind == 'fusion' else None}
        for i, row in enumerate(bundle['rows'])])
    common.write_json(directory / 'input_metadata.json', bundle['provenance'])
    base = dict(dataset=bundle['dataset'], route=bundle['route'], kind=kind,
                dna_weight=alpha, condition=bundle.get('condition', 'raw'), dimension=int(bundle['vectors'].shape[1]),
                sample_count=n, true_gcf_count=len(set(truth)), coverage=1.0,
                result_directory=directory.relative_to(output).as_posix())
    average_dir = directory / 'average'
    average_dir.mkdir()
    tree = build_average_linkage(distances)
    np.save(average_dir / 'linkage.npy', tree, allow_pickle=False)
    cuts = []
    for i, threshold in enumerate(threshold_grid(tree)):
        labels = cut_average_linkage(tree, float(threshold))
        cuts.append(dict(run_id=f'cut_{i:04d}', threshold=float(threshold),
                         n_clusters=len(np.unique(labels)), true_gcf_count=len(set(truth))))
    # Exactly the previous selection: smallest count error, then lower threshold.
    chosen = choose_matched_cut(cuts)
    labels = cut_average_linkage(tree, chosen['threshold'])
    common.write_tsv(average_dir / 'cuts.tsv', [dict(r, selected=r is chosen) for r in cuts])
    common.write_assignments(average_dir / 'clusters.tsv', bundle, [(chosen['run_id'], labels)])
    average = dict(base, method='average', run_id=chosen['run_id'], threshold=chosen['threshold'],
                   **common.score_partition(truth, labels, distances))
    average.update(noise_count=0, noise_fraction=0., assigned_fraction=1.,
                   native_n_clusters=average['n_clusters'], evaluation_n_clusters=average['n_clusters'],
                   family_count_error=abs(average['n_clusters']-len(set(truth))))
    common.write_json(average_dir / 'metrics.json', average)
    density_dir = directory / 'hdbscan'
    density_dir.mkdir()
    fitted = fit_hdbscan(distances, **HDBSCAN)
    scores, evaluation = score_density_partition(truth, fitted['labels'], distances)
    density = dict(base, method='hdbscan', run_id='mcs_0002_ms_0002_eom', **HDBSCAN, **scores)
    for key in ('v_measure', 'ari', 'homogeneity', 'completeness', 'ami'):
        density[key] = scores['full_' + key]
    common.write_tsv(density_dir / 'clusters.tsv', [
        dict(run_id=density['run_id'], row=i, sample_id=key,
             original_bgc_id=bundle['rows'][i]['original_bgc_id'], gcf_raw=truth[i],
             cluster_id=int(fitted['labels'][i]), evaluation_cluster_id=int(evaluation[i]),
             is_noise=int(fitted['labels'][i] == -1), membership_strength=float(fitted['probabilities'][i]))
        for i, key in enumerate(ids)])
    common.write_json(density_dir / 'metrics.json', density)
    return [average, density], {'average': labels, 'hdbscan': fitted['labels']}


def verify_reference(bundle, rows, partitions, table, reference_base):
    """Check old hashes, identities, geometry, memberships and scores, not scores alone."""
    old = table[(bundle['dataset'], bundle['route'])]
    condition = bundle.get('condition', 'raw')
    if old['condition'] != condition:
        raise ValueError('Reference preprocessing condition differs')
    checks = []
    for row in rows:
        method = row['method']
        prefix = 'average_' if method == 'average' else ''
        root = Path(old[prefix + 'source_root'])
        if not root.is_absolute():
            root = reference_base / root
        meta = common.read_json(root / 'metadata.json')
        if meta.get('status') != 'complete':
            raise ValueError('Reference run is not complete')
        rel = Path(bundle['dataset']) / bundle['route']
        condition_rel = rel / condition
        files = [rel / 'samples.tsv', condition_rel / 'cosine_distances.npy',
                 condition_rel / 'clusters.tsv', condition_rel / 'metrics.tsv']
        for name in files:
            if common.file_sha256(root / name) != meta['artifact_sha256'].get(name.as_posix()):
                raise ValueError(f'Reference artifact hash mismatch: {root / name}')
        parent = next(r for r in meta['inputs'] if r['dataset'] == bundle['dataset']
                      and r['route'] == bundle['route'])
        if parent['artifact_sha256'] != bundle['provenance']['artifact_sha256']:
            raise ValueError('Reference feature provenance mismatch')
        samples = common.read_tsv(root / rel / 'samples.tsv')
        if ([r['sample_id'] for r in samples] != bundle['ids']
                or [r['gcf_raw'] for r in samples] != bundle['labels']):
            raise ValueError('Reference sample ordering or labels differ')
        old_distances = np.load(root / condition_rel / 'cosine_distances.npy', allow_pickle=False)
        np.testing.assert_allclose(bundle['distances'], old_distances, rtol=0, atol=1e-12)
        run_id = old[prefix + 'run_id']
        members = [r for r in common.read_tsv(root / condition_rel / 'clusters.tsv') if r['run_id'] == run_id]
        members.sort(key=lambda r: int(r['row']))
        if [r['sample_id'] for r in members] != bundle['ids']:
            raise ValueError('Reference partition IDs differ')
        old_labels = np.array([int(r['cluster_id']) for r in members])
        old_labels = (common.canonical_labels(old_labels) if method == 'average'
                      else canonical_density_labels(old_labels))
        np.testing.assert_array_equal(partitions[method], old_labels)
        metric_prefix = 'average_' if method == 'average' else 'full_'
        for name in ('v_measure', 'ari'):
            if not np.isclose(row[name], float(old[metric_prefix + name]), atol=1e-12, rtol=0):
                raise ValueError(f'Reference {name} differs: {bundle["dataset"]}/{bundle["route"]}')
        previous_metrics = common.read_tsv(root / condition_rel / 'metrics.tsv')
        previous = next(r for r in previous_metrics if r['run_id'] == run_id)
        if method == 'average':
            if row['run_id'] != run_id or not np.isclose(row['threshold'], float(previous['threshold']), atol=1e-12, rtol=0):
                raise ValueError('Reference average cut differs')
        else:
            if (int(previous['min_cluster_size']), int(previous['min_samples']),
                    previous['cluster_selection_method']) != (2, 2, 'eom'):
                raise ValueError('Reference HDBSCAN parameters differ')
            if row['noise_count'] != int(previous['noise_count']):
                raise ValueError('Reference noise count differs')
        checks.append(dict(dataset=bundle['dataset'], route=bundle['route'], method=method,
                           status='verified', condition=condition, reference_root=str(root),
                           metadata_sha256=common.file_sha256(root / 'metadata.json'),
                           distance_max_abs_error=float(np.max(np.abs(bundle['distances']-old_distances))),
                           identical_partition=True, v_measure=row['v_measure'], ari=row['ari']))
    return checks


def compare(metrics):
    baselines = {(r['dataset'], r['route'], r['method']): r for r in metrics if r['kind'] == 'baseline'}
    comparisons = []
    for row in metrics:
        if row['kind'] != 'fusion':
            continue
        protein = row['route'].removesuffix('_dna')
        parents = {route: baselines[(row['dataset'], route, row['method'])]
                   for route in ('esm2', 'mac', 'dna_full')}
        comparisons.append(dict(row, protein_route=protein,
            protein_v_measure=parents[protein]['v_measure'], dna_v_measure=parents['dna_full']['v_measure'],
            delta_v_protein=row['v_measure']-parents[protein]['v_measure'],
            delta_v_dna=row['v_measure']-parents['dna_full']['v_measure'],
            best_single_v_measure=max(r['v_measure'] for r in parents.values()),
            delta_v_best_single=row['v_measure']-max(r['v_measure'] for r in parents.values()),
            protein_ari=parents[protein]['ari'], delta_ari_protein=row['ari']-parents[protein]['ari'],
            protein_noise_fraction=parents[protein]['noise_fraction']))
    return comparisons


def make_report(metrics, comparisons, bundles, reference_checks, endpoints, alphas):
    condition = bundles[0].get('condition', 'raw')
    transformation = ('原始 cosine；分别单位化后融合' if condition == 'raw' else
                      '各数据集、各模态分别减去完整无标签队列均值，再分别L2，最后加权拼接')
    lines = [f'# 冻结蛋白 + DNA 拼接：{condition} cosine 聚类', '',
             '新增 ESM2+DNA（2048维）、MAC+DNA（1024维）；复用已有完整队列与冻结特征。',
             '`z = [sqrt(1-alpha) p; sqrt(alpha) d]`，p/d 分别单位化。',
             '距离按数学等价的 `(1-alpha) D_protein + alpha D_DNA` 计算，并核对显式拼接 cosine；端点精确复用父矩阵。',
             f'预先固定 DNA 权重：{alphas}；**主结果为等权 alpha=0.5**，没有按标签选择最佳权重。',
             f'本轮变换：{transformation}。没有PCA、UMAP、Leiden、模型训练或重新提取特征。',
             '融合差值比较使用同一预处理下的单模型；中心化均值按队列估计，属于传导式分析。', '',
             'Average-linkage 沿用所有不同合并高度，取簇数最接近真实 GCF 数的切点，并列取较小阈值。',
             '这属于真实家族数辅助的诊断；保存完整树、各切点簇数和选中成员表，不以最高 V 选择切点。',
             'HDBSCAN 固定 sklearn 2/2/EOM（min_samples 含自身），保留原生 -1；仅评分时将每个噪声点视为独立单例。',
             'V 上升不一定代表家族恢复改善，应同时查看 ARI、噪声比例及簇数。', '']
    lines += annotation_notes(bundles)
    for method in ('average', 'hdbscan'):
        lines += [f'## 等权拼接：{method}', '',
                  '| 数据集 | 蛋白路线 | 蛋白 V | DNA V | 融合 V | ΔV 蛋白 | ΔV 最强单模型 | 融合 ARI | ΔARI 蛋白 | 噪声 |',
                  '| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |']
        for r in comparisons:
            if r['method']==method and r['dna_weight']==.5:
                lines.append(f"| {r['dataset'].split('_')[1]} | {r['protein_route']} | {r['protein_v_measure']:.4f} | "
                             f"{r['dna_v_measure']:.4f} | {r['v_measure']:.4f} | {r['delta_v_protein']:+.4f} | "
                             f"{r['delta_v_best_single']:+.4f} | {r['ari']:.4f} | {r['delta_ari_protein']:+.4f} | {r['noise_fraction']:.1%} |")
    lines += ['', '## 预设权重敏感性（全部报告）', '',
              '| 数据集 | 路线 | 聚类 | DNA 权重 | V | ΔV 蛋白 | ARI | 噪声 |',
              '| --- | --- | --- | ---: | ---: | ---: | ---: | ---: |']
    for r in comparisons:
        lines.append(f"| {r['dataset'].split('_')[1]} | {r['route']} | {r['method']} | {r['dna_weight']:g} | "
                     f"{r['v_measure']:.4f} | {r['delta_v_protein']:+.4f} | {r['ari']:.4f} | {r['noise_fraction']:.1%} |")
    lines += ['', '## 核验与边界', '',
              f'完成 {len(metrics)} 个划分：{len(metrics)-len(comparisons)} 个单模型参照及 {len(comparisons)} 个融合划分。',
              f'{len(reference_checks)} 项旧单模型对照核验、{len(endpoints)} 项融合端点核验通过；保留全部样本。',
              '端点权重0/1的距离、成员标签和分数分别精确还原对应蛋白/DNA基线；来源文件用哈希追溯。',
              '这不是独立测试集上的权重优化，不声称生物学显著性；训练重叠、物种/GC影响尚未在本轮排查。',
              '[全部分数](metrics.tsv) · [融合差值](fusion_comparison.tsv) · [等权结果](equal_weight_comparison.tsv) · [核验](validation.json)', '']
    return '\n'.join(lines)


def compare_raw_reference(metrics, bundles, root):
    """Attribute centering gains separately from gains over centered protein."""
    root = Path(root).expanduser().resolve()
    meta = common.read_json(root / 'metadata.json')
    if meta.get('status') != 'complete' or meta['parameters']['condition'] != 'raw':
        raise ValueError('Raw fusion reference must be a complete raw run')
    for name in ('metrics.tsv', 'protocol.json'):
        if common.file_sha256(root / name) != meta['artifact_sha256'].get(name):
            raise ValueError(f'Raw fusion reference hash mismatch: {name}')
    for bundle in bundles:
        old = next((r for r in meta['inputs'] if r['dataset'] == bundle['dataset']
                    and r['route'] == bundle['route']), None)
        if old is None or old['artifact_sha256'] != bundle['provenance']['artifact_sha256']:
            raise ValueError('Raw fusion reference used different source features')
        path = Path(bundle['dataset']) / bundle['route'] / 'samples.tsv'
        if common.file_sha256(root / path) != meta['artifact_sha256'].get(path.as_posix()):
            raise ValueError('Raw fusion reference sample hash differs')
        samples = common.read_tsv(root / path)
        if ([r['sample_id'] for r in samples] != bundle['ids'] or
                [r['gcf_raw'] for r in samples] != bundle['labels']):
            raise ValueError('Raw fusion reference sample IDs or labels differ')
    def key(row):
        a = row['dna_weight']
        return row['dataset'], row['route'], row['method'], None if a in ('', None) else float(a)
    previous = {}
    for row in common.read_tsv(root / 'metrics.tsv'):
        if row['condition'] != 'raw' or key(row) in previous:
            raise ValueError('Invalid raw fusion reference rows')
        previous[key(row)] = row
    effects = []
    for row in metrics:
        old = previous.get(key(row))
        if old is None:
            raise ValueError('Requested weight/model is absent from raw fusion reference')
        effects.append(dict(row, raw_v_measure=float(old['v_measure']),
                            delta_v_centering=row['v_measure']-float(old['v_measure']),
                            raw_ari=float(old['ari']), delta_ari_centering=row['ari']-float(old['ari']),
                            raw_noise_fraction=float(old['noise_fraction'])))
    return effects, dict(path=str(root),metadata_sha256=common.file_sha256(root/'metadata.json'),
                         matched_partitions=len(effects),status='verified')


def analyze(output, args, bundles, references):
    if args.condition == 'centered_only':
        bundles = [center_bundle(b) for b in bundles]
    metrics, reference_checks, endpoint_checks = [], [], []
    partitions, scores = {}, {}
    by_dataset = {}
    for bundle in bundles:
        by_dataset.setdefault(bundle['dataset'], {})[bundle['route']] = bundle
        rows, labels = measure(output / bundle['dataset'] / bundle['route'], bundle, output, kind='baseline')
        metrics.extend(rows)
        partitions[(bundle['dataset'],bundle['route'])] = labels
        scores.update({(r['dataset'],r['route'],r['method']): r for r in rows})
        if references is not None:
            reference_checks.extend(verify_reference(bundle, rows, labels, references, args.reference_base))
        print(f"Verified baseline: {bundle['dataset']}/{bundle['route']}", flush=True)
    fusion_inputs = []
    for dataset, parents in by_dataset.items():
        for protein in ('esm2','mac'):
            for i, alpha in enumerate(args.dna_weights):
                bundle = fuse_bundles(parents[protein], parents['dna_full'], alpha)
                target = output / dataset / bundle['route'] / f'weight_{i:02d}'
                rows, labels = measure(target, bundle, output, kind='fusion', alpha=alpha)
                metrics.extend(rows)
                fusion_inputs.append(dict(result_directory=target.relative_to(output).as_posix(), **bundle['provenance']))
                if alpha in (0., 1.):
                    route = protein if alpha==0. else 'dna_full'
                    np.testing.assert_array_equal(bundle['distances'], parents[route]['distances'])
                    for row in rows:
                        method=row['method']
                        np.testing.assert_array_equal(labels[method], partitions[(dataset,route)][method])
                        parent=scores[(dataset,route,method)]
                        for name in ('v_measure','ari','noise_fraction'):
                            if row[name] != parent[name]:
                                raise ValueError(f'Fusion endpoint {name} differs')
                        endpoint_checks.append(dict(dataset=dataset,route=bundle['route'],dna_weight=alpha,
                                                    method=method,parent_route=route,status='verified'))
                print(f"{dataset}/{bundle['route']}/DNA={alpha:g}: "
                      f"average V={rows[0]['v_measure']:.4f}, HDBSCAN V={rows[1]['v_measure']:.4f}",flush=True)
    comparisons=compare(metrics)
    common.write_tsv(output/'metrics.tsv',metrics)
    common.write_tsv(output/'fusion_comparison.tsv',comparisons)
    common.write_tsv(output/'equal_weight_comparison.tsv',[r for r in comparisons if r['dna_weight']==.5])
    common.write_json(output/'validation.json',dict(status='verified',reference_checks=reference_checks,endpoint_checks=endpoint_checks))
    report = make_report(metrics,comparisons,bundles,reference_checks,endpoint_checks,args.dna_weights)
    raw_reference = None
    if args.raw_fusion_reference is not None:
        effects, raw_reference = compare_raw_reference(metrics, bundles, args.raw_fusion_reference)
        common.write_tsv(output/'centering_effect.tsv', effects)
        report += '\n## 等权融合：中心化相对原始融合\n\n'
        report += '| 数据集 | 路线 | 聚类 | 原始融合 V | 中心化融合 V | Δ中心化 |\n| --- | --- | --- | ---: | ---: | ---: |\n'
        for r in effects:
            if r['kind'] == 'fusion' and r['dna_weight'] == .5:
                report += f"| {r['dataset'].split('_')[1]} | {r['route']} | {r['method']} | {r['raw_v_measure']:.4f} | {r['v_measure']:.4f} | {r['delta_v_centering']:+.4f} |\n"
        report += '\n[完整中心化变化表](centering_effect.tsv)。该差值包含中心化本身的贡献；融合价值仍须对照中心化后的单模型。\n'
    (output/'summary.md').write_text(report,encoding='utf-8')
    provenance=common.source_provenance()
    for name in ('cluster_fusion.py','fusion_features.py','cluster_pca_average.py','cluster_hdbscan.py',
                 'hdbscan_core.py','prepare_reconstructed_features.py','pca_transform.py'):
        provenance['source_sha256'][name]=common.file_sha256(Path(__file__).with_name(name))
    common.write_json(output/'metadata.json',dict(format='bgc_raw_fusion_clustering_v1' if args.condition == 'raw' else 'bgc_centered_fusion_clustering_v1',status='complete',
        finished_at_utc=datetime.now(timezone.utc).isoformat(),
        arguments={k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},
        parameters=dict(condition=args.condition,dna_weights=args.dna_weights,primary_dna_weight=.5,
            hdbscan=HDBSCAN,average_cut='nearest true GCF count; tie: lower threshold',
            weight_selection='all predefined values; no maximum-V selection',
            noise_policy='native -1 retained; each noise point a separate evaluation singleton'),
        completed_partitions=len(metrics),inputs=[b['provenance'] for b in bundles],fusion_inputs=fusion_inputs,
        raw_fusion_reference=raw_reference,
        artifact_sha256={p.relative_to(output).as_posix():common.file_sha256(p) for p in sorted(output.rglob('*'))
                        if p.is_file() and p.name!='status.json'},**provenance))
    (output/'status.json').write_text(json.dumps(dict(status='complete',completed_partitions=len(metrics)),indent=2)+'\n')


def build_parser():
    parser=argparse.ArgumentParser(description=__doc__)
    root=common.ROOT/'data/processed'
    parser.add_argument('--be-features',type=Path,default=root/'features_be_v1')
    parser.add_argument('--be-cohort',type=Path,default=root/'pilot_be_v1/cohort.tsv')
    parser.add_argument('--gh-features',type=Path,default=root/'features_gh_reconstructed_v1')
    parser.add_argument('--gh-cohort',type=Path,default=root/'pilot_gh_reconstructed_v1/cohort.tsv')
    parser.add_argument('--datasets',nargs='+',choices=tuple(common.DATASETS),default=list(common.DATASETS))
    parser.add_argument('--dna-weights',nargs='+',type=float,default=list(DEFAULT_ALPHAS))
    parser.add_argument('--condition',choices=('raw','centered_only'),default='raw',
                        help='Center and re-normalize each modality separately before weighted concatenation')
    parser.add_argument('--raw-fusion-reference',type=Path,
                        help='Optional completed raw fusion run for separate centering-effect comparisons')
    parser.add_argument('--reference-table',type=Path,default=root/'hdbscan_comparison_v1/fixed_comparison.tsv')
    parser.add_argument('--reference-base',type=Path,default=common.ROOT,
                        help='Base for relative reference paths recorded in the fixed comparison table')
    parser.add_argument('--output',type=Path,help='New directory; default depends on --condition')
    return parser


def run(args):
    if args.output is None:
        name = 'fusion_clustering_v1' if args.condition == 'raw' else 'fusion_centered_clustering_v1'
        args.output = common.ROOT / 'data/processed' / name
    if args.raw_fusion_reference is not None and args.condition != 'centered_only':
        raise ValueError('--raw-fusion-reference is only for centered_only runs')
    weights=args.dna_weights
    if (not weights or len(weights)!=len(set(weights)) or
            any(not np.isfinite(a) or not 0<=a<=1 for a in weights)):
        raise ValueError('DNA weights must be unique finite values in [0,1]')
    if .5 not in weights or 0. not in weights or 1. not in weights:
        raise ValueError('Include weights 0 and 1 for endpoint checks and 0.5 for the primary result')
    if args.output.expanduser().resolve().exists():
        raise ValueError('Output already exists; choose a new directory')
    references={}
    for r in common.read_tsv(args.reference_table,('dataset','route','condition','average_v_measure','full_v_measure')):
        if r['condition']==args.condition:
            key=(r['dataset'],r['route'])
            if key in references:
                raise ValueError('Duplicate baseline reference')
            if (int(r['min_cluster_size']),int(r['min_samples']),r['cluster_selection_method'])!=(2,2,'eom'):
                raise ValueError('Baseline HDBSCAN parameters differ')
            references[key]=r
    bundles=load_bundles(args)
    if any((b['dataset'],b['route']) not in references for b in bundles):
        raise ValueError('Missing baseline reference for the requested condition')
    # Protect all native inputs through the existing loaders before creating output.
    output=common.create_output(args.output)
    try:
        common.write_json(output/'protocol.json',dict(dna_weights=weights,primary_dna_weight=.5,
            condition=args.condition,hdbscan=HDBSCAN,reference_table=str(args.reference_table),
            reference_table_sha256=common.file_sha256(args.reference_table),
            cohorts=[dict(path=str(p),sha256=common.file_sha256(p)) for p in
                     dict.fromkeys(args.be_cohort if c in ('B','E') else args.gh_cohort for c in args.datasets)]))
        analyze(output,args,bundles,references)
    except Exception as exc:
        (output/'status.json').write_text(json.dumps(dict(status='failed',error=str(exc)),indent=2)+'\n')
        raise
    return output


def main(argv=None):
    parser=build_parser()
    try:
        output=run(parser.parse_args(argv))
    except (ValueError,OSError,KeyError,RuntimeError,ImportError,AssertionError) as exc:
        parser.exit(1,f'Fusion analysis failed: {exc}\n')
    print(f'Saved fusion comparison to {output}')


if __name__=='__main__':
    main()
