# 原始、仅中心化与 PCA95 的 HDBSCAN 比较

入口为 [`scripts/cluster_hdbscan.py`](../scripts/cluster_hdbscan.py)，
聚类与噪声评分辅助函数为 [`scripts/hdbscan_core.py`](../scripts/hdbscan_core.py)。
本轮实现三种输入条件，复用现有 B/E/G/H 的 ESM2、BGC-MAC 和 DNA full 特征。
随后已在四个数据集完成648组真实数据实验，见 [结果与解释](hdbscan_results.md)。
UMAP 留到下一轮；本入口不运行模型推理或 Leiden。

## 输入空间

各数据集、各模型分别处理，GCF 标签只用于事后评分，不参与变换或聚类。
三种条件都向 HDBSCAN 传入完整的 cosine 距离矩阵：

| 条件名 | 变换 | 对照目的 |
| --- | --- | --- |
| `raw` | 原生单位向量经 float64 重新归一化，计算 cosine | 与原始 cosine average-linkage 使用相同几何 |
| `centered_only` | 减去该组向量均值，逐行重新 L2，再计算 cosine | 分离中心化的影响 |
| `pca95` | 中心化 full SVD PCA，取累计解释方差至少95%的最少有效主成分，逐行 L2，再计算 cosine | 与既有 PCA95 average-linkage 对照 |

PCA 复用 [`pca_transform.py`](../scripts/pca_transform.py)，不做逐特征标准化或 whitening。
有效秩上限为 `min(N−1, D)`，并检查数值秩；95% 方差比例计算于投影后 L2 之前。
它表示中心化后向量变化的保留程度，不是 GCF 信息或性能的保留率。
本入口不扫描其他方差目标或固定 PCA 维数。

中心化、PCA 均在整组无标签样本上拟合，属于 transductive 分析。
如果某个变换使样本成为零或近零向量，该条件整体失败并记录原因，不删除该样本后评分。
不能把 Euclidean 距离悄悄替换进这些条件；即使单位向量的邻居顺序相同，
HDBSCAN 的稳定性选择结果也不保证与 cosine 相同。

## 运行

在项目根目录、已安装 [`requirements-clustering.txt`](../requirements-clustering.txt)
的环境中运行。使用已有 `scikit-learn==1.9.1` 的 `sklearn.cluster.HDBSCAN`，
不需要额外安装 `hdbscan` 包，也不需要 GPU。

默认运行 B/E 三路线、三种条件及完整参数网格：

```bash
python scripts/cluster_hdbscan.py
```

默认输入为 `data/processed/features_be_v1/` 和
`data/processed/pilot_be_v1/cohort.tsv`，输出为新的
`data/processed/clustering_hdbscan_v1/`。显式指定 B/E 的示例：

```bash
python scripts/cluster_hdbscan.py \
  --features-root data/processed/features_be_v1 \
  --cohort data/processed/pilot_be_v1/cohort.tsv \
  --datasets B E --routes esm2 mac dna_full \
  --conditions raw centered_only pca95 \
  --min-cluster-sizes 2 3 5 \
  --min-samples 2 3 6 \
  --selection-methods eom leaf \
  --output data/processed/clustering_hdbscan_be_v1
```

G/H 使用服务器返回的恢复后队列：

```bash
python scripts/cluster_hdbscan.py \
  --features-root data/processed/features_gh_reconstructed_v1 \
  --cohort data/processed/pilot_gh_reconstructed_v1/cohort.tsv \
  --datasets G H --routes esm2 mac dna_full \
  --conditions raw centered_only pca95 \
  --min-cluster-sizes 2 3 5 \
  --min-samples 2 3 6 \
  --selection-methods eom leaf \
  --output data/processed/clustering_hdbscan_gh_reconstructed_v1
```

`--conditions`、`--routes`、`--datasets` 可选择子集。
`--no-plots` 关闭可选绘图，成员表、距离矩阵和指标仍保存。
输出必须使用新目录，脚本拒绝覆盖已有分析；重跑时更换 `--output` 版本。

共享加载器按显式向量行号和稳定 `sample_id` 对齐完整队列，保留原始 Unicode GCF 标签，
核对特征、源 GBK 和提取记录中的哈希。H 必须使用恢复后的 prepared schema，
不能传入旧 `pilot_gh_v1/` 的 coordinate-only H 队列。
UOC915 的两条未恢复 aSDomain 及 `needs_review / retain` 状态继续进入来源元数据，
不因聚类成功而变成注释完整，也不自动排除该样本。

## 参数含义与预设网格

| 参数 | 默认值 | 含义 |
| --- | --- | --- |
| `--min-cluster-sizes` | `2 3 5` | 允许保留的最小密度簇规模；较大设置无法独立找回更小的家族 |
| `--min-samples` | `2 3 6` | 密度邻域大小，使用 sklearn **包含自身**的约定，独立于最小簇规模 |
| `--selection-methods` | `eom leaf` | EOM 选稳定分支；leaf 提供更细的划分，全部保留用于对照 |

其余算法设置固定为 `metric="precomputed"`、`algorithm="brute"`、`copy=True`、
`alpha=1.0`、`cluster_selection_epsilon=0.0`、`allow_single_cluster=False`。
`copy=True` 保护同一条件的距离矩阵，避免算法原地修改后影响其他参数组合。
未启用自动按标签寻找簇数或按最高 V-measure 选择参数；默认每个条件有18种组合，
每组数据集/模型共54种。参数超过样本数时明确记录跳过，不自动缩小参数。

`sklearn` 与 `scikit-learn-contrib/hdbscan` 的 `min_samples` 计数约定不同：
本脚本默认 `2/3/6` 分别对应后者的 `1/2/5`。
不可只根据数字复制文献参数；应同时记录实现和版本。
具体定义见 [sklearn HDBSCAN API](https://scikit-learn.org/stable/modules/generated/sklearn.cluster.HDBSCAN.html)。

本项目有大量小家族：B 的23个家族中16个为单例，E 的90个家族中38个只有两个成员；
G 仅11个样本。因此最小簇规模2是重要对照，3和5用于观察小家族损失。
这些网格是本次预设探索方案，不是已证实的最佳参数。

## 噪声、覆盖与评分

每个原生输出样本都有一行成员记录。`cluster_id=-1` 表示没有被选定的密度簇接纳，
不表示输入无效或生物学上无意义。原生簇号保留这一噪声标记，不能把所有 `-1`
解释为同一个真实家族。
非噪声簇号按稳定样本顺序重新编号，成员划分不变。

完整队列评分另建 `evaluation_cluster_id`：每个噪声点各自作为一个独立 singleton。
例如原生 `[0, 0, -1, -1]` 可对应评价标签 `[0, 0, 1, 2]`。
这只是完整划分的评分约定，不是 HDBSCAN 发现了两个额外家族。

| 字段 | 解释 |
| --- | --- |
| `coverage` | 输入样本保留率；成功运行必须为1，包括噪声样本 |
| `assigned_count`、`assigned_fraction` | 被原生密度簇接纳的样本数和比例 |
| `noise_count`、`noise_fraction` | 原生 `-1` 的样本数和比例 |
| `native_n_clusters` | 算法发现的非噪声簇数 |
| `evaluation_n_clusters` | 完整队列评分的簇数，包含每个噪声点的独立 singleton |
| `full_homogeneity`、`full_completeness`、`full_v_measure`、`full_ari`、`full_ami` | 使用完整队列及评价标签的指标 |
| `assigned_*` | 只在非噪声样本子集上计算的辅助指标，必须同时查看覆盖率 |
| `assigned_silhouette_cosine` | 非噪声子集在当前条件 cosine 空间的 silhouette；未定义时留空并给出原因 |
| `membership_strength` | 算法给出的成员归属强度；不是“属于真实 GCF”的校准概率 |

全噪声是合法结果，照常保存；此时 `assigned_fraction=0`、`native_n_clusters=0`，
完整队列评分等价于全 singleton，已分配子集指标留空并写明原因。
`singleton_baselines.tsv` 同时提供全 singleton 的评分，帮助识别大量拒绝归类造成的表面高分。
V-measure 本身不做随机一致性校正，需同时查看 ARI、完整样本覆盖与家族拆分情况。

仅已分配子集的分数不能与 average-linkage 的完整队列分数直接比较。
既有 average 汇总还使用了真实 GCF 数辅助选切点，而本脚本保留整个预设网格；
两种参数选择口径需明确标注。不要根据 `evaluation_n_clusters` 套用“最近真实家族数”
选择 HDBSCAN 设置，因为增加噪声也会增加评价单例和评价簇数。

## 输出

| 文件 | 内容 |
| --- | --- |
| `summary.md` | 全部完成设置的指标、覆盖率、评分政策与注释限制 |
| `metrics.tsv` | 所有完成条件和参数组合的完整指标，无最高分筛选 |
| `conditions.tsv` | 原始、中心化、PCA95 的维数、方差与成功/失败记录 |
| `runs.tsv` | 有效变换下每个参数组合的完成/跳过状态及原因 |
| `singleton_baselines.tsv` | 完整队列的全 singleton 评价参照 |
| `metadata.json`、`status.json` | 整体状态、参数、输入和代码来源、版本及产物哈希 |
| `coverage_vs_v_measure.png/.svg` | 已分配比例与完整队列 V-measure，显示全部完成设置；可关闭 |
| `Dataset_*/route/bgc_ids.tsv`、`samples.tsv` | 稳定 ID、实际数组行号、原始特征行号、标签与来源 |
| `Dataset_*/route/mean.npy`、`transform.npz` | 中心化均值；请求 PCA 时保存的可追溯 PCA 变换 |
| 条件目录中的 `unit_vectors.npy`、`cosine_distances.npy` | 实际聚类输入几何，行号对应同组映射表 |
| 条件目录中的 `clusters.tsv`、`metrics.tsv` | 逐参数完整成员、原生/评价簇号、噪声标志、归属强度及指标 |

HDBSCAN 不改变原生编码器导出或已有 average/PCA 输出。
本次保存的 FP64 条件向量是分析产物，不能冒充原始 `bgc_vectors_v1` 特征。
若有条件失败，应同时查看状态、失败原因和实际完成范围，不能把部分完成解释为完整实验。
部分变换失败时状态为 `complete_with_condition_failures`；没有任何参数设置完成时为
`no_completed_runs`，CLI 非零退出。拟合或写入发生意外异常时标记 `failed`，
拟合错误附带数据集、模型、条件和参数组合；这种目录不能作为完整结果使用。
这些执行状态与“拟合成功但全部样本是噪声”的有效结果分开记录。

## 实现验证

实现阶段曾在本地读取 B/E/G/H 的12组真实特征，仅检查加载与变换。
36个条件的向量和 cosine 矩阵与已有 average/PCA 分析在 `atol=1e-12, rtol=0`
内一致；最大向量差约 `8.16e-15`，最大距离差约 `1.56e-15`。
合成数据已跑通三条件、EOM/leaf、成员表、评分、来源哈希和可选图表。
核心与入口的17项专项回归测试全部通过，覆盖全噪声、退化变换、参数越界及输出保护。

运行 HDBSCAN 专项回归测试：

```bash
python -m unittest discover -s tests -p 'test*hdbscan*.py' -v
```
