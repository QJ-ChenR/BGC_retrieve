# G/H 恢复注释后的 average-linkage 分析

服务器返回的 `pilot_gh_reconstructed_v1/` 和 `features_gh_reconstructed_v1/`
已通过本地核验。准备 metadata、cohort、101 个 GBK 及六组特征的哈希与服务器记录一致；
保留 G 的 11 个样本 / 3 个 GCF、H 的 90 个样本 / 10 个 GCF。
三路线仍使用 B/E 相同的模型权重、编码器源码和提取设置。
H 的 UOC915 两条 aSDomain 仍未恢复，全部样本保留，注释状态为 `needs_review`。

本次只运行原始 cosine＋average-linkage 和 PCA 后的 cosine＋average-linkage。
没有重新提取特征或运行 Leiden。原始、旧队列、B/E 特征及既有聚类结果均保持不变。

## 结果

[完整 PCA 报告](../data/processed/clustering_pca_average_gh_reconstructed_v1/summary.md)
包含所有维数及原始对照；
[选定切点指标](../data/processed/clustering_pca_average_gh_reconstructed_v1/matched_metrics.tsv)
保留 H/C/V、ARI、簇数、覆盖和相对对照的变化。

| 数据集 | 表征 | 原始 V | 仅中心化 V | PCA95 维数 | PCA95 V |
| --- | --- | ---: | ---: | ---: | ---: |
| G | ESM2 | 0.3768 | 0.8255 | 5 | 0.6988 |
| G | BGC-MAC | 0.6988 | 0.6988 | 4 | 0.6988 |
| G | DNA full | 0.2741 | 0.2741 | 5 | 0.2741 |
| H | ESM2 | 0.5420 | 0.5655 | 14 | 0.6107 |
| H | BGC-MAC | 0.5588 | 0.6294 | 7 | 0.5658 |
| H | DNA full | 0.5521 | 0.5928 | 10 | 0.5827 |

每个条件取预测簇数最接近真实 GCF 数的切点，平局取较小阈值；本次所有条件均精确匹配
G=3/H=10。95% 是沿用 B/E 的预设展示点，不是按最高 V-measure 挑选的维数。
中心化本身会改变 cosine：例如 G/ESM2 的中心化改善大于 PCA95 改善，
H/MAC 的 PCA95 低于仅中心化，不能把相对 raw 的提升全归因于降维。

原始空间共评分 303 个切点。PCA 实验完成 57 个条件、3,392 个切点，
21 个超出有效秩的固定维数请求明确跳过，无失败条件。G 有效秩 10、H 有效秩 89；
所有条件保留完整样本。六组 PCA raw 对照与独立原始空间运行的距离逐位一致，指标一致。
完整维数曲线见
[V-measure 曲线](../data/processed/clustering_pca_average_gh_reconstructed_v1/v_measure_by_dimension.png)。

## 运行与复现

在项目根目录、具有 `requirements-clustering.txt` 中数值与绘图依赖的环境运行。
G/H 需显式指定输入目录和 `--datasets`；默认值继续指向 B/E。

```bash
python scripts/pilot_features.py validate \
  --prepared data/processed/pilot_gh_reconstructed_v1 \
  --output data/processed/features_gh_reconstructed_v1

python scripts/cluster_average.py \
  --features-root data/processed/features_gh_reconstructed_v1 \
  --cohort data/processed/pilot_gh_reconstructed_v1/cohort.tsv \
  --datasets G H --routes esm2 mac dna_full \
  --output data/processed/clustering_average_gh_reconstructed_v1

python scripts/cluster_pca_average.py \
  --features-root data/processed/features_gh_reconstructed_v1 \
  --cohort data/processed/pilot_gh_reconstructed_v1/cohort.tsv \
  --datasets G H --routes esm2 mac dna_full \
  --dimensions 2 4 8 16 32 64 128 256 \
  --variance-targets 0.90 0.95 0.99 \
  --reference-average data/processed/clustering_average_gh_reconstructed_v1 \
  --output data/processed/clustering_pca_average_gh_reconstructed_v1
```

以上目录是已完成的本次输出；重跑时换用新的输出版本，并把 `--reference-average`
同步改为新的 G/H 原始运行。脚本拒绝覆盖已有结果。不要使用默认 B/E 目录作为 G/H raw 参考。
算法、切树和 PCA 的数值设置沿用 [原始基线](clustering_baselines.md) 与
[PCA 说明](pca_average.md)，逐数据集、逐模型独立计算，不合并 G/H。

加载器要求 H 来自 `bgc_reconstructed_pilot_inputs_v1`，拒绝旧的 coordinate-only H 队列。
它调用准备阶段的可迁移验证器，检查全部嵌入来源和 GBK，再核对 `run.json` 的准备 metadata
哈希和复核字段。各组 `metadata.inputs` 的 `annotation_context` 覆盖整个准备队列，
`annotation_context_scope` 明确说明范围；成员级的限制保存在 `samples.tsv`。
ESM/MAC 缓存只核验来源哈希，不为聚类反序列化缓存或加载模型。

## 作者公开 BiG-SCAPE 外部参考

以下来自已有的作者 `curated_benchmarked.tar.gz`，按作者 notebook 中最近真实家族数的规则
分别选择每种配置的 cutoff，并列取原顺序的第一个；没有按最高 V-measure 选择 cutoff。
本次没有重跑 BiG-SCAPE。

| 版本 | alignment / extension | G V | H V |
| --- | --- | ---: | ---: |
| 1.1.9 | global | 1.0000 | 0.7798 |
| 1.1.9 | glocal | 1.0000 | 0.7797 |
| 2.0.0-beta.1 | global | 1.0000 | 0.7812 |
| 2.0.0-beta.1 | glocal / legacy | 1.0000 | 0.7314 |
| 2.0.0-beta.1 | glocal / simple_match | 1.0000 | 0.8402 |
| 2.0.0-beta.1 | glocal / greedy | 1.0000 | 0.7887 |
| 2.0.0-beta.1 | local / legacy | 1.0000 | 0.7183 |
| 2.0.0-beta.1 | local / simple_match | 1.0000 | 0.7321 |
| 2.0.0-beta.1 | local / greedy | 0.8183 | 0.7499 |

完整 cutoff、簇数、归档成员路径和覆盖检查见
[公开参考 TSV](../data/processed/clustering_gh_audit_v1/bigscape_published.tsv)。
其来源为 [作者 Zenodo 归档](https://zenodo.org/records/16838820)；本地审计记录
归档校验值、notebook 选择代码和各 Summary 文件哈希。

这些数值高于此处 raw/PCA95 简表，但不能据此声称严格同样本的性能差距。
H 的公开混淆矩阵只包含 75–80/90 个样本、6–8/10 个真实家族；
G 的 `2.0 local greedy` 矩阵也只有 9/11，其余 G 矩阵的总数与家族大小完整。
矩阵不完整不等于已证实 Summary 评分排除了这些样本，故没有用其重算值替换作者分数。
有效 BGC ID 尚未逐一核验，且本次输入有坐标修复与注释恢复；这些是外部参考，
不能冒充同输入的本地 BiG-SCAPE 复现。

G 只有 11 个样本，H 仍有上述已知注释缺口；模型训练重叠也尚未排查。
真实家族数参与切点选择、PCA 在全体无标签样本上拟合，均应随结果报告，
不能将这些诊断分数称为独立测试集泛化性能。
