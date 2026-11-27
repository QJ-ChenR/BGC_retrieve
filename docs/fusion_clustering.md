# 冻结蛋白与 DNA 特征拼接

入口为 [`scripts/cluster_fusion.py`](../scripts/cluster_fusion.py)，向量构造与配对校验在
[`scripts/fusion_features.py`](../scripts/fusion_features.py)。本轮新增 **ESM2+DNA、MAC+DNA**
两条路线，复用 B/E/G/H 的服务器特征；不训练、修改或重新调用 encoder。

## 本轮固定设计

对每个样本，两个模态分别 L2 归一化，再构造
`z = [sqrt(1-alpha) * protein; sqrt(alpha) * DNA]`。ESM2+DNA 为2048维，
MAC+DNA 为1024维；不同维数不需要额外投影。alpha 表示 DNA 的相似度权重，
不是直接乘向量的系数。

预设权重为 `0, 0.01, 0.1, 0.25, 0.5, 1`，**0.5等权拼接是主结果**。
两个端点用于还原单模型；其他值是全部报告的敏感性分析，不挑最高 V 作为独立测试成绩。
已完成原始 cosine 和 `centered_only` 两轮，分别保存；PCA融合和蛋白之间的融合对照留待后续。

中心化条件先取现有加载器返回的FP64单位向量，按**每个数据集、每个模态**计算样本均值：
`p = L2(p_raw - mean(p_raw))`、`d = L2(d_raw - mean(d_raw))`，再按同一公式拼接。
这个顺序与原来的单模型 `centered_only` 基线一致。两个模态各自重新L2，才能保持
alpha为固定的cosine权重；不能用拼接后一次整体L2代替。它不是逐维标准化或白化，也不降维。
均值来自完整无标签队列，属于传导式分析；未来新增样本检索应使用预先固定的参考/训练均值。
零或近零中心化残差会使整个条件失败，不静默删除样本。

复用现有聚类与评价函数：

- Average-linkage：SciPy average/UPGMA，从 condensed cosine 距离构造完整层次树。
  扫描全部不同合并高度和0，选择预测簇数最接近真实 GCF 数的切点，并列取较小阈值。
  真值只参与切点选择及评分，不构造融合特征或层次树；这是标签辅助诊断。
- HDBSCAN：`sklearn.cluster.HDBSCAN`，固定 `min_cluster_size=2, min_samples=2, EOM`；
  其余参数与原流程相同，`min_samples` 包含自身。
- 完整队列 V-measure 为主要比较指标，同时保存 H/C/ARI/AMI、簇数、噪声及已分配子集评分。
  HDBSCAN 的原生 `-1` 保留；仅在完整队列评分时，每个噪声样本单独作为一个评价单例。
  V 上升而 ARI 下降或噪声增加时，不应直接判定家族恢复改善。

cosine 距离使用与显式拼接等价的 `(1-alpha) * D_protein + alpha * D_DNA`，
逐组检查与拼接向量的 cosine 误差不超过 `1e-12`。端点精确复用父距离矩阵，
避免零块拼接或重复归一化的浮点差异影响聚类边界。

## 运行

在已有聚类环境中执行，不需要 PyTorch 或 GPU。数值依赖沿用
[`requirements-clustering.txt`](../requirements-clustering.txt)，G/H输入核验另需已有准备环境的 Biopython。

```bash
OPENBLAS_NUM_THREADS=1 python scripts/cluster_fusion.py
```

默认读取：

- `features_be_v1/` 与 `pilot_be_v1/cohort.tsv`；
- `features_gh_reconstructed_v1/` 与 `pilot_gh_reconstructed_v1/cohort.tsv`；
- `hdbscan_comparison_v1/fixed_comparison.tsv` 及其中记录的对应预处理条件的 average/HDBSCAN结果。

这些路径均在 `data/processed/` 下。可用 `--be-features`、`--be-cohort`、
`--gh-features`、`--gh-cohort`、`--reference-table`、`--reference-base` 替换。
`--reference-base` 用于解析旧汇总表中的相对路径，默认为当前仓库根目录。
服务器复现须同时具有原来的聚类参考输出，不能只复制特征数组。

默认输出 `data/processed/fusion_clustering_v1/`；拒绝覆盖已有目录。重新运行例子：

```bash
OPENBLAS_NUM_THREADS=1 python scripts/cluster_fusion.py \
  --datasets B E G H \
  --dna-weights 0 0.01 0.1 0.25 0.5 1 \
  --output data/processed/fusion_clustering_v2
```

必须保留权重0、0.5和1。默认共12组单模型、48组加权融合，每组运行两种聚类，
合计120个选中划分。Average 同时保存完整层次树和全部切点簇数，成员表只存选中划分。

中心化融合及与上一轮原始融合的配对比较：

```bash
OPENBLAS_NUM_THREADS=1 python scripts/cluster_fusion.py \
  --condition centered_only \
  --raw-fusion-reference data/processed/fusion_clustering_v1 \
  --output data/processed/fusion_centered_clustering_v1
```

`--condition`默认仍为`raw`；中心化条件的默认输出是`fusion_centered_clustering_v1`。
`--raw-fusion-reference`为可选参数，仅适用于中心化条件；检查原始运行的输入来源、
样本顺序及产物哈希后，另外保存`centering_effect.tsv`。主比较表始终相对**同一条件的单模型**，
不会将“中心化+融合”相对raw蛋白的总变化全部归功于融合。

## 身份、来源和输出

复用严格输入加载器，检查实际行号、完整样本ID、序列来源哈希、标签、提取记录与共享ESM缓存。
DNA 与蛋白按 sample_id 对齐，不能靠行数相等或取交集；保留 B=39、E=281、G=11、H=90。
H继续使用恢复注释后的队列，`UOC915`的两条已知aSDomain缺口和retain政策带入融合来源记录。

先重现12组单模型的两种划分，与旧输出比较哈希、样本、距离、成员和 V/ARI。
再检查两条融合路线的0/1端点是否还原相应单模型距离、成员及评分。

- `summary.md`：等权主结果、全部权重及解释边界。
- `metrics.tsv`：全部120个选中划分；`fusion_comparison.tsv`：相对蛋白、DNA及最强单模型的差值。
- `equal_weight_comparison.tsv`：16个等权融合结果；`validation.json`：旧基线与端点核验。
- 每个数据集/路线/权重：融合向量、距离、样本及两路源行号、父模型来源、完整average树及切点、两种聚类的成员和评分。
- `protocol.json`：运行前记录权重、参考表和队列哈希；`metadata.json`：代码、依赖、输入和产物哈希。
- 中心化条件另外保存每个原生模态的`centering_mean.npy`、均值拟合样本与来源；融合来源记录包含两个父模态的中心化信息。
- `status.json`：运行状态。失败目录保留为失败证据，重新运行使用新目录。

原有输入、单模型结果和展示图保留不动。融合是否有效以新结果为准，
本实验不解决编码器训练数据重叠或DNA的物种/GC混杂问题。

## 原始融合结果（2026-11-26）

全部120个划分完成，24项旧基线复现和32项0/1端点核验通过。
等权主结果如下，括号内为相对对应蛋白单模型的 V 差值：

| 数据集 | 聚类 | ESM2+DNA V（Δ蛋白） | MAC+DNA V（Δ蛋白） |
| --- | --- | ---: | ---: |
| B | Average | 0.7848（−0.0732） | 0.8700（0.0000） |
| E | Average | 0.7661（−0.0244） | 0.8133（−0.0001） |
| G | Average | 0.2741（−0.1027） | 0.6988（0.0000） |
| H | Average | 0.5549（+0.0129） | **0.5928（+0.0341）** |
| B | HDBSCAN | 0.6696（−0.2064） | 0.8773（+0.0068） |
| E | HDBSCAN | 0.8606（−0.0352） | 0.8775（−0.0072） |
| G | HDBSCAN | 0.5635（−0.0238） | 0.6922（+0.0084） |
| H | HDBSCAN | 0.7138（+0.0223） | 0.6927（−0.0007） |

**没有跨数据集的一致改善。** ESM2等权融合在B/E/G的两种聚类中都下降。
MAC等权融合在Average的B/G保持相同结果，E的V近乎不变；H同时改善V和ARI，
其中ARI从0.2985升到0.3448。H的这一融合V也超过本数据集三个原始单模型。

H的ESM2+DNA在HDBSCAN下V提高，但ARI从0.2594降到0.2308，不能据此认定整体更好。
MAC+DNA在B/G的HDBSCAN有小幅V/ARI改善；B的噪声比例同时从25.6%增至30.8%。

预设权重敏感性中，H的MAC+DNA在alpha=0.25时Average V=0.5949，
ESM2+DNA同权重时V=0.5861；E的MAC+DNA在alpha=0.1时V=0.8150。
这些是同队列描述性观察，不能把各队列最优权重再包装成独立测试结果。

[完整报告](../data/processed/fusion_clustering_v1/summary.md) ·
[全部差值](../data/processed/fusion_clustering_v1/fusion_comparison.tsv) ·
[等权16行](../data/processed/fusion_clustering_v1/equal_weight_comparison.tsv)

独立审计通过：606项结果哈希、60组表示、120个划分、12630行成员和6315个average切点均核验。
直接调用 sklearn 重算 H/C/V/ARI/AMI，与保存值误差为0；显式拼接cosine最大误差为
`3.11e-15`。48项原生特征哈希、421个准备GBK哈希及1263条来源记录一致，H缺口标记仍保留。
见 [审计摘要](../data/processed/fusion_clustering_audit_v1/summary.md)。
13项融合核心测试、6项流程测试及30项相关既有测试全部通过。

## 中心化融合结果（2026-11-26）

保留同一421样本、六个预设权重和聚类设置，另完成120个划分。
12组中心化单模型的均值、单位向量和距离逐元素复现旧输出；24项旧基线与32项融合端点核验通过。
以下均为alpha=0.5，括号为相对**中心化后对应蛋白单模型**的V差值：

| 数据集 | 聚类 | ESM2+DNA V（Δ蛋白） | MAC+DNA V（Δ蛋白） |
| --- | --- | ---: | ---: |
| B | Average | 0.7820（−0.0590） | 0.8479（−0.0316） |
| E | Average | 0.7917（−0.0144） | 0.8043（−0.0088） |
| G | Average | 0.6988（−0.1267） | 0.6988（0.0000） |
| H | Average | 0.5962（+0.0307） | 0.6073（−0.0222） |
| B | HDBSCAN | 0.6151（−0.2369） | 0.8104（−0.0558） |
| E | HDBSCAN | 0.8780（−0.0170） | 0.8781（−0.0030） |
| G | HDBSCAN | 0.5950（−0.0887） | 0.5950（−0.0887） |
| H | HDBSCAN | 0.6910（+0.0072） | 0.6955（+0.0270） |

**中心化改变了结果，但没有使等权融合获得跨数据集的一致收益。**
在16个等权结果中，只有H的MAC+DNA HDBSCAN超过该数据集、该中心化条件下的所有单模型，
相对最强DNA单模型只增加0.0029。其ARI相对MAC从0.2184升至0.2421，噪声比例从20.0%降至15.6%。

两个需要区分预处理贡献的例子：

- G的ESM2+DNA Average从原始融合0.2741升至中心化融合0.6988，
  但中心化ESM2单模型已达0.8255，加入DNA反而降低0.1267。
- H的MAC+DNA Average从原始融合0.5928升至中心化融合0.6073，
  但中心化MAC单模型为0.6294。融合的ARI从对应中心化MAC的0.3675升至0.3832，
  V和ARI方向不同，不能笼统称为性能提高。

预设权重中有局部收益：alpha=0.25时E的ESM2+DNA Average为0.8204（对蛋白+0.0143），
MAC+DNA为0.8226（+0.0095），ARI也都提高。它们是同队列敏感性结果，
不能据此分别为四个数据集选最优权重，再视为独立测试成绩。

[中心化完整报告](../data/processed/fusion_centered_clustering_v1/summary.md) ·
[中心化相对原始的变化](../data/processed/fusion_centered_clustering_v1/centering_effect.tsv) ·
[相对中心化单模型的融合贡献](../data/processed/fusion_centered_clustering_v1/fusion_comparison.tsv)

当前21项融合核心测试、8项流程测试通过，覆盖新旧条件、模态对齐、归一化顺序、端点、
噪声保留、来源篡改拒绝以及原始结果保护。
独立审计核验619项产物哈希、12个均值、60组表示、120个划分和所有比较差值；
H/C/V/ARI/AMI直接重算误差为0，显式拼接cosine最大误差`2.45e-15`以内。
原始融合606项产物哈希全部未变，见[中心化审计摘要](../data/processed/fusion_centered_clustering_audit_v1/summary.md)。

## 其他融合路线：仅建议，尚未实现

1. **先改善单模态几何，再融合。** 可比较中心化后去除少量占主导的主成分，
   与目前PCA95保留主方向不同；仍保持各模态L2及单模型对照。
   [All-but-the-Top](https://arxiv.org/abs/1702.01417)提供了这个思路，但原研究针对词向量，
   不构成对BGC有效的证据。主方向也可能包含功能信号；G仅11样本，避免不加正则的全维白化。
2. **局部相似性网络融合。** [SNF](https://pubmed.ncbi.nlm.nih.gov/24464287/)先分别建模态网络再融合；
   [WNN](https://pubmed.ncbi.nlm.nih.gov/34062119/)在单细胞数据中估计每个样本的模态权重。
   可以借鉴以避免给所有BGC同一权重，但需要独立设计邻居数、核宽度和对称化等细节。
   这属于依赖当前队列的图融合，不直接产出候选库无关的固定BGC向量；不能把融合图距离仍标为原始cosine。
3. **冻结encoder，训练小型投影与门控融合层。** 若目标是可独立编码、可加入新BGC的检索系统，
   可将两路投影到共同维数，以蛋白为主、由门控加入DNA残差。此项是项目架构建议，
   尚无本队列收益证据。需要独立训练/验证数据、按BGC及同源组隔离，并与同容量蛋白头比较；
   不能用这421个已反复查看结果的样本同时训练和宣称独立泛化。
