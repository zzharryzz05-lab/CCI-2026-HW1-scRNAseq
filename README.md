# CCI 2026 HW1 · EB 到 iMK 的单细胞转录组分析

[阅读 7 页报告](report/CCI_HW1.pdf) · [查看提交版 Notebook](notebook/CCI_HW1.ipynb) · [浏览 Python 源码](scripts/CCI_HW1.py) · [查看结果](results/)

本项目使用 [GSE207654](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE207654) 的 D0、D3、D5、D7 四个样本，复现 [Qin 等人（2022）](https://doi.org/10.1016/j.stem.2022.07.004) 的部分单细胞分析。报告涵盖质量控制、Harmony 批次校正、细胞注释、GO 富集和去除预测双细胞后的敏感性分析。

![Harmony 校正前后的 UMAP](results/umap_before_after_harmony.png)

## 提交版结果

| 分析步骤 | 记录 | 对应文件 |
| --- | --- | --- |
| 细胞质控 | D0、D3、D5、D7 分别保留 8,975、5,504、6,258、7,385 个细胞 | [过滤统计](results/qc_filtering_summary.csv) |
| Harmony 与 Leiden | 28,122 个细胞，7 个群 | [聚类图](results/leiden_harmony_umap.png) · [各群细胞数](results/leiden_harmony_cluster_sizes.csv) |
| 双细胞敏感性分析 | 去除 338 个预测双细胞后保留 27,784 个细胞，重新聚类得到 6 个群 | [分群交叉表](results/doublet_erythroid/baseline_to_singlet_clusters.csv) · [红系标记对照](results/doublet_erythroid/erythroid_markers_before_after.png) |

主分析按细胞总计数 ≥ 2,500、线粒体计数占比 ≤ 15% 过滤。基因过滤使用所有保留细胞中总 UMI ≥ 10。随后归一化至每个细胞 10,000，执行 log1p，选取 2,000 个高变基因和 50 个主成分。Harmony 按样本校正，Leiden 分辨率为 0.15。时间点和样本一一对应，批次效应与时间效应无法独立估计。

## 在新副本中运行

在仓库根目录执行。重跑会写入 `results/` 下的同名文件，建议在单独的工作副本中运行。

```bash
conda env create -f environment.yml
conda activate cci-scrna
bash scripts/download_data.sh
shasum -a 256 -c checksums/data.sha256
jupyter lab notebook/CCI_HW1.ipynb
```

在 Jupyter 中选择 `cci-scrna` 环境的 Python 内核，按顺序运行。也可在仓库根目录用 `python scripts/CCI_HW1.py` 运行相同的计算步骤。脚本按顺序导出所有非空代码单元，并补充了 `display` 导入。仅在 Notebook 中显示的图表可在提交版中浏览。

- **输入**　下载脚本将 4 个样本的矩阵、条码和基因表保存在 `data/raw/`。原始数据、虚拟环境和大型 H5AD 文件未纳入版本管理。
- **D7 文件**　原始矩阵末尾存在异常文本。Notebook 核对文件哈希后在内存中读取有效前缀，并排除 3 个不完整条码。若校验值不符，请先核对数据版本。
- **GO 基因集**　分析使用的 [GO Biological Process 2025](results/completed_20261109/resources/GO_Biological_Process_2025.gmt) 已按代码查找路径保留。
- **环境**　[环境定义](environment.yml) 供安装使用。[版本清单](environment.versions.json) 记录归档时本机环境中的主要包版本。
- **公开版本**　报告和 Notebook 保留作业中的分析内容及图表。

## 探索记录

以下文件保留各阶段的代码和运行状态。主分析以本页顶部的 Notebook 和报告为准。

| 文件 | 范围与运行状态 |
| --- | --- |
| [几何均值归一化](notebook/CCI_HW1_geomean.ipynb) | 运行到标记基因检查，后续注释未完成。[对比结果](results/geomean_normalization/) |
| [MNN 校正](notebook/CCI_HW1_MNN.ipynb) | 使用 R 和 Bioconductor 的 batchelor。与 Harmony 对照时保存有 AssertionError。[历史输出](results/mnn/) 仅供查阅。 |
| [早期分析](notebook/CCI_HW1_completed_20261109.ipynb) | 从 11 月 9 日的工作包中提取，分析参数与提交版有差异。 |
| [Leiden 分辨率扫描](results/doublet_erythroid/leiden_resolution_scan/) | 保存各分辨率的群体交叉表、汇总表和对比图。[匹配随机移除对照](results/doublet_erythroid/matched_random_removal_controls.csv) 也一并保留。 |
