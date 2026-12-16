# Generated from notebook/CCI_HW1.ipynb. Run from the repository root.
from IPython.display import display

# %%
from pathlib import Path
import sys
import scanpy as sc

ROOT = Path.cwd()
if ROOT.name == "notebook":
    ROOT = ROOT.parent

DATA = ROOT / "data" / "raw"
RESULTS = ROOT / "results"
RESULTS.mkdir(exist_ok=True)

print("Python:", sys.executable)
print("Scanpy:", sc.__version__)
print("项目目录:", ROOT)

assert DATA.is_dir(), "请将 notebook 保存并运行在项目根目录"
print("找到矩阵:", [p.name for p in sorted(DATA.glob("*.matrix.mtx"))])

# %%
import pandas as pd
import hashlib
from io import BytesIO
from itertools import islice
from scipy.io import mmread
from anndata import AnnData


def read_counts(path):
    # 仅对已核实的 D7 损坏版本跳过异常尾部；其他文件正常读取。
    if path.name != "GSM6304416_iMK_D7.matrix.mtx":
        return sc.read_mtx(path)

    digest = hashlib.sha256()
    with path.open("rb") as source:
        for block in iter(lambda: source.read(1024 * 1024), b""):
            digest.update(block)
    if digest.hexdigest() != "d0637ac1e58113fdc1a5fe6e4a0740f3eddf60ceff0b9fc99ec1b474ad380c2d":
        return sc.read_mtx(path)

    # 原文件不变：在内存中保留前 35,944,352 条计数并修正表头。
    with path.open("rb") as source, BytesIO() as cleaned:
        cleaned.write(next(source))
        cleaned.write(next(source))
        assert next(source).split() == [b"32738", b"10617", b"35951943"]
        cleaned.write(b"32738 10617 35944352\n")
        for line in islice(source, 35_944_352):
            cleaned.write(line)
        cleaned.seek(0)
        counts = mmread(cleaned)

    assert counts.shape == (32738, 10617) and counts.nnz == 35_944_352
    result = AnnData(counts.astype("float32").tocsr())
    result.uns["input_repair"] = {
        "source": str(path),
        "removed_tail_lines": 169,
        "missing_entries": 7591,
        "affected_cell_columns_1based": [10615, 10616, 10617],
        "cells_removed": 0,
    }
    print("D7：读取原文件，跳过末尾 169 行异常文本；保留全部细胞（末尾 3 个计数不完整）。")
    return result


samples = {
    "D0": "GSM6304413_EB_D0",
    "D3": "GSM6304414_iMK_D3",
    "D5": "GSM6304415_iMK_D5",
    "D7": "GSM6304416_iMK_D7",
}

adatas = {}

for timepoint, prefix in samples.items():
    genes = pd.read_csv(
        DATA / f"{prefix}.genes.tsv",
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
    )
    barcodes = pd.read_csv(
        DATA / f"{prefix}.barcodes.tsv",
        sep="\t",
        header=None,
        dtype=str,
        keep_default_na=False,
    )[0]

    # 转置为：细胞 × 基因，并转换为 CSR 稀疏矩阵
    adata = read_counts(DATA / f"{prefix}.matrix.mtx").T
    adata.X = adata.X.tocsr()

    assert adata.shape == (len(barcodes), len(genes)), (
        f"{prefix}: 矩阵维度与 barcode / genes 文件不匹配"
    )
    assert genes[0].is_unique, f"{prefix}: Ensembl ID 存在重复"
    assert barcodes.is_unique, f"{prefix}: barcode 存在重复"

    # 使用 Ensembl ID 作为基因索引，保留基因符号
    adata.var_names = genes[0].to_numpy()
    adata.var["gene_symbol"] = genes[1].to_numpy()

    # 加样本前缀，避免不同样本的 barcode 重名
    adata.obs_names = [f"{prefix}:{bc}" for bc in barcodes]
    adata.obs["barcode"] = barcodes.to_numpy()
    adata.obs["sample"] = prefix
    adata.obs["timepoint"] = timepoint

    adatas[timepoint] = adata
    print(f"{timepoint}: {adata.n_obs:,} 个细胞 × {adata.n_vars:,} 个基因")

print("\n读取完成，可用 adatas['D0'] 查看 D0 样本。")

# %%
import numpy as np
import pandas as pd
from scipy import sparse

checks = []

for sample, adata in adatas.items():
    X = adata.X
    values = X.data if sparse.issparse(X) else np.asarray(X).ravel()

    finite = np.isfinite(values)
    finite_values = values[finite]

    total_counts = np.asarray(X.sum(axis=1)).ravel()
    n_genes = np.asarray((X > 0).sum(axis=1)).ravel()
    zero_cells = n_genes == 0

    checks.append({
        "sample": sample,
        "cells": adata.n_obs,
        "genes": adata.n_vars,
        "非有限数值数": int((~finite).sum()),
        "负数值数": int((finite_values < 0).sum()),
        "非整数值数": int(
            (finite_values != np.floor(finite_values)).sum()
        ),
        "全零细胞数": int(zero_cells.sum()),
        "重复细胞ID数": int(adata.obs_names.duplicated().sum()),
        "重复基因ID数": int(adata.var_names.duplicated().sum()),
        "最小总计数": float(total_counts.min()),
        "中位总计数": float(np.median(total_counts)),
        "最大总计数": float(total_counts.max()),
    })

    if zero_cells.any():
        print(f"{sample} 全零细胞：")
        print(adata.obs_names[zero_cells].tolist())

display(pd.DataFrame(checks).set_index("sample"))

# %%
damaged_barcodes = {
    "TTTGTTGCATCACAGT-1",
    "TTTGTTGCATTCTCTA-1",
    "TTTGTTGTCACGATCA-1",
}

d7 = adatas["D7"]
remove = d7.obs["barcode"].isin(damaged_barcodes)

print("本次删除的 barcode：", d7.obs.loc[remove, "barcode"].tolist())

adatas["D7"] = d7[~remove].copy()

print(f"D7：{d7.n_obs:,} → {adatas['D7'].n_obs:,} 个细胞")
assert not adatas["D7"].obs["barcode"].isin(damaged_barcodes).any()

# %%
import numpy as np
import pandas as pd

qc_tables = []

for sample, adata in adatas.items():
    # 标记人类线粒体基因
    adata.var["mt"] = (
        adata.var["gene_symbol"]
        .fillna("")
        .str.upper()
        .str.startswith("MT-")
    )

    # 基于尚未归一化的原始计数计算 QC 指标
    sc.pp.calculate_qc_metrics(
        adata,
        qc_vars=["mt"],
        percent_top=None,
        log1p=False,
        inplace=True,
    )

    print(
        f"{sample}: {adata.n_obs:,} 个细胞，"
        f"识别到 {int(adata.var['mt'].sum())} 个线粒体基因"
    )

    table = adata.obs[
        ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    ].copy()
    table["sample"] = sample
    qc_tables.append(table)

qc = pd.concat(qc_tables)

# 保存过滤前的逐细胞指标
qc.to_csv(RESULTS / "qc_before_filtering.csv", index_label="cell_id")

display(
    qc.groupby("sample", sort=False)[
        ["total_counts", "n_genes_by_counts", "pct_counts_mt"]
    ].median().rename(columns={
        "total_counts": "总计数中位数",
        "n_genes_by_counts": "检测基因数中位数",
        "pct_counts_mt": "线粒体计数百分比中位数",
    })
)

# %%
import matplotlib.pyplot as plt
import seaborn as sns

order = ["D0", "D3", "D5", "D7"]

# 前两项取 log10(x+1)，方便看清跨度较大的分布
plot_qc = qc.copy()
plot_qc["log10_counts"] = np.log10(plot_qc["total_counts"] + 1)
plot_qc["log10_genes"] = np.log10(plot_qc["n_genes_by_counts"] + 1)

fig, axes = plt.subplots(1, 3, figsize=(13, 4))

for ax, metric, label in zip(
    axes,
    ["log10_genes", "log10_counts", "pct_counts_mt"],
    [
        "Detected genes: log10(n + 1)",
        "Total counts: log10(n + 1)",
        "Mitochondrial counts (%)",
    ],
):
    sns.violinplot(
        data=plot_qc,
        x="sample",
        y=metric,
        order=order,
        inner="quart",
        cut=0,
        ax=ax,
    )
    ax.set(xlabel="", ylabel=label)

fig.suptitle("QC before filtering — damaged D7 records already excluded")
fig.tight_layout()
fig.savefig(
    RESULTS / "qc_before_filtering_violin.png",
    dpi=200,
    bbox_inches="tight",
)
plt.show()

# 每个样本单独查看计数、基因数和线粒体比例之间的关系
fig, axes = plt.subplots(
    1, 4, figsize=(16, 4), sharex=True, sharey=True,
    constrained_layout=True,
)
vmax = max(1.0, float(qc["pct_counts_mt"].max()))

for ax, sample in zip(axes, order):
    subset = qc.loc[qc["sample"] == sample]
    points = ax.scatter(
        subset["total_counts"] + 1,
        subset["n_genes_by_counts"] + 1,
        c=subset["pct_counts_mt"],
        cmap="viridis",
        vmin=0,
        vmax=vmax,
        s=3,
        alpha=0.6,
        rasterized=True,
    )
    ax.set(
        title=sample,
        xscale="log",
        yscale="log",
        xlabel="Total counts + 1",
    )

axes[0].set_ylabel("Detected genes + 1")
fig.colorbar(points, ax=axes, label="Mitochondrial counts (%)")
fig.savefig(
    RESULTS / "qc_before_filtering_scatter.png",
    dpi=200,
    bbox_inches="tight",
)
plt.show()

# %%
import numpy as np
import matplotlib.pyplot as plt

ct = 2500
mt = 15

order = ["D0", "D3", "D5", "D7"]
fig, (ax_counts, ax_mito) = plt.subplots(
    1, 2, figsize=(13, 4), sharex=True, layout="constrained"
)

for sample in order:
    subset = qc.loc[qc["sample"] == sample]

    # 每个样本内，两项指标各自从高到低排序。
    # 两图中相同的 rank 不一定对应同一个细胞。
    counts = np.sort(subset["total_counts"].dropna().to_numpy())[::-1]
    mito = np.sort(subset["pct_counts_mt"].dropna().to_numpy())[::-1]

    ax_counts.plot(
        np.arange(1, len(counts) + 1), counts + 1, label=sample, lw=1.5
    )
    ax_mito.plot(
        np.arange(1, len(mito) + 1), mito, label=sample, lw=1.5
    )

# 左图画的是 counts + 1，阈值位置也加 1。
ax_counts.axhline(ct + 1, color="0.4", ls="--", lw=1, label="threshold")
ax_mito.axhline(mt, color="0.4", ls="--", lw=1, label="threshold")

ax_counts.set(
    title="Total UMI counts",
    xlabel="Cell rank (highest first)",
    ylabel="Total UMIs + 1",
    yscale="log",
)
ax_mito.set(
    title="Mitochondrial fraction",
    xlabel="Cell rank (highest first)",
    ylabel="Mitochondrial UMIs (%)",
)

for ax in (ax_counts, ax_mito):
    ax.legend(frameon=False)
    ax.grid(axis="y", alpha=0.2)

fig.savefig(
    RESULTS / "qc_before_filtering_cell_rank.png",
    dpi=200,
    bbox_inches="tight",
)
plt.show()

# %%
adatas_qc = {}
qc_summary = []

for sample, adata in adatas.items():
    low_counts = adata.obs["total_counts"] < 2500
    high_mt = adata.obs["pct_counts_mt"] > 15
    keep = ~(low_counts | high_mt)

    adatas_qc[sample] = adata[keep].copy()

    qc_summary.append({
        "样本": sample,
        "过滤前细胞数": adata.n_obs,
        "总计数低于阈值counts": int(low_counts.sum()),
        "线粒体比例高于阈值": int(high_mt.sum()),
        "同时不合格": int((low_counts & high_mt).sum()),
        "实际删除数": int((~keep).sum()),
        "保留细胞数": int(keep.sum()),
        "保留率(%)": round(100 * keep.mean(), 2),
    })

qc_summary = pd.DataFrame(qc_summary).set_index("样本")
display(qc_summary)

qc_summary.to_csv(RESULTS / "qc_filtering_summary.csv")

# %%
# 使用前面保留的 adatas（过滤前）和 adatas_qc（过滤后）
sample_order = ["D0", "D3", "D5", "D7"]
stage_order = ["Before QC", "After QC"]
metrics = ["n_genes_by_counts", "total_counts", "pct_counts_mt"]

tables = []
for stage, datasets in [("Before QC", adatas), ("After QC", adatas_qc)]:
    for sample in sample_order:
        table = datasets[sample].obs[metrics].copy()
        table["sample"] = sample
        table["stage"] = stage
        tables.append(table)

qc_compare = pd.concat(tables, ignore_index=True)

# 基因数和总计数用 log10(x+1) 展示；线粒体比例保留百分比
qc_compare["log10_genes"] = np.log10(qc_compare["n_genes_by_counts"] + 1)
qc_compare["log10_counts"] = np.log10(qc_compare["total_counts"] + 1)

fig, axes = plt.subplots(1, 3, figsize=(16, 5))
palette = {"Before QC": "#9CA3AF", "After QC": "#3B82F6"}

for ax, metric, label in zip(
    axes,
    ["log10_genes", "log10_counts", "pct_counts_mt"],
    [
        "Detected genes: log10(n + 1)",
        "Total counts: log10(n + 1)",
        "Mitochondrial counts (%)",
    ],
):
    sns.violinplot(
        data=qc_compare,
        x="sample",
        y=metric,
        hue="stage",
        order=sample_order,
        hue_order=stage_order,
        palette=palette,
        inner="quart",
        cut=0,
        dodge=True,
        ax=ax,
    )
    ax.set(xlabel="", ylabel=label)
    ax.legend(title="", loc="best", fontsize=8)

# 标出实际使用的过滤阈值
axes[1].axhline(
    np.log10(2500 + 1), color="#DC2626", linestyle="--", linewidth=1
)
axes[2].axhline(
    15, color="#DC2626", linestyle="--", linewidth=1
)

fig.suptitle("QC comparison: total counts ≥ 2,500 and mitochondrial counts ≤ 15%")
fig.tight_layout()
fig.savefig(
    RESULTS / "qc_before_after_violin.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()


# 散点图：上排过滤前，下排过滤后；坐标范围和颜色范围统一
fig, axes = plt.subplots(
    2, 4,
    figsize=(17, 8),
    sharex=True,
    sharey=True,
    constrained_layout=True,
)

vmax = max(1.0, float(qc_compare["pct_counts_mt"].max()))

for row, stage in enumerate(stage_order):
    for col, sample in enumerate(sample_order):
        ax = axes[row, col]
        subset = qc_compare.loc[
            (qc_compare["stage"] == stage)
            & (qc_compare["sample"] == sample)
        ]

        points = ax.scatter(
            subset["total_counts"] + 1,
            subset["n_genes_by_counts"] + 1,
            c=subset["pct_counts_mt"],
            cmap="viridis",
            vmin=0,
            vmax=vmax,
            s=3,
            alpha=0.6,
            rasterized=True,
        )
        ax.axvline(
            2500 + 1,
            color="#DC2626",
            linestyle="--",
            linewidth=1,
        )
        ax.set(
            xscale="log",
            yscale="log",
            title=f"{sample} | {stage} | n={len(subset):,}",
        )
        if row == 1:
            ax.set_xlabel("Total counts + 1")
        if col == 0:
            ax.set_ylabel("Detected genes + 1")

fig.colorbar(
    points,
    ax=axes.ravel().tolist(),
    label="Mitochondrial counts (%)",
    shrink=0.8,
)
fig.savefig(
    RESULTS / "qc_before_after_scatter.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()

# %%
# 第 1 格：替换原来按样本检出比例的代码。
# 合并细胞 QC 后的原始 UMI，查看每个基因的总 UMI 分布。
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sample_order = ["D0", "D3", "D5", "D7"]
adata_qc_counts = ad.concat(
    [adatas_qc[sample] for sample in sample_order],
    axis=0,
    join="inner",
    merge="same",
    index_unique=None,
)
assert adata_qc_counts.obs_names.is_unique

gene_total_umis = np.asarray(adata_qc_counts.X.sum(axis=0)).ravel()
candidate_cutoffs = [1, 5, 10, 20, 50, 100, 200, 500]

display(pd.DataFrame({
    "最低总 UMI": candidate_cutoffs,
    "保留基因数": [
        int((gene_total_umis >= cutoff).sum()) for cutoff in candidate_cutoffs
    ],
}))

positive_totals = gene_total_umis[gene_total_umis > 0]
bins = np.geomspace(1, max(2, positive_totals.max() + 1), 65)

fig, ax = plt.subplots(figsize=(8, 4))
ax.hist(positive_totals, bins=bins, color="#468895")
ax.set(
    xscale="log",
    xlabel="Total raw UMI per gene across all cells",
    ylabel="Genes per bin",
    title=f"Gene UMI totals | zero-count genes: {(gene_total_umis == 0).sum():,}",
)
fig.tight_layout()
plt.show()

# %%
MIN_GENE_UMIS = 10
TARGET_SUM = 10_000

if MIN_GENE_UMIS is None:
    raise ValueError("请把 MIN_GENE_UMIS 改为选定的最低总 UMI 数")

keep_genes, _ = sc.pp.filter_genes(
    adata_qc_counts,
    min_counts=MIN_GENE_UMIS,
    inplace=False,
)
adata = adata_qc_counts[:, keep_genes].copy()

if np.any(np.asarray(adata.X.sum(axis=1)).ravel() == 0):
    raise ValueError("基因过滤后出现全零细胞，请核对门槛")

adata.layers["counts"] = adata.X.copy()
sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
sc.pp.log1p(adata)

adata.uns["preprocessing_parameters"] = {
    "gene_min_counts": MIN_GENE_UMIS,
    "normalization_target_sum": TARGET_SUM,
}

print(f"细胞数：{adata.n_obs:,}")
print(f"基因数：{adata_qc_counts.n_vars:,} → {adata.n_vars:,}")

# %%
import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt

N_HVG = 2_000
N_PCS = 50
SEED = 0

# 1. 高变基因选择
# flavor="seurat" 使用归一化并 log1p 后的表达，不使用 counts 层
sc.pp.highly_variable_genes(
    adata,
    flavor="seurat",
    n_top_genes=N_HVG,
    subset=False,
)

n_hvg = int(adata.var["highly_variable"].sum())
print(f"高变基因数：{n_hvg:,}")

# 保存基因选择结果
adata.var[
    ["gene_symbol", "highly_variable", "means",
     "dispersions", "dispersions_norm"]
].to_csv(RESULTS / "highly_variable_genes.csv", index_label="gene_id")

sc.pl.highly_variable_genes(adata, show=False)
plt.savefig(
    RESULTS / "highly_variable_genes.png",
    dpi=200,
    bbox_inches="tight",
)
plt.show()

# 2. 仅复制高变基因的表达，用于缩放及 PCA
# 不复制 counts 层，减少额外内存占用
pca_data = ad.AnnData(
    X=adata[:, adata.var["highly_variable"]].X.copy(),
    obs=adata.obs.copy(),
    var=adata.var.loc[adata.var["highly_variable"]].copy(),
)

assert min(pca_data.shape) > N_PCS, "细胞数或高变基因数不足以计算 50 个 PC"

# 每个基因中心化、标准化；截断极端标准化值
# 此处可能将稀疏矩阵转为稠密矩阵，需要一些内存
sc.pp.scale(pca_data, zero_center=True, max_value=10)

sc.tl.pca(
    pca_data,
    n_comps=N_PCS,
    svd_solver="arpack",
    random_state=SEED,
)

# 3. 将 PCA 结果保存回主对象，原始表达和 counts 层不变
adata.obsm["X_pca"] = pca_data.obsm["X_pca"].copy()
adata.uns["pca"] = pca_data.uns["pca"].copy()
adata.uns["pca"]["params"]["use_highly_variable"] = True

# 未参与 PCA 的基因载荷记为 0
adata.varm["PCs"] = np.zeros(
    (adata.n_vars, N_PCS),
    dtype=pca_data.varm["PCs"].dtype,
)
adata.varm["PCs"][adata.var["highly_variable"].to_numpy(), :] = (
    pca_data.varm["PCs"]
)

adata.uns["preprocessing_parameters"].update({
    "hvg_flavor": "seurat",
    "hvg_n_top_genes": N_HVG,
    "pca_n_comps": N_PCS,
    "scale_max_value": 10,
    "random_seed": SEED,
})

assert np.isfinite(adata.obsm["X_pca"]).all()
print("PCA 矩阵形状：", adata.obsm["X_pca"].shape)
print(
    f"前 {N_PCS} 个 PC 累计解释方差比例："
    f"{adata.uns['pca']['variance_ratio'].sum():.2%}"
)

# 4. 碎石图
sc.pl.pca_variance_ratio(
    adata,
    n_pcs=N_PCS,
    log=True,
    show=False,
)
plt.savefig(
    RESULTS / "pca_variance_ratio.png",
    dpi=200,
    bbox_inches="tight",
)
plt.show()

del pca_data

# %%
import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt

N_NEIGHBORS = 15
N_PCS = 50
SEED = 0

assert "X_pca" in adata.obsm, "请先运行 PCA"
assert adata.obsm["X_pca"].shape[1] >= N_PCS

# 1. 基于未校正 PCA 构建邻居图
sc.pp.neighbors(
    adata,
    n_neighbors=N_NEIGHBORS,
    n_pcs=N_PCS,
    use_rep="X_pca",
    metric="euclidean",
    random_state=SEED,
    key_added="neighbors_uncorrected",
)

# 2. 计算 UMAP，并另存未校正坐标
sc.tl.umap(
    adata,
    neighbors_key="neighbors_uncorrected",
    min_dist=0.5,
    random_state=SEED,
)
adata.obsm["X_umap_uncorrected"] = adata.obsm["X_umap"].copy()

assert np.isfinite(adata.obsm["X_umap_uncorrected"]).all()
print("未校正 UMAP 形状：", adata.obsm["X_umap_uncorrected"].shape)

# 3. 按时间点及 QC 指标着色
sc.pl.embedding(
    adata,
    basis="umap_uncorrected",
    color=[
        "timepoint",
        "total_counts",
        "n_genes_by_counts",
        "pct_counts_mt",
    ],
    title=[
        "Uncorrected — timepoint",
        "Uncorrected — total counts",
        "Uncorrected — detected genes",
        "Uncorrected — mitochondrial counts (%)",
    ],
    ncols=2,
    size=5,
    frameon=False,
    show=False,
)
plt.savefig(
    RESULTS / "umap_uncorrected.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()

# 4. 保存参数与坐标
adata.uns["umap_uncorrected"] = {
    "n_neighbors": N_NEIGHBORS,
    "n_pcs": N_PCS,
    "min_dist": 0.5,
    "random_seed": SEED,
}

pd.DataFrame(
    adata.obsm["X_umap_uncorrected"],
    index=adata.obs_names,
    columns=["UMAP1", "UMAP2"],
).join(adata.obs[["sample", "timepoint"]]).to_csv(
    RESULTS / "umap_uncorrected_coordinates.csv",
    index_label="cell_id",
)

# %%
import harmonypy as hm
import numpy as np
import scanpy as sc
import matplotlib.pyplot as plt
from importlib.metadata import version

N_PCS = 50
N_NEIGHBORS = 15
SEED = 0

assert "X_umap_uncorrected" in adata.obsm
assert adata.obs["sample"].notna().all()
assert adata.obsm["X_pca"].shape[1] >= N_PCS

# 1. Harmony：以 sample 为校正字段
# theta=2，其他算法参数使用当前 harmonypy 版本默认值
pca_input = adata.obsm["X_pca"][:, :N_PCS].copy()

harmony_result = hm.run_harmony(
    data_mat=pca_input,
    meta_data=adata.obs,
    vars_use=["sample"],
    theta=2.0,
    max_iter_harmony=10,
    random_state=SEED,
    verbose=True,
)

# harmonypy 2.1.0 输出：细胞 × PC
corrected = np.asarray(harmony_result.Z_corr)
assert corrected.shape == pca_input.shape, (
    f"Harmony 输出维度异常：{corrected.shape}，预期 {pca_input.shape}"
)
assert np.isfinite(corrected).all()

adata.obsm["X_pca_harmony"] = corrected.copy()

# 2. 使用校正后的 PCA 构建独立邻居图
sc.pp.neighbors(
    adata,
    n_neighbors=N_NEIGHBORS,
    n_pcs=N_PCS,
    use_rep="X_pca_harmony",
    metric="euclidean",
    random_state=SEED,
    key_added="neighbors_harmony",
)

# 3. 计算 Harmony 后的 UMAP
sc.tl.umap(
    adata,
    neighbors_key="neighbors_harmony",
    min_dist=0.5,
    random_state=SEED,
)
adata.obsm["X_umap_harmony"] = adata.obsm["X_umap"].copy()

# 4. 按时间点绘制校正前后对照
fig, axes = plt.subplots(1, 2, figsize=(13, 5))

for ax, basis, title in zip(
    axes,
    ["umap_uncorrected", "umap_harmony"],
    ["Before Harmony", "After Harmony"],
):
    sc.pl.embedding(
        adata,
        basis=basis,
        color="timepoint",
        title=title,
        size=5,
        frameon=False,
        ax=ax,
        show=False,
    )

fig.tight_layout()
fig.savefig(
    RESULTS / "umap_before_after_harmony.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()

# 5. 记录参数
adata.uns["harmony_run"] = {
    "harmonypy_version": version("harmonypy"),
    "batch_key": "sample",
    "n_pcs": N_PCS,
    "theta": 2.0,
    "max_iter_harmony": 10,
    "random_state": SEED,
    "n_neighbors": N_NEIGHBORS,
    "umap_min_dist": 0.5,
}

print("Harmony PCA：", adata.obsm["X_pca_harmony"].shape)
print("Harmony UMAP：", adata.obsm["X_umap_harmony"].shape)

del harmony_result, corrected, pca_input

# %%
import scanpy as sc
import matplotlib.pyplot as plt

RESOLUTION = 0.15
SEED = 0
CLUSTER_KEY = "leiden_harmony"

assert "neighbors_harmony" in adata.uns, "请先构建 Harmony 邻居图"
assert "X_umap_harmony" in adata.obsm, "请先计算 Harmony UMAP"

# 1. 使用 Harmony 邻居图进行 Leiden 聚类
sc.tl.leiden(
    adata,
    resolution=RESOLUTION,
    neighbors_key="neighbors_harmony",
    key_added=CLUSTER_KEY,
    flavor="igraph",
    directed=False,
    n_iterations=2,
    random_state=SEED,
)

# 2. 查看各 cluster 的细胞数
cluster_sizes = (
    adata.obs[CLUSTER_KEY]
    .value_counts(sort=False)
    .rename("n_cells")
    .to_frame()
)
cluster_sizes["percent"] = (
    cluster_sizes["n_cells"] / adata.n_obs * 100
).round(2)

print(f"Leiden resolution={RESOLUTION}")
print(f"共得到 {len(cluster_sizes)} 个 cluster")
display(cluster_sizes)

# 3. 在同一套 Harmony UMAP 上展示聚类和时间点
fig, axes = plt.subplots(1, 2, figsize=(14, 5))

sc.pl.embedding(
    adata,
    basis="umap_harmony",
    color=CLUSTER_KEY,
    legend_loc="on data",
    legend_fontsize=9,
    title=f"Leiden clusters | resolution={RESOLUTION}",
    size=5,
    frameon=False,
    ax=axes[0],
    show=False,
)

sc.pl.embedding(
    adata,
    basis="umap_harmony",
    color="timepoint",
    title="Timepoint",
    size=5,
    frameon=False,
    ax=axes[1],
    show=False,
)

fig.tight_layout()
fig.savefig(
    RESULTS / "leiden_harmony_umap.png",
    dpi=300,
    bbox_inches="tight",
)
plt.show()

# 4. 保存聚类标签和细胞数
adata.obs[
    ["barcode", "sample", "timepoint", CLUSTER_KEY]
].to_csv(
    RESULTS / "leiden_harmony_cell_labels.csv",
    index_label="cell_id",
)

cluster_sizes.to_csv(
    RESULTS / "leiden_harmony_cluster_sizes.csv",
    index_label="cluster",
)

# %%
import matplotlib.pyplot as plt
import scanpy as sc

# Qin et al. Figure 5E–G 的原文 marker
paper_markers = {
    "Erythroid": ["GYPA", "KLF1", "EPB42"],
    "Precursor-associated": ["ANXA1", "CD44", "LMO4"],
    "Megakaryocytic": ["ITGA3", "ITGA6", "GP1BA", "GP9", "F2R", "SELP"],
}

# 当前 adata 用 Ensembl ID 作索引，gene_symbol 列存基因名。
genes = [gene for panel in paper_markers.values() for gene in panel]
marker_rows = adata.var.loc[adata.var["gene_symbol"].isin(genes)]

duplicated = marker_rows["gene_symbol"].duplicated(keep=False)
if duplicated.any():
    symbols = marker_rows.loc[duplicated, "gene_symbol"].unique().tolist()
    raise ValueError(f"以下 marker 对应多个基因 ID，请先核对：{symbols}")

symbol_to_id = dict(zip(marker_rows["gene_symbol"], marker_rows.index))
missing = [gene for gene in genes if gene not in symbol_to_id]
if missing:
    print("基因过滤后未找到的 marker：", missing)

markers_present = {}
for panel, panel_genes in paper_markers.items():
    present = [gene for gene in panel_genes if gene in symbol_to_id]
    if present:
        markers_present[panel] = present

genes_present = [gene for panel in markers_present.values() for gene in panel]
if not genes_present:
    raise ValueError("当前 adata 中未找到 Figure 5E–G 的 marker")

# 只在绘图副本中使用基因名。
marker_adata = adata[:, [symbol_to_id[gene] for gene in genes_present]].copy()
marker_adata.var_names = genes_present

# 替换原来的 dotplot 部分，后面的 UMAP 代码照常运行。
dotplot = sc.pl.dotplot(
    marker_adata,
    genes_present,
    groupby="leiden_harmony",
    use_raw=False,
    cmap="Oranges",
    swap_axes=True,
    figsize=(9, 5.5),
    return_fig=True,
)

# 右侧显示点大小和颜色的图例。
dotplot.legend(
    size_title="Fraction of cells\nin group (%)",
    colorbar_title="Mean log-normalized\nexpression in group",
)

ax = dotplot.get_axes()["mainplot_ax"]
ax.figure.subplots_adjust(left=0.31, right=0.96)
ax.set_xlabel("Leiden cluster")

# 读取每个基因在图上的位置，在基因名左侧画括号和类别。
gene_y = {
    label.get_text(): y
    for label, y in zip(ax.get_yticklabels(), ax.get_yticks())
}
transform = ax.get_yaxis_transform()

for cell_type, panel_genes in markers_present.items():
    rows = [gene_y[gene] for gene in panel_genes]
    top = min(rows) - 0.35
    bottom = max(rows) + 0.35

    ax.plot(
        [-0.19, -0.23, -0.23, -0.19],
        [top, top, bottom, bottom],
        transform=transform,
        color="0.25",
        linewidth=1,
        clip_on=False,
    )
    ax.text(
        -0.26,
        (top + bottom) / 2,
        cell_type,
        transform=transform,
        ha="right",
        va="center",
        fontsize=10,
        clip_on=False,
    )

plt.show()

sc.pl.embedding(
    marker_adata,
    basis="umap_harmony",
    color=genes_present,
    use_raw=False,
    cmap="Oranges",
    ncols=3,
    frameon=False,
)

# %%
import pandas as pd
import scanpy as sc

cluster_labels = {
    "0": "EB",
    "1": "EB-like",
    "5": "iMK",
    "2": "iPEM",
    "6": "6",
    "3": "mix-iPEM",
    "4": "4",
}

adata.obs["cell_type"] = pd.Categorical(
    adata.obs["leiden_harmony"].astype(str).map(cluster_labels),
    categories=list(cluster_labels.values()),
)

assert adata.obs["cell_type"].notna().all(), "部分 Leiden 群缺少注释，请核对群编号"

ax = sc.pl.embedding(
    adata,
    basis="umap_harmony",
    color="cell_type",
    legend_loc="on data",
    legend_fontoutline=2,
    frameon=False,
    title="Harmony UMAP",
    show=False,
)

hidden_labels = {cluster_labels["6"], cluster_labels["4"]}
for label in ax.texts:
    if label.get_text() in hidden_labels:
        label.set_visible(False)

plt.show()

# %%
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter

sample_order = ["D0", "D3", "D5", "D7"]
cluster_order = ["EB", "EB-like", "mix-iPEM", "iPEM", "iMK"]

sample_counts = (
    pd.crosstab(adata.obs["cell_type"], adata.obs["timepoint"])
    .reindex(index=cluster_order, columns=sample_order, fill_value=0)
    .rename(index={"mix-iPEM": "iPEM-mix", "iMK": "IMK"})
)
sample_proportions = sample_counts.div(sample_counts.sum(axis=1), axis=0)

stack_order = sample_order[::-1]
sample_colors = {
    "D0": "#D8DA5C",
    "D3": "#58B7C1",
    "D5": "#3079BE",
    "D7": "#10365C",
}

ax = sample_proportions[stack_order].plot.bar(
    stacked=True,
    color=[sample_colors[sample] for sample in stack_order],
    figsize=(8, 4),
    width=0.82,
    rot=0,
)

ax.set(xlabel="Cell type cluster", ylabel="Sample proportion", ylim=(0, 1))
ax.yaxis.set_major_formatter(PercentFormatter(xmax=1))

handles, labels = ax.get_legend_handles_labels()
ax.legend(
    handles[::-1],
    labels[::-1],
    title="Time point",
    bbox_to_anchor=(1.02, 1),
    loc="upper left",
    frameon=False,
)

ax.figure.tight_layout()
plt.show()

# %%
import pandas as pd
import scanpy as sc
from scipy import sparse

tf_genes = ["MYB", "FLI1"]
tf_group_order = ["EB", "EB-like", "mix-iPEM", "iPEM", "iMK"]

# 按基因名查找 adata 中对应的 Ensembl ID。
gene_ids = []
for gene in tf_genes:
    matches = adata.var.index[adata.var["gene_symbol"].eq(gene)]
    if len(matches) != 1:
        raise ValueError(f"{gene} 匹配到 {len(matches)} 个基因 ID，请核对 gene_symbol")
    gene_ids.append(matches[0])

tf_data = adata[adata.obs["cell_type"].isin(tf_group_order), gene_ids].copy()
tf_data.var_names = tf_genes
tf_data.obs["cell_type"] = pd.Categorical(
    tf_data.obs["cell_type"], categories=tf_group_order, ordered=True
)

# 点大小表示检出比例，颜色表示平均 log 归一化表达。
sc.pl.dotplot(
    tf_data,
    tf_genes,
    groupby="cell_type",
    categories_order=tf_group_order,
    use_raw=False,
    cmap="Oranges",
)

# 在 iPEM 中逐细胞判断，每个基因至少有 1 个原始 UMI 即记为检出。
ipem = tf_data[tf_data.obs["cell_type"].eq("iPEM")]
counts = ipem.layers["counts"]
counts = counts.toarray() if sparse.issparse(counts) else counts
myb, fli1 = (counts > 0).T

detection = pd.Series(
    {
        "Both detected": (myb & fli1).sum(),
        "MYB only": (myb & ~fli1).sum(),
        "FLI1 only": (fli1 & ~myb).sum(),
        "Neither detected": (~myb & ~fli1).sum(),
    },
    name="iPEM cells",
)

summary = detection.to_frame()
summary["iPEM (%)"] = (detection / ipem.n_obs * 100).round(2)
print(f"Total iPEM cells: {ipem.n_obs:,}")
display(summary)

# %%
import textwrap
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy.stats import hypergeom
from statsmodels.stats.multitest import multipletests

# 只比较 EB 和 EB-like。两边各自的上调基因分别做 GO BP 富集。
group_key = "cell_type"
groups = ["EB", "EB-like"]
labels = adata.obs[group_key]
keep = labels.isin(groups)

if labels[keep].nunique() != 2:
    raise ValueError("当前 adata 里需要同时有 EB 和 EB-like")

pair = ad.AnnData(
    X=adata[keep.to_numpy()].X.copy(),
    obs=adata.obs.loc[keep, [group_key]].copy(),
    var=adata.var[["gene_symbol"]].copy(),
)
pair.obs[group_key] = pd.Categorical(pair.obs[group_key], categories=groups)

# 子集里只有两群，所以 rest 就是另一群。
# 使用 log-normalized 表达。这是细胞群之间的探索性比较。
sc.tl.rank_genes_groups(
    pair,
    groupby=group_key,
    groups=groups,
    reference="rest",
    method="wilcoxon",
    corr_method="benjamini-hochberg",
    tie_correct=True,
    pts=True,
    use_raw=False,
    n_genes=pair.n_vars,
)

# 复用项目已有的 GO Biological Process 基因集。
gmt_name = "GO_Biological_Process_2025.gmt"
gmt_path = Path(RESULTS) / "resources" / gmt_name
if not gmt_path.is_file():
    gmt_path = Path(RESULTS) / "completed_20261109" / "resources" / gmt_name
if not gmt_path.is_file():
    raise FileNotFoundError(gmt_path)

gene_sets = {}
for line in gmt_path.read_text().splitlines():
    term, _, *members = line.split("\t")
    gene_sets[term] = set(members)

# 背景是参与差异检验且有 GO BP 注释的基因。
tested_genes = set(pair.var["gene_symbol"].dropna()) - {""}
background = tested_genes & set().union(*gene_sets.values())

eligible_terms = {}
for term, members in gene_sets.items():
    members_in_background = members & background
    if 10 <= len(members_in_background) <= 500:
        eligible_terms[term] = members_in_background

deg_tables = {}
go_tables = {}
fig, axes = plt.subplots(1, 2, figsize=(15, 5.5), layout="constrained")

for ax, group, reference in zip(axes, groups, groups[::-1]):
    de = sc.get.rank_genes_groups_df(pair, group=group)
    de["gene_symbol"] = de["names"].map(pair.var["gene_symbol"])

    # 沿用项目的 marker 筛选阈值。
    up = de.loc[
        (de["pvals_adj"] < 0.05)
        & (de["logfoldchanges"] > 0.25)
        & (de["pct_nz_group"] >= 0.25)
    ].copy()
    deg_tables[group] = up
    query = set(up["gene_symbol"].dropna()) & background

    ax.set_title(f"Higher in {group} vs {reference}")
    print(f"{group} vs {reference} | GO 输入基因数 {len(query)}")

    if not query:
        ax.text(0.5, 0.5, "No genes passed the GO input filters",
                transform=ax.transAxes, ha="center")
        ax.set_axis_off()
        continue

    rows = []
    for term, members in eligible_terms.items():
        overlap = query & members
        rows.append({
            "term": term,
            "overlap": len(overlap),
            "p_value": hypergeom.sf(
                len(overlap) - 1, len(background), len(members), len(query)
            ),
            "genes": ", ".join(sorted(overlap)),
        })

    go = pd.DataFrame(rows)
    go["FDR"] = multipletests(go["p_value"], method="fdr_bh")[1]
    go = go.sort_values(["FDR", "p_value"])
    go_tables[group] = go

    top = go.loc[(go["FDR"] < 0.05) & (go["overlap"] >= 3)].head(10)
    display(top[["term", "overlap", "FDR", "genes"]])

    if top.empty:
        ax.text(0.5, 0.5, "No terms passed the display filters",
                transform=ax.transAxes, ha="center")
        ax.set_axis_off()
        continue

    ax.barh(
        [textwrap.fill(term, 40) for term in top["term"]],
        -np.log10(top["FDR"].clip(lower=1e-300)),
        color="#CB6B29" if group == "EB" else "#4878A8",
    )
    ax.invert_yaxis()
    ax.set_xlabel("−log₁₀(FDR)")

plt.show()

# %%
import re
import textwrap

import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle

# 接在 GO 分析后面运行。用 FDR 筛选，表中显示富集检验的原始 P 值。
groups = ["EB", "EB-like"]
colors = {"EB": "#F8E2D2", "EB-like": "#D5E3F4"}
top_n = 10
plot_rows = {}

for group in groups:
    go = go_tables.get(group)
    rows = []

    if go is not None:
        top = (
            go.loc[(go["FDR"] < 0.05) & (go["overlap"] >= 3)]
            .sort_values("p_value")
            .head(top_n)
        )
        for term, p in top[["term", "p_value"]].itertuples(index=False, name=None):
            term = re.sub(r"\s*\(GO:\d+\)$", "", term)
            term = textwrap.fill(term, width=55)
            p_text = f"{p:.2E}" if p > 0 else "<1E-300"
            height = 1.15 + term.count("\n")
            rows.append((term, p_text, height))

    plot_rows[group] = rows or [("No enriched terms passed the filters", "—", 1.15)]

header_height = 1.3
total_height = header_height + sum(
    height for rows in plot_rows.values() for _, _, height in rows
)
fig, ax = plt.subplots(figsize=(8, 0.28 * total_height + 0.5))
ax.set(xlim=(0, 1), ylim=(total_height + 0.2, 0))
ax.axis("off")

ax.text(0.15, 0.65, "GO terms", weight="bold", va="center", fontsize=12)
ax.text(0.97, 0.65, "P value", weight="bold", ha="right", va="center", fontsize=12)
ax.hlines(header_height, 0.13, 0.98, color="black", linewidth=1.2)

y = header_height
for group in groups:
    rows = plot_rows[group]
    block_height = sum(height for _, _, height in rows)

    ax.add_patch(
        Rectangle((0.01, y), 0.12, block_height, facecolor=colors[group], edgecolor="none")
    )
    ax.text(0.07, y + block_height / 2, group, ha="center", va="center", fontsize=10)

    for term, p_text, height in rows:
        row_center = y + height / 2
        ax.text(0.15, row_center, term, va="center", fontsize=10)
        ax.text(0.97, row_center, p_text, ha="right", va="center", fontsize=10)
        y += height

    ax.hlines(y, 0.13, 0.98, color="black", linewidth=1)

fig.tight_layout()
plt.show()

# %%
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

sample_order = ["D0", "D3", "D5", "D7"]
expected_doublet_rate = 0.05
score_tables = []
scrublet_summary = []

fig, axes = plt.subplots(1, 4, figsize=(15, 3.5), sharex=True, layout="constrained")
bins = np.linspace(0, 1, 41)

for ax, sample in zip(axes, sample_order):
    # adatas_qc 保存的是细胞 QC 后、基因过滤和归一化之前的原始 UMI。
    raw = adatas_qc[sample].copy()
    sc.pp.scrublet(
        raw,
        expected_doublet_rate=expected_doublet_rate,
        random_state=0,
    )

    info = raw.uns["scrublet"]
    threshold = info["threshold"]
    scores = raw.obs[["doublet_score", "predicted_doublet"]].copy()
    score_tables.append(scores)

    n_doublets = int(scores["predicted_doublet"].sum())
    scrublet_summary.append({
        "sample": sample,
        "n_cells": raw.n_obs,
        "threshold": threshold,
        "predicted_doublets": n_doublets,
        "predicted_doublets_pct": 100 * n_doublets / raw.n_obs,
    })

    ax.hist(scores["doublet_score"], bins=bins, density=True,
            histtype="step", linewidth=1.5, label="Observed cells")
    ax.hist(info["doublet_scores_sim"], bins=bins, density=True,
            histtype="step", linewidth=1.5, label="Simulated doublets")
    ax.axvline(threshold, color="0.25", ls="--", label="Auto threshold")
    ax.set(title=sample, xlabel="Scrublet score")

axes[0].set_ylabel("Density")
axes[-1].legend(frameon=False, fontsize=8)
plt.show()

doublet_scores = pd.concat(score_tables, verify_integrity=True)
current_scores = doublet_scores.reindex(adata.obs_names)
if current_scores["predicted_doublet"].isna().any():
    raise ValueError("部分当前细胞没有匹配到 Scrublet 结果，请核对 barcode 索引")

display(pd.DataFrame(scrublet_summary).round(3))

doublets_by_type = (
    current_scores.assign(cell_type=adata.obs["cell_type"])
    .groupby("cell_type", observed=True)["predicted_doublet"]
    .agg(n_cells="size", predicted_doublets="sum")
)
doublets_by_type["predicted_doublets_pct"] = (
    100 * doublets_by_type["predicted_doublets"] / doublets_by_type["n_cells"]
)
display(doublets_by_type.round(2))

# %%
import anndata as ad
import harmonypy as hm
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from sklearn.metrics import adjusted_rand_score

prep = adata.uns["preprocessing_parameters"]
harmony_params = adata.uns["harmony_run"]
neighbors_key = "neighbors_harmony"
neighbors_params = adata.uns[neighbors_key]["params"]
leiden_params = adata.uns[CLUSTER_KEY]["params"]

calls = doublet_scores["predicted_doublet"].reindex(adata.obs_names)
if calls.isna().any():
    raise ValueError("部分细胞缺少 Scrublet 判定，请核对 barcode")

calls = calls.astype(bool)
retained_ids = calls.index[~calls]

# 从 QC 后的原始 UMI 重新合并，再按当前基线的参数预处理。
adata_singlets = ad.concat(
    [
        adatas_qc[sample][adatas_qc[sample].obs_names.isin(retained_ids)]
        for sample in sample_order
    ],
    axis=0,
    join="inner",
    merge="same",
    index_unique=None,
)
assert adata_singlets.obs_names.is_unique
assert adata_singlets.obs_names.difference(retained_ids).empty
assert adata_singlets.n_obs == len(retained_ids)

# 与主分析使用相同的基因总 UMI 门槛和归一化目标。
sc.pp.filter_genes(adata_singlets, min_counts=prep["gene_min_counts"])
sc.pp.normalize_total(adata_singlets, target_sum=prep["normalization_target_sum"])
sc.pp.log1p(adata_singlets)

sc.pp.highly_variable_genes(
    adata_singlets,
    flavor=prep["hvg_flavor"],
    n_top_genes=prep["hvg_n_top_genes"],
)

hvg = adata_singlets.var["highly_variable"]
pca_data = ad.AnnData(
    X=adata_singlets[:, hvg].X.copy(),
    obs=adata_singlets.obs.copy(),
    var=adata_singlets.var.loc[hvg].copy(),
)
sc.pp.scale(pca_data, zero_center=True, max_value=prep["scale_max_value"])
sc.tl.pca(
    pca_data,
    n_comps=prep["pca_n_comps"],
    svd_solver="arpack",
    random_state=prep["random_seed"],
)
adata_singlets.obsm["X_pca"] = pca_data.obsm["X_pca"].copy()
del pca_data

harmony = hm.run_harmony(
    data_mat=adata_singlets.obsm["X_pca"][:, :harmony_params["n_pcs"]].copy(),
    meta_data=adata_singlets.obs,
    vars_use=[harmony_params["batch_key"]],
    theta=harmony_params["theta"],
    max_iter_harmony=harmony_params["max_iter_harmony"],
    random_state=harmony_params["random_state"],
)
corrected = np.asarray(harmony.Z_corr)
assert corrected.shape == (adata_singlets.n_obs, harmony_params["n_pcs"])
assert np.isfinite(corrected).all()
adata_singlets.obsm["X_pca_harmony"] = corrected.copy()
del harmony, corrected

sc.pp.neighbors(
    adata_singlets,
    n_neighbors=neighbors_params["n_neighbors"],
    n_pcs=neighbors_params["n_pcs"],
    use_rep="X_pca_harmony",
    metric=neighbors_params["metric"],
    random_state=neighbors_params["random_state"],
    key_added=neighbors_key,
)
sc.tl.umap(
    adata_singlets,
    neighbors_key=neighbors_key,
    min_dist=harmony_params["umap_min_dist"],
    random_state=harmony_params["random_state"],
)
sc.tl.leiden(
    adata_singlets,
    neighbors_key=neighbors_key,
    resolution=leiden_params["resolution"],
    flavor="igraph",
    directed=False,
    n_iterations=leiden_params["n_iterations"],
    random_state=leiden_params["random_state"],
    key_added="leiden_singlets",
)

# 用共同细胞比较新旧 Leiden，保留原注释供绘图对照。
common_ids = adata_singlets.obs_names
adata_singlets.obs["cell_type_before"] = adata.obs.loc[common_ids, "cell_type"]

old_clusters = adata.obs.loc[common_ids, CLUSTER_KEY]
new_clusters = adata_singlets.obs["leiden_singlets"]
ari = adjusted_rand_score(old_clusters, new_clusters)

print(f"细胞数：{adata.n_obs:,} → {adata_singlets.n_obs:,}")
print(f"Leiden 群数：{adata.obs[CLUSTER_KEY].nunique()} → {new_clusters.nunique()}")
print(f"共同细胞的 ARI：{ari:.3f}")

removal = calls.groupby(adata.obs["cell_type"], observed=True).agg(
    n_before="size",
    predicted_doublets="sum",
)
removal["n_after"] = removal["n_before"] - removal["predicted_doublets"]
removal["removed_pct"] = 100 * removal["predicted_doublets"] / removal["n_before"]
display(removal.round(2))

singlet_overlap = pd.crosstab(
    adata_singlets.obs["cell_type_before"],
    new_clusters,
    rownames=["Original cell type"],
    colnames=["Recomputed Leiden"],
)
display(singlet_overlap)

# 由共同细胞交叉表核对编号。新群 0 同时包含大量原 EB 和 EB-like。
expected_sources = {"0": "EB", "1": "mix-iPEM", "2": "iMK", "3": "4", "4": "iPEM", "5": "6"}
if singlet_overlap.idxmax().to_dict() != expected_sources:
    raise ValueError("去双细胞后的群对应关系发生变化，请核对交叉表再更新注释")
singlet_labels = {
    "0": "EB / EB-like",
    "1": "mix-iPEM",
    "2": "iMK",
    "3": "Unlabeled 3",
    "4": "iPEM",
    "5": "Unlabeled 5",
}
singlet_named_types = ["EB / EB-like", "mix-iPEM", "iPEM", "iMK"]
singlet_hidden_types = ["Unlabeled 3", "Unlabeled 5"]
adata_singlets.obs["cell_type_singlets"] = pd.Categorical(
    new_clusters.astype(str).map(singlet_labels),
    categories=singlet_named_types + singlet_hidden_types,
)
doublet_results = RESULTS / "doublet_erythroid"
doublet_results.mkdir(exist_ok=True)
singlet_overlap.to_csv(doublet_results / "baseline_to_singlet_clusters.csv")
adata_singlets.obs[["sample", "timepoint", "cell_type_before", "leiden_singlets",
                    "cell_type_singlets"]].to_csv(
    doublet_results / "singlet_cell_labels.csv", index_label="cell_id",
)

if "cell_type_colors" in adata.uns:
    adata_singlets.uns["cell_type_before_colors"] = adata.uns["cell_type_colors"].copy()
    baseline_colors = dict(zip(adata.obs["cell_type"].cat.categories, adata.uns["cell_type_colors"]))
    color_sources = ["EB", "mix-iPEM", "iPEM", "iMK", "4", "6"]
    adata_singlets.uns["cell_type_singlets_colors"] = [baseline_colors[x] for x in color_sources]

fig, axes = plt.subplots(1, 3, figsize=(15, 4.5), layout="constrained")
panels = [
    (adata, "umap_harmony", "cell_type", "Before removal"),
    (adata_singlets, "umap", "cell_type_before", "After removal · original labels"),
    (adata_singlets, "umap", "cell_type_singlets", "After removal · updated labels"),
]

for ax, (obj, basis, color, title) in zip(axes, panels):
    sc.pl.embedding(
        obj,
        basis=basis,
        color=color,
        title=title,
        ax=ax,
        size=5,
        frameon=False,
        legend_loc="on data",
        legend_fontoutline=2,
        show=False,
    )

    hidden = singlet_hidden_types if color == "cell_type_singlets" else ["4", "6"]
    for label in ax.texts:
        if label.get_text() in hidden:
            label.set_visible(False)

fig.savefig(doublet_results / "singlet_annotation_umap.png", dpi=250, bbox_inches="tight")
plt.show()

# %%
from scipy import sparse

# 原文 Figure 5E 的红系 marker。上下两张图使用同一个表达色标。
erythroid_genes = paper_markers["Erythroid"]
erythroid_ids = [symbol_to_id[gene] for gene in erythroid_genes]
stages = [
    ("Before removal", adata, "umap_harmony", "cell_type"),
    ("After removal", adata_singlets, "umap", "cell_type_before"),
]

fig, axes = plt.subplots(2, len(erythroid_genes), figsize=(13, 8.2), layout="constrained")
for j, (gene, gene_id) in enumerate(zip(erythroid_genes, erythroid_ids)):
    vmax = max(float(obj[:, gene_id].X.max()) for _, obj, _, _ in stages)
    for i, (stage, obj, basis, _) in enumerate(stages):
        sc.pl.embedding(
            obj, basis=basis, color=gene_id, use_raw=False, cmap="Oranges",
            vmin=0, vmax=vmax, size=5, frameon=False, ax=axes[i, j],
            title=f"{stage} · {gene}", show=False,
        )

fig.savefig(doublet_results / "erythroid_markers_before_after.png", dpi=250, bbox_inches="tight")
plt.show()

# 按原注释追踪 EB 和 EB-like，用同一口径比较去除前后的检出比例和均值。
erythroid_summary = []
for stage, obj, _, label_key in stages:
    for cell_type in ["EB", "EB-like"]:
        expr = obj[obj.obs[label_key].eq(cell_type), erythroid_ids].X
        expr = expr.toarray() if sparse.issparse(expr) else np.asarray(expr)
        for j, gene in enumerate(erythroid_genes):
            values = expr[:, j]
            erythroid_summary.append({
                "original_cell_type": cell_type,
                "stage": stage,
                "gene": gene,
                "n_cells": len(values),
                "detected_pct": 100 * (values > 0).mean(),
                "mean_log_expression": values.mean(),
            })

erythroid_summary = pd.DataFrame(erythroid_summary)
erythroid_summary.to_csv(doublet_results / "erythroid_marker_summary.csv", index=False)
display(erythroid_summary.round(3))

# %%
import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from scipy import sparse

marker_source, marker_groupby = adata, "cell_type"
marker_key = "baseline_cell_type_markers"
top_n = 5

labels = marker_source.obs[marker_groupby]
group_order = ["EB", "EB-like", "mix-iPEM", "iPEM", "iMK"]
plot_cells = labels.isin(group_order)

# 只为这五群筛选 marker。第 4、6 群的细胞仍纳入 rest 对照。
sc.tl.rank_genes_groups(
    marker_source,
    groupby=marker_groupby,
    groups=group_order,
    reference="rest",
    method="wilcoxon",
    corr_method="benjamini-hochberg",
    tie_correct=True,
    pts=True,
    use_raw=False,
    n_genes=marker_source.n_vars,
    key_added=marker_key,
)

ranked = sc.get.rank_genes_groups_df(marker_source, group=None, key=marker_key)
ranked["group"] = pd.Categorical(
    ranked["group"], categories=group_order, ordered=True
)
ranked["gene_symbol"] = (
    ranked["names"]
    .map(marker_source.var["gene_symbol"])
    .astype("string")
    .replace("", pd.NA)
    .fillna(ranked["names"].astype("string"))
)

top_markers = (
    ranked.loc[
        ranked["group"].notna()
        & (ranked["pvals_adj"] < 0.05)
        & (ranked["logfoldchanges"] > 0.25)
        & (ranked["pct_nz_group"] >= 0.25)
    ]
    .sort_values(["group", "scores"], ascending=[True, False])
    .drop_duplicates(["group", "gene_symbol"])
    .groupby("group", observed=True)
    .head(top_n)
    .reset_index(drop=True)
)

if top_markers.empty:
    raise ValueError("当前阈值下没有筛到 marker")

# 只提取入选 marker 的表达矩阵。
expr = marker_source[:, top_markers["names"].tolist()].X
expr = expr.toarray() if sparse.issparse(expr) else np.asarray(expr)

# 点面积表示检出比例，颜色表示群内平均 log 归一化表达。
mean_expr, fraction = [], []
for group in group_order:
    values = expr[labels.eq(group).to_numpy()]
    mean_expr.append(values.mean(axis=0))
    fraction.append((values > 0).mean(axis=0))

mean_expr = np.stack(mean_expr, axis=1)
fraction = np.stack(fraction, axis=1)
n_genes, n_groups = mean_expr.shape
x, y = np.meshgrid(np.arange(n_groups), np.arange(n_genes))
max_dot_area = 140

fig, (label_ax, ax, legend_ax) = plt.subplots(
    1, 3,
    figsize=(10, max(5, 0.23 * n_genes + 1.2)),
    gridspec_kw={"width_ratios": [2.1, 4.1, 1.45]},
    layout="constrained",
)

label_ax.set(xlim=(0, 1), ylim=(n_genes - 0.5, -0.5))
label_ax.axis("off")
legend_ax.axis("off")

dots = ax.scatter(
    x.ravel(),
    y.ravel(),
    s=max_dot_area * fraction.ravel(),
    c=mean_expr.ravel(),
    cmap="viridis",
    vmin=0,
    edgecolors="none",
)
ax.set(xlim=(-0.5, n_groups - 0.5), ylim=(n_genes - 0.5, -0.5))
ax.set_xticks(np.arange(n_groups), group_order, rotation=35, ha="right")
ax.set_yticks([])
ax.spines[["top", "right", "left"]].set_visible(False)
ax.tick_params(axis="x", length=0)

# 左侧色带标出每组 marker 的来源群。
palette = plt.get_cmap("tab10")
for i, (group, block) in enumerate(top_markers.groupby("group", observed=True)):
    first, last = block.index[0], block.index[-1]
    label_ax.text(
        0.46, (first + last) / 2, str(group),
        ha="right", va="center", fontsize=10, fontweight="semibold",
    )
    label_ax.vlines(
        0.50, first - 0.35, last + 0.35,
        color=palette(i), linewidth=3,
    )
    if first > 0:
        ax.axhline(first - 0.5, color="0.88", linewidth=0.8, zorder=0)

for row, gene in enumerate(top_markers["gene_symbol"]):
    label_ax.text(0.98, row, gene, ha="right", va="center", fontsize=9)

# 右侧显示点大小和颜色图例。
fractions = [0.25, 0.50, 0.75, 1.00]
handles = [
    legend_ax.scatter([], [], s=max_dot_area * p, color="0.3")
    for p in fractions
]
legend_ax.legend(
    handles,
    [f"{p:.0%}" for p in fractions],
    title="Cells expressing",
    loc="upper left",
    frameon=False,
    labelspacing=0.8,
)

cax = legend_ax.inset_axes([0.07, 0.36, 0.78, 0.02])
cbar = fig.colorbar(dots, cax=cax, orientation="horizontal")
cbar.ax.set_title("Mean log expression", loc="left", fontsize=9)
plt.show()

# 用同一批 marker 画小提琴图。重复入选的基因在显示名中标明来源群。
plot_labels = top_markers["gene_symbol"].copy()
repeated = plot_labels.duplicated(keep=False)
plot_labels.loc[repeated] = (
    plot_labels.loc[repeated]
    + " [" + top_markers.loc[repeated, "group"].astype("string") + "]"
)

violin_obs = marker_source.obs.loc[plot_cells, [marker_groupby]].copy()
violin_obs[marker_groupby] = violin_obs[marker_groupby].cat.set_categories(
    group_order, ordered=True
)

marker_data = ad.AnnData(
    X=expr[plot_cells.to_numpy()],
    obs=violin_obs,
    var=pd.DataFrame(index=plot_labels.tolist()),
)

sc.pl.stacked_violin(
    marker_data,
    plot_labels.tolist(),
    groupby=marker_groupby,
    categories_order=group_order,
    use_raw=False,
    swap_axes=True,
    cmap="viridis",
    figsize=(9, max(6, 0.32 * n_genes)),
)

# %%
import sys
from importlib.metadata import PackageNotFoundError, version

packages = [
    "scanpy",
    "anndata",
    "numpy",
    "pandas",
    "scipy",
    "harmonypy",
    "pynndescent",    # 邻居搜索
    "umap-learn",    # UMAP
    "igraph",       # Leiden 聚类
    "scikit-learn",  # PCA、ARI
    "scikit-image",  # Scanpy 内置 Scrublet 的自动阈值
    "statsmodels",   # GO 富集的多重检验校正
    "matplotlib",
    "seaborn",
]

print(f"{'Python':<16} {sys.version.split()[0]}")
for package in packages:
    try:
        print(f"{package:<16} {version(package)}")
    except PackageNotFoundError:
        print(f"{package:<16} 当前环境未找到包元数据")
