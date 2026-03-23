import pandas as pd
import seaborn as sns
import matplotlib.pyplot as plt

def plot_celltype_proportion_boxplot(
    adata,
    sample_key="sample",
    group_key="group",
    celltype_key="celltype",
    focus_celltypes=None,          # 例如 "B" 或 ["B","T"]
    order=None,                    # 细胞类型显示顺序
    palette_box=None,              # 分组-箱线图颜色 dict，如 {"ctrl":"#...", "BC":"#..."}
    palette_swarm=None,            # 分组-点颜色 dict
    sizebox = 0.3,
    sizeswarm = 3,
    figsize=(8,4)
):
    """
    按样本绘制各 cell type 在不同组的比例箱线图 + 点图（每个样本内归一化为1）
    - focus_celltypes: 只画这些 celltype；比例仍基于样本总细胞数（不会因筛选而变成1）
    - order: 固定 Cell type 的显示顺序
    - palette_box / palette_swarm: 自定义每个组的颜色映射
    返回 fig
    """

    import seaborn as sns

    # 设置 Seaborn 样式，不显示网格线
    sns.set(style="white")
    # 1) 每个样本的 cell type 计数
    counts = pd.crosstab(adata.obs[sample_key], adata.obs[celltype_key])

    # 2) 转为比例（组成型归一化）
    prop = counts.div(counts.sum(axis=1), axis=0)

    # 3) 加回 group 信息
    prop[group_key] = adata.obs.groupby(sample_key)[group_key].first()

    # 4) 转成长表
    df = (
        prop.reset_index()
            .melt(id_vars=[sample_key, group_key],
                  var_name="Cell type",
                  value_name="Proportion")
    )

    # —— 只聚焦指定细胞类型（比例仍是相对总细胞数） —— #
    if focus_celltypes is not None:
        # 兼容传入字符串或列表
        if isinstance(focus_celltypes, str):
            focus = [focus_celltypes]
        else:
            focus = list(focus_celltypes)

        # 直接用 isin（即使原列是 category 也安全）
        df = df[df["Cell type"].isin(focus)]
        if df.empty:
            raise ValueError(f"No rows match focus_celltypes={focus}. "
                             f"Available: {sorted(prop.drop(columns=[group_key]).columns.tolist())}")

    # —— 固定显示顺序（可选） —— #
    if order is not None:
        df["Cell type"] = pd.Categorical(df["Cell type"], categories=order, ordered=True)


    # 5) 画图
    fig, ax = plt.subplots(figsize=figsize)
    sns.boxplot(
        data=df, x="Cell type", y="Proportion",
        hue=group_key, showcaps=True, showfliers=False, width=sizebox,
        palette=palette_box, ax=ax
    )
    sns.swarmplot(
        data=df, x="Cell type", y="Proportion",
        hue=group_key, dodge=True, size=sizeswarm,
        palette=palette_swarm, ax=ax
    )

    # 去掉重复图例
    handles, labels = ax.get_legend_handles_labels()
    n = df[group_key].nunique()
    ax.legend(handles[:n], labels[:n], title="Group", frameon=True)

    ax.set_xticklabels(ax.get_xticklabels(), rotation=90, ha="right")
    plt.tight_layout()
    return fig



import pandas as pd
import matplotlib.pyplot as plt

def plot_celltype_bar(

    adata, sample_key="sample", group_key="group", celltype_key="celltype",
    celltype_colors=None,figsize=(12, 6)
):
    """
    按样本绘制细胞类型组成的堆叠条形图（每个样本归一化为1）

    参数：
        adata       : AnnData 对象
        sample_key  : obs 里存样本ID的列名 (默认 'sample')
        group_key   : obs 里存分组条件的列名 (默认 'group')
        celltype_key: obs 里存细胞类型的列名 (默认 'celltype')
        celltype_colors : dict, 可选
            给定 celltype -> 颜色 的映射，例如:
            {
                "B": "#1f77b4",
                "T": "#ff7f0e",
                "Myeloid": "#2ca02c",
            }
    返回：
        fig 对象
    """
    import pandas as pd
    import matplotlib.pyplot as plt

    # 1) 每个样本的 cell type 计数
    counts = pd.crosstab(adata.obs[sample_key], adata.obs[celltype_key])

    # 2) 转为比例，确保每个样本加起来=1
    prop = counts.div(counts.sum(axis=1), axis=0)

    # 3) 把分组信息加回来（方便排序或分组上色）
    prop[group_key] = adata.obs.groupby(sample_key)[group_key].first()

    # 4) 按 group 排序（可选，让对照组在前）
    prop = prop.sort_values(by=group_key)

    # 5) 绘制堆叠条形图
    fig, ax = plt.subplots(figsize=figsize)

    # 如果提供了颜色字典，按 celltype 顺序取颜色
    if celltype_colors is not None:
        # 注意顺序要和 prop.columns 对齐（去掉 group）
        color_list = [celltype_colors.get(ct, "grey") for ct in prop.drop(columns=[group_key]).columns]
        prop.drop(columns=[group_key]).plot(
            kind="bar",
            stacked=True,
            ax=ax,
            color=color_list
        )
    else:
        prop.drop(columns=[group_key]).plot(
            kind="bar",
            stacked=True,
            ax=ax,
            colormap="tab20"  # 默认配色
        )

    # 美化
    ax.set_ylabel("Proportion")
    ax.set_xlabel("Sample")
    ax.legend(title="Cell type", bbox_to_anchor=(1.05, 1), loc="upper left")
    ax.grid(False)

    plt.tight_layout()
    
    return fig


def newBarplot(adata,colors,groupby="sample",figsize=(6, 6)):
    import pandas as pd
    import matplotlib.pyplot as plt
    import seaborn as sns

    # 1. 准备数据：计算每个分组中各细胞类型的比例
    # crosstab 用于计算交叉表，normalize='index' 表示按行归一化（即算出百分比）
    df_plot = pd.crosstab(adata.obs[groupby], adata.obs['celltype'], normalize='index')

    # 2. (可选) 如果你想指定特定的细胞类型顺序，可以在这里重新索引
    # custom_order = ["SFT_Tumor", "OC_like_Macrophages", "Macrophages", "T_NK_Cells", ...]
    # df_plot = df_plot[custom_order]

    # 3. 定义颜色 (使用您之前的高颜值配色，或者自动生成)
    # 如果之前定义了 my_colors 字典，可以这样提取：color_list = [my_colors[ct] for ct in df_plot.columns]
    # 这里为了演示，我使用一个高颜值的自动色盘 'tab20'
    # my_cmap = plt.get_cmap('tab20')
    color_list = [colors[ct] for ct in df_plot.columns]
    # 4. 绘图
    # kind='bar' 是柱状图，stacked=True 是堆叠
    ax = df_plot.plot(kind='bar',
                      stacked=True,
                      figsize=figsize,  # 图片大小 (宽, 高)
                      color=color_list,  # 颜色方案，也可以换成 'Set2', 'Spectral' 等
                      grid=False,
                      width=0.8)  # 柱子的宽度

    # 5. 美化图表
    plt.title("Cell Type Fraction by Group", fontsize=14)
    plt.xlabel(groupby, fontsize=12)
    plt.ylabel("Fraction of Cells", fontsize=12)

    # 把图例移到外面，防止遮挡
    plt.legend(title='Cell Type', bbox_to_anchor=(1.05, 1), loc='upper left', frameon=False)

    # 调整 X 轴标签角度（横着写还是斜着写）
    plt.xticks(rotation=90)

    # 去掉顶部和右侧的边框，更美观
    sns.despine()

    # 自动调整布局防遮挡
    plt.tight_layout()

    # 保存
    # plt.savefig("cell_proportion_stacked_bar.pdf")
    return plt
    plt.show()

