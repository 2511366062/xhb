def setGrid(isNeed):
    import matplotlib as mpl, seaborn as sns
    import scanpy as sc
    import matplotlib.pyplot as plt

    plt.style.use('default')  # 取消自定义样式
    plt.rcParams['pdf.fonttype'] = 42  # Type 42 (TrueType) 字体，可编辑
    plt.rcParams['ps.fonttype'] = 42  # PostScript 字体也设置为 Type 42
    sc.settings.set_figure_params(dpi=300, dpi_save=600)
    if not isNeed:
        sns.set_theme(style="white", rc={"axes.grid": False})


