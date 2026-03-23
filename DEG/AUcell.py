import DEG.GeneSets as GeneSets
import decoupler as dc
import scanpy as sc
import os
def goAucell(adata,category,dbver,filters = ''):
    df = GeneSets.getGeneSetsDataFrame(category,dbver,filters = filters)
    print("goAucell")
    print(df)
    dc.mt.aucell(adata, df, tmin=3, layer='normalize')
    for gs in filters:
        adata.obs[gs] = adata.obsm['score_aucell'][gs]

    return adata

def picture_umap(adata,varName,cellFillName,groupby,filenames):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/umap/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    groubyNames = adata.obs[groupby].unique().tolist()
    for group in groubyNames:
        sc.pl.umap(
            adata[adata.obs[groupby] == group, :],
            color=varName,
            cmap="winter",  # 自己喜欢的 colormap
            vmin=0,  # 也可不设；或设为分位数：vmin='p1', vmax='p99'
            vmax='p99',
            ncols=3,
            frameon=True,#方框
            save=f'{group}.pdf'
        )


def picture_violin(adata,varName,cellFillName,groupby,filenames ):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/{filenames}/violin/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)

    sc.pl.violin(adata,
                 keys=varName,
                 groupby=groupby,
                 jitter=0,
                 size=2,
                 log=False,
                 cut=0,
                 save='violin.pdf',
                 rotation=45)






def picture_stacked_violin(adata,varName,cellFillName,groupby,filenames):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/{filenames}/stacked_violin/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)



    sc.pl.stacked_violin(adata,
                         varName,
                         groupby=groupby,
                         cmap="RdBu_r",
                         dendrogram=False,
                         save=f'_stacked_violin.pdf')  # 调整画布大小为 10x6 英寸


def picture_dotplot(adata,varName,cellFillName,groupby,filenames):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/{filenames}/dotplot/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)


    sc.pl.dotplot(adata,
                         varName,
                         groupby=groupby,
                         cmap="RdBu_r",
                         dendrogram=False,
                         save=f'_stacked_violin.pdf')  # 调整画布大小为 10x6 英寸


def picture_matrixplot(adata, varName, cellFillName, groupby,filenames):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/{filenames}/matrixplot/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)

    sc.pl.matrixplot(adata,
                  varName,
                  groupby=groupby,
                  cmap="RdBu_r",
                  dendrogram=False,
                  save=f'_matrixplot.pdf')  # 调整画布大小为 10x6 英寸


def picture_heatmap(adata, varName, cellFillName, groupby,filenames):
    sc.settings.figdir = f"./fig/{cellFillName}/AUCell/{filenames}/heatmap/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)

    sc.pl.heatmap(adata,
                  varName,
                  groupby=groupby,
                  cmap="RdBu_r",
                  dendrogram=False,
                  save=f'_heatmap.pdf')  # 调整画布大小为 10x6 英寸





