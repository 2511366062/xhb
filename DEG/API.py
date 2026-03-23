

def getDEGdatas(adata,cell,ctrlName,groupsName,groups,pct = 0.4,log2FC = 0.6,pval = 0.05):

    '''

    :param adata: 细胞亚群adata数据结构
    :param cell: 当前细胞名称
    :param ctrlName: 对照组
    :param pct:
    :param log2FC:
    :param pval:
    :return: 结果字典
    '''

    import numpy as np
    import scanpy as sc
    print('didi')
    cellnames = [cell] + np.unique(adata.obs['celltype']).tolist()

    upGenes_dict = dict()
    downGenes_dict = dict()
    genesDf_dict = dict()
    tempsubList = dict()

    for cellname in cellnames:
        if cellname == cell:
            temp_sub = adata
        else:
            temp_sub = adata[adata.obs.celltype == cellname]


        sc.tl.rank_genes_groups(temp_sub, groupby="group",
                                reference=ctrlName,#参考组
                                layer='normalize',
                                groupsName=groupsName,
                                groups = groups,
                                method="wilcoxon",pts=True)

        from scanpy.get import rank_genes_groups_df


        # 把所有 cluster 的结果合并到一个表
        df_up = rank_genes_groups_df(temp_sub, None,pval_cutoff=pval,log2fc_min=log2FC)
        df_down = rank_genes_groups_df(temp_sub, None,pval_cutoff=pval,log2fc_max= -log2FC)
        df_genes = rank_genes_groups_df(temp_sub, None,pval_cutoff = 0.99)
        print('didi2')
        df_genes["neg_log10"] = -np.log10(df_genes["pvals_adj"])
        df_genes["tag"] = np.where(df_genes["logfoldchanges"] > log2FC, "up",
                             np.where(df_genes["logfoldchanges"] < -log2FC, "down", "no"))

        df_up = df_up[df_up['pct_nz_group'] > pct]
        df_down = df_down[df_down['pct_nz_group'] > pct]

        upGenes = df_up['names'].tolist()
        downGenes = df_down['names'].tolist()

        genesDf_dict[cellname] = df_genes
        upGenes_dict[cellname] = upGenes.copy()
        downGenes_dict[cellname] = downGenes.copy()
        tempsubList[cellname] = temp_sub.copy()

    return {"upGenes_dict": upGenes_dict,
            "downGenes_dict": downGenes_dict,
            "tempsubList": tempsubList,
            "genesDf_dict": genesDf_dict,
            "cellnames": cellnames}


#def doPDF():

import scanpy as sc
import os

def picture_violin(adata,cellFillName,groupby,GeneDict,upOrdown):
    sc.settings.figdir = f"./fig/{cellFillName}/DEG/{upOrdown}/violin/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    celltypes = adata.obs['celltype'].unique().tolist()+[cellFillName]
    for celltype in celltypes:
        varnames = GeneDict[celltype]
        if len(varnames) == 0:
            continue
        temp = adata
        if celltype != cellFillName:
            temp = adata[adata.obs['celltype'] == celltype, :].copy()

        sc.pl.violin(temp,
                     keys=varnames,
                     groupby=groupby,
                     jitter=0,
                     size=2,
                     log=False,
                     cut=0,

                     save=f'_{celltype}.pdf',
                     rotation=45)






def picture_stacked_violin(adata,GeneDict,cellFillName,groupby,dir):
    sc.settings.figdir = f"./fig/{cellFillName}/DEG/{dir}/stacked_violin/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    celltypes = adata.obs['celltype'].unique().tolist()+[cellFillName]
    for celltype in celltypes:
        varnames = GeneDict[celltype]
        if len(varnames) == 0:
            continue
        temp = adata
        if celltype != cellFillName:
            temp = adata[adata.obs['celltype']  == celltype, :].copy()

        sc.pl.stacked_violin(temp,
                             varnames,
                             groupby=groupby,
                             cmap="summer",
                             dendrogram=False,
                             standard_scale="var",
                             save=f'_{celltype}.pdf')  # 调整画布大小为 10x6 英寸


def picture_dotplot(adata,GeneDict,cellFillName,groupby,dir):
    sc.settings.figdir = f"./fig/{cellFillName}/DEG/{dir}/dotplot/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    celltypes = adata.obs['celltype'].unique().tolist()+[cellFillName]
    for celltype in celltypes:
        varnames = GeneDict[celltype]
        if len(varnames) == 0:
            continue
        temp = adata
        if celltype != cellFillName:

            temp = adata[adata.obs['celltype']  == celltype, :].copy()
        sc.pl.dotplot(temp,
                        varnames,
                        groupby=groupby,
                        cmap="summer",
                        standard_scale="var",
                        dendrogram=False,
                        save=f'_{celltype}.pdf')  # 调整画布大小为 10x6 英寸


def picture_matrixplot(adata, GeneDict, cellFillName, groupby,dir):
    sc.settings.figdir = f"./fig/{cellFillName}/DEG/{dir}/matrixplot/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    celltypes = adata.obs['celltype'].unique().tolist()+[cellFillName]
    for celltype in celltypes:
        varnames = GeneDict[celltype]
        if len(varnames) == 0:
            continue
        temp = adata
        if celltype != cellFillName:
            temp = adata[adata.obs['celltype']  == celltype, :].copy()
        sc.pl.matrixplot(temp,
                      varnames,
                      groupby=groupby,
                      cmap="summer",
                      standard_scale="var",
                      dendrogram=False,
                      save=f'_{celltype}.pdf')  # 调整画布大小为 10x6 英寸


def picture_heatmap(adata, GeneDict, cellFillName, groupby,dir):
    sc.settings.figdir = f"./fig/{cellFillName}/DEG/{dir}/heatmap/{groupby}"  # 可改自己的目录
    os.makedirs(sc.settings.figdir, exist_ok=True)
    celltypes = adata.obs['celltype'].unique().tolist()+[cellFillName]
    for celltype in celltypes:
        varnames = GeneDict[celltype]

        if len(varnames) == 0:
            continue
        temp = adata
        if celltype != cellFillName:
            temp = adata[adata.obs['celltype']  == celltype, :].copy()
        sc.pl.heatmap(temp,
                      varnames,
                      groupby=groupby,
                      cmap="summer",
                      dendrogram=False,
                      standard_scale="var",
                      save=f'_{celltype}.pdf')  # 调整画布大小为 10x6 英寸


