
import decoupler as dc
import numpy as np
import scanpy as sc
import pandas as pd
from exceptiongroup import catch


def getUIMData(adata,cell,collectri,n_markers):
    cellnames = [cell] + np.unique(adata.obs['celltype']).tolist()
    groupGenes_dict = dict()
    tempsubdict = dict()
    for cellname in cellnames:
        if cellname == cell:
            temp_sub = adata
        else:
            temp_sub = adata[adata.obs.celltype == cellname]

        dc.mt.ulm(data=temp_sub, net=collectri)


        score = dc.pp.get_obsm(adata=temp_sub, key="score_ulm")

        df = dc.tl.rankby_group(adata=score, groupby="group", reference="rest", method="t-test_overestim_var")
        df = df[df["stat"] > 0]

        n_markers = n_markers
        source_markers = (
            df.groupby("group")
            .head(n_markers)
            .drop_duplicates("name")
            .groupby("group")["name"]
            .apply(lambda x: list(x))
            .to_dict()
        )

        groupGenes_dict[cellname] = source_markers.copy()
        tempsubdict[cellname] = score.copy()

    return groupGenes_dict, tempsubdict




def picture_net(adatas,groupGenes_dict,tempsubdict,collectri,mcell):
    cellnames = [mcell] + np.unique(adatas.obs['celltype']).tolist()
    groups = np.unique(adatas.obs['group']).tolist()
    for group in groups:
        for cellname in cellnames:
            score = tempsubdict[cellname]
            #上调下调的都画
            merged_list = [item for sublist in groupGenes_dict[cellname].values() for item in sublist]
            if cellname == mcell:
                gex_bcells = adatas[adatas.obs['group'] == group].to_df().mean(0).to_frame().T
                score_bcells = score[score.obs["group"] == group].to_df().mean(0).to_frame().T
            else:
                gex_bcells = adatas[(adatas.obs['group'] == group) &
                                  (adatas.obs['celltype'] == cellname)].to_df().mean(0).to_frame().T
                score_bcells = score[score.obs["group"] == group].to_df().mean(0).to_frame().T

            for tf in merged_list:
                sc.settings.figdir = f"./fig/{mcell}/TF/net/{group}/{cellname}"  # 可改自己的目录
                os.makedirs(sc.settings.figdir, exist_ok=True)

                dc.pl.network(
                    data=gex_bcells,
                    score=score_bcells,
                    net=collectri,
                    sources=tf,
                    targets=25,
                    size_node=20,  # 节点大小
                    figsize=(8, 8),
                    s_cmap="Reds",
                    size_label=1,  # 标签大小
                    # c_pos_w='#FFAFCC',#促进颜色
                    # c_neg_w='A2D2FF',#抑制颜色
                    save=f'{sc.settings.figdir}/_{tf}.pdf'
                )

import os

def picture_umap(adatas,groupGenes_dict,tempsubdict,mcell):
    cellnames = [mcell] + np.unique(adatas.obs['celltype']).tolist()
    groups = np.unique(adatas.obs['group']).tolist()
    for group in groups:
        for cellname in cellnames:
            score = tempsubdict[cellname]
            #上调下调的都画
            merged_list = [item for sublist in groupGenes_dict[cellname].values() for item in sublist]

            score_bcells = score[score.obs["group"] == group]

            for tf in merged_list:
                try:
                    sc.settings.figdir = f"./fig/{mcell}/TF/umap/{group}/{cellname}"  # 可改自己的目录
                    os.makedirs(sc.settings.figdir, exist_ok=True)

                    score_bcells.obs[f'ulm_{tf}'] = score_bcells.obsm['score_ulm'][tf]
                    sc.pl.umap(score_bcells, color=f'ulm_{tf}',
                               cmap="PiYG",
                               vmin=0,
                               vmax=3,
                               save=f'_{tf}.pdf',
                               title=tf)
                except Exception as e:
                    print(e)


                sc.settings.figdir = f"./fig/{mcell}/TF/umap/{group}/{cellname}"  # 可改自己的目录
                os.makedirs(sc.settings.figdir, exist_ok=True)

                score_bcells.obs[f'ulm_{tf}'] = score_bcells.obsm['score_ulm'][tf]
                sc.pl.umap(score_bcells, color=f'ulm_{tf}',
                           cmap="PiYG",
                           vmin=0,
                           vmax = 3,
                           save=f'_{tf}.pdf',
                           title=tf)


import nobaby

def picture_matrixplot(groupGenes_dict,tempsubdict,mcell,group):
    from matplotlib.colors import LinearSegmentedColormap
    colors = ["#80CA86FF",'#FDFDFDFF', "#E33F8E"]
    marker_cmap = LinearSegmentedColormap.from_list("my_gradient", colors)
    for key in groupGenes_dict.keys():
        groupGenes = groupGenes_dict[key]
        temp = tempsubdict[key]
        break_tag = False
        for item in groupGenes:
            if len(item) == 0:
                break_tag = True
        if break_tag:continue
        sc.settings.figdir = f"./fig/{mcell}/TF/matrixplot/{group}"  # 可改自己的目录
        os.makedirs(sc.settings.figdir, exist_ok=True)

        nobaby.setGrid(True)
        try:
            sc.pl.matrixplot(
                adata=temp,
                var_names=groupGenes,
                groupby=group,
                dendrogram=False,
                standard_scale="var",
                colorbar_title="Z-scaled scores",
                cmap=marker_cmap,
                save=f'_heatmap_{key}.pdf'
            )

        except Exception as e:
            print('error')


