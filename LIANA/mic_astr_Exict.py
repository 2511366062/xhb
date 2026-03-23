
import liana as li

from enum import unique

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import numpy as np
# import pooch
from scipy.sparse import csr_matrix
from scipy.io import mmwrite
from pathlib import Path
import anndata
import copy
from scipy.io import mmread
from scipy.sparse import csr_matrix
import glob
import re
import nobaby

nobaby.setGrid(False)
li.mt.show_methods()


'''
from liana.mt import rank_aggregate

?rank_aggregate.__call__
rank_aggregate.describe()
'''







from liana.method import singlecellsignalr, connectome, cellphonedb, natmi, logfc, cellchat, geometric_mean

temp = sc.read_h5ad('./h5ad/all.h5ad')

adata_mic = sc.read_h5ad('./h5ad/mic.h5ad')
adata_Astrocytes = sc.read_h5ad('./h5ad/Astrocytes.h5ad')
adata_Endo = temp[temp.obs['celltype'] == 'Endothelial'].copy()
adata_Excit = sc.read_h5ad('./h5ad/excit.h5ad')

adatas = anndata.concat([adata_mic,adata_Astrocytes,adata_Excit,adata_Endo], join='outer', fill_value=0)
adatas.obs['celltype'].value_counts()

#课题1
sender_genes = [
    # ---------------------------------------------------------
    # 🔺 变强的代谢/应激通讯 (AD 中异常暴露或分泌的求救/代偿信号)
    # ---------------------------------------------------------
    'SLC16A9',   # (Astro 上调) 单羧酸转运蛋白(MCT)。HIF1A崩溃后，星形胶质试图通过上调它来进行代偿性的乳酸/酮体外排通讯。
    'ABCA1',     # (Astro 上调) 胆固醇/脂质外排泵。微环境脂质代谢崩溃，它被大量部署到膜表面试图向小胶质/内皮发送脂质代谢包裹(HDL)。
    'HSP90AA1',  # (Mic 上调) 极其致命的热休克报警信号，因极度ATP枯竭被分泌出细胞外。
    'PDGFC',     # (Mic 上调) 试图呼叫内皮细胞进行血管缺氧代偿的分泌因子。
    'SLC38A1',   # (Astro 上调) 氨基酸能量底物(谷氨酰胺)转运受体，代谢重塑的跨膜标志。
    'SLC39A11',  # (Astro 上调) 细胞膜上的金属离子转运通道，应对线粒体氧化应激。
    'SLC24A4',   # (Astro 上调) 钙/钾交换体，能量(ATP)耗竭后维持膜电位的最后挣扎。

    # ---------------------------------------------------------
    # 🔻 变弱的营养/血管稳态通讯 (AD 中因供能不足而断裂的健康连结)
    # ---------------------------------------------------------
    'PTGDS',     # (Astro & Mic 共同下调！) 前列腺素D2合成酶。它分泌入微环境，是维持血管舒张和全脑代谢节律的核心信号。它的双重断裂是血管网络塌方的铁证。
    'AQP4',      # (Astro 下调) 神级靶点！水通道蛋白4。它是胶质淋巴系统(清洗乳酸和代谢废物)的核心物理大门。下调意味着代谢废物彻底淤积在微环境中！
    'ATP1A2',    # (Astro 下调) 钠钾泵！消耗大脑绝大部分ATP，它的下调代表星形胶质细胞无法再向微环境输出葡萄糖/乳酸所需的离子梯度信号。
    'SLC4A4',    # (Astro 下调) 碳酸氢钠共转运体。控制微环境pH值，乳酸转运系统因它下调导致酸碱失衡而瘫痪。
    'SLCO1C1',   # (Astro 下调) 关键的甲状腺激素/代谢物跨膜转运受体，大脑整体代谢调节天线被折断。
    'SPP1',      # (Mic 下调) 缺氧诱导的微环境修复分泌因子，修复通讯彻底中断。
    'PSAP',      # (Mic 下调) 鞘脂激活蛋白，向微环境发送脂质循环信号的中断。
    'TMSB4X'     # (Mic 下调) 促微血管生成与代谢修复的分泌肽，血管代偿宣告失败。
]




adata_Excit.obs['celltype'].unique()


source_labels=[
    # --- 小胶质细胞 (Mic) 核心受害群体 ---
    'Stressed_Mic',    # 代谢彻底崩溃，发出 HSP90AA1 等致死性报警信号
    'Myelin_Phag_Mic', # 耗能大户停摆，PTGDS/PSAP 营养信号断供
    'BAMs',            # 血管周围缺氧感知器，微血管通讯断裂

    # --- 星形胶质细胞 (Astro) 核心受害群体 ---
    'DAA',             # 疾病相关星形胶质，脂质转运(ABCA1)和离子稳态(SLC)异常的大本营
    'Mito',            # 线粒体塌方中心，AQP4 和 ATP泵大面积下调，失去代谢清洗能力
    'Risk',            # 代谢危险群，葡萄糖/能量转运完全重塑
    'Phag'             # 虽然是星形的吞噬群，但 SLC4A4 (pH失衡) 的下调让乳酸转运直接报废
]

target_labels = [
    'Endothelial'
]


for groupName in adatas.obs['group'].unique().tolist():


    need_group = adatas[adatas.obs['group'] == groupName].copy()
    # run cellphonedb
    cellphonedb(need_group,
                groupby='celltype',
                # NOTE by default the resource uses HUMAN gene symbols
                resource_name='consensus',
                expr_prop=0.1,
                layer='normalize',
                use_raw=False,
                verbose=True, key_added='cpdb_res')
    df_res = need_group.uns['cpdb_res'].copy()


    '''
    li.mt.rank_aggregate(tumor,
                         groupby='celltype',
                         resource_name='consensus',
                         expr_prop=0.1,
                         layer='normalize',
                         use_raw=False,
                         verbose=True)
    '''


    #设置路径
    os.getcwd()
    os.chdir('D:\\lxk\\project\\xuhuaibao_IDO')


    filedir = f'./fig/cellphone/{groupName}/'
    os.makedirs(filedir, exist_ok=True)
    for sender_gene in sender_genes:

        try:
            p = li.pl.dotplot(adata=need_group,
                              colour='lr_means',
                              size='cellphone_pvals',
                              inverse_size=True,  # we inverse sign since we want small p-values to have large sizes
                              source_labels=source_labels,
                              target_labels=target_labels,
                              ligand_complex=sender_gene,
                              cmap='winter',
                              # finally, since cpdbv2 suggests using a filter to FPs
                              # we filter the pvals column to <= 0.05
                              filter_fun=lambda x: (x['cellphone_pvals'] <= 0.05),
                              uns_key='cpdb_res',  # uns_key to use, default is 'liana_res'

                              )

            p.save(f'{filedir}dotplot_{sender_gene}.pdf',width=15,height = 10,dpi = 600)



            my_plot = li.pl.tileplot(adata=need_group,
                                     # NOTE: fill & label need to exist for both
                                     # ligand_ and receptor_ columns
                                     fill='means',
                                     label='props',
                                     label_fun=lambda x: f'{x:.2f}',
                                     cmap='winter',
                                     orderby='cellphone_pvals',
                                     orderby_ascending=True,
                                     source_labels=source_labels,
                                     target_labels=target_labels,
                                     uns_key='cpdb_res',  # NOTE: default is 'liana_res'
                                     source_title='Ligand',
                                     target_title='Receptor',
                                     ligand_complex=sender_gene,
                                     filter_fun=lambda x: (x['cellphone_pvals'] <= 0.05),

                                     # figure_size=(12, 7),

                                     )
            my_plot.show()
            my_plot.save(f'{filedir}tileplot_{sender_gene}.pdf',width=15,height = 10,dpi = 600)

        except Exception as e:
            # 如果出错，打印错误信息（可选），然后跳过
            print(f"跳过异常数据 :{sender_gene}\n {e}")
            continue

