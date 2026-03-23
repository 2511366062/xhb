from enum import unique

import scanpy as sc
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import numpy as np
#import pooch
from scipy.sparse import csr_matrix
from scipy.io import mmwrite
from pathlib import Path
import anndata
import copy
from scipy.io import mmread
from scipy.sparse import csr_matrix
import glob
import re
import importlib
print("scanpy version:", sc.__version__)
print("numpy version:", np.__version__)
import matplotlib.pyplot as plt


os.chdir('d:\\lxk\\project\\xuhuaibao_IDO')
os.getcwd()
import API.nobaby
API.nobaby.setGrid(True)
os.getcwd()


from gseapy import Msigdb
import gseapy as gp

import sys
import os
sys.path.append(f'{os.getcwd()}\\API')
import API.AUcell as aucell
import API.GeneSets
importlib.reload(aucell)

cellFillName = "all"
adatas = sc.read_h5ad('./h5ad/all.h5ad')

np.unique(adatas.obs['celltype'])

from gseapy import Msigdb
import gseapy as gp
msig = Msigdb()
msig.list_dbver()
msig.list_category(dbver="2025.1.Hs")
hallmarks = msig.get_gmt(category='h.all', dbver="2025.1.Hs")
hallmarks.keys()

 # 针对小鼠海马体 AD 神经炎症研究精选的 Hallmark 通路
filters  = list(hallmarks.keys())




pathways_df =API.GeneSets.getGeneSetsDataFrame(category='h.all', dbver="2025.1.Hs",filters = hallmarks.keys() )

import decoupler as dc
dc.mt.aucell(adatas, pathways_df, tmin=3,layer = 'normalize')
for gs in filters:
    adatas.obs[gs] = adatas.obsm['score_aucell'][gs]


import API.nobaby
API.nobaby.setGrid(True)

#aucell.picture_umap(adatas,varName=filters,cellFillName=cellFillName,groupby="sample")
aucell.picture_umap(adatas,varName=filters,cellFillName=cellFillName,groupby="group")


aucell.picture_violin(adatas,filters,cellFillName,groupby="sample")
aucell.picture_violin(adatas,filters,cellFillName,groupby="group")

aucell.picture_stacked_violin(adatas,filters,cellFillName,groupby="sample")
aucell.picture_stacked_violin(adatas,filters,cellFillName,groupby="group")

aucell.picture_dotplot(adatas,filters,cellFillName,groupby="sample")
aucell.picture_dotplot(adatas,filters,cellFillName,groupby="group")

aucell.picture_matrixplot(adatas,filters,cellFillName,groupby="sample")
aucell.picture_matrixplot(adatas,filters,cellFillName,groupby="group")

aucell.picture_heatmap(adatas,filters,cellFillName,groupby="sample")
aucell.picture_heatmap(adatas,filters,cellFillName,groupby="group")
## 小提琴图



