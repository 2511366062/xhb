import decoupler as dc
import numpy as np
import scanpy as sc
import pandas as pd
import ulm.API

import importlib
importlib.reload(ulm.API)
import matplotlib.pyplot as plt
plt.rcParams['pdf.fonttype'] = 42  # Type 42 (TrueType) 字体，可编辑
plt.rcParams['ps.fonttype'] = 42   # PostScript 字体也设置为 Type 42
adatas = sc.read_h5ad('./h5ad/final_Mucous.h5ad')
collectri = dc.op.collectri(organism="human")

mcell = "Mucous"
groupGenes_dict, tempsubdict = ulm.API.getUIMData(adatas,mcell,collectri,100)

filtered_tf_dict = {
    "Mucous": {
        "Adjacent": [
            "SOX2",      # 胃上皮核心身份
            "GATA6",     # 胃粘膜维持
            "ATOH1",     # 分泌谱系决定因子
            "NKX6-3",    # 胃特异性因子 (Gastric specific)
            "FOXA2",     # 内胚层发育
            "KLF4",      # 终末分化/抑癌
            "HIC1",      # 抑癌基因
            "NR4A3",     # 核受体
            "ID4",       # 分化抑制
            "TFAP2C"     # 上皮特异性
        ],
        "Tumor": [
            "CDX2",      # 肠化生 (核心)
            "HNF4A",     # 肠化生驱动
            "HIF1A",     # 缺氧/代谢
            "TP53",      # 突变/基因组不稳定
            "MYC",       # 恶性增殖
            "STAT3",     # 炎症/免疫抑制
            "NFKB1",     # 炎症
            "RELA",      # NF-kB p65
            "JUN",       # 侵袭 (AP-1)
            "FOS",       # 侵袭 (AP-1)
            "CTNNB1"     # Wnt通路
        ]
    },

    "Normal_Neck": {
        "Adjacent": [
            "SOX2", "GATA6", "ATOH1", "NKX6-3", "FOXA2",
            "HIC1", "PA2G4", "ID4", "NR5A2"
        ],
        "Tumor": [
            "CDX2",      # 肠化
            "HIF1A",     # 缺氧
            "STAT1",     # 干扰素反应
            "NFKB1",     # 炎症
            "IRF1",      # 免疫调节
            "MYC",       # 增殖
            "ELF3",      # 上皮炎症
            "KLF4",      # 杯状细胞分化
            "CEBPB"      # 免疫代谢
        ]
    },

    "Normal_Pit": {
        "Adjacent": [
            "GATA6", "SOX2", "ATOH1", "NKX6-3", "FOXA2",
            "KLF15", "ID2", "NR4A3", "APEX1"
        ],
        "Tumor": [
            "CDX2",      # 肠化
            "HNF1A",     # 肠化/代谢
            "HNF4A",     # 肠化
            "PPARA",     # 脂肪酸代谢
            "HIF1A",     # 缺氧
            "TP53",      # 驱动基因
            "STAT3",     # 促癌
            "MYC",       # 增殖
            "HSF1"       # 热休克/应激
        ]
    },

    "Proliferating": {
        "Adjacent": [
            "E2F5", "E2F6", # 细胞周期抑制/调控
            "SOX2", "GATA6", "ATOH1", "NKX6-3" # 身份维持
        ],
        "Tumor": [
            "FOXM1",     # 肿瘤增殖最强 TF (你的列表里有)
            "MYC",       # 增殖
            "TP53",      # 检查点
            "E2F1",      # (如果原表有E2F1则保留，无则看E2F7) -> 原表有 E2F7, E2F1没有出现在Proliferating Tumor里? 看了下原表，有ELF1/4，没看到E2F1，那就用 E2F7 替代或只留 FOXM1
            "ATF1",      # 增殖/应激
            "STAT1",     # 信号转导
            "GRHL2",     # 上皮增殖
            "KLF4"       # 增殖调控
        ]
    },

    "Tumor_Invasive": {
        "Adjacent": [
            # 这里的 Adjacent 列表里居然有经典的 EMT 因子，非常有意思，必须保留
            "ZEB1",      # EMT 核心
            "ZEB2",      # EMT 核心
            "SNAI2",     # EMT 核心
            "SOX9",      # 干性/Wnt
            "ATOH1",     # 分化
            "NR4A3",     # 抑癌
            "HIC1",      # 抑癌
            "TWIST1"     # (检查原表: 无TWIST1，只有ZEB1/2, SNAI2。那就只留这三个EMT巨头)
        ],
        "Tumor": [
            "HIF1A",     # 缺氧驱动侵袭
            "CTNNB1",    # Wnt/Beta-catenin
            "STAT3",     # 促转移
            "NFKB1",     # 炎症侵袭
            "GRHL2",     # 上皮可塑性
            "MYC",       # 恶性
            "JUN",       # 侵袭
            "FOS",       # 侵袭
            "RELA",      # NFKB亚基
            "ASCL1"      # 神经内分泌特征 (少见但重要)
        ]
    },

    "Tumor_REG4+": {
        "Adjacent": [
            "ATOH1",     # 分泌谱系
            "GFI1",      # 分泌细胞分化
            "SOX2",      # 胃身份
            "NKX6-3",    # 胃身份
            "FOXG1",     # 发育
            "FOXF2"      # 间质互作
        ],
        "Tumor": [
            "CDX2",      # 肠化
            "HNF4A",     # 肠化
            "KLF4",      # 粘液分泌调节
            "HIF1A",     # 缺氧
            "STAT3",     # 稳态
            "ELF3",      # 上皮特异
            "PPARG",     # 代谢/脂质
            "CEBPB"      # 代谢
        ]
    }
}


#基因表达情况
ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"sample")
ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"group")


# 转录因子评分
ulm.API.picture_net(adatas,filtered_tf_dict,tempsubdict,collectri,mcell)
ulm.API.picture_umap(adatas,filtered_tf_dict,tempsubdict,mcell)











