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
adatas = sc.read_h5ad('./h5ad/mic.h5ad')
collectri = dc.op.collectri(organism="human")

mcell = "Microglia"
groupGenes_dict, tempsubdict = ulm.API.getUIMData(adatas,mcell,collectri,100)


#课题1
filtered_tf_dict  = {
    'Antigen_Presenting_DAM': {
        # 抗原呈递群在AD中表现出极度的钙调神经磷酸酶激活(NFATC1/4)，且抗原呈递相关的干扰素调节网络(IRF4)出现异常
        'AD': ['REST', 'NFATC1', 'NFATC4', 'IRF4'],
        # 维持正常抗原呈递与免疫温和通讯
        'HA': ['RELA', 'JUN', 'NFKB1', 'REL', 'STAT1', 'CEBPB', 'ATF2', 'FOSL2', 'STAT3', 'JUND']
    },
    'BAMs': {
        # 脑膜/边界巨噬细胞在AD中遭受严重的干扰素(IRF4/9)和系统性炎症应激
        'AD': ['REST', 'NFATC1', 'CEBPD', 'IRF9', 'IRF4', 'NFATC2'],
        'HA': ['RELA', 'NFKB1', 'JUN', 'FOS', 'IRF6', 'ATF3', 'IRF5', 'STAT3', 'STAT1']
    },
    'Homeostatic_Mic': {
        # 稳态小胶质细胞在AD中被强行拖入由干扰素(IRF4/8)和钙超载(NFATC1)主导的毒性网络
        'AD': ['NFATC1', 'REST', 'IRF4', 'IRF8'],
        # 经典的生理状态守护者
        'HA': ['RELA', 'FOSL2', 'NFKB1', 'REL', 'JUN', 'IRF5', 'JUND', 'CEBPA', 'FOS']
    },
    'Inflammatory_SPP1_DAM': {
        # SPP1+ 促炎/损伤相关小胶质细胞群，爆发出强烈的促炎因子级联风暴(NFKB2, IRF6/9)
        'AD': ['REST', 'NFATC1', 'NFKB2', 'IRF6', 'IRF9'],
        'HA': ['JUN', 'RELA', 'NFKB1', 'ATF2', 'REL', 'FOSL1', 'ATF4', 'STAT6', 'CEBPB', 'NFATC2']
    },
    'Microglia': {
        # 泛小胶质细胞群毒性化铁证：IRF8是促成小胶质细胞剧烈表型转变（向神经毒性发展）的顶级主脑
        'AD': ['REST', 'NFATC1', 'IRF4', 'IRF8', 'NFATC4'],
        'HA': ['RELA', 'JUN', 'NFKB1', 'REL', 'FOSL2', 'STAT1', 'CEBPB', 'SPI1', 'FOS', 'JUNB']
    },
    'Myelin_Phag_Mic': {
        # 吞噬群被促炎的JAK/STAT通路(STAT5A/B)强行驱动进行过度/病理性的髓鞘和突触吞噬
        'AD': ['STAT5B', 'NFATC1', 'STAT5A', 'NFKB2'],
        # 正常的碎片清理依赖温和的转录调控(SPI1即PU.1)
        'HA': ['FOSL2', 'FOSB', 'SPI1', 'FOSL1', 'IRF6']
    },
    'Stressed_Mic': {
        # 极度应激亚群，SPIB介导了强烈的毒性免疫反应，IRF8驱动凋亡或衰老重塑
        'AD': ['REST', 'IRF4', 'IRF8', 'SPIB', 'NFATC1', 'IRF1'],
        'HA': ['NFKB1', 'RELA', 'JUN', 'FOSL2', 'CEBPG', 'FOSL1']
    },
    'Proliferating_Mic':{
        'AD':[],
        'HA':[]
    },
    'T_cells': {
        'AD': [],
        'HA': []
    },
}

#课题2
filtered_tf_dict  = {
    'Antigen_Presenting_DAM': {
        # AD中出现了极强的饥饿/代谢毒性印记(TFE3，驱动自噬和溶酶体生成)，以及低效的缺氧应激(HIF3A)
        'AD': ['HIF3A', 'TFE3', 'NFE2L3', 'FOXD1', 'FOXO4', 'FOXF2', 'MLXIPL', 'NFE2L1', 'FOXO3', 'FOXP1'],
        # 健康的糖酵解引擎(HIF1A)，脂质调控(SREBF1/2)和节律代谢(CLOCK)
        'HA': ['CREB1', 'BMAL1', 'CREB3', 'SREBF2', 'HIF1A', 'CLOCK', 'SREBF1', 'FOXM1', 'PPARA', 'FOXD3']
    },
    'BAMs': {
        # 氧化应激响应(NFE2L3)
        'AD': ['FOXF2', 'FOXG1', 'FOXO4', 'FOXF1', 'FOXA3', 'NFE2L3', 'FOXC1'],
        'HA': ['CREB1', 'CREB3', 'BMAL1', 'HIF1A', 'PPARD', 'SREBF2', 'CLOCK', 'FOXP2', 'FOXJ1', 'SREBF1']
    },
    'Homeostatic_Mic': {
        # 稳态群被迫进入由TFE3主导的自噬网络和HIF3A主导的病态缺氧反应
        'AD': ['NFE2L3', 'TFE3', 'HIF3A', 'CLOCK', 'FOXP1', 'FOXO3', 'FOXG1', 'FOXF2', 'FOXD1'],
        'HA': ['SREBF2', 'BMAL1', 'SREBF1', 'FOXH1', 'FOXQ1', 'FOXA1', 'FOXJ1', 'MLXIP', 'CREB3', 'FOXA2']
    },
    'Inflammatory_SPP1_DAM': {
        # 促炎耗能极大，AD组激活了用于调控极其恶劣环境下的自噬(TFE3)和糖脂重塑转录(MLXIPL/ChREBP)
        'AD': ['TFE3', 'FOXP1', 'MLXIPL', 'FOXO4', 'FOXF2', 'CLOCK', 'FOXD1'],
        # 完美的糖/脂双引擎配置 (MYC/HIF1A + SREBF1 + PPARG/A)
        'HA': ['FOXA2', 'BMAL1', 'CREB1', 'SREBF1', 'MYC', 'SREBF2', 'FOXH1', 'CREB3', 'PPARG', 'PPARA']
    },
    'Microglia': {
        # 全局小胶质细胞群代谢塌方铁证：HIF3A替换了HIF1A，TFE3介导全局自噬，FOXO3介导强烈的氧化应激(ROS)重排
        'AD': ['NFE2L3', 'TFE3', 'HIF3A', 'FOXF2', 'FOXP1', 'FOXO3', 'FOXG1', 'FOXD1', 'FOXC1', 'FOXO4'],
        'HA': ['BMAL1', 'CREB1', 'CREB3', 'FOXM1', 'SREBF2', 'SREBF1', 'HIF1A', 'MYC', 'FOXA2', 'FOXH1']
    },
    'Myelin_Phag_Mic': {
        # 吞噬髓鞘需要极高的代谢支撑，AD中只能靠自噬(TFE3)和缺氧代偿(HIF3A)续命
        'AD': ['FOXP1', 'NFE2L3', 'TFE3', 'FOXF2', 'HIF3A', 'FOXC1', 'FOXN1'],
        # 健康的巨噬作用由MYC高能量底物和溶酶体/自噬总开关(TFEB)优雅维持
        'HA': ['MYC', 'FOXL2', 'SREBF1', 'TFEB', 'PPARGC1A', 'FOXM1']
    },
    'Stressed_Mic': {
        # 【致死性的应激靶点聚集】TFE3感应极度饥饿，HIF3A感应极度缺氧，NFE2L3对抗濒死的氧化应激
        'AD': ['FOXF2', 'TFE3', 'HIF3A', 'NFE2L3', 'FOXP1', 'CLOCK', 'FOXQ1', 'FOXN1'],
        # 正常的代谢周期维持
        'HA': ['MYC', 'FOXM1', 'SREBF1', 'FOXJ1', 'FOXA2', 'FOXH1', 'CREB1', 'PPARD', 'FOXL2', 'FOXA1']
    },
    'Proliferating_Mic': {
        'AD': [],
        'HA': []
    },
    'T_cells': {
        'AD': [],
        'HA': []
    },
}



#基因表达情况
#ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"sample")
ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"group")


# 转录因子评分
ulm.API.picture_net(adatas,filtered_tf_dict,tempsubdict,collectri,mcell)
ulm.API.picture_umap(adatas,filtered_tf_dict,tempsubdict,mcell)











