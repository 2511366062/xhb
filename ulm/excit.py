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
adatas = sc.read_h5ad('./h5ad/excit.h5ad')
collectri = dc.op.collectri(organism="human")

mcell = "excit"
groupGenes_dict, tempsubdict = ulm.API.getUIMData(adatas,mcell,collectri,100)




# 修正版：严格基于您数据的核心转录因子字典 (Top 10 per condition)
# 剔除了不存在的 TOX, BATF, PRDM1 等

filtered_tf_dict  = {
    'CA1': {
        # AD: 强烈的干扰素与炎症风暴。SPI1(PU.1)通常在免疫细胞中表达，出现在神经元极为异常；CEBPA驱动慢性炎症
        'AD': ['REST', 'IRF2', 'IRF4', 'IRF6', 'IRF8', 'NFKB2', 'BACH2', 'BCL3', 'SPI1', 'CEBPA'],
        # HA: 维持基础细胞稳态和生理性应激响应（HSF1热休克，YY1/SP1基础转录保护）
        'HA': ['JUN', 'ATF1', 'ATF5', 'ATF6', 'CIITA', 'SP1', 'SP4', 'YY1', 'CREM', 'HSF1']
    },
    'CA2': {
        # AD: 干扰素应答核心(IRF2/3/8)；ATF4代表严重的内质网应激；HMGB2和BCL11B参与炎症染色质重塑
        'AD': ['IRF2', 'IRF3', 'IRF8', 'ATF4', 'NR4A3', 'BCL11B', 'HMGB2', 'TCF4', 'ID4', 'RUNX1'],
        # HA: 健康细胞抗炎防御(CEBPB, NFE2L2)和稳态维持(TP53, JUN, FOXL2)
        'HA': ['TP53', 'JUN', 'CEBPB', 'NFKB', 'NFE2L2', 'HSF1', 'FOXL2', 'HIF1A', 'MYC', 'EGR1']
    },
    'CA3': {
        # AD: NF-κB大爆发(NFKB1/2)；IRF8/9干扰素毒性；ZEB2/NOTCH1参与病理性神经重塑
        'AD': ['NFKB1', 'NFKB2', 'IRF8', 'IRF9', 'AHRR', 'BCL11B', 'ZEB2', 'WT1', 'NOTCH1', 'DLX3'],
        # HA: 维持生理免疫耐受。REST提供保护，IRF4/5/7处于基础防御状态
        'HA': ['REST', 'IRF4', 'IRF5', 'IRF7', 'IRF6', 'BRCA1', 'BCL3', 'BCL6', 'JUND', 'SMAD4']
    },
    'DG': {
        # AD: NFKB2/NFKBIZ极度放大炎症级联；TBX21(T-bet)是经典免疫因子，证明免疫失调已打入神经元内部
        'AD': ['NFKB2', 'NFKBIZ', 'IRF5', 'IRF6', 'REST', 'BACH2', 'BCL3', 'TBX21', 'RXRA', 'SOX2'],
        # HA: 正常状态下的基础应激防御(STAT1, ATF3, ATF5)和基因组稳定(BRCA1)
        'HA': ['STAT1', 'ATF3', 'ATF5', 'BRCA1', 'ZIC1', 'CEBPZ', 'SIN3A', 'E2F1', 'MAX', 'EZH2']
    },
    'EC': {
        # AD: 干扰素毒性(IRF1/3/6)；NFAT5介导渗透压与炎症双重应激；SMAD1/2参与纤维化和慢性损伤
        'AD': ['IRF1', 'IRF3', 'IRF6', 'NFAT5', 'CEBPA', 'CEBPG', 'SMAD1', 'SMAD2', 'BCL3', 'IKZF1'],
        # HA: 健康皮层的抗压护盾(TP53/73)；正常的信号传导(STAT1, STAT5A)
        'HA': ['TP53', 'TP73', 'JUN', 'STAT1', 'STAT5A', 'CEBPB', 'MYC', 'XBP1', 'ATF5', 'NFKB']
    },
    'Subiculum': {
        # AD: 极其恐怖的炎症网络。IRF2/4/5/7/8全面集结；NFATC1与RUNX1联合推动神经退行性病变
        'AD': ['REST', 'NFKB2', 'IRF2', 'IRF4', 'IRF5', 'IRF7', 'IRF8', 'NFATC1', 'RUNX1', 'TBX21'],
        # HA: 生理性免疫平衡，NFKB和RELA在正常生理水平下维持突触可塑性
        'HA': ['TP53', 'JUN', 'ATF3', 'STAT1', 'RELA', 'NFKB', 'CREB1', 'HSF1', 'MYC', 'ZEB1']
    },
    'excit': {
        # AD (整体): 干扰素风暴(IRF5/6/8)、NF-κB引爆(NFKB2)、凋亡调控(DAXX)与深刻的免疫反应(STAT6)
        'AD': ['IRF5', 'IRF8', 'NFKB2', 'IRF2', 'STAT6', 'IRF6', 'BACH2', 'DAXX', 'SALL1', 'TCF7'],
        # HA (整体): 健康的免疫刹车(IRF4)，坚固的基础防线(ATF3, STAT1, TP53, TP73)
        'HA': ['ATF3', 'STAT1', 'IRF4', 'MYC', 'TP53', 'TP73', 'EGR1', 'GATA3', 'CREB5', 'SMAD7']
    }
}

filtered_tf_dict  = {
    'CA1': {
        # AD: PPARGC1B(即PGC-1β)病理代偿；TFEB极度饥饿自噬；REST/BACH2/HOXA9参与神经元死亡前重塑
        'AD': ['PPARGC1B', 'TFEB', 'ATF7', 'REST', 'BACH2', 'HNF1A', 'GLI2', 'DNMT1', 'HOXA9', 'FOXQ1'],
        # HA: HIF1A(糖酵解核心,在AD中失活); MYC(能量引擎); PPARGC1A(健康线粒体); TFAM(线粒体DNA转录)
        'HA': ['HIF1A', 'MYC', 'PPARGC1A', 'NFE2L2', 'TFAM', 'NRF1', 'XBP1', 'CREM', 'HSF1', 'ATF6']
    },
    'CA2': {
        # AD: ARNT(HIF1a缺失后的徒劳代偿); MLXIPL(ChREBP，感应糖极度缺乏); ESRRA调节脂质代谢紊乱
        'AD': ['ARNT', 'MLXIPL', 'PPARGC1B', 'ESRRA', 'CREBZF', 'RUNX1', 'TCF4', 'ID4', 'CHD4', 'HMGB2'],
        # HA: 极强的健康代谢底子。HIF1A和MYC主导糖代谢，NFE2L2抗氧化，FOXO3抗衰老
        'HA': ['HIF1A', 'MYC', 'NFE2L2', 'FOXO3', 'TP53', 'EGR1', 'HSF1', 'CEBPB', 'JUN', 'TFEB']
    },
    'CA3': {
        # AD: AHRR！(IDO1分解的犬尿氨酸直接激活AHR靶点，课题铁证)；TFEB/TFE3联手推动疯狂自噬
        'AD': ['AHRR', 'MLXIPL', 'PPARGC1B', 'TFEB', 'TFE3', 'ESRRB', 'VDR', 'NKX3-1', 'HDAC3', 'NCOR1'],
        # HA: 正常脂质与能量代谢的维系(TCF7L2)以及染色质稳态保护(BRCA1)
        'HA': ['BRCA1', 'TCF7L2', 'REST', 'SMAD4', 'KLF15', 'KDM5C', 'TRIM28', 'BCL6', 'JUND', 'EZH2']
    },
    'DG': {
        # AD: RXRA脂质代谢崩溃；NFE2L3氧化应激失代偿；DOT1L和MYCN参与组蛋白与代谢恶性重塑
        'AD': ['RXRA', 'NFE2L3', 'BACH2', 'ATF7', 'RORC', 'TBX21', 'DOT1L', 'MYCN', 'KDM5B', 'KLF11'],
        # HA: 人体最强抗氧化防线NFE2L2(NRF2)；PARK7(DJ-1)神级线粒体保护因子，在AD中全部丢失
        'HA': ['NFE2L2', 'PPARGC1A', 'PARK7', 'MTF1', 'BRCA1', 'EZH2', 'MAX', 'MYBL2', 'HDAC1', 'TP73']
    },
    'EC': {
        # AD: FOXO1诱发代谢性凋亡；APEX1对大量ROS产生DNA修复反应；HDAC9/KMT2B进行表观遗传关闭
        'AD': ['FOXO1', 'PPARGC1B', 'APEX1', 'MSX2', 'ETV6', 'HDAC9', 'KMT2B', 'SMAD1', 'CEBPA', 'IKZF1'],
        # HA: MYC持续供能；XBP1维持内质网(脂质/蛋白)稳态；ID2和KAT5参与活跃的基因转录
        'HA': ['MYC', 'NFE2L2', 'XBP1', 'TFEB', 'TP53', 'HSF1', 'CEBPB', 'ID2', 'KAT5', 'STAT5A']
    },
    'Subiculum': {
        # AD: AHRR再次印证IDO1毒性漫延！PPARGC1B线粒体代偿；VDR/EP300参与极其深刻的神经退行性改变
        'AD': ['AHRR', 'PPARGC1B', 'ATF7', 'REST', 'VDR', 'EP300', 'KDM5A', 'KDM5B', 'DOT1L', 'MYCN'],
        # HA: 健康线粒体(PPARGC1A)与能量代谢调控因子(CREB1, PDX1, LMO2)的完美配合
        'HA': ['MYC', 'NFE2L2', 'PPARGC1A', 'CREB1', 'TP53', 'HSF1', 'KMT2A', 'DNMT3B', 'LMO2', 'PDX1']
    },
    'excit': {
        # AD (整体): 全局代偿与自噬。TFEB/TFE3感知饥饿；RXRA脂代谢异常；SMARCA4驱动病理染色质打开
        'AD': ['PPARGC1B', 'TFEB', 'TFE3', 'RXRA', 'SMARCA4', 'DOT1L', 'KDM5B', 'KDM5C', 'DAXX', 'DNMT1'],
        # HA (整体): 全局能量引擎。糖酵解大核(MYC), 健康线粒体(PPARGC1A), 强效抗氧化(NFE2L2, PARK7)
        'HA': ['MYC', 'PPARGC1A', 'NFE2L2', 'PARK7', 'TP53', 'HSF1', 'CREB5', 'KMT2A', 'EGR1', 'FOXO3']
    }
}
#基因表达情况
#ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"sample")
ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"group")


# 转录因子评分
ulm.API.picture_net(adatas,filtered_tf_dict,tempsubdict,collectri,mcell)
ulm.API.picture_umap(adatas,filtered_tf_dict,tempsubdict,mcell)











