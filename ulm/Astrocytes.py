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
adatas = sc.read_h5ad('./h5ad/Astrocytes.h5ad')
collectri = dc.op.collectri(organism="human")

mcell = "Astrocytes"
groupGenes_dict, tempsubdict = ulm.API.getUIMData(adatas,mcell,collectri,100)


#课题1
filtered_tf_dict  = {
'Astrocytes': {
        'AD': [
            'NFATC1',  # 极度炎症应激标志：钙调神经磷酸酶核心下游，代表星形细胞发生严重的“钙超载”
            'NFATC2',  # 同上，驱动慢性炎症基因的转录爆发
            'NFATC4',  # 同上，形成钙失调-炎症毒性闭环
            'IRF8',    # 干扰素风暴核心：标志着星形胶质细胞正在经历极其强烈的微环境免疫毒性
            'REST',    # 细胞濒死与重塑：在严重应激下强行关闭大量正常生理基因
            'NFKBIZ',  # NF-κB 通路的强效放大器，证明炎症级联反应已完全失控
            'STAT5A',  # 介导极其强烈的异常细胞因子/趋化因子信号
            'ZNF423',  # 严重的 DNA 损伤与氧化应激响应因子
            'BCLAF1'   # 凋亡和转录抑制因子，参与毒性微环境下的细胞死亡调控
        ],
        'HA': [
            'RELA',    # NF-κB 经典亚基，在健康细胞中维持基础的免疫防线与细胞存活
            'REL',     # 维持基础免疫稳态
            'NFKB1',   # 生理性炎症信号调节
            'JUN',     # AP-1 复合体核心：维持星形胶质细胞正常的生理性突触修剪与修复
            'JUND',    # 保护细胞免受生理性氧化应激损伤
            'FOS',     # 与 JUN 协同，参与正常的细胞周期与外界刺激的温和响应
            'FOSL2',   # AP-1 家族，维持稳态
            'ATF3',    # 健康状态下应对微小波动的快速“适应性应激”开关
            'SPI1',    # (PU.1) 维持与小胶质细胞的健康免疫基础通讯
            'CEBPG'    # 调控温和、非毒性的基础炎症与解毒转录
        ]
    },
    'DAA': {
        # 疾病相关星形胶质(DAA)在AD中展现出极强的钙调神经磷酸酶激活(NFATC1/2/4)，这是极度病理应激的铁证
        'AD': ['REST', 'NFATC1', 'NFATC4', 'NFATC2', 'STAT5A', 'NFIB', 'ZNF423'],
        # 健康稳态下的胶质细胞依赖基础的NF-kB和AP-1(JUN)来维持轻度生理性免疫防御
        'HA': ['REL', 'RELA', 'NFKB1', 'JUN', 'JUND', 'STAT1', 'ATF2', 'FOS', 'FOSL2']
    },
    'H1': {
        # H1亚群在AD中表现出干扰素/炎症信号放大(IRF8)与钙失代偿(NFATC1)
        'AD': ['NFATC1', 'REST', 'IRF8', 'NFATC4', 'ZNF423'],
        # 维持正常的基础稳态转录
        'HA': ['REL', 'RELA', 'JUN', 'JUND', 'NFKB1', 'FOSB', 'SPI1', 'IRF1']
    },
    'H2': {
        # 干扰素毒性(IRF8, IRF3)全面渗透入胶质网络
        'AD': ['NFATC1', 'IRF8', 'STAT5A', 'NFATC2', 'IRF3'],
        # 基础免疫稳态
        'HA': ['SPI1', 'IRF1', 'CEBPZ']
    },
    'Mito': {
        # 线粒体受损亚群在AD中触发了强烈的凋亡/应激转录响应
        'AD': ['REST', 'NFATC1', 'IRF8', 'ZNF423'],
        'HA': ['STAT2', 'FOSL2', 'NFYA', 'NFYB']
    },
    'Phag': {
        # 吞噬亚群在AD中被SPIB（强效促炎/病原体响应转录因子）过度激活
        'AD': ['NFATC1', 'REST', 'SPIB', 'ZNF300'],
        # 健康的吞噬细胞维持温和的AP-1(ATF3/JUN)修剪功能
        'HA': ['ATF3', 'ATF4', 'JUN', 'JUND', 'JUNB', 'RELA', 'FOSL1', 'FOSL2']
    },
    'Risk': {
        # 风险变异群（如微胶质样特征）爆发出强烈的促炎网络(FOSB, SPIB, NFE2)
        'AD': ['NFATC1', 'NFATC4', 'SPIB', 'FOSB', 'NFE2'],
        'HA': ['REL', 'RELA', 'NFKB1', 'JUN', 'JUND', 'ATF3', 'FOSL1', 'FOSL2']
    },
    'Syn': {
        # 负责突触调节的亚群在AD中遭受了严重的干扰素风暴(IRF8)和炎症级联(NFKBIZ)
        'AD': ['REST', 'NFATC1', 'NFATC2', 'NFATC4', 'IRF8', 'NFKBIZ', 'ZNF423'],
        'HA': ['REL', 'RELA', 'JUN', 'JUND', 'JUNB', 'FOS', 'FOSL2', 'NFKB1', 'CEBPG']
    },
    'UPR': {
        # 内质网应激(UPR)亚群在AD中发生了强烈的代谢/炎症应激转录调控(ATF4, CEBPA/D/E)
        'AD': ['CEBPA', 'CEBPD', 'CEBPE', 'ATF4', 'REST', 'NFATC1', 'NFATC4', 'STAT5B'],
        'HA': ['REL', 'RELA', 'NFKB1', 'NFKBIB', 'STAT1']
    },
    'excit': {
        # 【核心神经元群】AD中由于神经毒性导致极度钙超载(NFATC1/2/4)和严重的炎症应激(REST, IRF8, NFKBIZ)
        'AD': ['REST', 'NFATC1', 'NFATC2', 'NFATC4', 'IRF8', 'STAT5A', 'NFKBIZ', 'ZNF423'],
        # 健康状态下维持突触可塑性与基础生理转录
        'HA': ['REL', 'RELA', 'JUN', 'JUND', 'NFKB1', 'FOS', 'FOSL2', 'ATF3', 'CEBPG']
    }
}

#课题2
filtered_tf_dict  ={
'Astrocytes': {
        'AD': [
            'VHL',      # 绝对的神级靶点！VHL 负责泛素化并降解 HIF-1α。它的异常上调是 HIF-1α-乳酸代谢轴在 AD 中被彻底摧毁的“直接凶手”！
            'HIF3A',    # 缺氧诱导因子3α：微环境处于极度缺氧状态的代偿产物，且它会竞争性抑制正常的 HIF-1α 通路
            'PPARGC1B', # PGC-1β：健康代谢崩盘后，被迫启动的病理/低效线粒体代偿网络
            'NPAS2',    # 核心生物钟基因：它的出现标志着星形细胞的“昼夜代谢节律”已完全错乱
            'MYCN',     # 应对极度细胞饥饿和严重代谢应激的异常代谢重编因子
            'FOXQ1',    # 调节衰老和代谢异常的转录因子
            'FOXP1',    # 异常脂质代谢调控与神经重塑
            'MEOX1'     # 缺氧微环境下异常激活的病理转录因子
        ],
        'HA': [
            'MYC',      # 完美的能量引擎！驱动细胞极高糖酵解速率的“总指挥”，它是星形胶质产能产乳酸的基石，在 AD 组完全丢失！
            'SREBF1',   # 维持星形胶质细胞极其关键的健康脂质合成与转运（如胆固醇）
            'TFEB',     # 溶酶体与自噬的健康循环中枢，负责定期清理细胞内代谢废物
            'CLOCK',    # 顶级生物钟引擎，维持全天候的能量代谢与乳酸释放节律
            'BMAL2',    # 与 CLOCK 协同，驱动健康的代谢循环
            'CREB1',    # 细胞内响应 cAMP（能量信使）的最核心因子，维持能量稳态
            'FOXM1',    # 保护细胞免受代谢性氧化损伤，维持正常分裂更新
            'TP53',     # 守护基因组稳定，防止线粒体发生灾难性代谢病变
            'HNF4A'     # 维系糖脂代谢网络的基础稳态
        ]
    },
    'DAA': {
        # DAA毒性星形在AD中被迫依赖PPARGC1B进行线粒体代偿，MYCN参与病理性代谢重编程
        'AD': ['PPARGC1B', 'MYCN', 'FOXQ1', 'FOXP1', 'FOXF2'],
        # 健康的星形拥有完美的HIF1A(糖酵解开关), MYC(能量引擎)和SREBF1(脂质稳态)
        'HA': ['HIF1A', 'MYC', 'SREBF1', 'SREBF2', 'TFEB', 'CLOCK', 'CREB1', 'FOXM1']
    },
    'H1': {
        # 能量代谢网络崩塌后的代偿转录
        'AD': ['PPARGC1B', 'CREB5', 'FOXN1', 'FOXF2'],
        # 维持高糖酵解和细胞自噬稳态(TFEB)
        'HA': ['MYC', 'TFEB', 'SREBF1', 'CLOCK', 'CREB3L1', 'HIF3A', 'FOXA1']
    },
    'H2': {
        # 昼夜代谢节律受损(NPAS2)，病理线粒体代偿(PPARGC1B)
        'AD': ['PPARGC1B', 'NPAS2', 'CREB5', 'FOXF2', 'FOXQ1'],
        'HA': ['FOXM1']
    },
    'Mito': {
        # 线粒体崩塌后，细胞处于极度缺氧和能量危机中(HIF3A直接命中靶点！)
        'AD': ['PPARGC1B', 'HIF3A', 'MYCN', 'FOXQ1', 'FOXP1'],
        # 正常状态下的健康线粒体发生(PPARGC1A，即PGC-1a，是健康线粒体的神级转录因子)
        'HA': ['PPARGC1A', 'SREBF1', 'FOXJ1']
    },
    'Phag': {
        # 吞噬需要消耗巨大能量，AD中由于缺乏糖酵解被迫激活饥饿自噬网络(TFE3)
        'AD': ['TFE3', 'PPARGC1B', 'CREB5', 'FOXO6', 'FOXF2'],
        # 健康吞噬细胞拥有最强抗氧化能力(NFE2L2,即NRF2)以及HIF1A支撑的能量
        'HA': ['HIF1A', 'MYC', 'NFE2L2', 'SREBF1', 'CREBBP', 'FOXM1', 'FOXA2']
    },
    'Risk': {
        # 风险变异群展现出极度缺氧印记(HIF3A)
        'AD': ['HIF3A', 'PPARGC1B', 'MYCN', 'FOXQ1'],
        # 基础糖/脂代谢稳态
        'HA': ['HIF1A', 'MYC', 'SREBF1', 'CLOCK', 'CREBBP', 'FOXM1']
    },
    'Syn': {
        # 突触支持细胞的代谢危机：脂质代谢/抗氧化异常(NFE2L1)，内质网/代谢重塑(CREB3L3)
        'AD': ['PPARGC1B', 'HIF3A', 'NFE2L1', 'CREB3L3', 'CREB5', 'FOXQ1'],
        # 健康的突触支持离不开MYC和HIF1A提供的充足能量
        'HA': ['HIF1A', 'MYC', 'TFEB', 'CLOCK', 'CREB3L1', 'FOXA1']
    },
    'UPR': {
        # 内质网应激亚群在AD中受IDO1毒物攻击(AHR，极其关键！)，抗氧化防线被强行调动(NFE2L1/2)
        'AD': ['AHR', 'NFE2L1', 'NFE2L2', 'FOXP1'],
        # 健康组维持正常的脂质合成网络和昼夜能量节律
        'HA': ['HIF1A', 'MYC', 'SREBF1', 'SREBF2', 'CREB1', 'CREBBP', 'FOXL2', 'FOXD3']
    },
    'excit': {
        # 【核心神经元群】乳酸穿梭崩塌后的惨状：昼夜代谢节律完全错乱(NPAS2)，被迫依赖异常缺氧通路(HIF3A)和病理线粒体代偿(PPARGC1B)
        'AD': ['PPARGC1B', 'HIF3A', 'NPAS2', 'MYCN', 'FOXQ1', 'FOXP1'],
        # 健康神经元拥有无与伦比的健康糖酵解活力(MYC)与完善的自噬废物清理能力(TFEB)
        'HA': ['MYC', 'SREBF1', 'TFEB', 'CLOCK', 'CREB1', 'CREB3L1', 'FOXM1']
    }
}



#基因表达情况
#ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"sample")
ulm.API.picture_matrixplot(filtered_tf_dict,tempsubdict,mcell,"group")


# 转录因子评分
ulm.API.picture_net(adatas,filtered_tf_dict,tempsubdict,collectri,mcell)
ulm.API.picture_umap(adatas,filtered_tf_dict,tempsubdict,mcell)











