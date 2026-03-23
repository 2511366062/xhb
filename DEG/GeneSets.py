
from gseapy import Msigdb
import pandas as pd

def getGeneSetsdict(category,dbver,filters = '') -> dict:
    msig = Msigdb()
    geneSets = msig.get_gmt(category=category, dbver=dbver)
    if filters != '':
        geneSets = {k: v for k, v in geneSets.items() if k in filters}

    print(f"getGeneSetsdict lens = {len(geneSets)}")
    return geneSets

def getGeneSetsDataFrame(category,dbver,filters = ''):
    genesSetdict = getGeneSetsdict(category,dbver,filters)
    rows = []
    for pathway, genes in genesSetdict.items():
        for gene in genes:
            rows.append({"source": pathway, "target": gene})

    pathways_df = pd.DataFrame(rows)

    # 再重，确保 source-target 唯一
    pathways_df = pathways_df.drop_duplicates(subset=["source", "target"])
    print(pathways_df)
    return pathways_df




