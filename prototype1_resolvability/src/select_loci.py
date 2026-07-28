import pandas as pd, numpy as np
G = pd.read_parquet("gene_features_hg38.parquet")

# curated clinically-important hard loci (paralog-rich / repeat-rich) + easy controls
HARD = ["SMN1","SMN2","PMS2","STRC","CYP2D6","GBA1","NEB","HBA1","HBA2","IKBKG",
        "OPN1LW","OPN1MW","RHCE","RHD","CFH","CFHR1","CFHR3","NAIP","SERF1A",
        "TTN","LPA","PRSS1","CR1","AMY1A","FCGR3A","HYDIN","NCF1","MRC1","KMT2C"]
EASY = ["BRCA1","BRCA2","TP53","CFTR","MECP2","SCN1A","FBN1","MYH7","APOE","LDLR",
        "PAH","HBB","F8","F9","DMD","RB1","VHL","MLH1","MSH2","APC"]

def pick(names, label):
    sub = G[G.gene.isin(names)].copy()
    sub["panel_class"] = label
    return sub

panel = pd.concat([pick(HARD,"hard_curated"), pick(EASY,"easy_control")])
# add data-driven extremes
seg = G[(G.segdup_cov>0.5) & (G.best_paralog_identity>0.98) & (~G.gene.isin(panel.gene))]
seg = seg.nlargest(15,"best_paralog_identity").assign(panel_class="segdup_extreme")
vntr = G[(G.str_max_consensusSize>200) & (G.str_cov>0.08) & (~G.gene.isin(panel.gene))]
vntr = vntr.nlargest(15,"str_cov").assign(panel_class="vntr_extreme")
panel = pd.concat([panel, seg, vntr]).drop_duplicates("gene").reset_index(drop=True)
panel.to_csv("locus_panel.csv", index=False)
print("panel n =", len(panel))
print(panel.panel_class.value_counts().to_string())
print()
cols=["gene","chrom","txStart","txEnd","span","segdup_cov","best_paralog_identity",
      "n_paralog_loci","str_cov","str_max_consensusSize","is_cmrg","panel_class"]
print(panel[cols].sort_values(["panel_class","gene"]).to_string(index=False,
      float_format=lambda v: f"{v:.4f}"))
