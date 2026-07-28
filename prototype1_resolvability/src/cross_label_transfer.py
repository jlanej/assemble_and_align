#!/usr/bin/env python
"""
The decisive test of "mechanism versus statistical fit".

A logistic regression on the raw annotation features beats the mechanistic model on
the GIAB CMRG label (AUC ~0.79 vs ~0.55). The question is whether that extra
performance is knowledge about assembly difficulty or knowledge about which genes GIAB
chose to curate. A model that has learned real difficulty should TRANSFER to the second,
independently measured hardness label; a model that has learned the curation process
should not.

We therefore fit each model on one label and score it on the other, and compare both
against the mechanistic risk, which is fitted to NEITHER label (it has no free
parameters trained on either — calibration is a monotone map and cannot change AUC).
"""
import numpy as np
import pandas as pd
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.pipeline import make_pipeline
from sklearn.metrics import roc_auc_score
from run_prototype1 import FEATURE_COLS


def main():
    G = pd.read_parquet("out/gene_risk_full.parquet")
    feats = [c for c in FEATURE_COLS if c in G.columns]
    X = np.nan_to_num(G[feats].values, nan=0.0, posinf=0.0, neginf=0.0)
    clin = G.is_clinical.values.astype(bool)
    ycm = G.is_cmrg.astype(int).values
    yxr = G.xr_hard.fillna(False).astype(int).values
    rm = G.risk_mech.values

    fit = lambda Xi, yi: make_pipeline(
        StandardScaler(), LogisticRegression(max_iter=4000)).fit(Xi, yi)
    m_cm = fit(X[clin], ycm[clin])
    m_xr = fit(X, yxr)
    p = lambda m, Xi: m.predict_proba(Xi)[:, 1]

    rows = [
        dict(model="logistic_full", trained_on="cmrg_clinical",
             tested_on="cmrg_clinical", note="in-sample (no CV)",
             n=int(clin.sum()), n_pos=int(ycm[clin].sum()),
             auc=roc_auc_score(ycm[clin], p(m_cm, X[clin]))),
        dict(model="logistic_full", trained_on="cmrg_clinical",
             tested_on="xref_hard", note="TRANSFER",
             n=len(G), n_pos=int(yxr.sum()),
             auc=roc_auc_score(yxr, p(m_cm, X))),
        dict(model="logistic_full", trained_on="xref_hard",
             tested_on="xref_hard", note="in-sample (no CV)",
             n=len(G), n_pos=int(yxr.sum()),
             auc=roc_auc_score(yxr, p(m_xr, X))),
        dict(model="logistic_full", trained_on="xref_hard",
             tested_on="cmrg_clinical", note="TRANSFER",
             n=int(clin.sum()), n_pos=int(ycm[clin].sum()),
             auc=roc_auc_score(ycm[clin], p(m_xr, X[clin]))),
        dict(model="mechanistic", trained_on="neither (no free parameters)",
             tested_on="cmrg_clinical", note="parameter-free",
             n=int(clin.sum()), n_pos=int(ycm[clin].sum()),
             auc=roc_auc_score(ycm[clin], rm[clin])),
        dict(model="mechanistic", trained_on="neither (no free parameters)",
             tested_on="xref_hard", note="parameter-free",
             n=len(G), n_pos=int(yxr.sum()),
             auc=roc_auc_score(yxr, rm)),
    ]
    t = pd.DataFrame(rows)
    t.to_csv("out/cross_label_transfer.csv", index=False)
    print(t.round(4).to_string(index=False))
    return t


if __name__ == "__main__":
    main()
