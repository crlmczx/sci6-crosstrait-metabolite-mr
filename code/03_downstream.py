#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L3–L5 · 下游分析
L3 多重检验（全局 BH + 按终点分层 BH + 方向一致性）
L4 共享 vs 特异分解（共享度评分 · 终点相似性矩阵 · 层次聚类 · 方向一致性）
输出：results/{mr_fdr.tsv, sharing_by_metabolite.tsv, endpoint_similarity.tsv,
              shared_specific_summary.json}
"""
import json
import os

import numpy as np
import pandas as pd
from scipy.cluster.hierarchy import fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
RES = os.path.join(ROOT, "analysis", "results")

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return np.array([])
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def main():
    df = pd.read_csv(os.path.join(RES, "mr_all.tsv"), sep="\t")
    print("MR 结果：%d 行 · %d 个终点 · %d 个代谢物"
          % (len(df), df["endpoint"].nunique(), df["accession"].nunique()))

    # ---- L3 FDR ----
    d = df.dropna(subset=["ivw_p"]).copy()
    d["fdr_global"] = bh(d["ivw_p"].values)
    d["fdr_within_endpoint"] = d.groupby("endpoint")["ivw_p"].transform(lambda s: bh(s.values))
    d["fdr_within_liver"] = np.nan
    m = d["endpoint"].isin(LIVER)
    d.loc[m, "fdr_within_liver"] = bh(d.loc[m, "ivw_p"].values)
    d["pass_fdr_global"] = d["fdr_global"] < 0.05
    d["pass_fdr_endpoint"] = d["fdr_within_endpoint"] < 0.05
    d["nominal"] = d["ivw_p"] < 0.05
    d["robust3"] = ((d["ivw_p"] < 0.05) & (d.get("egger_int_p", pd.Series(np.nan, index=d.index)) > 0.05)
                    & (np.sign(d.get("wm_b", np.nan)) == np.sign(d["ivw_b"])))
    d.to_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t", index=False)
    print("名义 (p<0.05): %d | 终点内 FDR<0.05: %d | 全局 FDR<0.05: %d | robust3: %d"
          % (d["nominal"].sum(), d["pass_fdr_endpoint"].sum(),
             d["pass_fdr_global"].sum(), d["robust3"].sum()))

    # ---- L4 共享度（按"终点内 FDR"计数，避免全局 FDR 过度保守） ----
    sig = d[d["pass_fdr_endpoint"]].copy()
    rows = []
    for acc, g in sig.groupby("accession"):
        ep = set(g["endpoint"])
        n_liv = len(ep & set(LIVER))
        n_met = len(ep & set(META))
        n_ctl = len(ep & set(CTRL))
        pos = int((g["ivw_b"] > 0).sum())
        neg = int((g["ivw_b"] < 0).sum())
        rows.append({"accession": acc, "trait": g["trait"].iloc[0],
                     "n_endpoints_total": len(ep), "n_liver": n_liv,
                     "n_metabolic": n_met, "n_control": n_ctl,
                     "n_pos": pos, "n_neg": neg,
                     "dir_consistent": (pos == 0 or neg == 0),
                     "min_p": float(g["ivw_p"].min()),
                     "median_beta": float(g["ivw_b"].median()),
                     "class": ("shared_liver" if n_liv >= 3 else
                               "partial_liver" if n_liv == 2 else
                               "single_liver" if n_liv == 1 else "none")})
    sh = pd.DataFrame(rows).sort_values(["n_liver", "n_endpoints_total"], ascending=False)
    sh.to_csv(os.path.join(RES, "sharing_by_metabolite.tsv"), sep="\t", index=False)
    print("\n显著代谢物 %d 个；其中 n_liver>=3 (共享) %d 个"
          % (len(sh), (sh["n_liver"] >= 3).sum()))

    # ---- 终点相似性矩阵（用共同可测代谢物的 IVW 效应谱） ----
    piv = d.pivot_table(index="accession", columns="endpoint", values="ivw_b")
    piv = piv.dropna(thresh=int(0.8 * piv.shape[1]))
    print("相似性矩阵用基质：%d 代谢物 × %d 终点" % piv.shape)
    C = piv.corr(method="spearman", min_periods=30)
    C.to_csv(os.path.join(RES, "endpoint_similarity.tsv"), sep="\t")
    # 层次聚类
    if C.shape[0] >= 3:
        D = 1 - C.values
        D = (D + D.T) / 2
        np.fill_diagonal(D, 0)
        Z = linkage(squareform(D, checks=False), method="average")
        cl = fcluster(Z, t=4, criterion="maxclust")
        pd.DataFrame({"endpoint": C.index, "cluster": cl}).to_csv(
            os.path.join(RES, "endpoint_clusters.tsv"), sep="\t", index=False)
        print("终点聚类（4 簇）:", dict(zip(C.index, cl)))

    # ---- 汇总 ----
    liv_liv = C.loc[[e for e in LIVER if e in C.index], [e for e in LIVER if e in C.index]]
    ctl_in = [e for e in CTRL if e in C.index]
    liv_in = [e for e in LIVER if e in C.index]
    summary = {
        "n_metabolites_screened": int(df["accession"].nunique()),
        "n_endpoints": int(df["endpoint"].nunique()),
        "n_tests": int(len(d)),
        "n_nominal": int(d["nominal"].sum()),
        "n_fdr_endpoint": int(d["pass_fdr_endpoint"].sum()),
        "n_fdr_global": int(d["pass_fdr_global"].sum()),
        "n_robust3": int(d["robust3"].sum()),
        "n_metabolites_significant": int(len(sh)),
        "n_shared_liver_ge3": int((sh["n_liver"] >= 3).sum()) if len(sh) else 0,
        "mean_liver_liver_similarity": float(np.nanmean(liv_liv.values[np.triu_indices(len(liv_liv), 1)]))
        if len(liv_in) > 1 else None,
        "mean_liver_control_similarity": float(np.nanmean(
            C.loc[liv_in, ctl_in].values)) if (liv_in and ctl_in) else None,
    }
    with open(os.path.join(RES, "shared_specific_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)
    print("\n汇总:")
    for k, v in summary.items():
        print("  %-34s %s" % (k, v))


if __name__ == "__main__":
    main()
