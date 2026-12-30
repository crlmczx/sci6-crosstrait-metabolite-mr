#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""信号结构诊断：工具强度 / 共享度分布 / 各阈值下的共享计数"""
import os

import numpy as np
import pandas as pd

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
RES = os.path.join(ROOT, "analysis", "results")
LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS",
         "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
         "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]

d = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")
print("=== 工具强度 ===")
print(d.groupby("n_snp").size().rename("次数").to_string())
print("\nF 统计量分位: ", np.nanpercentile(d["F_mean"], [5, 25, 50, 75, 95]).round(1))
print("F_mean < 10 占比: %.1f%%" % (100 * (d["F_mean"] < 10).mean()))
print("n_snp>=3 占比: %.1f%%" % (100 * (d["n_snp"] >= 3).mean()))

print("\n=== 各阈值下「肝谱共享」分布（每代谢物在 14 个肝终点中显著的个数）===")
for name, mask in [("名义 p<0.05", d["nominal"]),
                   ("终点内 FDR<0.05", d["pass_fdr_endpoint"]),
                   ("全局 FDR<0.05", d["pass_fdr_global"]),
                   ("robust3", d["robust3"])]:
    s = d[mask & d["endpoint"].isin(LIVER)].groupby("accession").size()
    cnt = s.value_counts().sort_index()
    print("\n  [%s] 有信号的代谢物 %d 个" % (name, len(s)))
    print("   肝内显著个数 → 代谢物数:", dict(cnt))
    print("   ≥2 个肝终点: %d    ≥3: %d    ≥4: %d"
          % ((s >= 2).sum(), (s >= 3).sum(), (s >= 4).sum()))

print("\n=== 跨全部 21 终点（含代谢轴/对照）的共享 ===")
for name, mask in [("名义 p<0.05", d["nominal"]), ("终点内 FDR<0.05", d["pass_fdr_endpoint"])]:
    s = d[mask].groupby("accession").size()
    print("  [%s]  ≥2 终点 %d / ≥3 %d / ≥5 %d / ≥8 %d"
          % (name, (s >= 2).sum(), (s >= 3).sum(), (s >= 5).sum(), (s >= 8).sum()))

print("\n=== 最强共享代谢物 TOP15（按显著终点数，终点内 FDR）===")
sig = d[d["pass_fdr_endpoint"]]
g = sig.groupby(["accession", "trait"]).agg(
    n_ep=("endpoint", "nunique"), n_liv=("endpoint", lambda x: sum(e in LIVER for e in x)),
    min_p=("ivw_p", "min"), med_b=("ivw_b", "median")).reset_index()
g = g.sort_values(["n_liv", "n_ep", "min_p"], ascending=[False, False, True])
for r in g.head(15).itertuples():
    print("  %-38s 肝%2d 总%2d  minP=%.1e  medβ=%+.3f"
          % (str(r.trait)[:38], r.n_liv, r.n_ep, r.min_p, r.med_b))

print("\n=== 肝终点两两相似性（最高 10 对）===")
C = pd.read_csv(os.path.join(RES, "endpoint_similarity.tsv"), sep="\t", index_col=0)
pairs = []
for i, a in enumerate(C.index):
    for b in C.columns[i + 1:]:
        pairs.append((a, b, C.loc[a, b]))
pairs.sort(key=lambda x: -x[2])
for a, b, v in pairs[:10]:
    tag = "肝×肝" if (a in LIVER and b in LIVER) else ("肝×对照" if (a in LIVER) != (b in LIVER) else "其他")
    print("  %-28s × %-28s ρ=%+.3f  [%s]" % (a[:28], b[:28], v, tag))
