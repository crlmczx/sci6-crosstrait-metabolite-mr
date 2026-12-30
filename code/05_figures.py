#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L5-fig · 首张「共享/特异」图组
   Fig1 代谢物 × 终点 共享/特异热图（signed -log10 P，显著格标点）
   Fig2 终点相似性矩阵 + 层次聚类（肝谱 vs 代谢轴 vs 非肝对照）
"""
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap
from scipy.cluster.hierarchy import dendrogram, linkage

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
RES = os.path.join(ROOT, "analysis", "results")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS",
         "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
         "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
ORDER = LIVER + META + CTRL
SHORT = {
    "C3_HEPATOCELLU_CARC_EXALLC": "HCC", "CIRRHOSIS_BROAD": "Cirrhosis",
    "K11_FIBROCHIRLIV": "Fibrosis\n+cirrhosis", "CHIRHEP_NAS": "Cirrhosis\nNAS",
    "FIBROLIV": "Liver\nfibrosis", "NAFLD": "NAFLD", "NASH": "NASH",
    "K11_ALCOLIV": "Alcohol\nliver", "AB1_VIRAL_HEPATITIS": "Viral\nhepatitis",
    "K11_CHRONHEP": "Chronic\nhepatitis", "K11_HEPFAIL": "Hepatic\nfailure",
    "I9_VARICVEOES": "Oesophageal\nvarices", "CHIRBIL_PRIM": "PBC",
    "K11_CHOLANGI": "PSC", "E4_OBESITY": "Obesity", "E4_LIPOPROT": "Lipoprotein",
    "E4_HYPERCHOL": "Hyper-\ncholesterol.", "E4_HYPERLIPNAS": "Hyper-\nlipidaemia",
    "C3_COLON_EXALLC": "Colon\ncancer", "M13_ARTHROSIS": "Arthrosis",
    "J10_ASTHMA_EXMORE": "Asthma",
}
plt.rcParams.update({"font.family": "DejaVu Sans", "axes.linewidth": 0.8,
                     "savefig.dpi": 300, "figure.dpi": 110})

# 双向色阶：蓝(保护/负) — 白 — 红(风险/正)
CMAP = LinearSegmentedColormap.from_list("bwr2", ["#1b3a8c", "#6f9ad6", "#ffffff",
                                                  "#e08a80", "#a01b1b"])


def main():
    d = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")
    d = d[d["endpoint"].isin(ORDER)].copy()
    d["slogp"] = np.sign(d["ivw_b"]) * -np.log10(d["ivw_p"].clip(lower=1e-300))
    piv = d.pivot_table(index=["accession", "trait"], columns="endpoint",
                        values="slogp", aggfunc="first")
    piv = piv.reindex(columns=ORDER)

    # ---- Fig 1：显著代谢物（robust3 或名义）排序 ----
    sig = d[(d["robust3"]) | (d["nominal"])]
    rank = (sig.groupby(["accession", "trait"])["endpoint"].nunique()
            .sort_values(ascending=False))
    keep = list(rank.index[:60])
    P = piv.loc[[k for k in keep if k in piv.index]]
    if not len(P):
        print("❌ 无可绘制的显著代谢物"); return
    M = P.to_numpy(dtype=float)
    vmax = np.nanpercentile(np.abs(M), 99)

    fig, ax = plt.subplots(figsize=(16.0, 0.30 * len(P) + 3.8))
    im = ax.imshow(M, aspect="auto", cmap=CMAP, vmin=-vmax, vmax=vmax)
    ax.set_xticks(range(len(ORDER)))
    ax.set_xticklabels([SHORT[e] for e in ORDER], rotation=45, ha="right", fontsize=9)
    ax.set_yticks(range(len(P)))
    ax.set_yticklabels([str(t)[:46] for (_a, t) in P.index], fontsize=7.5)
    # 显著标点
    fd = d.set_index(["accession", "trait", "endpoint"])
    for i, key in enumerate(P.index):
        for j, ep in enumerate(ORDER):
            try:
                row = fd.loc[(key[0], key[1], ep)]
            except KeyError:
                continue
            if isinstance(row, pd.DataFrame):
                row = row.iloc[0]
            if bool(row.get("robust3", False)):
                ax.text(j, i, "●", ha="center", va="center", fontsize=5.2, color="k")
            elif bool(row.get("pass_fdr_global", False)):
                ax.text(j, i, "○", ha="center", va="center", fontsize=5.0, color="k")
    # 分组分隔线
    for b in (len(LIVER) - 0.5, len(LIVER) + len(META) - 0.5):
        ax.axvline(b, color="k", lw=1.5)
    ax.set_title("Figure 1 | Shared and specific plasma-metabolite causal effects across the "
                 "hepatobiliary disease spectrum\n"
                 "colour = signed −log₁₀P (blue protective / red risk) · "
                 "● robust (no pleiotropy, direction-consistent) · ○ global FDR<0.05",
                 fontsize=11, pad=14)
    cb = fig.colorbar(im, ax=ax, fraction=0.022, pad=0.015)
    cb.set_label("signed −log₁₀ P (IVW)", fontsize=9)
    ax.text(len(LIVER) / 2 - 0.5, -1.6, "LIVER SPECTRUM (14)", ha="center", fontsize=8.5,
            color="#1b3a8c", weight="bold")
    ax.text(len(LIVER) + len(META) / 2 - 0.5, -1.6, "METABOLIC (4)", ha="center",
            fontsize=8.5, color="#7a4b00", weight="bold")
    ax.text(len(LIVER) + len(META) + len(CTRL) / 2 - 0.5, -1.6, "CONTROLS (3)", ha="center",
            fontsize=8.5, color="#555555", weight="bold")
    fig.tight_layout()
    f1 = os.path.join(FIG, "Fig1_shared_specific_heatmap.png")
    fig.savefig(f1, bbox_inches="tight"); plt.close(fig)
    print("✅", f1, "（%d 代谢物 × %d 终点）" % P.shape)

    # ---- Fig 2：终点相似性 + 聚类 ----
    C = pd.read_csv(os.path.join(RES, "endpoint_similarity.tsv"), sep="\t", index_col=0)
    C = C.reindex(index=ORDER, columns=ORDER)
    D = 1 - C.values
    D = (D + D.T) / 2
    np.fill_diagonal(D, 0)
    Z = linkage(D[np.triu_indices(len(ORDER), 1)], method="average")

    fig = plt.figure(figsize=(11.6, 10.4))
    axd = fig.add_axes([0.20, 0.80, 0.60, 0.16])
    dendrogram(Z, labels=[SHORT[e] for e in ORDER], ax=axd, color_threshold=0,
               above_threshold_color="#444444")
    axd.set_yticks([]); axd.tick_params(axis="x", labelsize=8.5)
    for s in axd.spines.values():
        s.set_visible(False)
    axh = fig.add_axes([0.20, 0.20, 0.60, 0.58])
    im = axh.imshow(C.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
    axh.set_xticks(range(len(ORDER)))
    axh.set_xticklabels([SHORT[e] for e in ORDER], rotation=42, ha="right", fontsize=8.5)
    axh.set_yticks(range(len(ORDER)))
    axh.set_yticklabels([SHORT[e] for e in ORDER], fontsize=8.5)
    for b in (len(LIVER) - 0.5, len(LIVER) + len(META) - 0.5):
        axh.axvline(b, color="k", lw=1.6); axh.axhline(b, color="k", lw=1.6)
    cax = fig.add_axes([0.815, 0.20, 0.022, 0.58])
    fig.colorbar(im, cax=cax).set_label("Spearman ρ of metabolite causal effects", fontsize=9)
    fig.suptitle("Figure 2 | Endpoints cluster by their plasma-metabolite causal profile\n"
                 "liver spectrum (top-left block) is internally more concordant than with "
                 "non-liver controls", fontsize=11.5, y=0.975)
    f2 = os.path.join(FIG, "Fig2_endpoint_similarity_cluster.png")
    fig.savefig(f2, bbox_inches="tight"); plt.close(fig)
    print("✅", f2)

    # ---- 数值对照 ----
    li = [e for e in LIVER]
    ci = [e for e in CTRL]
    ll = C.loc[li, li].values[np.triu_indices(len(li), 1)]
    lc = C.loc[li, ci].values.ravel()
    print("\n肝×肝 平均 ρ = %.3f（中位 %.3f, n=%d）" % (ll.mean(), np.median(ll), len(ll)))
    print("肝×对照 平均 ρ = %.3f（中位 %.3f, n=%d）" % (lc.mean(), np.median(lc), len(lc)))
    print("比值 = %.2f×" % (ll.mean() / lc.mean()))


if __name__ == "__main__":
    main()
