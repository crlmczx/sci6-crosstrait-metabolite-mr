#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""⑤a · 论文主图出图（Figure 1–5）
Fig1 共享/特异热图：显著代谢物 × 21 终点（β 配色 + 显著性标记）
Fig2 终点因果谱相似性 + 层次聚类
Fig3 代谢物→肝基因→肝病链（基因层 MR）
Fig4 敏感性看板（功效混杂诊断 + 功效条件化置换 + 留一法）
Fig5 共享核心（花生四烯酸-GPC 类）在下游终点的效应 + 上游基因
输出：figures/Fig{1..5}_*.png（300 dpi）
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage
from scipy.spatial.distance import squareform

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
RES = os.path.join(ROOT, "analysis", "results")
FIG = os.path.join(ROOT, "figures")
os.makedirs(FIG, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9,
                     "axes.linewidth": 0.8, "savefig.dpi": 300,
                     "figure.facecolor": "white", "axes.facecolor": "white"})

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
ORDER = LIVER + META + CTRL
SHORT = {
    "C3_HEPATOCELLU_CARC_EXALLC": "HCC", "CIRRHOSIS_BROAD": "Cirrhosis",
    "K11_FIBROCHIRLIV": "Fibrosis/cirrhosis", "CHIRHEP_NAS": "Cirrhosis NAS",
    "FIBROLIV": "Liver fibrosis", "NAFLD": "NAFLD", "NASH": "NASH",
    "K11_ALCOLIV": "Alcoholic liver dis.", "AB1_VIRAL_HEPATITIS": "Viral hepatitis",
    "K11_CHRONHEP": "Chronic hepatitis", "K11_HEPFAIL": "Hepatic failure",
    "I9_VARICVEOES": "Oesophageal varices", "CHIRBIL_PRIM": "PBC",
    "K11_CHOLANGI": "PSC", "E4_OBESITY": "Obesity",
    "E4_LIPOPROT": "Lipoprotein dis.", "E4_HYPERCHOL": "Hypercholesterolaemia",
    "E4_HYPERLIPNAS": "Hyperlipidaemia", "C3_COLON_EXALLC": "Colon cancer",
    "M13_ARTHROSIS": "Arthrosis", "J10_ASTHMA_EXMORE": "Asthma"}
GC = {"liver": "#C0392B", "metabolic": "#E67E22", "control": "#2C7FB8"}


def grp(e):
    return "liver" if e in LIVER else ("metabolic" if e in META else "control")


def load_all():
    a = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")
    a = a[["accession", "trait", "endpoint", "ivw_b", "ivw_se", "ivw_p", "n_snp"]].rename(
        columns={"ivw_b": "b", "ivw_se": "se", "ivw_p": "p"})
    b = pd.read_csv(os.path.join(RES, "mr_single_iv.tsv"), sep="\t")
    b = b[["accession", "trait", "endpoint", "wald_b", "wald_se", "wald_p", "n_snp"]].rename(
        columns={"wald_b": "b", "wald_se": "se", "wald_p": "p"})
    mm = pd.concat([a, b], ignore_index=True)
    t2 = pd.read_csv(os.path.join(RES, "M_T2_significant_pairs.tsv"), sep="\t")
    pr = t2[["accession", "endpoint", "primary", "fdr_endpoint", "n_liver_primary"]]
    mm = mm.merge(pr, on=["accession", "endpoint"], how="left")
    mm["primary"] = mm["primary"].fillna(False)
    return mm


# ================= Figure 1 =================
def fig1(m, T2):
    m_liv = m[m["endpoint"].isin(LIVER)]
    minp = m_liv.groupby("accession")["p"].min()
    tr = m.drop_duplicates("accession").set_index("accession")["trait"]
    shared = set(T2.loc[T2["n_liver_primary"] >= 1, "accession"])
    keep = shared | set(minp.sort_values().head(28).index)
    order_acc = [a for a in minp.sort_values().index if a in keep]
    sel = pd.DataFrame({"accession": order_acc, "trait": [tr[a] for a in order_acc]})
    nl = m_liv[m_liv["primary"]].groupby("accession").size()
    sel["n_liver"] = sel["accession"].map(nl).fillna(0).astype(int)
    sel["minp"] = sel["accession"].map(minp)
    sel = sel.sort_values(["n_liver", "minp"], ascending=[False, True]).head(42)
    accs = list(sel["accession"])
    P = m[m["accession"].isin(accs)].pivot_table(index="accession", columns="endpoint",
                                                 values="b", aggfunc="mean").reindex(
        index=accs, columns=ORDER)
    Pv = m[m["accession"].isin(accs)].pivot_table(index="accession", columns="endpoint",
                                                  values="p", aggfunc="min").reindex(
        index=accs, columns=ORDER)
    fr = pd.read_csv(os.path.join(RES, "M_T2_significant_pairs.tsv"), sep="\t")
    Fd = fr.pivot_table(index="accession", columns="endpoint", values="primary",
                        aggfunc="max").reindex(index=accs, columns=ORDER).fillna(0)

    v = np.nanmax(np.abs(P.values))
    fig, ax = plt.subplots(figsize=(9.6, 12.2))
    im = ax.pcolormesh(np.arange(P.shape[1] + 1), np.arange(P.shape[0] + 1),
                       P.values[::-1], cmap="RdBu_r",
                       norm=TwoSlopeNorm(vcenter=0, vmin=-v, vmax=v), edgecolors="white",
                       linewidth=0.35)
    for i in range(P.shape[0]):
        for j in range(P.shape[1]):
            p = Pv.values[i, j]
            if not np.isfinite(p):
                continue
            if Fd.values[i, j] > 0:
                ax.plot(j + .5, P.shape[0] - i - .5, "o", ms=4.2, mfc="#111111",
                        mec="white", mew=0.5)
            elif p < 0.05:
                ax.plot(j + .5, P.shape[0] - i - .5, "o", ms=2.6, mfc="none",
                        mec="#333333", mew=0.7)
    ax.set_xticks(np.arange(P.shape[1]) + .5)
    ax.set_xticklabels([SHORT[e] for e in ORDER], rotation=90, fontsize=7.6)
    for t, e in zip(ax.get_xticklabels(), ORDER):
        t.set_color(GC[grp(e)])
    ax.set_yticks(np.arange(P.shape[0]) + .5)
    ylab = [str(t)[:46] for t in sel["trait"]]
    ax.set_yticklabels(ylab[::-1], fontsize=7.4)
    for t, nl in zip(ax.get_yticklabels(), sel["n_liver"].values[::-1]):
        if nl >= 2:
            t.set_fontweight("bold")
    # 分组顶栏
    y0 = P.shape[0] + 0.15
    for g, cols in (("liver", LIVER), ("metabolic", META), ("control", CTRL)):
        idx = [ORDER.index(e) for e in cols]
        ax.add_patch(plt.Rectangle((min(idx), y0), len(idx), 0.75, color=GC[g],
                                   clip_on=False, lw=0))
        ax.text(np.mean(idx) + .5, y0 + 1.35, "%s (n=%d)" % (g, len(cols)),
                ha="center", va="bottom", fontsize=8, color=GC[g], fontweight="bold")
    ax.set_xlim(0, P.shape[1]); ax.set_ylim(0, P.shape[0])
    cb = fig.colorbar(im, ax=ax, fraction=0.024, pad=0.015)
    cb.set_label("Causal effect of metabolite on endpoint (β, log-OR)", fontsize=8.5)
    ax.set_title("Shared and specific plasma-metabolite causal effects across the\n"
                 "hepatobiliary disease spectrum (top %d metabolites; 21 FinnGen R12 endpoints)"
                 % P.shape[0], fontsize=10.5, pad=34)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", mfc="#111111", mec="white",
                              ms=5, label="significance: FDR < 0.05 (BH, within endpoint)"),
                       Line2D([], [], marker="o", ls="", mfc="none", mec="#333333",
                              ms=4, label="nominal P < 0.05"),
                       Line2D([], [], color="none", label="bold label = shared in ≥2 liver endpoints")],
              loc="upper left", bbox_to_anchor=(0, -0.30), frameon=False, fontsize=8)
    fig.tight_layout()
    p = os.path.join(FIG, "Fig1_shared_specific_heatmap.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig)
    print("Fig1 →", p, P.shape)
    return p


# ================= Figure 2 =================
def fig2():
    C = pd.read_csv(os.path.join(RES, "endpoint_similarity.tsv"), sep="\t", index_col=0)
    C = C.reindex(index=ORDER, columns=ORDER)
    D = 1 - C.values; D = (D + D.T) / 2; np.fill_diagonal(D, 0)
    Z = linkage(squareform(D, checks=False), method="average")
    fig = plt.figure(figsize=(11.2, 5.4))
    ax0 = fig.add_axes([0.06, 0.24, 0.20, 0.66])
    dn = dendrogram(Z, orientation="left", no_labels=True, ax=ax0,
                    color_threshold=0.7 * max(Z[:, 2]))
    ax0.invert_yaxis(); ax0.axis("off")
    order = dn["leaves"]
    ax = fig.add_axes([0.30, 0.24, 0.50, 0.66])
    M = C.values[np.ix_(order, order)]
    im = ax.pcolormesh(np.arange(len(order) + 1), np.arange(len(order) + 1), M[::-1],
                       cmap="RdYlBu_r", vmin=-0.4, vmax=0.9, edgecolors="white", lw=0.4)
    ax.set_xticks(np.arange(len(order)) + .5)
    ax.set_xticklabels([SHORT[ORDER[i]] for i in order], rotation=90, fontsize=7.6)
    for t, i in zip(ax.get_xticklabels(), order):
        t.set_color(GC[grp(ORDER[i])])
    ax.set_yticks(np.arange(len(order)) + .5)
    ax.set_yticklabels([SHORT[ORDER[i]] for i in order[::-1]], fontsize=7.6)
    for t, i in zip(ax.get_yticklabels(), order[::-1]):
        t.set_color(GC[grp(ORDER[i])])
    ax.set_aspect("equal")
    cb = fig.colorbar(im, ax=ax, fraction=0.036, pad=0.02)
    cb.set_label("Spearman ρ of metabolite causal-effect profiles", fontsize=8)
    ax.set_title("Similarity of causal metabolite architecture across the 21 endpoints",
                 fontsize=10.5)
    fig.text(0.30, 0.055, "Liver–liver mean ρ = 0.119   |   liver–control mean ρ = 0.074\n"
             "label-permutation test (10,000 perms): Δ = 0.045, P = 0.20 (not significant)",
             fontsize=8.4)
    p = os.path.join(FIG, "Fig2_endpoint_similarity_cluster.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig)
    print("Fig2 →", p)
    return p


# ================= Figure 3 =================
def fig3():
    T4 = pd.read_csv(os.path.join(RES, "M_T4_gene_layer.tsv"), sep="\t")
    gm = pd.read_csv(os.path.join(RES, "gene_eqtl_mr_fdr.tsv"), sep="\t")
    fig = plt.figure(figsize=(13.6, 5.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.05, 1.5, 0.85], wspace=0.42)

    ax = fig.add_subplot(gs[0, 0])
    t = T4.sort_values(["n_fdr", "min_p"], ascending=[False, True]).head(15).iloc[::-1]
    colr = ["#C0392B" if s in ("FADS3", "MBOAT7") else "#7F8C8D" for s in t["symbol"]]
    ax.barh(np.arange(len(t)), t["n_fdr"], color=colr, height=0.72)
    ax.set_yticks(np.arange(len(t))); ax.set_yticklabels(t["symbol"], fontsize=8.4)
    for i, s in enumerate(t["symbol"]):
        if s in ("FADS3", "MBOAT7"):
            ax.get_yticklabels()[i].set_fontweight("bold")
    for i, v in enumerate(t["n_fdr"].values):
        ax.text(v + 0.15, i, "%d" % v, va="center", fontsize=7.4)
    ax.set_xlabel("No. of liver endpoints with FDR < 0.05 (of 14)", fontsize=8.5)
    ax.set_title("a  Liver cis-eQTL genes ranked by\nendpoint convergence", fontsize=9.6)
    ax.set_xlim(0, 10); ax.grid(axis="x", ls=":", lw=0.5, alpha=0.6)

    ax = fig.add_subplot(gs[0, 1])
    gl = gm[gm["group"] == "liver"]
    eps = [e for e in LIVER]
    cols = {"FADS3": "#C0392B", "MBOAT7": "#1F6FB2"}
    off = {"FADS3": -0.19, "MBOAT7": 0.19}
    for gene, c in cols.items():
        g = gl[gl["symbol"] == gene].set_index("endpoint").reindex(eps)
        y = np.arange(len(eps)) + off[gene]
        lo = (g["b"] - 1.96 * g["se"]).values; hi = (g["b"] + 1.96 * g["se"]).values
        ax.errorbar(g["b"].values, y, xerr=[g["b"].values - lo, hi - g["b"].values],
                    fmt="o", ms=3.4, lw=1.0, color=c, capsize=1.8,
                    label="%s (min P=%.1e)" % (gene, g["p"].min()))
        sig = (g["pass_fdr_endpoint"].values == True)
        ax.plot(g["b"].values[sig], y[sig], "o", ms=6.0, mfc="none", mec=c, mew=1.0)
    ax.axvline(0, color="k", lw=0.8, ls="--")
    ax.set_yticks(np.arange(len(eps)))
    ax.set_yticklabels([SHORT[e] for e in eps], fontsize=7.8)
    ax.set_xlabel("Causal effect of 1-SD higher hepatic expression (log-OR)", fontsize=8.5)
    ax.set_title("b  Genetically predicted hepatic expression → liver phenotypes", fontsize=9.6)
    ax.legend(fontsize=7.8, loc="lower right", frameon=False)
    ax.grid(axis="x", ls=":", lw=0.5, alpha=0.6)
    ax.set_ylim(-0.8, len(eps) - 0.2)

    ax = fig.add_subplot(gs[0, 2])
    t2 = T4.sort_values(["n_fdr", "min_p"], ascending=[False, True]).head(15)
    eq = pd.read_csv(os.path.join(RES, "liver_eqtl_snp_gene.tsv"), sep="\t")
    minpx = eq.groupby("symbol")["pval_nominal"].min()
    xs_ = t2["symbol"].map(minpx).values
    ax.scatter(xs_, t2["n_fdr"], s=26,
               c=["#C0392B" if s in ("FADS3", "MBOAT7") else "#7F8C8D" for s in t2["symbol"]])
    for sym, xv, yv in zip(t2["symbol"], xs_, t2["n_fdr"]):
        if sym in ("FADS3", "MBOAT7"):
            ax.annotate(sym, (xv, yv), xytext=(-5, 5), textcoords="offset points",
                        fontsize=8, fontweight="bold", ha="right")
    ax.set_xscale("log"); ax.invert_xaxis()
    ax.set_xlabel("Strongest liver cis-eQTL P", fontsize=8.5)
    ax.set_ylabel("No. of liver endpoints (FDR<0.05)", fontsize=8.5)
    ax.set_title("c  eQTL strength vs\nendpoint convergence", fontsize=9.6)
    ax.grid(ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Convergent metabolite → liver gene → disease chain (GTEx v8 liver cis-eQTL instruments)",
                 fontsize=11, y=1.02)
    p = os.path.join(FIG, "Fig3_metabolite_gene_disease_chain.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig)
    print("Fig3 →", p)
    return p


# ================= Figure 4 =================
def fig4():
    d = pd.read_csv(os.path.join(RES, "specificity_power_diagnosis.tsv"), sep="\t")
    pc = json.load(open(os.path.join(RES, "specificity_power_conditioned.json")))
    lo = pd.read_csv(os.path.join(RES, "loo_summary.tsv"), sep="\t")
    fig = plt.figure(figsize=(13.6, 4.4))
    gs = fig.add_gridspec(1, 3, wspace=0.34)

    ax = fig.add_subplot(gs[0, 0])
    x = np.log10(d["n_cases"].values); y = d["hit_rate"].values
    for _, r in d.iterrows():
        ax.scatter(np.log10(r["n_cases"]), r["hit_rate"], s=30,
                   color=GC[r["group"]], zorder=3, edgecolor="white", lw=0.5)
    b = np.polyfit(x, y, 1); xs = np.linspace(x.min(), x.max(), 50)
    ax.plot(xs, np.polyval(b, xs), "k--", lw=1.0)
    ax.set_xlabel("log$_{10}$(number of cases)", fontsize=8.6)
    ax.set_ylabel("Nominal hit rate (P < 0.05)", fontsize=8.6)
    ax.set_title("a  Detection rate is driven by power\n(Kendall τ = 0.545, P = 5.7×10$^{-4}$)",
                 fontsize=9.4)
    ax.grid(ls=":", lw=0.5, alpha=0.6)
    ax.legend(handles=[Line2D([], [], marker="o", ls="", color=GC[g], label=g)
                       for g in ("liver", "metabolic", "control")],
              fontsize=7.6, frameon=False)

    ax = fig.add_subplot(gs[0, 1])
    obs3 = pc["power_conditioned_permutation"]["n_metab_liver_ge3"]
    obs2 = pc["power_conditioned_permutation"]["mean_n_liver_of_top20"]
    r3 = obs3["observed"] / obs3["null_mean"]
    r2 = obs2["observed"] / obs2["null_mean"]
    ax.bar([0, 1], [r3, r2], width=0.5, color=["#C0392B", "#1F6FB2"])
    ax.axhline(1.0, color="k", ls="--", lw=1.2)
    ax.text(1.42, 1.03, "null expectation", fontsize=7.6, ha="right", va="bottom")
    ax.annotate("%d vs %.1f\n(null)" % (obs3["observed"], obs3["null_mean"]),
                (0, r3), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=7.4)
    ax.annotate("%.2f vs %.2f\n(null)" % (obs2["observed"], obs2["null_mean"]),
                (1, r2), xytext=(0, 6), textcoords="offset points", ha="center", fontsize=7.4)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["metabolites shared\nin ≥3 liver endpoints",
                        "mean liver hits\n(top 20 metabolites)"], fontsize=7.8)
    ax.set_ylabel("Observed / power-conditioned null", fontsize=8.6)
    ax.set_ylim(0, 2.25)
    ax.set_title("b  Cross-endpoint sharing exceeds\npower-conditioned null (P < 10$^{-4}$)",
                 fontsize=9.4)
    ax.text(0.5, 2.12, "both P < 10⁻⁴ (5,000 permutations)", ha="center", fontsize=7.6,
            color="#444444")
    ax.grid(axis="y", ls=":", lw=0.5, alpha=0.6)

    ax = fig.add_subplot(gs[0, 2])
    s = lo[lo["ivw_p"] < 0.05]
    ax.hist(100 * s["max_abs_rel_change"], bins=34, color="#8E44AD", alpha=0.82)
    ax.axvline(100 * s["max_abs_rel_change"].median(), color="k", ls="--", lw=1.0,
               label="median %.0f%%" % (100 * s["max_abs_rel_change"].median()))
    ax.set_xlabel("Max |Δβ|/|β| across leave-one-out folds (%)", fontsize=8.6)
    ax.set_ylabel("Significant metabolite–endpoint pairs", fontsize=8.6)
    ax.set_title("c  Leave-one-out sensitivity\n(%.0f%% direction-stable, n=%d)"
                 % (100 * lo.loc[lo["ivw_p"] < 0.05, "sign_stable"].mean(), len(s)),
                 fontsize=9.4)
    ax.legend(fontsize=7.8, frameon=False)
    ax.grid(ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Sensitivity analyses: power confounding, sharing enrichment and instrument robustness",
                 fontsize=11, y=1.04)
    p = os.path.join(FIG, "Fig4_sensitivity_dashboard.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig)
    print("Fig4 →", p)
    return p


# ================= Figure 5 =================
def fig5(m, T3):
    core = ["GCST90200685", "GCST90200692", "GCST90199788", "GCST90200067",
            "GCST90200332", "GCST90200080"]
    T3i = T3.set_index("accession")
    core = [a for a in core if a in T3i.index]
    fig = plt.figure(figsize=(12.4, 5.0))
    gs = fig.add_gridspec(1, 2, width_ratios=[1.75, 1.0], wspace=0.30)
    ax = fig.add_subplot(gs[0, 0])
    ypos, ylabs = [], []
    k = 0
    for a in core:
        g = m[m["accession"] == a].set_index("endpoint").reindex(ORDER)
        for e in ORDER:
            if not np.isfinite(g.loc[e, "p"]) if e in g.index else True:
                continue
            r = g.loc[e]
            lo_, hi_ = r["b"] - 1.96 * r["se"], r["b"] + 1.96 * r["se"]
            c = GC[grp(e)]
            ax.errorbar(r["b"], k, xerr=[[r["b"] - lo_], [hi_ - r["b"]]], fmt="o", ms=3.3,
                        lw=0.9, color=c, capsize=1.6)
            if r["p"] < 0.05:
                ax.plot(r["b"], k, "o", ms=5.6, mfc="none", mec="#111111", mew=0.9)
            ypos.append(k); ylabs.append(SHORT[e]); k += 1
        k += 1.2
        ax.axhline(k - 0.7, color="#DDDDDD", lw=0.8)
    ax.axvline(0, color="k", ls="--", lw=0.8)
    ax.set_yticks(np.arange(len(ylabs)))
    ax.set_yticklabels(ylabs, fontsize=6.9)
    ax.invert_yaxis()
    ax.set_xlabel("Causal effect (log-OR per SD of metabolite)", fontsize=8.6)
    ax.set_title("Arachidonoyl-glycerophosphocholine species across all 21 endpoints\n"
                 "(open circle = nominal P < 0.05)", fontsize=9.8)
    ax.grid(axis="x", ls=":", lw=0.5, alpha=0.6)

    ax = fig.add_subplot(gs[0, 1])
    genes = ["FADS3", "MBOAT7", "LIPC", "ALDH1A2", "ANGPTL3", "UGT1A1", "SULT2A1"]
    T4 = pd.read_csv(os.path.join(RES, "M_T4_gene_layer.tsv"), sep="\t").set_index("symbol")
    gg = [g for g in genes if g in T4.index]
    vals = [T4.loc[g, "n_fdr"] for g in gg]
    ax.barh(np.arange(len(gg)), vals,
            color=["#C0392B" if g in ("FADS3", "MBOAT7") else "#7F8C8D" for g in gg],
            height=0.66)
    ax.set_yticks(np.arange(len(gg))); ax.set_yticklabels(gg, fontsize=9)
    ax.invert_yaxis()
    ax.set_xlabel("Liver endpoints with FDR < 0.05 (of 14)", fontsize=8.6)
    ax.set_title("Upstream liver genes targeted by the\nshared phospholipid species", fontsize=9.8)
    ax.grid(axis="x", ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("The shared causal core: arachidonoyl-glycerophosphocholines and their hepatic gene targets",
                 fontsize=11, y=1.03)
    p = os.path.join(FIG, "Fig5_shared_core_arachidonoyl_GPC.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig)
    print("Fig5 →", p)
    return p


if __name__ == "__main__":
    m = load_all()
    T2 = pd.read_csv(os.path.join(RES, "M_T2_significant_pairs.tsv"), sep="\t")
    T3 = pd.read_csv(os.path.join(RES, "M_T3_shared_metabolites.tsv"), sep="\t")
    print("合并效果表：%d 行" % len(m))
    fig1(m, T2); fig2(); fig3(); fig4(); fig5(m, T3)
    print("\n全部图件出齐 ✅")
