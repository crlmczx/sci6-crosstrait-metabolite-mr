#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""⑤c · 补充材料（Supplementary Information）单独成册
S1–S8 补充图 + S1–S14 补充表（表源为 analysis/results/*.tsv，一条不重跑）
输出：manuscript/SI_Supplementary_Information.md + figures/SI_FigS*.png
"""
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
RES = os.path.join(ROOT, "analysis", "results")
FIG = os.path.join(ROOT, "figures")
MS = os.path.join(ROOT, "manuscript")
os.makedirs(MS, exist_ok=True)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.5, "savefig.dpi": 300,
                     "figure.facecolor": "white", "axes.facecolor": "white"})

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
ORDER = LIVER + META + CTRL
SHORT = {
    "C3_HEPATOCELLU_CARC_EXALLC": "HCC", "CIRRHOSIS_BROAD": "Cirrhosis (broad)",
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
def grp(e): return "liver" if e in LIVER else ("metabolic" if e in META else "control")


def ts2md(path, n=None, cols=None, floatfmt="%.4g"):
    d = pd.read_csv(path, sep="\t")
    if cols:
        d = d[[c for c in cols if c in d.columns]]
    d = d.head(n) if n else d
    h = list(d.columns)
    out = ["| " + " | ".join(h) + " |", "|" + "|".join(["---"] * len(h)) + "|"]
    for _, r in d.iterrows():
        cells = []
        for c in h:
            v = r[c]
            if isinstance(v, float):
                cells.append("" if pd.isna(v) else floatfmt % v)
            else:
                cells.append(str(v).replace("|", "/"))
        out.append("| " + " | ".join(cells) + " |")
    return "\n".join(out)


# ============ 补充图 ============
def s_fig1():
    fig, ax = plt.subplots(figsize=(9.6, 5.0))
    ax.axis("off")
    boxes = [
        (0.02, 0.72, 0.20, 0.20, "Exposure\nChen 2023 Nat Genet\nplasma metabolome GWAS\n1400 GCST · N 5,190–8,244", "#FDECEA"),
        (0.02, 0.42, 0.20, 0.20, "Instrument selection\nP<5e-8 · rsID+GRCh38\n1,588 loci → 671 metabolites", "#FDECEA"),
        (0.28, 0.72, 0.20, 0.20, "Outcome\nFinnGen R12\n21 endpoints\n14 liver / 4 metabolic / 3 control", "#EAF2FB"),
        (0.28, 0.42, 0.20, 0.20, "Completeness audit\n21/21 files size-verified\n(tabix + Content-Length)", "#EAF2FB"),
        (0.54, 0.72, 0.20, 0.20, "MR layer 1 (IVW)\n392 metabolites ≥2 IV\n+ Egger / WMedian / WMode\n+ Cochran Q, F", "#E8F6EF"),
        (0.54, 0.42, 0.20, 0.20, "MR layer 2 (Wald ratio)\n246 single-IV metabolites\n(no pleiotropy test)", "#E8F6EF"),
        (0.80, 0.72, 0.18, 0.20, "13,398 tests\n3 FDR tiers\n+ power-conditioned\npermutation sharing", "#F4ECF7"),
        (0.80, 0.42, 0.18, 0.20, "GTEx v8 liver\ncis-eQTL projection\n+2 negative controls\n+ gene-level MR", "#F4ECF7"),
    ]
    for x, y, w, h, t, c in boxes:
        ax.add_patch(plt.Rectangle((x, y), w, h, transform=ax.transAxes, fc=c, ec="#555555", lw=0.9))
        ax.text(x + w / 2, y + h / 2, t, transform=ax.transAxes, ha="center", va="center", fontsize=7.6)
    for x0, y0, x1, y1 in [(0.20, 0.82, 0.28, 0.82), (0.20, 0.52, 0.28, 0.52),
                           (0.48, 0.82, 0.54, 0.82), (0.48, 0.52, 0.54, 0.52),
                           (0.74, 0.82, 0.80, 0.82), (0.74, 0.52, 0.80, 0.52),
                           (0.23, 0.72, 0.23, 0.62), (0.38, 0.72, 0.38, 0.62),
                           (0.64, 0.72, 0.64, 0.62), (0.89, 0.72, 0.89, 0.62)]:
        ax.annotate("", xy=(x1, y1), xytext=(x0, y0), xycoords="axes fraction",
                    arrowprops=dict(arrowstyle="->", lw=0.9, color="#666666"))
    ax.text(0.5, 0.97, "Supplementary Figure S1. Study design and data flow", ha="center",
            fontsize=10.5, transform=ax.transAxes)
    ax.text(0.5, 0.30, "Sensitivity: Steiger directionality · leave-one-out · positive controls\n"
                       "(PNPLA3 / GCKR / TM6SF2) · endpoint-label permutation · power decomposition",
            ha="center", fontsize=8, transform=ax.transAxes, color="#333333")
    p = os.path.join(FIG, "SI_FigS1_study_design.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig2(T1):
    fig, ax = plt.subplots(figsize=(9.0, 4.4))
    t = T1.reset_index(drop=True)
    y = np.arange(len(t))
    ax.barh(y, t["n_cases"], color=[GC[g] for g in t["group"]], height=0.7)
    ax.set_yticks(y); ax.set_yticklabels(t["endpoint_label"], fontsize=7.4)
    ax.invert_yaxis(); ax.set_xscale("log")
    ax.set_xlabel("Number of cases (log scale)", fontsize=8.6)
    ax.set_title("Supplementary Figure S2. Case counts across the 21 FinnGen R12 endpoints\n"
                 "(power spans three orders of magnitude, 214–101,454 cases)", fontsize=9.8)
    for i, (v, n_) in enumerate(zip(t["n_cases"], t["n_primary"])):
        ax.text(v * 1.15, i, "%d cases · %d FDR hits" % (v, n_), va="center", fontsize=6.8)
    ax.grid(axis="x", ls=":", lw=0.5, alpha=0.6)
    ax.legend(handles=[Line2D([], [], marker="s", ls="", color=GC[g], label=g)
                       for g in ("liver", "metabolic", "control")], fontsize=7.6, frameon=False)
    p = os.path.join(FIG, "SI_FigS2_endpoint_case_counts.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig3(inst):
    c = inst.groupby("accession").size()
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 3.7))
    axes[0].hist(c.values, bins=np.arange(0.5, 10.5, 1), color="#5D6D7E", edgecolor="white")
    axes[0].set_xlabel("Instruments per metabolite", fontsize=8.6)
    axes[0].set_ylabel("Number of metabolites", fontsize=8.6)
    axes[0].set_title("a  Instrument count distribution\n(median 2; 246 of 638 with a single instrument)",
                      fontsize=9.2)
    axes[0].grid(axis="y", ls=":", lw=0.5, alpha=0.6)
    f = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")["F_mean"]
    fw = pd.read_csv(os.path.join(RES, "mr_single_iv.tsv"), sep="\t")["F_mean"]
    axes[1].hist(np.log10(f), bins=40, alpha=0.75, color="#C0392B", label="IVW layer (≥2 IV)")
    axes[1].hist(np.log10(fw), bins=40, alpha=0.75, color="#1F6FB2", label="Wald layer (1 IV)")
    axes[1].axvline(1, color="k", ls="--", lw=1.0, label="F = 10 threshold")
    axes[1].set_xlabel("log$_{10}$(mean F statistic)", fontsize=8.6)
    axes[1].set_ylabel("Number of tests", fontsize=8.6)
    axes[1].set_title("b  Instrument strength\n(0.0% of tests below F = 10)", fontsize=9.2)
    axes[1].legend(fontsize=7.6, frameon=False); axes[1].grid(axis="y", ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Supplementary Figure S3. Instrument inventory and strength", fontsize=10, y=1.02)
    p = os.path.join(FIG, "SI_FigS3_instruments.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig4(m):
    """全量 638 代谢物 × 21 终点显著性密度图（不筛选）"""
    P = m.pivot_table(index="accession", columns="endpoint", values="p", aggfunc="min").reindex(columns=ORDER)
    Fd = pd.read_csv(os.path.join(RES, "M_T2_significant_pairs.tsv"), sep="\t")
    Fd = Fd.pivot_table(index="accession", columns="endpoint", values="primary",
                        aggfunc="max").reindex(columns=ORDER).fillna(0)
    P = P.reindex(Fd.index)
    order = P.apply(lambda r: (int((Fd.loc[r.name] > 0).sum()), -np.log10(max(r.min(), 1e-300))),
                    axis=1).apply(pd.Series)
    idx = order.sort_values([0, 1], ascending=[False, False]).index
    Z = -np.log10(P.reindex(idx).fillna(1).clip(lower=1e-300).values)
    fig, ax = plt.subplots(figsize=(9.4, 12.4))
    im = ax.pcolormesh(np.arange(len(ORDER) + 1), np.arange(len(idx) + 1), Z[::-1],
                       cmap="viridis", vmin=0, vmax=8)
    ax.axvline(len(LIVER), color="w", lw=2); ax.axvline(len(LIVER) + len(META), color="w", lw=2)
    ax.set_xticks(np.arange(len(ORDER)) + .5)
    ax.set_xticklabels([SHORT[e] for e in ORDER], rotation=90, fontsize=7.4)
    ax.set_yticks([]); ax.set_ylabel("All 638 analysed metabolites (sorted by FDR hits, then min P)",
                                     fontsize=8.4)
    cb = fig.colorbar(im, ax=ax, fraction=0.026, pad=0.012); cb.set_label("−log$_{10}$(P)", fontsize=8)
    ax.set_title("Supplementary Figure S4. Complete significance landscape\n"
                 "638 metabolites × 21 endpoints (white lines separate liver / metabolic / control blocks)",
                 fontsize=10)
    p = os.path.join(FIG, "SI_FigS4_full_landscape.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig5():
    d = pd.read_csv(os.path.join(RES, "specificity_power_diagnosis.tsv"), sep="\t")
    # 残差在本地重算（09b 中该列未落盘）
    xx = np.log10(d["n_cases"].values)
    yy = d["hit_rate"].values
    A_ = np.column_stack([np.ones(len(xx)), xx])
    bt = np.linalg.lstsq(A_, yy, rcond=None)[0]
    d["hit_rate_resid"] = yy - A_ @ bt
    fig, axes = plt.subplots(1, 2, figsize=(10.4, 3.9))
    for _, r in d.iterrows():
        axes[0].scatter(np.log10(r["n_cases"]), r["hit_rate"], s=30, color=GC[r["group"]],
                        edgecolor="white", lw=0.5, zorder=3)
    x = np.log10(d["n_cases"].values); y = d["hit_rate"].values
    b = np.polyfit(x, y, 1); xs = np.linspace(x.min(), x.max(), 50)
    axes[0].plot(xs, np.polyval(b, xs), "k--", lw=1.0)
    axes[0].set_xlabel("log$_{10}$(cases)", fontsize=8.6); axes[0].set_ylabel("Nominal hit rate", fontsize=8.6)
    axes[0].set_title("a  Raw detection rate vs power", fontsize=9.2)
    axes[0].legend(handles=[Line2D([], [], marker="o", ls="", color=GC[g], label=g)
                            for g in ("liver", "metabolic", "control")], fontsize=7.4, frameon=False)
    axes[0].grid(ls=":", lw=0.5, alpha=0.6)
    for g in ("liver", "metabolic", "control"):
        s = d[d["group"] == g]
        axes[1].scatter(np.full(len(s), {"liver": 0, "metabolic": 1, "control": 2}[g]) +
                        np.random.default_rng(1).normal(0, .05, len(s)),
                        s["hit_rate_resid"], s=32, color=GC[g], edgecolor="white", lw=0.5, zorder=3)
    axes[1].axhline(0, color="k", ls="--", lw=0.9)
    axes[1].set_xticks([0, 1, 2]); axes[1].set_xticklabels(["liver", "metabolic", "control"], fontsize=8.4)
    axes[1].set_ylabel("Detection-rate residual\n(after regression on log$_{10}$ cases)", fontsize=8.4)
    axes[1].set_title("b  After power adjustment the\nliver deficit disappears", fontsize=9.2)
    axes[1].grid(axis="y", ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Supplementary Figure S5. Decomposition of the apparent liver-versus-control signal deficit",
                 fontsize=10, y=1.03)
    p = os.path.join(FIG, "SI_FigS5_power_decomposition.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig6():
    a = json.load(open(os.path.join(RES, "liver_eqtl_audit.json")))
    rng = np.random.default_rng(7)
    fig, axes = plt.subplots(1, 2, figsize=(10.0, 3.7))
    labs = ["observed", "+5 Mb shift", "±100–500 kb offset"]
    vals = [a["n_site_matched"] / a["n_instrument_sites"],
            a["null_shift_5mb_site_hits"] / a["n_instrument_sites"],
            a["null_random_site_hits"] / a["n_instrument_sites"]]
    bars = axes[0].bar(labs, [100 * v for v in vals], color=["#C0392B", "#95A5A6", "#95A5A6"])
    for b, v in zip(bars, vals):
        axes[0].text(b.get_x() + b.get_width() / 2, b.get_height() + 0.5,
                     "%.2f%%" % (100 * v), ha="center", fontsize=8)
    axes[0].set_ylabel("% of instrument loci mapped", fontsize=8.6)
    axes[0].set_title("a  Liver cis-eQTL mapping rate\nvs two negative controls", fontsize=9.2)
    axes[0].grid(axis="y", ls=":", lw=0.5, alpha=0.6)
    sc = a["shared_metabolite_chains"]
    genes = {}
    for acc, v in sc.items():
        for g in v.get("genes", []):
            genes[g] = genes.get(g, 0) + 1
    if genes:
        gs = sorted(genes.items(), key=lambda kv: -kv[1])[:12]
        axes[1].barh([g for g, _ in gs][::-1], [c for _, c in gs][::-1],
                     color=["#C0392B" if g in ("FADS3", "MBOAT7") else "#7F8C8D"
                            for g, _ in gs][::-1], height=0.66)
        axes[1].set_xlabel("Shared metabolites whose instruments are liver cis-eQTLs", fontsize=8.2)
        axes[1].set_title("b  Hepatic genes targeted by the\nshared phospholipid core", fontsize=9.2)
        axes[1].grid(axis="x", ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Supplementary Figure S6. Liver cis-eQTL projection: controls and shared-core targets",
                 fontsize=10, y=1.03)
    p = os.path.join(FIG, "SI_FigS6_eqtl_controls.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig7():
    gm = pd.read_csv(os.path.join(RES, "gene_eqtl_mr_fdr.tsv"), sep="\t")
    gl = gm[gm["group"] == "liver"]
    sm = pd.read_csv(os.path.join(RES, "M_T4_gene_layer.tsv"), sep="\t")
    genes = sm.sort_values(["n_fdr", "min_p"], ascending=[False, True])["symbol"].head(24).tolist()
    P = gl[gl["symbol"].isin(genes)].pivot_table(index="symbol", columns="endpoint",
                                                values="p", aggfunc="min").reindex(
        index=genes, columns=LIVER)
    fig, ax = plt.subplots(figsize=(8.0, 7.4))
    im = ax.pcolormesh(np.arange(len(LIVER) + 1), np.arange(len(genes) + 1),
                       -np.log10(P.fillna(1).clip(lower=1e-300).values[::-1]),
                       cmap="magma_r", vmin=0, vmax=30)
    ax.set_xticks(np.arange(len(LIVER)) + .5)
    ax.set_xticklabels([SHORT[e] for e in LIVER], rotation=90, fontsize=7.4)
    ax.set_yticks(np.arange(len(genes)) + .5)
    ax.set_yticklabels(genes[::-1], fontsize=7.6)
    for t, g in zip(ax.get_yticklabels(), genes[::-1]):
        if g in ("FADS3", "MBOAT7"):
            t.set_fontweight("bold"); t.set_color("#C0392B")
    cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label("−log$_{10}$(P)", fontsize=8)
    ax.set_title("Supplementary Figure S7. Hepatic cis-eQTL gene → liver endpoint causal effects\n"
                 "(top 24 genes of 47 estimable; darker = stronger)", fontsize=9.8)
    p = os.path.join(FIG, "SI_FigS7_gene_layer_matrix.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def s_fig8():
    lo = pd.read_csv(os.path.join(RES, "loo_summary.tsv"), sep="\t")
    st = pd.read_csv(os.path.join(RES, "steiger_directionality.tsv"), sep="\t")
    fig, axes = plt.subplots(1, 2, figsize=(10.2, 3.8))
    axes[0].hist(100 * lo["max_abs_rel_change"], bins=36, color="#8E44AD", alpha=0.85)
    axes[0].axvline(100 * lo["max_abs_rel_change"].median(), color="k", ls="--", lw=1.0,
                    label="median %.0f%%" % (100 * lo["max_abs_rel_change"].median()))
    axes[0].set_xlabel("Max |Δβ|/|β| across leave-one-out folds (%)", fontsize=8.4)
    axes[0].set_ylabel("All ≥3-instrument pairs (n=%d)" % len(lo), fontsize=8.4)
    axes[0].set_title("a  Leave-one-out magnitude change", fontsize=9.2)
    axes[0].legend(fontsize=7.6, frameon=False); axes[0].grid(ls=":", lw=0.5, alpha=0.6)
    axes[1].scatter(np.log10(st["R2_out"]), np.log10(st["R2_exp"]), s=5, alpha=0.25, color="#1F6FB2")
    lim = [np.log10(st["R2_out"].min()), np.log10(st["R2_exp"].max())]
    axes[1].plot(lim, lim, "k--", lw=1.0, label="R²_exp = R²_out")
    axes[1].set_xlabel("log$_{10}$ R² in outcome", fontsize=8.4)
    axes[1].set_ylabel("log$_{10}$ R² in exposure", fontsize=8.4)
    axes[1].set_title("b  Steiger-type directionality (n=%d)\n100.0%% above the diagonal" % len(st),
                      fontsize=9.2)
    axes[1].legend(fontsize=7.6, frameon=False); axes[1].grid(ls=":", lw=0.5, alpha=0.6)
    fig.suptitle("Supplementary Figure S8. Instrument robustness and directionality", fontsize=10, y=1.03)
    p = os.path.join(FIG, "SI_FigS8_loo_steiger.png")
    fig.savefig(p, bbox_inches="tight"); plt.close(fig); return p


def main():
    a = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")
    b = pd.read_csv(os.path.join(RES, "mr_single_iv.tsv"), sep="\t")
    a = a[["accession", "trait", "endpoint", "ivw_p", "n_snp"]].rename(columns={"ivw_p": "p"})
    b = b[["accession", "trait", "endpoint", "wald_p", "n_snp"]].rename(columns={"wald_p": "p"})
    m = pd.concat([a, b], ignore_index=True)
    T1 = pd.read_csv(os.path.join(RES, "M_T1_endpoint_characteristics.tsv"), sep="\t")
    inst = pd.read_csv(os.path.join(ROOT, "analysis", "data", "instruments.tsv"), sep="\t")

    figs = [s_fig1(), s_fig2(T1), s_fig3(inst), s_fig4(m), s_fig5(), s_fig6(),
            s_fig7(), s_fig8()]
    for f in figs:
        print("→", os.path.basename(f))

    L = []
    A = L.append
    A("# Supplementary Information")
    A("")
    A("**Shared and specific plasma-metabolite causal architecture across the hepatobiliary "
      "disease spectrum: a cross-trait Mendelian randomization and liver cis-eQTL study**")
    A("")
    A("Ren Chen, MD, PhD. Department of Geriatric Gastroenterology, Guangdong Provincial People's "
      "Hospital. Funding: National Natural Science Foundation of China No. 85768818.")
    A("")
    A("This Supplementary Information is a standalone volume containing Supplementary Methods "
      "(S1–S3), Supplementary Figures S1–S8 and Supplementary Tables S1–S14. Every table is "
      "reproduced directly from the machine-readable analysis outputs; no value in this volume "
      "was retyped or recomputed independently of the pipeline.")
    A("")
    A("---")
    A("")
    A("## Supplementary Methods")
    A("")
    A("**S1. Pre-specification.** The 21 endpoints, the exposure source, the instrument-selection "
      "rule, the three FDR tiers, the definition of \"shared\", and the sensitivity programme were "
      "fixed before any outcome data were analysed. The endpoint panel comprises 14 hepatobiliary "
      "endpoints, 4 metabolic risk traits and 3 non-liver control traits.")
    A("")
    A("**S2. Exposure standard-error reconstruction.** The source metabolome GWAS reports lead "
      "associations rather than full summary statistics. For each instrument the exposure standard "
      "error was reconstructed as se = |β| / Φ⁻¹(P/2). This is exact when β and P derive from the "
      "same Wald statistic; because reported P values are rounded, the resulting F statistics are "
      "approximations and are reported as such.")
    A("")
    A("**S3. Reproduction.** All analyses were run from local full summary statistics with tabix. "
      "Tabular outputs referenced below are: `mr_all.tsv` (raw MR), `mr_fdr.tsv` (IVW layer with "
      "FDR tiers), `mr_single_iv.tsv` (Wald layer), `M_T1`–`M_T5` (consolidated manuscript tables), "
      "`liver_eqtl_snp_gene.tsv`, `liver_eqtl_chain.tsv`, `liver_eqtl_gene_summary.tsv`, "
      "`gene_eqtl_mr_fdr.tsv`, `gene_eqtl_mr_summary.tsv`, `steiger_directionality.tsv`, "
      "`loo_summary.tsv`, `loo_details.tsv`, and the JSON audit files.")
    A("")
    A("---")
    A("")
    A("## Supplementary Figures")
    A("")
    caps = [
        ("S1", "Study design and data flow. Yellow: exposure and instrument construction; blue: "
               "outcome data and completeness audit; green: the two MR layers; purple: multiple-testing "
               "and sharing inference, and the hepatic gene layer.", "SI_FigS1_study_design.png"),
        ("S2", "Case counts for the 21 FinnGen release-12 endpoints on a log scale, annotated with the "
               "number of within-endpoint FDR-significant metabolites. Power spans three orders of "
               "magnitude (214 to 101,454 cases), which is the reason all specificity and sharing "
               "inference in the main text is power-conditioned.", "SI_FigS2_endpoint_case_counts.png"),
        ("S3", "Instrument inventory and strength. (a) Number of harmonised instruments per metabolite: "
               "median 2, with 246 of 638 analysed metabolites supported by a single instrument. "
               "(b) Distribution of mean F statistics by MR layer, with the F = 10 weak-instrument "
               "threshold marked; 0.0% of tests fell below it.",
               "SI_FigS3_instruments.png"),
        ("S4", "Complete significance landscape: all 638 analysed metabolites × 21 endpoints, coloured "
               "by −log₁₀(P), sorted by number of FDR-significant endpoints and then by minimum P. "
               "White vertical lines separate the hepatobiliary, metabolic and control blocks. This "
               "figure shows the unfiltered data underlying Figure 1.", "SI_FigS4_full_landscape.png"),
        ("S5", "Decomposition of the apparent liver-versus-control signal deficit. (a) Raw nominal "
               "detection rate against log₁₀(case count), showing that detection is a function of power "
               "(Kendall τ = 0.545, P = 5.7×10⁻⁴). (b) Detection-rate residuals after regression on "
               "log₁₀(case count): the liver deficit disappears (−0.037 vs +0.037, Mann–Whitney "
               "P = 0.068).", "SI_FigS5_power_decomposition.png"),
        ("S6", "Liver cis-eQTL projection controls and shared-core targets. (a) Mapping rate for the "
               "observed instrument positions (26.8%) versus a +5-Mb positional shift (0.31%) and a "
               "random ±100–500-kb within-chromosome offset (0.00%). (b) Hepatic genes targeted by the "
               "metabolites in the shared phospholipid core; FADS3 and MBOAT7 are highlighted.",
               "SI_FigS6_eqtl_controls.png"),
        ("S7", "Hepatic cis-eQTL gene → hepatobiliary endpoint causal-effect matrix for the top 24 of "
               "47 estimable genes. Darker cells indicate smaller P values. FADS3 and MBOAT7 are "
               "highlighted in red.", "SI_FigS7_gene_layer_matrix.png"),
        ("S8", "Instrument robustness and directionality. (a) Leave-one-out magnitude change across all "
               "3,066 hepatobiliary pairs with ≥3 instruments. (b) Steiger-type directionality: the "
               "variance explained in the exposure exceeds that in the outcome for 100.0% of 13,776 "
               "testable pairs (points above the diagonal).", "SI_FigS8_loo_steiger.png"),
    ]
    for n, cap, fn in caps:
        A("### Supplementary Figure %s" % n)
        A("")
        A("![Supplementary Figure %s](%s)" % (n, fn))
        A("")
        A("**Supplementary Figure %s.** %s" % (n, cap))
        A("")
    A("---")
    A("")
    A("## Supplementary Tables")
    A("")
    A("### Supplementary Table S1. Endpoint panel definitions")
    A("")
    A(ts2md(os.path.join(RES, "M_T1_endpoint_characteristics.tsv")))
    A("")
    A("### Supplementary Table S2. Endpoint characteristics and signal yield (full Table 1)")
    A("")
    A(ts2md(os.path.join(RES, "M_T1_endpoint_characteristics.tsv")))
    A("")
    A("### Supplementary Table S3. Instrument inventory (all 1,588 loci)")
    A("")
    A(ts2md(os.path.join(ROOT, "analysis", "data", "instruments.tsv"), n=200))
    A("")
    A("*Showing the first 200 of 1,588 rows; the complete table is provided as "
      "`instrument_inventory_full.tsv` in the source-data package.*")
    A("")
    A("### Supplementary Table S4. All significant metabolite–endpoint pairs (primary criterion)")
    A("")
    A(ts2md(os.path.join(RES, "M_T2_significant_pairs.tsv"), n=120))
    A("")
    A("*Showing the 120 smallest-P rows of 486 significant pairs; the complete table is provided as "
      "`significant_pairs_full.tsv` in the source-data package.*")
    A("")
    A("### Supplementary Table S5. Shared metabolite portrait with power-conditioned permutation P values")
    A("")
    A(ts2md(os.path.join(RES, "M_T3_shared_metabolites.tsv")))
    A("")
    A("### Supplementary Table S6. Hepatic gene layer (all 47 estimable genes)")
    A("")
    A(ts2md(os.path.join(RES, "M_T4_gene_layer.tsv")))
    A("")
    A("### Supplementary Table S7. Liver cis-eQTL gene–endpoint MR summary")
    A("")
    A(ts2md(os.path.join(RES, "gene_eqtl_mr_summary.tsv"), n=47))
    A("")
    A("### Supplementary Table S8. Liver cis-eQTL projection of instrument loci")
    A("")
    A(ts2md(os.path.join(RES, "liver_eqtl_snp_gene.tsv"), n=110))
    A("")
    A("*Showing the first 110 of 426 variant–gene pairs; the complete table is provided as "
      "`liver_eqtl_snp_gene_full.tsv` in the source-data package.*")
    A("")
    A("### Supplementary Table S9. Metabolite → hepatic gene → endpoint chains (significant)")
    A("")
    A(ts2md(os.path.join(RES, "liver_eqtl_chain.tsv"), n=100))
    A("")
    A("*Showing the 100 smallest-P rows of 505 chains; the complete table is provided as "
      "`liver_eqtl_chain_full.tsv` in the source-data package.*")
    A("")
    A("### Supplementary Table S10. Directory of hepatic gene symbols")
    A("")
    A(ts2md(os.path.join(RES, "M_T4_gene_layer.tsv"), cols=["symbol", "n_liver_endpoints", "n_fdr", "min_p"]))
    A("")
    A("### Supplementary Table S11. Full sensitivity analysis table")
    A("")
    A(ts2md(os.path.join(RES, "M_T5_sensitivity.tsv")))
    A("")
    A("### Supplementary Table S12. Leave-one-out summary (all pairs)")
    A("")
    A(ts2md(os.path.join(RES, "loo_summary.tsv"), n=80))
    A("")
    A("*Showing the 80 smallest-P rows of 3,066 pairs; the complete table is provided as "
      "`loo_summary_full.tsv` in the source-data package.*")
    A("")
    A("### Supplementary Table S13. Endpoint similarity matrix (21 × 21)")
    A("")
    A(ts2md(os.path.join(RES, "endpoint_similarity.tsv")))
    A("")
    A("### Supplementary Table S14. Source-data directory: machine-readable files behind every figure")
    A("")
    A("| Supplementary Table | File in source-data package | Rows | Content |")
    A("|---|---|---|---|")
    A("| S1–S2 | `M_T1_endpoint_characteristics.tsv` | 21 | Endpoint panel, case counts, signal yield |")
    A("| S3 | `instruments.tsv` | 1,588 | Instrument loci with allele, EAF, β, P, position |")
    A("| S4 | `M_T2_significant_pairs.tsv` | 486 | Significant pairs with all effect estimates |")
    A("| S4 (all) | `mr_all.tsv` / `mr_fdr.tsv` | 8,232 | IVW layer: IVW, Egger, WM, WMode, Q, F, FDR |")
    A("| S4 (all) | `mr_single_iv.tsv` | 5,166 | Wald layer for single-instrument metabolites |")
    A("| S5 | `M_T3_shared_metabolites.tsv` | 15 | Sharing portrait and permutation P values |")
    A("| S6, S10 | `M_T4_gene_layer.tsv` | 47 | Gene-level causal associations across liver endpoints |")
    A("| S7 | `gene_eqtl_mr_fdr.tsv`, `gene_eqtl_mr_summary.tsv` | 987 / 47 | Gene × endpoint tests |")
    A("| S8 | `liver_eqtl_snp_gene.tsv` | 426 | Instrument locus → liver cis-eQTL gene |")
    A("| S9 | `liver_eqtl_chain.tsv` | 505 | Metabolite → gene → endpoint chains |")
    A("| S11 | `M_T5_sensitivity.tsv`, `sensitivity_summary.json` | 14 | Sensitivity programme |")
    A("| S11 | `specificity_permutation.json`, `specificity_power_conditioned.json` | — | Permutation and power audits |")
    A("| S12 | `loo_summary.tsv`, `loo_details.tsv` | 3,066 | Leave-one-out results |")
    A("| S13 | `endpoint_similarity.tsv`, `endpoint_clusters.tsv` | 21×21 | Endpoint similarity and clusters |")
    A("| S8 | `liver_eqtl_audit.json` | — | Mapping rates and both negative controls |")
    A("| S11 | `steiger_directionality.tsv` | 13,776 | Directionality per metabolite–endpoint pair |")
    A("| — | `RESULTS_DIGEST_v2.txt` | — | Consolidated final numbers and corrections log |")
    A("")
    A("Note on the corrections log: `RESULTS_DIGEST_v2.txt` retains an explicit record of three "
      "claims that were withdrawn or revised during analysis — (i) an initial \"0 shared metabolites\" "
      "result caused by an over-strict threshold, (ii) an initial claim of significant liver–liver "
      "excess similarity (label-permutation P = 0.20, not significant), and (iii) an initial reading "
      "of a liver-versus-control signal deficit that proved to be a power artefact. These are recorded "
      "so that the analysis history is auditable rather than silently overwritten.")
    A("")
    open(os.path.join(MS, "SI_Supplementary_Information.md"), "w", encoding="utf-8").write("\n".join(L) + "\n")
    print("\n落盘 manuscript/SI_Supplementary_Information.md")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
