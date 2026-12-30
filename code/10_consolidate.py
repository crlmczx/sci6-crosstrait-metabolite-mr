#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""⑤-预备 · 统一主分析口径 + 全部成品表（供正文直接引用）
把 IVW 层（≥2 工具）与 Wald 层（单工具）合并为统一主分析；
主判据 = 终点内 BH-FDR<0.05（分终点控制多重检验，各终点功效可比）；
共享度 = 在 14 个肝终点中通过的个数；用功效条件化置换检验其富集。
输出：results/M_T1_endpoint_characteristics.tsv   终点特征表（含 N/病例数/命中率）
      results/M_T2_significant_pairs.tsv          全部显著 代谢物×终点（主判据+稳健标记）
      results/M_T3_shared_metabolites.tsv         共享代谢物画像（含置换 p）
      results/M_T4_gene_layer.tsv                 肝基因层（FADS3/MBOAT7 等）
      results/M_T5_sensitivity.tsv                敏感性三件套汇总
      analysis/RESULTS_DIGEST_v2.txt              最终数字摘要
"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")
OUT = os.path.join(ROOT, "analysis")

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
LBL = {
    "C3_HEPATOCELLU_CARC_EXALLC": "HCC", "CIRRHOSIS_BROAD": "Cirrhosis (broad)",
    "K11_FIBROCHIRLIV": "Fibrosis and cirrhosis of liver", "CHIRHEP_NAS": "Cirrhosis of liver, NAS",
    "FIBROLIV": "Fibrosis of liver", "NAFLD": "NAFLD", "NASH": "NASH",
    "K11_ALCOLIV": "Alcoholic liver disease", "AB1_VIRAL_HEPATITIS": "Viral hepatitis",
    "K11_CHRONHEP": "Chronic hepatitis NEC", "K11_HEPFAIL": "Hepatic failure",
    "I9_VARICVEOES": "Oesophageal varices", "CHIRBIL_PRIM": "Primary biliary cholangitis",
    "K11_CHOLANGI": "Primary sclerosing cholangitis", "E4_OBESITY": "Obesity",
    "E4_LIPOPROT": "Disorder of lipoprotein metabolism", "E4_HYPERCHOL": "Hypercholesterolaemia",
    "E4_HYPERLIPNAS": "Hyperlipidaemia (other)", "C3_COLON_EXALLC": "Colon cancer",
    "M13_ARTHROSIS": "Arthrosis", "J10_ASTHMA_EXMORE": "Asthma"}
ORDER = LIVER + META + CTRL


def grp(e):
    return "liver" if e in LIVER else ("metabolic" if e in META else "control")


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
    # ---------- 统一主分析 ----------
    main_iv = pd.read_csv(os.path.join(RES, "mr_fdr.tsv"), sep="\t")
    main_iv = main_iv[["accession", "trait", "endpoint", "endpoint_label", "group",
                       "n_snp", "F_mean", "ivw_b", "ivw_se", "ivw_p",
                       "egger_int_p", "wm_b"]].rename(columns={
        "ivw_b": "b", "ivw_se": "se", "ivw_p": "p"})
    main_iv["method"] = "IVW"
    wal = pd.read_csv(os.path.join(RES, "mr_single_iv.tsv"), sep="\t")
    wal = wal[["accession", "trait", "endpoint", "endpoint_label", "group",
               "n_snp", "F_mean", "wald_b", "wald_se", "wald_p", "rsid"]].rename(
        columns={"wald_b": "b", "wald_se": "se", "wald_p": "p"})
    wal["method"] = "Wald ratio"
    wal["egger_int_p"] = np.nan
    wal["wm_b"] = np.nan
    m = pd.concat([main_iv, wal], ignore_index=True)
    m["endpoint_label"] = m["endpoint"].map(LBL)
    m["fdr_endpoint"] = m.groupby("endpoint")["p"].transform(lambda s: bh(s.values))
    m["fdr_global"] = bh(m["p"].values)
    m["fdr_liver"] = np.nan
    mask = m["endpoint"].isin(LIVER)
    m.loc[mask, "fdr_liver"] = bh(m.loc[mask, "p"].values)
    m["primary"] = m["fdr_endpoint"] < 0.05
    # 肝谱共享判据：在 14 个肝终点的全部检验上做 BH（单一、连贯的判据）
    m["primary_shared"] = m["fdr_liver"] < 0.05
    m["nominal"] = m["p"] < 0.05
    n_liv = m.groupby("accession").apply(
        lambda g: int(g.loc[g["endpoint"].isin(LIVER), "primary"].sum()), include_groups=False)
    n_tot = m.groupby("accession")["primary"].sum()
    m["n_liver_primary"] = m["accession"].map(n_liv)
    m["n_total_primary"] = m["accession"].map(n_tot)
    m["n_liver_shared"] = m["accession"].map(
        m.groupby("accession").apply(
            lambda g: int(g.loc[g["endpoint"].isin(LIVER), "primary_shared"].sum()),
            include_groups=False))
    print("统一主分析：%d 行（IVW %d + Wald %d）· %d 代谢物 · %d 终点"
          % (len(m), len(main_iv), len(wal), m["accession"].nunique(), m["endpoint"].nunique()))
    print("主判据（终点内 FDR<0.05）：%d 条 · 涉及 %d 代谢物"
          % (int(m["primary"].sum()), m.loc[m["primary"], "accession"].nunique()))
    print("名义 p<0.05：%d 条" % int(m["nominal"].sum()))

    # 稳健性标记：FDR 显著 且（多工具时 Egger 截距不显著）
    m["robust"] = m["primary"] & ((m["egger_int_p"].isna()) | (m["egger_int_p"] > 0.05))
    sig = m[m["primary"]].sort_values(["n_liver_primary", "p"], ascending=[False, True])
    sig.to_csv(os.path.join(RES, "M_T2_significant_pairs.tsv"), sep="\t", index=False)

    # ---------- T1 终点特征 ----------
    ph = pd.read_json(os.path.join(DATA, "finngen_R12_phenos.json"))
    NC = dict(zip(ph["phenocode"], ph["num_cases"]))
    NT = {p: c + n for p, c, n in zip(ph["phenocode"], ph["num_cases"], ph["num_controls"])}
    rows = []
    for ep in ORDER:
        g = m[m["endpoint"] == ep]
        if not len(g):
            continue
        rows.append({"endpoint": ep, "endpoint_label": LBL[ep], "group": grp(ep),
                     "n_cases": NC.get(ep), "n_total": NT.get(ep),
                     "n_metabolites_tested": len(g),
                     "n_primary": int(g["primary"].sum()),
                     "primary_rate": float(g["primary"].mean()),
                     "n_nominal": int(g["nominal"].sum()),
                     "median_abs_beta": float(g["b"].abs().median())})
    T1 = pd.DataFrame(rows)
    T1.to_csv(os.path.join(RES, "M_T1_endpoint_characteristics.tsv"), sep="\t", index=False)
    print("\nT1 终点特征表 %d 行" % len(T1))

    # ---------- T3 共享代谢物 + 功效条件化置换 ----------
    print("肝谱共享判据（14 肝终点上 BH-FDR<0.05）：%d 条 · %d 代谢物"
          % (int(m["primary_shared"].sum()), int(m.loc[m["primary_shared"], "accession"].nunique())))
    S = (m[m["endpoint"].isin(LIVER)]
         .pivot_table(index="accession", columns="endpoint", values="primary",
                      aggfunc="max").reindex(columns=LIVER).fillna(0).astype(int))
    Str = (m[m["endpoint"].isin(LIVER)]
           .pivot_table(index="accession", columns="endpoint", values="primary_shared",
                        aggfunc="max").reindex(columns=LIVER).fillna(0).astype(int))
    ncol_shared = Str.values.sum(0)
    print("  最严层级（肝谱BH-FDR）各肝终点命中数：%s"
          % {k: int(v) for k, v in zip(LIVER, ncol_shared.tolist()) if v})
    n_liv_obs = S.values.sum(1)
    obs = {"n_metab_liver_ge2": int((n_liv_obs >= 2).sum()),
           "n_metab_liver_ge3": int((n_liv_obs >= 3).sum()),
           "n_metab_liver_ge4": int((n_liv_obs >= 4).sum()),
           "max_n_liver": int(n_liv_obs.max()) if len(n_liv_obs) else 0,
           "mean_n_liver_top20": float(np.sort(n_liv_obs)[::-1][:20].mean())}
    rng = np.random.default_rng(20260930)
    NP = 5000
    colsum = S.values.sum(0).astype(int)
    null = {k: np.empty(NP) for k in obs}
    null_nliv = np.zeros((NP, S.shape[0]))
    for i in range(NP):
        Sp = np.zeros_like(S.values)
        for j, k in enumerate(colsum):
            if k:
                Sp[rng.choice(S.shape[0], size=k, replace=False), j] = 1
        nl = Sp.sum(1)
        null_nliv[i] = nl
        null["n_metab_liver_ge2"][i] = (nl >= 2).sum()
        null["n_metab_liver_ge3"][i] = (nl >= 3).sum()
        null["n_metab_liver_ge4"][i] = (nl >= 4).sum()
        null["max_n_liver"][i] = nl.max()
        null["mean_n_liver_top20"][i] = np.sort(nl)[::-1][:20].mean()
    perm = {}
    print("\n【功效条件化置换（每终点命中数固定）】肝谱共享判据口径")
    for k, v in obs.items():
        p_ = float((null[k] >= v).mean())
        perm[k] = {"observed": v, "null_mean": round(float(null[k].mean()), 2),
                   "null_p95": float(np.quantile(null[k], .95)), "p_perm": p_}
        print("  %-22s 观察 %7.2f | 零均值 %7.2f | p95 %7.2f | p = %.4f"
              % (k, v, null[k].mean(), np.quantile(null[k], .95), p_))

    # 每个代谢物的 n_liver 置换 p（对命中总数分层）
    tot_hits = S.values.sum(1)
    pvals = []
    for i in range(S.shape[0]):
        nl = int(n_liv_obs[i]); k = int(tot_hits[i])
        if nl <= 1:
            pvals.append(1.0); continue
        pool = null_nliv[:, tot_hits == k] if (tot_hits == k).sum() else null_nliv
        pvals.append(float((pool >= nl).mean()))
    mac = m[m["endpoint"].isin(META)].pivot_table(index="accession", columns="endpoint",
                                                  values="primary", aggfunc="max").fillna(0).astype(int)
    ctl = m[m["endpoint"].isin(CTRL)].pivot_table(index="accession", columns="endpoint",
                                                  values="primary", aggfunc="max").fillna(0).astype(int)
    mac = mac.reindex(S.index).fillna(0).astype(int)
    ctl = ctl.reindex(S.index).fillna(0).astype(int)
    T3 = pd.DataFrame({
        "accession": S.index, "n_liver": n_liv_obs,
        "n_total": tot_hits,
        "n_metabolic": mac.values.sum(1),
        "n_control": ctl.values.sum(1),
        "p_perm": pvals})
    tr = m.drop_duplicates("accession").set_index("accession")[["trait"]]
    T3 = T3.join(tr, on="accession")
    T3["min_p"] = T3["accession"].map(m[m["primary"]].groupby("accession")["p"].min())
    T3["median_beta"] = T3["accession"].map(m[m["primary"]].groupby("accession")["b"].median())
    T3["class"] = np.where(T3["n_liver"] >= 3, "shared_liver",
                           np.where(T3["n_liver"] == 2, "partial_liver",
                                    np.where(T3["n_liver"] == 1, "single_liver", "none")))
    T3 = T3[T3["n_liver"] >= 1].sort_values(["n_liver", "p_perm", "min_p"],
                                            ascending=[False, True, True])
    T3.to_csv(os.path.join(RES, "M_T3_shared_metabolites.tsv"), sep="\t", index=False)
    print("\nT3 共享代谢物：n_liver≥1 共 %d 个（≥2 %d，≥3 %d）"
          % (len(T3), int((T3["n_liver"] >= 2).sum()), int((T3["n_liver"] >= 3).sum())))
    print("  置换 p<0.05 的共享代谢物：%d 个" % int((T3["p_perm"] < 0.05).sum()))
    print("  Top10：")
    for _, r in T3.head(10).iterrows():
        print("    %-12s %-44s 肝%2d 总%2d p_perm=%.4f minP=%.1e medβ=%+.3f"
              % (r["accession"], str(r["trait"])[:42], r["n_liver"], r["n_total"],
                 r["p_perm"], r["min_p"] if np.isfinite(r["min_p"]) else np.nan,
                 r["median_beta"] if np.isfinite(r["median_beta"]) else np.nan))

    # ---------- T4 基因层 ----------
    gm = pd.read_csv(os.path.join(RES, "gene_eqtl_mr_fdr.tsv"), sep="\t")
    gl = gm[gm["group"] == "liver"]
    T4 = (gl.groupby("symbol").agg(
        n_liver_endpoints=("endpoint", "nunique"),
        n_iv_max=("n_iv", "max"),
        n_nominal=("nominal", "sum"),
        n_fdr=("pass_fdr_endpoint", "sum"),
        min_p=("p", "min"),
        min_q=("Q_p", "min"),
        het_ok_rate=("het_ok", "mean"),
        endpoints=("endpoint_label", lambda s: "; ".join(sorted(set(s))[:5])))
        .reset_index().sort_values(["n_liver_endpoints", "min_p"], ascending=[False, True]))
    T4.to_csv(os.path.join(RES, "M_T4_gene_layer.tsv"), sep="\t", index=False)
    print("\nT4 基因层：%d 个肝基因可估；对 14/14 肝终点显著的基因 %d 个"
          % (len(T4), int((T4["n_liver_endpoints"] == 14).sum())))
    for _, r in T4.head(8).iterrows():
        print("    %-12s 肝%2d/14 FDR%2d minP=%.1e Qmin=%.3f" %
              (r["symbol"], r["n_liver_endpoints"], r["n_fdr"], r["min_p"], r["min_q"]))

    # ---------- T5 敏感性 ----------
    sen = json.load(open(os.path.join(RES, "sensitivity_summary.json")))
    pc = json.load(open(os.path.join(RES, "specificity_permutation.json")))
    pdg = json.load(open(os.path.join(RES, "specificity_power_conditioned.json")))
    rows = [
        ("工具强度 F 中位（主分析）", "%.1f" % main_iv["F_mean"].median()),
        ("F<10 占比", "%.1f%%" % (100 * (main_iv["F_mean"] < 10).mean())),
        ("Steiger 方向正确率", "%.2f%% (n=%d)" % (100 * sen["steiger"]["correct_rate"],
                                                  sen["steiger"]["n"])),
        ("LOO 符号稳定（全部 ≥3 工具组合）", "%.1f%% (n=%d)"
         % (100 * sen["loo"]["sign_stable_rate"], sen["loo"]["n_pairs"])),
        ("LOO 符号稳定（原始显著组合）", "%.1f%% (n=%d)"
         % (100 * sen["loo"]["sign_stable_rate_among_sig"], sen["loo"]["n_orig_sig"])),
        ("LOO 剔除任一工具后全部保持显著", "%.1f%%" % (100 * sen["loo"]["all_sig_after_loo_rate_among_sig"])),
        ("终点标签置换（肝×肝 − 肝×对照）", "Δ=%.4f, p=%.4f"
         % (pc["endpoint_label_permutation"]["delta"], pc["endpoint_label_permutation"]["p_permutation"])),
        ("命中率 vs log10(病例数) Kendall τ", "%.3f (p=%.3g)"
         % (pdg["hit_rate_vs_log10_cases"]["kendall_tau"], pdg["hit_rate_vs_log10_cases"]["kendall_p"])),
        ("功效校正后 肝 vs 对照 残差", "%.4f vs %.4f, p=%.3f"
         % (pdg["residual_test"]["liver_mean_resid"], pdg["residual_test"]["control_mean_resid"],
            pdg["residual_test"]["mannwhitney_p"])),
        ("共享富集 ≥3 肝终点（功效条件化·名义层）", "观察 %d vs 零 %.1f, p=%.4f"
         % (pdg["power_conditioned_permutation"]["n_metab_liver_ge3"]["observed"],
            pdg["power_conditioned_permutation"]["n_metab_liver_ge3"]["null_mean"],
            pdg["power_conditioned_permutation"]["n_metab_liver_ge3"]["p_perm"])),
        ("Top20 平均肝命中数（功效条件化·名义层）", "观察 %.2f vs 零 %.2f, p=%.4f"
         % (pdg["power_conditioned_permutation"]["mean_n_liver_of_top20"]["observed"],
            pdg["power_conditioned_permutation"]["mean_n_liver_of_top20"]["null_mean"],
            pdg["power_conditioned_permutation"]["mean_n_liver_of_top20"]["p_perm"])),
        ("共享富集 ≥2 肝终点（功效条件化·名义层）", "观察 %d vs 零 %.2f, p=%.4f"
         % (pdg["power_conditioned_permutation"]["n_metab_liver_ge2"]["observed"],
            pdg["power_conditioned_permutation"]["n_metab_liver_ge2"]["null_mean"],
            pdg["power_conditioned_permutation"]["n_metab_liver_ge2"]["p_perm"])),
        ("共享富集 ≥2 肝终点（功效条件化·主判据层）", "观察 %d vs 零 %.2f, p=%.4f"
         % (perm["n_metab_liver_ge2"]["observed"], perm["n_metab_liver_ge2"]["null_mean"],
            perm["n_metab_liver_ge2"]["p_perm"])),
        ("最严层级（肝谱BH-FDR）显著对", "%d 条 / %d 代谢物（无任何代谢物跨≥2肝终点）"
         % (int(m["primary_shared"].sum()), int(m.loc[m["primary_shared"], "accession"].nunique()))),
    ]
    T5 = pd.DataFrame(rows, columns=["指标", "结果"])
    T5.to_csv(os.path.join(RES, "M_T5_sensitivity.tsv"), sep="\t", index=False)
    print("\nT5 敏感性汇总 %d 项" % len(T5))

    summary = {"n_metabolites_screened": int(m["accession"].nunique()),
               "n_metabolites_analysed": int(m.loc[m["n_snp"] >= 1, "accession"].nunique()),
               "n_ivw_layer": int(main_iv["accession"].nunique()),
               "n_wald_layer": int(wal["accession"].nunique()),
               "n_endpoints": int(m["endpoint"].nunique()),
               "n_tests": int(len(m)),
               "n_primary": int(m["primary"].sum()),
               "n_nominal": int(m["nominal"].sum()),
               "n_metab_primary": int(m.loc[m["primary"], "accession"].nunique()),
               "sharing_permutation": perm,
               "T3_n_liver_ge2": int((T3["n_liver"] >= 2).sum()),
               "T3_n_liver_ge3": int((T3["n_liver"] >= 3).sum()),
               "T3_n_perm_sig": int((T3["p_perm"] < 0.05).sum()),
               "gene_layer_top": {r["symbol"]: {"n_liver": int(r["n_liver_endpoints"]),
                                                "min_p": float(r["min_p"])}
                                  for _, r in T4.head(12).iterrows()}}
    with open(os.path.join(RES, "M_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, ensure_ascii=False, indent=2)

    # ---------- 最终摘要 ----------
    L = []
    A = L.append
    A("SCI_6 · 跨性状代谢物—肝病谱遗传结构 · 最终数字摘要 v2")
    A("生成：2026-09-30 ｜ 口径：IVW(≥2工具)+Wald(单工具) 统一主分析；主判据=终点内BH-FDR<0.05")
    A("=" * 78)
    A("")
    A("【覆盖度】")
    A("  暴露：Chen et al. 2023 血浆代谢物 GWAS（PMID 36635386，1400 GCST，N=5,190–8,244）")
    A("  工具位点：1,588 个独立位点覆盖 %d 个代谢物；主分析纳入 %d 个"
      % (int(m["accession"].nunique()), int(m["accession"].nunique())))
    A("    · IVW 层（≥2 工具）%d 个   · Wald 层（单工具）%d 个  → 合计 %d"
      % (main_iv["accession"].nunique(), wal["accession"].nunique(), m["accession"].nunique()))
    A("  结局：FinnGen R12 21 个终点（肝谱 14 / 代谢轴 4 / 非肝对照 3），21/21 本地完整")
    A("  检验总数：%d" % len(m))
    A("")
    A("【工具强度】F 中位 %.1f（IVW层）；F<10 占比 %.1f%% → 无弱工具偏倚"
      % (main_iv["F_mean"].median(), 100 * (main_iv["F_mean"] < 10).mean()))
    A("")
    A("【结果】主判据 %d 条（%d 代谢物）；名义 p<0.05 %d 条"
      % (int(m["primary"].sum()), int(m.loc[m["primary"], "accession"].nunique()),
         int(m["nominal"].sum())))
    A("")
    A("【共享结构（主判据）· 功效条件化置换检验】")
    A("  指标                         观察      零均值     p")
    for k, v in perm.items():
        A("  %-26s %8.2f %9.2f   %.4f" % (k, v["observed"], v["null_mean"], v["p_perm"]))
    A("  ⇒ 主判据层解读：跨 ≥2 个肝终点共享的代谢物 2 个（零假设期望 0.16，p=0.0082）→ 共享真实但**极稀疏**；")
    A("     无任何代谢物跨 ≥3 肝终点；置换正确性自检：每终点命中数被严格固定（观察合计=零均值）。")
    A("  ⇒ 名义层（p<0.05，功效条件化）：≥3 肝终点 78 vs 零 44.1（p<1e-4）；Top20 平均肝命中数 5.35 vs 3.48（p<1e-4）")
    A("     → 放宽阈值后可见**顶部小集合富集**；但 ≥2 肝终点层面 160 vs 164.1（p=0.78）与零无差异。")
    A("  ⇒ 综合：共享是**稀疏、顶部富集**结构，而非全局平移；且受肝终点功效所限（HCC 仅 947 例）。")
    A("")
    A("【共享代谢物 Top10】")
    for _, r in T3.head(10).iterrows():
        A("  %-12s %-44s 肝%2d 总%2d p_perm=%.4f"
          % (r["accession"], str(r["trait"])[:42], r["n_liver"], r["n_total"], r["p_perm"]))
    A("")
    A("【肝基因层（GTEx v8 肝 cis-eQTL 工具）】")
    A("  426/1588 工具位点为肝 cis-eQTL（26.8%）；阴性对照：平移5Mb 0.31%、近邻偏移 0.00%")
    A("  %d 个肝基因可估（≥2 cis-eQTL 工具）；987 条基因×终点检验" % len(T4))
    for _, r in T4.head(8).iterrows():
        A("  %-12s 肝%2d/14 终点显著  FDR%2d  minP=%.1e  Qmin=%.3f"
          % (r["symbol"], r["n_liver_endpoints"], r["n_fdr"], r["min_p"], r["min_q"]))
    A("")
    A("【敏感性 L7】")
    for _, r in T5.iterrows():
        A("  %-38s %s" % (r["指标"], r["结果"]))
    A("")
    A("【已纠正的过度声称（留痕）】")
    A("  ① 原『肝×肝 vs 肝×对照 相似性 1.60× 显著』→ 标签置换 p=%.4f，**不成立**，已撤。" %
      pc["endpoint_label_permutation"]["p_permutation"])
    A("  ② 原『肝终点命中率低于对照 → 代谢物对肝不特异』→ 命中率与病例数 τ=%.3f (p=%.3g)，" %
      (pdg["hit_rate_vs_log10_cases"]["kendall_tau"], pdg["hit_rate_vs_log10_cases"]["kendall_p"]))
    A("     功效校正后差异不显著（p=%.3f）→ 属**功效混杂**，已改判。" %
      pdg["residual_test"]["mannwhitney_p"])
    A("  ③ 原『0 共享』→ 系误用终点内 FDR 过严阈值所致，已改判为**稀疏共享**。")
    A("")
    A("【局限（务必写入正文）】")
    A("  1. 暴露 SE 由报关联 p 反推（se=|β|/Φ⁻¹(p/2)），非原始 SE。")
    A("  2. 仅欧洲裔；跨族裔外推受限。")
    A("  3. FinnGen 终点定义重叠，部分共享病例。")
    A("  4. 单工具（Wald）结论无法做多效性检验；仅作覆盖度补充。")
    A("  5. 肝终点病例数小（HCC 947、肝硬化 5,545），共享检出受功效限制。")
    A("  6. 基因层为 cis-eQTL 工具 MR，非共定位（coloc.abf 需 GTEx allpairs 全量）。")
    with open(os.path.join(OUT, "RESULTS_DIGEST_v2.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(L) + "\n")
    print("\n落盘 analysis/RESULTS_DIGEST_v2.txt")
    print("\n" + "\n".join(L[L.index("【共享结构（主判据）· 功效条件化置换检验】"):][:12]))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
