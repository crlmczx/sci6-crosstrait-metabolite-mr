#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""④b L7c′ · 特异性检验的「功效校正」重做（决定性诊断）
问题：肝终点名义命中率 0.070 < 非肝对照 0.188 → 需判定是生物学「不特异」还是统计功效混杂。
诊断 1：每个终点的名义命中率 vs 该终点样本量 N（Kendall τ + 线性相关）→ 是否功效驱动。
诊断 2：功效条件化置换检验（每列固定命中数，跨代谢物洗牌）→ 在保留各终点真实功效的前提下，
        检验「跨终点共享」是否超出零假设。
输出：results/specificity_power_diagnosis.tsv, specificity_power_conditioned.json
"""
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
LABEL = {
    "C3_HEPATOCELLU_CARC_EXALLC": "HCC", "CIRRHOSIS_BROAD": "Cirrhosis (broad)",
    "K11_FIBROCHIRLIV": "Fibrosis & cirrhosis of liver", "CHIRHEP_NAS": "Cirrhosis of liver, NAS",
    "FIBROLIV": "Fibrosis of liver", "NAFLD": "NAFLD", "NASH": "NASH",
    "K11_ALCOLIV": "Alcoholic liver disease", "AB1_VIRAL_HEPATITIS": "Viral hepatitis",
    "K11_CHRONHEP": "Chronic hepatitis NEC", "K11_HEPFAIL": "Hepatic failure",
    "I9_VARICVEOES": "Oesophageal varices", "CHIRBIL_PRIM": "Primary biliary cholangitis",
    "K11_CHOLANGI": "Primary sclerosing cholangitis", "E4_OBESITY": "Obesity",
    "E4_LIPOPROT": "Disorder of lipoprotein metab.", "E4_HYPERCHOL": "Hypercholesterolaemia",
    "E4_HYPERLIPNAS": "Hyperlipidaemia (other)", "C3_COLON_EXALLC": "Colon cancer",
    "M13_ARTHROSIS": "Arthrosis", "J10_ASTHMA_EXMORE": "Asthma"}


def grp(e):
    return "liver" if e in LIVER else ("metabolic" if e in META else "control")


def main():
    # ---------- 合并两套 MR 结果（主 + Wald） ----------
    frames = []
    for fn, pcol, bcol in (("mr_fdr.tsv", "ivw_p", "ivw_b"),
                           ("mr_single_iv.tsv", "wald_p", "wald_b")):
        t = pd.read_csv(os.path.join(RES, fn), sep="\t")
        t = t[["accession", "trait", "endpoint", pcol, bcol, "n_snp"]].rename(
            columns={pcol: "p", bcol: "b"})
        t["source"] = fn
        frames.append(t)
    m = pd.concat(frames, ignore_index=True)
    m["sig"] = m["p"] < 0.05
    print("合并 MR 结果：%d 行 · %d 代谢物 · %d 终点"
          % (len(m), m["accession"].nunique(), m["endpoint"].nunique()))

    ph = pd.read_json(os.path.join(DATA, "finngen_R12_phenos.json"))
    N = dict(zip(ph["phenocode"], ph["num_cases"] + ph["num_controls"]))
    CASE = dict(zip(ph["phenocode"], ph["num_cases"]))

    # ---------- 诊断 1：命中率 vs 样本量 ----------
    rows = []
    for ep, g in m.groupby("endpoint"):
        rows.append({"endpoint": ep, "label": LABEL.get(ep, ep), "group": grp(ep),
                     "n_tests": len(g), "n_sig": int(g["sig"].sum()),
                     "hit_rate": float(g["sig"].mean()),
                     "N_total": N.get(ep, np.nan), "n_cases": CASE.get(ep, np.nan),
                     "power_proxy_cases": CASE.get(ep, np.nan)})
    d = pd.DataFrame(rows).sort_values("hit_rate", ascending=False)
    d.to_csv(os.path.join(RES, "specificity_power_diagnosis.tsv"), sep="\t", index=False)
    print("\n【诊断1】各终点名义命中率（按命中率降序）")
    print(d[["label", "group", "n_sig", "n_tests", "hit_rate", "n_cases", "N_total"]]
          .to_string(index=False, float_format=lambda x: "%.3f" % x))

    def corr(sub, key):
        x = np.log10(sub[key].values)
        y = sub["hit_rate"].values
        tau = stats.kendalltau(x, y)
        r = stats.pearsonr(x, y)
        return {"kendall_tau": float(tau.statistic), "kendall_p": float(tau.pvalue),
                "pearson_r": float(r[0]), "pearson_p": float(r[1]), "n": int(len(sub))}

    diag = {"hit_rate_vs_log10_cases": corr(d, "n_cases"),
            "hit_rate_vs_log10_Ntotal": corr(d, "N_total"),
            "liver_overall_hit_rate": float(d[d["group"] == "liver"]["n_sig"].sum()
                                            / d[d["group"] == "liver"]["n_tests"].sum()),
            "control_overall_hit_rate": float(d[d["group"] == "control"]["n_sig"].sum()
                                              / d[d["group"] == "control"]["n_tests"].sum())}
    print("\n  Kendall τ(命中率 vs log10 病例数) = %.3f (p=%.3g, n=%d)"
          % (diag["hit_rate_vs_log10_cases"]["kendall_tau"],
             diag["hit_rate_vs_log10_cases"]["kendall_p"],
             diag["hit_rate_vs_log10_cases"]["n"]))
    print("  Pearson r(命中率 vs log10 N_total) = %.3f (p=%.3g)"
          % (diag["hit_rate_vs_log10_Ntotal"]["pearson_r"],
             diag["hit_rate_vs_log10_Ntotal"]["pearson_p"]))
    # 功效校正后的组间比较：命中率对 log10(N) 回归取残差再比较
    x = np.log10(d["N_total"].values).reshape(-1, 1)
    y = d["hit_rate"].values
    A = np.column_stack([np.ones(len(x)), x])
    beta = np.linalg.lstsq(A, y, rcond=None)[0]
    d["hit_rate_resid"] = y - A @ beta
    lr = d[d["group"] == "liver"]["hit_rate_resid"]
    cr = d[d["group"] == "control"]["hit_rate_resid"]
    mw = stats.mannwhitneyu(lr, cr, alternative="two-sided")
    diag["residual_test"] = {"liver_mean_resid": float(lr.mean()),
                             "control_mean_resid": float(cr.mean()),
                             "mannwhitney_p": float(mw.pvalue)}
    print("  功效校正后残差：肝 %.4f vs 对照 %.4f（Mann-Whitney p=%.3g）"
          % (lr.mean(), cr.mean(), mw.pvalue))

    # ---------- 诊断 2：功效条件化置换检验 ----------
    piv = m.pivot_table(index="accession", columns="endpoint", values="p", aggfunc="min")
    sig = (piv < 0.05)
    cols = [c for c in piv.columns]
    col_sum = sig.sum(0).values.astype(int)
    liv_idx = [cols.index(e) for e in LIVER if e in cols]
    ctl_idx = [cols.index(e) for e in CTRL if e in cols]
    met_idx = [cols.index(e) for e in META if e in cols]
    obsv = {c: int(sig[c].sum()) for c in cols}
    print("\n【诊断2】功效条件化置换（每列命中数固定）")
    print("  观察：肝终点命中合计 %d / 对照 %d / 代谢 %d"
          % (sum(obsv[cols[i]] for i in liv_idx), sum(obsv[cols[i]] for i in ctl_idx),
             sum(obsv[cols[i]] for i in met_idx)))

    S = sig.values.astype(np.int8)          # metabolites × endpoints
    nm, ne = S.shape
    n_liv_obs = S[:, liv_idx].sum(1)
    stat_obs = {
        "n_metab_liver_ge2": int((n_liv_obs >= 2).sum()),
        "n_metab_liver_ge3": int((n_liv_obs >= 3).sum()),
        "max_n_liver": int(n_liv_obs.max()),
        "mean_n_liver_of_top20": float(np.sort(n_liv_obs)[::-1][:20].mean()),
        "sum_liver_hits": int(n_liv_obs.sum()),
    }
    rng = np.random.default_rng(20260930)
    NPERM = 5000
    null = {k: np.empty(NPERM) for k in stat_obs}
    d2 = dict(diag)
    mwres = []
    for i in range(NPERM):
        Sp = np.zeros_like(S)
        for j in range(ne):
            k = col_sum[j]
            if k == 0:
                continue
            idx = rng.choice(nm, size=k, replace=False)
            Sp[idx, j] = 1
        nl = Sp[:, liv_idx].sum(1)
        nc = Sp[:, ctl_idx].sum(1)
        null["n_metab_liver_ge2"][i] = (nl >= 2).sum()
        null["n_metab_liver_ge3"][i] = (nl >= 3).sum()
        null["max_n_liver"][i] = nl.max()
        null["mean_n_liver_of_top20"][i] = np.sort(nl)[::-1][:20].mean()
        null["sum_liver_hits"][i] = nl.sum()
        mwres.append(nl.mean() - nc.mean())
    pw = {}
    for k, v in stat_obs.items():
        p_ = float((null[k] >= v).mean())
        pw[k] = {"observed": v, "null_mean": float(null[k].mean()),
                 "null_p95": float(np.quantile(null[k], .95)),
                 "null_max": float(null[k].max()), "p_perm": p_}
        print("  %-24s 观察 %8.2f | 零均值 %8.2f | 零p95 %8.2f | p = %.4f"
              % (k, v, null[k].mean(), np.quantile(null[k], .95), p_))
    d2["power_conditioned_permutation"] = pw
    d2["live_vs_control_share_delta"] = {
        "observed": float(n_liv_obs.mean() - S[:, ctl_idx].sum(1).mean()),
        "null_mean": float(np.mean(mwres)), "n_perm": NPERM}
    print("  Δ(肝平均命中数 − 对照平均命中数) 观察 %.3f | 零均值 %.3f"
          % (d2["live_vs_control_share_delta"]["observed"],
             d2["live_vs_control_share_delta"]["null_mean"]))

    # 关键共享代谢物在功效条件化零分布下的 p（用其 n_liver 与全部同时命中数）
    keym = pd.read_csv(os.path.join(RES, "sharing_by_metabolite.tsv"), sep="\t")
    keym = keym.sort_values(["n_liver", "n_endpoints_total"], ascending=False).head(6)
    top = []
    for acc in keym["accession"]:
        if acc not in sig.index:
            continue
        row = S[sig.index.get_loc(acc)]
        nl = int(row[liv_idx].sum())
        tot = int(row.sum())
        # 零分布：从全部代谢物中随机抽一个(同总命中数)的置换实现
        cand = null["max_n_liver"]  # 用最大 n_liver 零分布作保守参照
        p_ = float((cand >= nl).mean()) if nl > 0 else 1.0
        top.append({"accession": acc, "trait": keym.loc[keym["accession"] == acc, "trait"].iloc[0],
                    "n_liver": nl, "n_total_hits": tot,
                    "p_perm_vs_max_null": p_})
    d2["top_shared_metabolites"] = top
    print("\n  共享代谢物（对照零分布 max_n_liver 的保守 p）:")
    for t in top:
        print("    %-12s %-42s 肝%d 总%d  p=%.4f"
              % (t["accession"], t["trait"][:40], t["n_liver"], t["n_total_hits"],
                 t["p_perm_vs_max_null"]))

    with open(os.path.join(RES, "specificity_power_conditioned.json"), "w", encoding="utf-8") as f:
        json.dump(d2, f, ensure_ascii=False, indent=2)
    print("\n落盘 results/specificity_power_diagnosis.tsv + specificity_power_conditioned.json ✅")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
