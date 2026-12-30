#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""④ L7 · 敏感性分析（三件套）
L7a Steiger 方向性：用真实 FinnGen N（官方 API）+ 代谢物 GWAS N，比较各工具 SNP
    对暴露/结局的解释方差 R²（r = t/sqrt(t²+N-2)），判定「代谢物→肝病」方向。
L7b 留一法（LOO）：对 ≥3 工具的 代谢物×肝终点 组合逐一剔除工具，检验稳健性。
L7c 非肝对照特异性：① 终点标签置换检验（10,000 次）比较「肝×肝」与「肝×对照」相似性
    ② 显著代谢物的肝终点命中率 vs 对照终点命中率（Fisher 精确检验）。
输出：results/{steiger_directionality.tsv, loo_summary.tsv, loo_details.tsv,
              specificity_permutation.json, sensitivity_summary.json}
"""
import json
import os
import re
import subprocess
import time

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")
GWAS = "/Users/crlmczx/data/hcc_realdat/gwas"
REMOTE = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
          "finngen_R12_{}.gz")
PHENOS = os.path.join(DATA, "finngen_R12_phenos.json")

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
META = ["E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS"]
CTRL = ["C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]
ENDPOINTS = [
    ("C3_HEPATOCELLU_CARC_EXALLC", "HCC"), ("CIRRHOSIS_BROAD", "Cirrhosis (broad)"),
    ("K11_FIBROCHIRLIV", "Fibrosis and cirrhosis of liver"),
    ("CHIRHEP_NAS", "Cirrhosis of liver, NAS"), ("FIBROLIV", "Fibrosis of liver"),
    ("NAFLD", "NAFLD"), ("NASH", "NASH"), ("K11_ALCOLIV", "Alcoholic liver disease"),
    ("AB1_VIRAL_HEPATITIS", "Viral hepatitis"), ("K11_CHRONHEP", "Chronic hepatitis NEC"),
    ("K11_HEPFAIL", "Hepatic failure"), ("I9_VARICVEOES", "Oesophageal varices"),
    ("CHIRBIL_PRIM", "Primary biliary cholangitis"),
    ("K11_CHOLANGI", "Primary sclerosing cholangitis"),
    ("E4_OBESITY", "Obesity"), ("E4_LIPOPROT", "Disorder of lipoprotein metabolism"),
    ("E4_HYPERCHOL", "Hypercholesterolaemia"), ("E4_HYPERLIPNAS", "Hyperlipidaemia (other)"),
    ("C3_COLON_EXALLC", "Colon cancer"), ("M13_ARTHROSIS", "Arthrosis"),
    ("J10_ASTHMA_EXMORE", "Asthma"),
]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
FLOOR_P = 1e-300


def pick_source(ep):
    local = os.path.join(GWAS, "finngen_R12_%s.gz" % ep)
    if os.path.exists(local) and os.path.exists(local + ".tbi") and os.path.getsize(local) > 1e6:
        return local, "local"
    return REMOTE.format(ep), "http"


def fetch(ep, bed, retries=2):
    src, kind = pick_source(ep)
    for k in range(retries + 1):
        try:
            r = subprocess.run(["tabix", src, "-R", bed], capture_output=True,
                               text=True, timeout=2400)
        except subprocess.TimeoutExpired:
            return None
        if r.stdout.strip():
            lines = [ln.split("\t") for ln in r.stdout.strip().split("\n") if ln.strip()]
            cols = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval",
                    "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]
            df = pd.DataFrame(lines, columns=cols[:len(lines[0])])
            for c in ("pos", "pval", "beta", "sebeta", "af_alt"):
                df[c] = pd.to_numeric(df[c], errors="coerce")
            df = df.dropna(subset=["beta", "sebeta"])
            df["chrom"] = df["chrom"].astype(str)
            return df.drop_duplicates(subset=["chrom", "pos"])
        if k < retries:
            time.sleep(3)
    return None


def align(ea, ref, alt):
    ea = (ea or "").upper(); ref = (ref or "").upper(); alt = (alt or "").upper()
    if ea == alt:
        return 1.0
    if ea == ref:
        return -1.0
    c = COMP.get(ea)
    if c == alt:
        return 1.0
    if c == ref:
        return -1.0
    return None


def parse_n(s):
    m = re.search(r"([\d,]{3,})", str(s))
    return float(m.group(1).replace(",", "")) if m else np.nan


def ivw(bx, by, sx, sy):
    b = by / bx
    se = np.abs(sy / bx)
    w = 1.0 / se ** 2
    est = float(np.sum(w * b) / np.sum(w))
    se_f = float(np.sqrt(1.0 / np.sum(w)))
    return est, se_f, float(2 * stats.norm.sf(abs(est / se_f)))


def main():
    out = {}
    # ---------------- 数据准备 ----------------
    inst = pd.read_csv(os.path.join(DATA, "instruments.tsv"), sep="\t")
    inst["chrom"] = inst["chrom"].astype(str).str.replace("^chr", "", regex=True)
    inst["pos"] = pd.to_numeric(inst["pos"], errors="coerce")
    inst = inst.dropna(subset=["pos"])
    inst["pos"] = inst["pos"].astype(int)
    inst["p"] = pd.to_numeric(inst["p"], errors="coerce")
    inst["beta"] = pd.to_numeric(inst["beta"], errors="coerce")
    inst["eaf"] = pd.to_numeric(inst["eaf"], errors="coerce")
    inst = inst.dropna(subset=["p", "beta"])
    inst["se"] = np.abs(inst["beta"]) / stats.norm.isf(np.maximum(inst["p"], FLOOR_P) / 2)
    inst["N_exp"] = inst["sample"].map(parse_n)
    inst = inst[(inst["se"] > 0) & np.isfinite(inst["se"])]
    inst = inst.sort_values("p").drop_duplicates(subset=["accession", "chrom", "pos"])

    ph = pd.read_json(PHENOS)
    N_out = dict(zip(ph["phenocode"], ph["num_cases"] + ph["num_controls"]))
    K = {p: (c / (c + n)) for p, c, n in zip(ph["phenocode"], ph["num_cases"], ph["num_controls"])}
    print("FinnGen R12 终点表：%d 个（含 num_cases/num_controls）" % len(ph))
    miss = [e for e, _ in ENDPOINTS if e not in N_out]
    print("缺 N 的终点：%s" % (miss or "无"))

    bed = os.path.join(DATA, "sens_regions.bed")
    regs = sorted({(str(r.chrom), int(r.pos)) for r in inst.itertuples()})
    with open(bed, "w") as f:
        for c, p in regs:
            f.write("%s\t%d\t%d\n" % (c, p - 1, p))
    print("唯一位点：%d\n" % len(regs))

    steiger_rows, loo_rows, loo_detail = [], [], []
    for ep, label in ENDPOINTS:
        t0 = time.time()
        o = fetch(ep, bed)
        if o is None or o.empty:
            print(">>> %-28s ⚠️ 跳过" % ep)
            continue
        idx = {(str(a), int(b)): i for i, (a, b) in enumerate(zip(o["chrom"], o["pos"]))}
        R = o[["ref", "alt", "beta", "sebeta", "pval", "af_alt"]].to_numpy()
        no = N_out.get(ep, np.nan)
        n_st = n_loo = 0
        for acc, g in inst.groupby("accession"):
            bx, sx, by, sy, ax, ao = [], [], [], [], [], []
            for r in g.itertuples():
                i = idx.get((str(r.chrom), int(r.pos)))
                if i is None:
                    continue
                sgn = align(r.ea, R[i][0], R[i][1])
                if sgn is None:
                    continue
                bx.append(float(r.beta)); sx.append(float(r.se))
                by.append(sgn * float(R[i][2])); sy.append(float(R[i][3]))
                ax.append(float(r.eaf) if np.isfinite(r.eaf) else np.nan)
                ao.append(float(R[i][5]) if np.isfinite(R[i][5]) else np.nan)
            if len(bx) < 1:
                continue
            bx, sx = np.array(bx), np.array(sx)
            by, sy = np.array(by), np.array(sy)
            if np.any(sy <= 0) or np.any(np.abs(bx) < 1e-12):
                continue
            b, se, p = ivw(bx, by, sx, sy)
            ne = float(g["N_exp"].iloc[0])

            # ---------- L7a Steiger ----------
            if np.isfinite(ne) and ne > 2 and np.isfinite(no) and no > 2:
                t_e = bx / sx
                t_o = by / sy
                r2_e = float(np.sum(t_e ** 2 / (t_e ** 2 + ne - 2)))
                r2_o = float(np.sum(t_o ** 2 / (t_o ** 2 + no - 2)))
                steiger_rows.append({
                    "accession": acc, "trait": g["trait"].iloc[0], "endpoint": ep,
                    "endpoint_label": label,
                    "group": ("liver" if ep in LIVER else "metabolic" if ep in META else "control"),
                    "n_snp": len(bx), "N_exp": ne, "N_out": no,
                    "R2_exp": r2_e, "R2_out": r2_o,
                    "steiger_correct": bool(r2_e > r2_o),
                    "ivw_b": b, "ivw_p": p})
                n_st += 1

            # ---------- L7b 留一法（仅肝终点 & ≥3 工具） ----------
            if ep in LIVER and len(bx) >= 3:
                bs, ps = [], []
                for k_ in range(len(bx)):
                    m = np.ones(len(bx), bool); m[k_] = False
                    bk, _, pk = ivw(bx[m], by[m], sx[m], sy[m])
                    bs.append(bk); ps.append(pk)
                bs, ps = np.array(bs), np.array(ps)
                flips = int(((ps < 0.05) != (p < 0.05)).sum())
                loo_rows.append({
                    "accession": acc, "trait": g["trait"].iloc[0], "endpoint": ep,
                    "endpoint_label": label, "n_snp": len(bx), "ivw_b": b, "ivw_p": p,
                    "loo_b_min": float(bs.min()), "loo_b_max": float(bs.max()),
                    "loo_b_median": float(np.median(bs)),
                    "max_abs_rel_change": float(np.max(np.abs(bs - b)) / (abs(b) + 1e-12)),
                    "sign_stable": bool(np.all(np.sign(bs) == np.sign(b))),
                    "n_sig_flip": flips,
                    "still_sig_after_loo": bool(p < 0.05 and np.all(ps < 0.05)),
                })
                loo_detail.append(pd.DataFrame({
                    "accession": acc, "endpoint": ep,
                    "dropped_rsid": [f"drop_{i}" for i in range(len(bx))],
                    "loo_b": bs, "loo_p": ps, "full_b": b, "full_p": p}))
                n_loo += 1
        print(">>> %-28s Steiger %4d · LOO %3d · %.0fs" % (ep, n_st, n_loo, time.time() - t0),
              flush=True)

    # ---------------- 汇总 L7a ----------------
    st = pd.DataFrame(steiger_rows)
    st.to_csv(os.path.join(RES, "steiger_directionality.tsv"), sep="\t", index=False)
    ok = st["steiger_correct"].mean()
    bygrp = st.groupby("group")["steiger_correct"].agg(["mean", "size"])
    print("\n【L7a Steiger】%d 条；方向正确率 %.2f%%" % (len(st), 100 * ok))
    print(bygrp.round(4).to_string())
    out["steiger"] = {"n": int(len(st)), "correct_rate": float(ok),
                      "by_group": {g: {"rate": float(r["mean"]), "n": int(r["size"])}
                                   for g, r in bygrp.iterrows()},
                      "median_N_exp": float(st["N_exp"].median()),
                      "median_N_out": float(st["N_out"].median())}

    # ---------------- 汇总 L7b ----------------
    lo = pd.DataFrame(loo_rows)
    lo.to_csv(os.path.join(RES, "loo_summary.tsv"), sep="\t", index=False)
    if loo_detail:
        pd.concat(loo_detail, ignore_index=True).to_csv(
            os.path.join(RES, "loo_details.tsv"), sep="\t", index=False)
    print("\n【L7b 留一法】%d 个 代谢物×肝终点 组合（≥3 工具）" % len(lo))
    print("  符号稳定 %.1f%% · 剔除任一工具后仍全部显著 %.1f%% · 中位最大相对变化 %.1f%%"
          % (100 * lo["sign_stable"].mean(), 100 * lo["still_sig_after_loo"].mean(),
             100 * lo["max_abs_rel_change"].median()))
    sig = lo[lo["ivw_p"] < 0.05]
    print("  其中原始显著 %d 个：符号稳定 %.1f%% · 全部保持显著 %.1f%%"
          % (len(sig), 100 * sig["sign_stable"].mean(),
             100 * sig["still_sig_after_loo"].mean()))
    out["loo"] = {"n_pairs": int(len(lo)),
                  "sign_stable_rate": float(lo["sign_stable"].mean()),
                  "all_sig_after_loo_rate": float(lo["still_sig_after_loo"].mean()),
                  "median_max_rel_change": float(lo["max_abs_rel_change"].median()),
                  "n_orig_sig": int(len(sig)),
                  "sign_stable_rate_among_sig": float(sig["sign_stable"].mean()) if len(sig) else None,
                  "all_sig_after_loo_rate_among_sig": float(sig["still_sig_after_loo"].mean()) if len(sig) else None}

    # ---------------- L7c 特异性 ----------------
    spec = {}
    C = pd.read_csv(os.path.join(RES, "endpoint_similarity.tsv"), sep="\t", index_col=0)
    eps = list(C.index)
    liv = [e for e in LIVER if e in eps]
    ctl = [e for e in CTRL if e in eps]
    met = [e for e in META if e in eps]

    def stat_of(mat):
        a = mat.loc[liv, liv].values[np.triu_indices(len(liv), 1)]
        b = mat.loc[liv, ctl].values.ravel()
        return float(np.nanmean(a) - np.nanmean(b)), float(np.nanmean(a)), float(np.nanmean(b))

    T, mL, mC = stat_of(C)
    rng = np.random.default_rng(20260930)
    labels = np.array(liv + met + ctl)
    null = np.empty(10000)
    for i in range(10000):
        p_ = rng.permutation(labels)
        M = C.loc[p_, p_]
        a = M.iloc[:len(liv), :len(liv)].values[np.triu_indices(len(liv), 1)]
        b = M.iloc[:len(liv), len(liv) + len(met):].values.ravel()
        null[i] = np.nanmean(a) - np.nanmean(b)
    pval = float((null >= T).mean())
    print("\n【L7c-① 终点标签置换检验】肝×肝 %.4f − 肝×对照 %.4f = Δ%.4f；置换 p = %.4f"
          % (mL, mC, T, pval))
    print("  零分布：均值 %.4f，p95 %.4f，最大值 %.4f"
          % (null.mean(), np.quantile(null, .95), null.max()))
    spec["endpoint_label_permutation"] = {
        "mean_liver_liver": mL, "mean_liver_control": mC, "delta": T,
        "p_permutation": pval, "n_perm": 10000,
        "null_mean": float(null.mean()), "null_p95": float(np.quantile(null, .95)),
        "null_max": float(null.max())}

    # ② 显著代谢物：肝 vs 对照 命中率
    allm = []
    for fn, pcol in (("mr_fdr.tsv", "ivw_p"), ("mr_single_iv.tsv", "wald_p")):
        fp = os.path.join(RES, fn)
        if os.path.exists(fp):
            t = pd.read_csv(fp, sep="\t")[["accession", "endpoint", pcol]].rename(
                columns={pcol: "p"})
            allm.append(t)
    am = pd.concat(allm, ignore_index=True)
    am["_g"] = np.where(am["endpoint"].isin(LIVER), "liver",
                        np.where(am["endpoint"].isin(META), "metabolic", "control"))
    hit = am.groupby(["accession", "_g"]).apply(
        lambda s: pd.Series({"n": len(s), "k": int((s["p"] < 0.05).sum())}),
        include_groups=False).reset_index()
    hp = hit.pivot(index="accession", columns="_g", values="k").fillna(0)
    hn = hit.pivot(index="accession", columns="_g", values="n").fillna(0)
    hp.to_csv(os.path.join(RES, "specificity_hits_by_metabolite.tsv"), sep="\t")
    rl = float(hp["liver"].sum() / hn["liver"].sum())
    rc = float(hp["control"].sum() / hn["control"].sum())
    rm = float(hp["metabolic"].sum() / hn["metabolic"].sum())
    tab = [[int(hp["liver"].sum()), int(hn["liver"].sum() - hp["liver"].sum())],
           [int(hp["control"].sum()), int(hn["control"].sum() - hp["control"].sum())]]
    odds, fp_ = stats.fisher_exact(tab)
    # 同一代谢物配对检验（肝 vs 对照 命中率）
    rr = []
    for acc in hp.index:
        if hn.loc[acc, "liver"] and hn.loc[acc, "control"]:
            rr.append((hp.loc[acc, "liver"] / hn.loc[acc, "liver"],
                       hp.loc[acc, "control"] / hn.loc[acc, "control"]))
    rr = np.array(rr)
    wp = stats.wilcoxon(rr[:, 0], rr[:, 1]).pvalue if len(rr) > 5 else np.nan
    print("\n【L7c-② 命中率】肝 %.3f · 代谢 %.3f · 非肝对照 %.3f" % (rl, rm, rc))
    print("  Fisher(肝 vs 对照): OR = %.2f, p = %.3g" % (odds, fp_))
    print("  配对 Wilcoxon（同一代谢物 肝命中率 vs 对照命中率）: n=%d, p = %.3g" % (len(rr), wp))
    spec["hit_rate"] = {"liver": rl, "metabolic": rm, "control": rc,
                        "fisher_OR_liver_vs_control": float(odds),
                        "fisher_p": float(fp_), "wilcoxon_p": float(wp),
                        "n_metabolites_paired": int(len(rr))}
    with open(os.path.join(RES, "specificity_permutation.json"), "w", encoding="utf-8") as f:
        json.dump(spec, f, ensure_ascii=False, indent=2)
    out["specificity"] = spec

    with open(os.path.join(RES, "sensitivity_summary.json"), "w", encoding="utf-8") as f:
        json.dump(out, f, ensure_ascii=False, indent=2)
    print("\n落盘 results/{steiger_directionality,loo_summary,loo_details,specificity_hits_by_metabolite}.tsv")
    print("     results/{specificity_permutation,sensitivity_summary}.json ✅")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
