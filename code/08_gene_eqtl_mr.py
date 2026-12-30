#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""③b L6b · 肝 cis-eQTL → 肝病谱 的基因层因果链（SMR 思路 + 异质性检验）
用 GTEx v8 肝的显著 cis-eQTL 变异作为「基因表达」的工具变量，
对 21 个 FinnGen R12 终点做 IVW；Cochran Q 用于识别单基因多效/连锁异质性
（SMR-HEIDI 的等价目标：Q 不显著 → 与「同一 cis 信号驱动」相容）。
输入：results/liver_eqtl_snp_gene.tsv（由 07 产出）+ FinnGen 本地 tabix
输出：results/gene_eqtl_mr.tsv, gene_eqtl_mr_fdr.tsv, gene_eqtl_mr_summary.tsv
"""
import json
import os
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

ENDPOINTS = [
    ("C3_HEPATOCELLU_CARC_EXALLC", "HCC", "liver"),
    ("CIRRHOSIS_BROAD", "Cirrhosis (broad)", "liver"),
    ("K11_FIBROCHIRLIV", "Fibrosis and cirrhosis of liver", "liver"),
    ("CHIRHEP_NAS", "Cirrhosis of liver, NAS", "liver"),
    ("FIBROLIV", "Fibrosis of liver", "liver"),
    ("NAFLD", "NAFLD", "liver"),
    ("NASH", "NASH", "liver"),
    ("K11_ALCOLIV", "Alcoholic liver disease", "liver"),
    ("AB1_VIRAL_HEPATITIS", "Viral hepatitis", "liver"),
    ("K11_CHRONHEP", "Chronic hepatitis NEC", "liver"),
    ("K11_HEPFAIL", "Hepatic failure", "liver"),
    ("I9_VARICVEOES", "Oesophageal varices", "liver"),
    ("CHIRBIL_PRIM", "Primary biliary cholangitis", "liver"),
    ("K11_CHOLANGI", "Primary sclerosing cholangitis", "liver"),
    ("E4_OBESITY", "Obesity", "metabolic"),
    ("E4_LIPOPROT", "Disorder of lipoprotein metabolism", "metabolic"),
    ("E4_HYPERCHOL", "Hypercholesterolaemia", "metabolic"),
    ("E4_HYPERLIPNAS", "Hyperlipidaemia (other)", "metabolic"),
    ("C3_COLON_EXALLC", "Colon cancer", "control"),
    ("M13_ARTHROSIS", "Arthrosis", "control"),
    ("J10_ASTHMA_EXMORE", "Asthma", "control"),
]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
MIN_IV = 2


def bh(p):
    p = np.asarray(p, float)
    n = len(p)
    if n == 0:
        return np.array([])
    o = np.argsort(p)
    q = np.empty(n)
    q[o] = np.minimum.accumulate((p[o] * n / (np.arange(n) + 1))[::-1])[::-1]
    return np.clip(q, 0, 1)


def pick_source(ep):
    local = os.path.join(GWAS, "finngen_R12_%s.gz" % ep)
    if os.path.exists(local) and os.path.exists(local + ".tbi") and os.path.getsize(local) > 1e6:
        return local, "local"
    return REMOTE.format(ep), "http"


def fetch(ep, bed, retries=2):
    src, kind = pick_source(ep)
    r = None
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
                if c in df:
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


def ivw_with_q(bx, by, sx, sy):
    b = by / bx
    se = np.abs(sy / bx)
    w = 1.0 / se ** 2
    est = float(np.sum(w * b) / np.sum(w))
    se_f = float(np.sqrt(1.0 / np.sum(w)))
    q = float(np.sum(w * (b - est) ** 2))
    df = len(b) - 1
    q_p = float(stats.chi2.sf(q, df)) if df > 0 else np.nan
    se_r = se_f * np.sqrt(max(q / df, 1.0)) if df > 0 else se_f
    return dict(b=est, se=se_f, p=float(2 * stats.norm.sf(abs(est / se_f))),
                se_rand=se_r, p_rand=float(2 * stats.norm.sf(abs(est / se_r))),
                Q=q, Q_df=df, Q_p=q_p, n_iv=len(b))


def main():
    e = pd.read_csv(os.path.join(RES, "liver_eqtl_snp_gene.tsv"), sep="\t")
    e = e.drop_duplicates(subset=["gene", "chrom", "pos"])
    print("肝 cis-eQTL 变异-基因对：%d · 基因 %d · 位点 %d"
          % (len(e), e["gene"].nunique(), e[["chrom", "pos"]].drop_duplicates().shape[0]))

    bed = os.path.join(DATA, "gtex_liver_eqtl_regions.bed")
    regs = sorted({(str(c), int(p)) for c, p in zip(e["chrom"], e["pos"])})
    with open(bed, "w") as f:
        for c, p in regs:
            f.write("%s\t%d\t%d\n" % (c, p - 1, p))
    print("唯一位点：%d\n" % len(regs))

    genes = sorted(e["gene"].unique())
    rows = []
    for ep, label, group in ENDPOINTS:
        t0 = time.time()
        o = fetch(ep, bed)
        if o is None or o.empty:
            print(">>> %s ⚠️ 跳过" % ep)
            continue
        idx = {(str(a), int(b)): i for i, (a, b) in enumerate(zip(o["chrom"], o["pos"]))}
        R = o[["ref", "alt", "beta", "sebeta", "pval", "af_alt"]].to_numpy()
        n_done = 0
        for gene in genes:
            gg = e[e["gene"] == gene]
            bx, sx, by, sy, vids = [], [], [], [], []
            for r in gg.itertuples():
                i = idx.get((str(r.chrom), int(r.pos)))
                if i is None:
                    continue
                # eQTL 的 slope 是针对 gtex_alt；先求出与 instrument ea 的符号
                s_e = align(r.ea, r.gtex_ref, r.gtex_alt)
                if s_e is None:
                    continue
                # 结局方向：ea 相对 FinnGen alt
                s_o = align(r.ea, R[i][0], R[i][1])
                if s_o is None:
                    continue
                bx.append(s_e * float(r.slope))
                sx.append(float(r.slope_se))
                by.append(s_o * float(R[i][2]))
                sy.append(float(R[i][3]))
                vids.append(r.rsid)
            if len(bx) < MIN_IV:
                continue
            bx, sx = np.array(bx), np.array(sx)
            by, sy = np.array(by), np.array(sy)
            if np.any(sx <= 0) or np.any(sy <= 0) or np.any(np.abs(bx) < 1e-12):
                continue
            res = {"gene": gene, "symbol": gg["symbol"].iloc[0],
                   "endpoint": ep, "endpoint_label": label, "group": group,
                   "n_iv": len(bx), "rsids": ",".join(map(str, vids[:12])),
                   "F_mean": float(np.mean(bx ** 2 / sx ** 2))}
            res.update(ivw_with_q(bx, by, sx, sy))
            # 单 IV 时无 Q，用 Wald 表达
            if len(bx) == 1:
                res["method"] = "Wald ratio"
            else:
                res["method"] = "IVW"
            rows.append(res)
            n_done += 1
        print(">>> %-28s %-34s %d 基因可估 · %.0fs"
              % (ep, label, n_done, time.time() - t0), flush=True)

    if not rows:
        print("❌ 无结果")
        return 2
    df = pd.DataFrame(rows)
    df["fdr_global"] = bh(df["p"].values)
    df["fdr_within_endpoint"] = df.groupby("endpoint")["p"].transform(lambda s: bh(s.values))
    df["fdr_within_gene"] = df.groupby("gene")["p"].transform(lambda s: bh(s.values))
    df["nominal"] = df["p"] < 0.05
    df["pass_fdr_endpoint"] = df["fdr_within_endpoint"] < 0.05
    # HEIDI 等价判据：Q 不显著（p>0.05）→ 与单一 cis 信号驱动相容
    df["het_ok"] = df["Q_p"].isna() | (df["Q_p"] > 0.05)
    df = df.sort_values("p")
    df.to_csv(os.path.join(RES, "gene_eqtl_mr_fdr.tsv"), sep="\t", index=False)
    df.to_csv(os.path.join(RES, "gene_eqtl_mr.tsv"), sep="\t", index=False)
    print("\n总检验：%d（%d 基因 × %d 终点）"
          % (len(df), df["gene"].nunique(), df["endpoint"].nunique()))
    print("名义 p<0.05: %d | 终点内 FDR<0.05: %d | 全局 FDR<0.05: %d"
          % (int(df["nominal"].sum()), int(df["pass_fdr_endpoint"].sum()),
             int((df["fdr_global"] < 0.05).sum())))

    liv = df[df["group"] == "liver"]
    sm = (liv.groupby(["gene", "symbol"])
          .agg(n_liver=("endpoint", "nunique"), min_p=("p", "min"),
               n_nominal=("nominal", "sum"),
               n_fdr=("pass_fdr_endpoint", "sum"),
               het_ok_rate=("het_ok", "mean"),
               endpoints=("endpoint_label", lambda s: "; ".join(sorted(set(s))[:4])))
          .reset_index().sort_values(["n_liver", "min_p"], ascending=[False, True]))
    sm.to_csv(os.path.join(RES, "gene_eqtl_mr_summary.tsv"), sep="\t", index=False)
    print("\n基因层（肝终点）收敛 Top12：")
    for _, r in sm.head(12).iterrows():
        print("  %-11s 肝终点%2d 名义%2d FDR%2d Q通过%.0f%% minP=%.1e | %s"
              % (r["symbol"], r["n_liver"], r["n_nominal"], r["n_fdr"],
                 100 * r["het_ok_rate"], r["min_p"], r["endpoints"][:44]))

    audit = {"n_pairs_tested": int(len(df)), "n_genes": int(df["gene"].nunique()),
             "n_nominal": int(df["nominal"].sum()),
             "n_fdr_endpoint": int(df["pass_fdr_endpoint"].sum()),
             "n_fdr_global": int((df["fdr_global"] < 0.05).sum()),
             "top_genes_liver": {r["symbol"]: {"n_liver": int(r["n_liver"]),
                                               "min_p": float(r["min_p"])}
                                 for _, r in sm.head(15).iterrows()}}
    with open(os.path.join(RES, "gene_eqtl_mr_audit.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, ensure_ascii=False, indent=2)
    print("\n落盘 results/gene_eqtl_mr{,_fdr,_summary}.tsv + audit.json ✅")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
