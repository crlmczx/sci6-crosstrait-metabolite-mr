#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L2 · 跨性状两样本孟德尔随机化（完整版）
暴露：Chen et al. 2023 血浆代谢物 GWAS（GWAS Catalog 报关联，p<5e-8 独立位点）
     暴露 SE 由报关联的 p 反推：se = |beta| / norm.isf(p/2)
结局：21 个 FinnGen R12 终点（肝病谱 14 · 代谢轴 4 · 非肝对照 3）
取数：tabix（本地完整文件优先；缺失/截断则退化为 tabix-over-HTTP，只取位点）
方法：IVW(fixed/random) · MR-Egger · weighted median · weighted mode · Cochran Q · F
输出：results/mr_all.tsv
"""
import argparse
import os
import subprocess
import sys
import time

import numpy as np
import pandas as pd
from scipy import stats

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")
GWAS = "/Users/crlmczx/data/hcc_realdat/gwas"
os.makedirs(RES, exist_ok=True)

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
MIN_IVW, MIN_EGGER = 2, 3
FLOOR_P = 1e-300


# ================= MR 估计量 =================
def ivw(bx, by, sx, sy):
    b = by / bx
    se = np.abs(sy / bx)
    w = 1.0 / se ** 2
    est = float(np.sum(w * b) / np.sum(w))
    se_f = float(np.sqrt(1.0 / np.sum(w)))
    q = float(np.sum(w * (b - est) ** 2))
    df = len(b) - 1
    q_p = float(stats.chi2.sf(q, df)) if df > 0 else np.nan
    se_r = se_f * np.sqrt(max(q / df, 1.0)) if df > 0 else se_f
    return dict(ivw_b=est, ivw_se=se_f,
                ivw_p=float(2 * stats.norm.sf(abs(est / se_f))),
                ivw_se_rand=se_r,
                ivw_p_rand=float(2 * stats.norm.sf(abs(est / se_r))),
                Q=q, Q_df=df, Q_p=q_p)


def egger(bx, by, sx, sy):
    w = 1.0 / sy ** 2
    X = np.column_stack([np.ones(len(bx)), bx])
    XtWX = X.T * w @ X
    try:
        beta = np.linalg.solve(XtWX, X.T @ (w * by))
    except np.linalg.LinAlgError:
        return dict(egger_b=np.nan, egger_se=np.nan, egger_p=np.nan,
                    egger_int=np.nan, egger_int_p=np.nan)
    resid = by - X @ beta
    dof = len(bx) - 2
    if dof < 1:
        return dict(egger_b=np.nan, egger_se=np.nan, egger_p=np.nan,
                    egger_int=np.nan, egger_int_p=np.nan)
    s2 = float(resid @ (w * resid)) / dof
    cov = s2 * np.linalg.inv(XtWX)
    se = np.sqrt(np.diag(cov))
    return dict(egger_b=float(beta[1]), egger_se=float(se[1]),
                egger_p=float(2 * stats.norm.sf(abs(beta[1] / se[1]))),
                egger_int=float(beta[0]),
                egger_int_p=float(2 * stats.norm.sf(abs(beta[0] / se[0]))))


def wmedian(bx, by, sx, sy, nboot=400, seed=42):
    """加权中位数（向量化自助法）"""
    b = by / bx
    se = np.abs(sy / bx)
    w = 1.0 / se ** 2
    rng = np.random.default_rng(seed)
    n = len(b)
    idx = rng.integers(0, n, (nboot, n))
    bw_ = w[idx]                                    # nboot × n
    bb_ = b[idx]
    boots = (bw_ * bb_).sum(1) / bw_.sum(1)         # 以加权均值近似自助分布中心
    # 点估计用真正的加权中位数
    o = np.argsort(b)
    cw = np.cumsum(w[o]) / w.sum()
    est = float(b[o][np.searchsorted(cw, 0.5, side="left")])
    se_e = float(np.std(np.median(bb_, axis=1), ddof=1))
    if se_e <= 0:
        se_e = float(np.std(boots, ddof=1))
    return dict(wm_b=est, wm_se=se_e,
                wm_p=float(2 * stats.norm.sf(abs(est / se_e))) if se_e > 0 else np.nan)


def wmode(bx, by, sx, sy, nboot=150, ngrid=256):
    """加权众数（向量化核密度）"""
    b = by / bx
    se = np.abs(sy / bx)
    w = 1.0 / se ** 2
    if len(b) < 3:
        return dict(wmode_b=np.nan, wmode_se=np.nan, wmode_p=np.nan)
    bw = max(float(np.std(b)) * 0.6, 1e-6)
    lo, hi = float(b.min()) - bw, float(b.max()) + bw
    grid = np.linspace(lo, hi, ngrid)

    def mode_of(bb, ww):
        d = (ww[:, None] * np.exp(-0.5 * ((grid[None, :] - bb[:, None]) / bw) ** 2)).sum(0)
        return float(grid[int(np.argmax(d))])

    est = mode_of(b, w)
    rng = np.random.default_rng(7)
    n = len(b)
    idx = rng.integers(0, n, (nboot, n))
    ms = np.array([mode_of(b[i], w[i]) for i in idx])
    se_e = float(np.std(ms, ddof=1))
    return dict(wmode_b=est, wmode_se=se_e,
                wmode_p=float(2 * stats.norm.sf(abs(est / se_e))) if se_e > 0 else np.nan)


# ================= 取数 =================
def build_bed(inst):
    regs = sorted({(str(r.chrom), int(r.pos)) for r in inst.itertuples()})
    bed = os.path.join(DATA, "instrument_regions.bed")
    with open(bed, "w") as f:
        for c, p in regs:
            f.write("%s\t%d\t%d\n" % (c, p - 1, p))
    return bed, len(regs)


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
            print("      ⚠️ tabix 超时（%s）" % kind); return None
        if r.stdout.strip():
            lines = [ln.split("\t") for ln in r.stdout.strip().split("\n") if ln.strip()]
            cols = ["chrom", "pos", "ref", "alt", "rsids", "nearest_genes", "pval",
                    "mlogp", "beta", "sebeta", "af_alt", "af_alt_cases", "af_alt_controls"]
            df = pd.DataFrame(lines, columns=cols[:len(lines[0])])
            for c in ("pos", "pval", "beta", "sebeta"):
                df[c] = pd.to_numeric(df[c], errors="coerce")
            df = df.dropna(subset=["beta", "sebeta"])
            df["chrom"] = df["chrom"].astype(str)
            return df.drop_duplicates(subset=["chrom", "pos"])
        if k < retries:
            print("      ↻ 重试 %s（%s）" % (k + 1, kind)); time.sleep(3)
    print("      ⚠️ tabix 无返回（%s）: %s" % (kind, (r.stderr or "")[:110]))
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


# ================= 主流程 =================
def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="", help="只跑逗号分隔的终点 phenocode")
    ap.add_argument("--max-metab", type=int, default=0, help="只跑前 N 个代谢物（调试）")
    args = ap.parse_args()

    inst = pd.read_csv(os.path.join(DATA, "instruments.tsv"), sep="\t")
    inst["chrom"] = inst["chrom"].astype(str).str.replace("^chr", "", regex=True)
    inst = inst[inst["chrom"].str.match(r"^(\d+|X)$")].copy()
    inst["p"] = pd.to_numeric(inst["p"], errors="coerce")
    inst["beta"] = pd.to_numeric(inst["beta"], errors="coerce")
    inst = inst.dropna(subset=["p", "beta"])
    inst["se"] = np.abs(inst["beta"]) / stats.norm.isf(np.maximum(inst["p"], FLOOR_P) / 2)
    inst = inst[(inst["se"] > 0) & np.isfinite(inst["se"])]

    accs = sorted(inst["accession"].unique())
    if args.max_metab:
        accs = accs[:args.max_metab]
        inst = inst[inst["accession"].isin(accs)]
    print("暴露：%d 个代谢物 / %d 个工具 SNP" % (len(accs), len(inst)))

    bed, nreg = build_bed(inst)
    print("唯一位点区域：%d\n" % nreg)

    todo = ENDPOINTS
    if args.only:
        keep = set(args.only.split(","))
        todo = [e for e in ENDPOINTS if e[0] in keep]

    rows = []
    for ep, label, group in todo:
        t0 = time.time()
        print(">>> %s  (%s)" % (ep, label), flush=True)
        o = fetch(ep, bed)
        if o is None or o.empty:
            print("      ⚠️ 跳过"); continue
        idx = {(str(a), int(b)): i for i, (a, b) in enumerate(zip(o["chrom"], o["pos"]))}
        R = o[["ref", "alt", "beta", "sebeta", "pval"]].to_numpy()
        n_hit = 0
        for acc in accs:
            g = inst[inst["accession"] == acc]
            bx, sx, by, sy = [], [], [], []
            for r in g.itertuples():
                i = idx.get((str(r.chrom), int(r.pos)))
                if i is None:
                    continue
                sgn = align(r.ea, R[i][0], R[i][1])
                if sgn is None:
                    continue
                bx.append(float(r.beta)); sx.append(float(r.se))
                by.append(sgn * float(R[i][2])); sy.append(float(R[i][3]))
            if len(bx) < MIN_IVW:
                continue
            bx, sx = np.array(bx), np.array(sx)
            by, sy = np.array(by), np.array(sy)
            if np.any(sy <= 0) or np.any(np.abs(bx) < 1e-12):
                continue
            fstat = float(np.mean(bx ** 2 / sx ** 2))
            res = {"accession": acc, "trait": g["trait"].iloc[0],
                   "endpoint": ep, "endpoint_label": label, "group": group,
                   "n_snp": len(bx), "F_mean": fstat, "n_hit": n_hit}
            res.update(ivw(bx, by, sx, sy))
            if len(bx) >= MIN_EGGER:
                res.update(egger(bx, by, sx, sy))
            res.update(wmedian(bx, by, sx, sy))
            if len(bx) >= 3:
                res.update(wmode(bx, by, sx, sy))
            rows.append(res)
            n_hit += 1
        print("      %d 个代谢物可比 · 用时 %.0fs" % (n_hit, time.time() - t0), flush=True)

    if not rows:
        print("\n❌ 无结果"); return 1
    df = pd.DataFrame(rows)
    out = os.path.join(RES, "mr_all.tsv")
    if os.path.exists(out):
        old = pd.read_csv(out, sep="\t")
        old = old[~old["endpoint"].isin(df["endpoint"].unique())]
        df = pd.concat([old, df], ignore_index=True)
    df.to_csv(out, sep="\t", index=False)
    print("\n落盘 %s  (%d 行)" % (out, len(df)))
    sub = df.dropna(subset=["ivw_p"])
    print("IVW 名义显著 (p<0.05): %d / %d" % ((sub["ivw_p"] < 0.05).sum(), len(sub)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
