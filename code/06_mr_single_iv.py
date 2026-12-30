#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""① L2b · 单工具代谢物 Wald ratio 补跑（覆盖度 392 → 671）
将仅 1 个可用工具的代谢物纳入，方法为 Wald ratio：b = by/bx, se = |sy/bx|。
与 02 共用取数/对齐口径，输出独立文件供敏感性分析引用。
输出：results/mr_single_iv.tsv
"""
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
FLOOR_P = 1e-300


def load_instruments():
    inst = pd.read_csv(os.path.join(DATA, "instruments.tsv"), sep="\t")
    inst["chrom"] = inst["chrom"].astype(str).str.replace("^chr", "", regex=True)
    inst = inst[inst["chrom"].str.match(r"^(\d+|X)$")].copy()
    inst["p"] = pd.to_numeric(inst["p"], errors="coerce")
    inst["beta"] = pd.to_numeric(inst["beta"], errors="coerce")
    inst["eaf"] = pd.to_numeric(inst["eaf"], errors="coerce")
    inst["pos"] = pd.to_numeric(inst["pos"], errors="coerce")
    inst = inst.dropna(subset=["p", "beta", "pos"])
    inst["se"] = np.abs(inst["beta"]) / stats.norm.isf(np.maximum(inst["p"], FLOOR_P) / 2)
    inst = inst[(inst["se"] > 0) & np.isfinite(inst["se"])]
    # 位点去重：同一代谢物同一 (chrom,pos) 只留 p 最小者
    inst = inst.sort_values("p").drop_duplicates(subset=["accession", "chrom", "pos"])
    return inst


def build_bed(inst):
    regs = sorted({(str(r.chrom), int(r.pos)) for r in inst.itertuples()})
    bed = os.path.join(DATA, "instrument_regions_single.bed")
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
    r = None
    for k in range(retries + 1):
        try:
            r = subprocess.run(["tabix", src, "-R", bed], capture_output=True,
                               text=True, timeout=2400)
        except subprocess.TimeoutExpired:
            print("      ⚠️ tabix 超时（%s）" % kind)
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
            print("      ↻ 重试 %d（%s）" % (k + 1, kind))
            time.sleep(3)
    print("      ⚠️ tabix 无返回（%s）: %s" % (kind, (r.stderr or "")[:110] if r else ""))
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


def main():
    inst = load_instruments()
    print("过滤后：%d 代谢物 / %d 工具行" % (inst["accession"].nunique(), len(inst)))
    cnt = inst.groupby("accession").size()
    single_acc = set(cnt[cnt == 1].index)
    print("单工具代谢物（原始）：%d" % len(single_acc))

    bed, nreg = build_bed(inst)
    print("唯一位点区域：%d\n" % nreg)

    rows = []
    for ep, label, group in ENDPOINTS:
        t0 = time.time()
        print(">>> %s (%s)" % (ep, label), flush=True)
        o = fetch(ep, bed)
        if o is None or o.empty:
            print("      ⚠️ 跳过")
            continue
        idx = {(str(a), int(b)): i for i, (a, b) in enumerate(zip(o["chrom"], o["pos"]))}
        R = o[["ref", "alt", "beta", "sebeta", "pval", "af_alt"]].to_numpy()
        n_out = 0
        for acc in single_acc:
            g = inst[inst["accession"] == acc]
            bx, sx, by, sy, afx, afo = [], [], [], [], [], []
            for r in g.itertuples():
                i = idx.get((str(r.chrom), int(r.pos)))
                if i is None:
                    continue
                sgn = align(r.ea, R[i][0], R[i][1])
                if sgn is None:
                    continue
                bx.append(float(r.beta)); sx.append(float(r.se))
                by.append(sgn * float(R[i][2])); sy.append(float(R[i][3]))
                afx.append(float(r.eaf) if np.isfinite(r.eaf) else np.nan)
                afo.append(float(R[i][5]) if np.isfinite(R[i][5]) else np.nan)
            if len(bx) != 1:
                continue
            bx = bx[0]; by = by[0]; sx = sx[0]; sy = sy[0]
            if abs(bx) < 1e-12 or sy <= 0:
                continue
            b = by / bx
            se = abs(sy / bx)
            rows.append({
                "accession": acc, "trait": g["trait"].iloc[0],
                "endpoint": ep, "endpoint_label": label, "group": group,
                "rsid": g["rsid"].iloc[0], "chrom": g["chrom"].iloc[0],
                "pos": int(g["pos"].iloc[0]),
                "ea": g["ea"].iloc[0], "eaf": afx, "af_out": afo,
                "bx": bx, "sx": sx, "by": by, "sy": sy,
                "n_snp": 1, "F_mean": float(bx ** 2 / sx ** 2),
                "wald_b": b, "wald_se": se,
                "wald_p": float(2 * stats.norm.sf(abs(b / se))),
            })
            n_out += 1
        print("      %d 个单工具代谢物可比 · 用时 %.0fs" % (n_out, time.time() - t0), flush=True)

    if not rows:
        print("\n❌ 无结果（不当结论）")
        return 2
    df = pd.DataFrame(rows)
    out = os.path.join(RES, "mr_single_iv.tsv")
    df.to_csv(out, sep="\t", index=False)
    print("\n落盘 %s (%d 行)" % (out, len(df)))
    print("覆盖代谢物：%d 个" % df["accession"].nunique())
    print("Wald 名义显著 p<0.05: %d / %d (%.1f%%)"
          % ((df["wald_p"] < 0.05).sum(), len(df), 100 * (df["wald_p"] < 0.05).mean()))
    q = df["F_mean"].quantile([.05, .5, .95])
    print("F:  p5=%.1f 中位=%.1f p95=%.1f" % (q.iloc[0], q.iloc[1], q.iloc[2]))
    print("F<10 占比：%.1f%%" % (100 * (df["F_mean"] < 10).mean()))
    return 0


if __name__ == "__main__":
    sys.exit(main())
