#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L2-pre · 阳性对照：15 个公认肝病/代谢位点 × 21 个 FinnGen 终点
   （GRCh38 坐标；同时验证 tabix-over-HTTP 链路对所有终点可用）"""
import os
import subprocess
import time

import pandas as pd

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")
GWAS = "/Users/crlmczx/data/hcc_realdat/gwas"
os.makedirs(RES, exist_ok=True)
REMOTE = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
          "finngen_R12_{}.gz")

SNPS = [   # (rsid, chrom, pos GRCh38, gene)
    ("rs738409", "22", 43928847, "PNPLA3"),
    ("rs58542926", "19", 19268742, "TM6SF2"),
    ("rs641738", "19", 54173592, "MBOAT7"),
    ("rs1260326", "2", 27508073, "GCKR"),
    ("rs1800562", "6", 26092913, "HFE"),
    ("rs12979860", "19", 39248147, "IFNL3"),
    ("rs429358", "19", 44908684, "APOE"),
    ("rs11591147", "1", 55039974, "PCSK9"),
    ("rs1367117", "2", 21012663, "APOB"),
    ("rs1801133", "1", 11796321, "MTHFR"),
    ("rs10455872", "6", 160589086, "LPA"),
    ("rs7903146", "10", 112998590, "TCF7L2"),
    ("rs9939609", "16", 53786615, "FTO"),
    ("rs17580", "14", 94380925, "SERPINA1"),
    ("rs1800795", "7", 22727026, "IL6"),
]
EP = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS",
      "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
      "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI",
      "E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS",
      "C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]

bed = os.path.join(DATA, "positive_control_snps.bed")
with open(bed, "w") as f:
    for _, c, p, _g in SNPS:
        f.write("%s\t%d\t%d\n" % (c, p - 1, p))
print("BED:", bed)

rows = []
for ep in EP:
    local = os.path.join(GWAS, "finngen_R12_%s.gz" % ep)
    src = local if (os.path.exists(local) and os.path.exists(local + ".tbi")
                    and os.path.getsize(local) > 1e6) else REMOTE.format(ep)
    t0 = time.time()
    try:
        r = subprocess.run(["tabix", src, "-R", bed], capture_output=True, text=True, timeout=900)
    except subprocess.TimeoutExpired:
        print("❌ %-28s 超时" % ep); continue
    n = len([x for x in r.stdout.split("\n") if x.strip()])
    kind = "local" if src.startswith("/") else "http"
    print("%-28s %-5s 命中 %2d 位点  %.0fs" % (ep, kind, n, time.time() - t0), flush=True)
    for ln in r.stdout.strip().split("\n"):
        if not ln.strip():
            continue
        p = ln.split("\t")
        rows.append({"endpoint": ep, "chrom": p[0], "pos": int(p[1]),
                     "ref": p[2], "alt": p[3], "rsids": p[4],
                     "nearest_genes": p[5], "pval": float(p[6]),
                     "beta": float(p[8]), "sebeta": float(p[9])})

df = pd.DataFrame(rows)
df.to_csv(os.path.join(RES, "positive_control_15snps_x_21endpoints.tsv"),
          sep="\t", index=False)
print("\n落盘 positive_control_15snps_x_21endpoints.tsv  %d 行" % len(df))
if not df.empty:
    df["mlogp"] = -np.log10(df["pval"].clip(lower=1e-300)) if False else -df["pval"].apply(
        lambda v: __import__("math").log10(max(v, 1e-300)))
    top = df.sort_values("pval").head(12)
    print("\n最强 12 个信号：")
    for r in top.itertuples():
        print("  %-28s %-9s %-10s beta=%+.3f  p=%.2e"
              % (r.endpoint, r.rsids, r.nearest_genes, r.beta, r.pval))
