#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L1 · 代谢物工具变量（批量路线）
   一次下载 GWAS Catalog associations 全量导出（73.7 MB），
   过滤出代谢物区间的全部关联 → instruments.tsv（幂等：zip 已存在即跳过下载）。
"""
import csv
import io
import os
import re
import sys
import urllib.request
import zipfile

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
os.makedirs(DATA, exist_ok=True)
ZIP = os.path.join(DATA, "_gwas_catalog_associations-full.zip")
URL = ("https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/"
       "gwas-catalog-associations_ontology-annotated-full.zip")

LO, HI = 90199621, 90201020          # 陈 et al. 2023 血浆代谢组
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/124.0 Safari/537.36"
GW = 5e-8


def download():
    if os.path.exists(ZIP) and os.path.getsize(ZIP) > 60e6:
        print(f"zip 已存在，跳过下载（{os.path.getsize(ZIP)/1e6:.1f} MB）")
        return
    print(f"下载 {URL}")
    req = urllib.request.Request(URL, headers={"User-Agent": UA})
    with urllib.request.urlopen(req, timeout=600) as r, open(ZIP, "wb") as f:
        n = 0
        while True:
            b = r.read(1 << 20)
            if not b:
                break
            f.write(b)
            n += len(b)
            if n % (10 << 20) < (1 << 20):
                print(f"   … {n/1e6:.0f} MB")
    print(f"完成 {os.path.getsize(ZIP)/1e6:.1f} MB")


def main():
    download()
    z = zipfile.ZipFile(ZIP)
    names = z.namelist()
    print("zip 内文件:", names)

    def pick(sub):
        for n in names:
            if sub in n and n.endswith(".tsv"):
                return n
        return None

    aname, sname = pick("association"), pick("studies")
    print("associations:", aname, "| studies:", sname)

    # 研究元信息（trait / 样本量）
    meta = {}
    if sname:
        with z.open(sname) as fh:
            rd = csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t")
            for row in rd:
                acc = (row.get("STUDY ACCESSION") or "").strip()
                m = re.match(r"GCST(\d+)", acc)
                if not m:
                    continue
                v = int(m.group(1))
                if LO <= v <= HI:
                    meta[acc] = {"trait": (row.get("DISEASE/TRAIT") or "").strip(),
                                 "init": (row.get("INITIAL SAMPLE SIZE") or "").strip(),
                                 "pmid": (row.get("PUBMED ID") or "").strip()}
        print(f"区间内研究: {len(meta)}")

    rows = []
    with z.open(aname) as fh:
        rd = csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t")
        cols = rd.fieldnames
        print("associations 列:", cols[:14], "…")
        for row in rd:
            acc = (row.get("STUDY ACCESSION") or "").strip()
            m = re.match(r"GCST(\d+)", acc)
            if not m:
                continue
            v = int(m.group(1))
            if not (LO <= v <= HI):
                continue
            rows.append(row)
    print(f"区间内关联行: {len(rows)}")
    if not rows:
        print("❌ 0 行 —— 停止（不要当结论）"); sys.exit(2)

    # 逐列容错取名
    def g(row, *cands):
        for c in cands:
            if c in row and row[c] not in (None, "", "NA", "NR"):
                return row[c]
        return ""

    out = os.path.join(DATA, "instruments.tsv")
    n_bad = 0
    with open(out, "w", encoding="utf-8") as f:
        f.write("accession\ttrait\trsid\tea\toea\teaf\tbeta\tse\tp\tpmid\n")
        for row in rows:
            acc = row["STUDY ACCESSION"].strip()
            rs = g(row, "SNPS")
            ea = g(row, "STRONGEST SNP-RISK ALLELE")
            eaf = g(row, "RISK ALLELE FREQUENCY")
            beta = g(row, "OR(BETA)")
            se = g(row, "95% CI") or ""
            try:
                p = float(g(row, "P-VALUE"))
            except ValueError:
                n_bad += 1
                continue
            if p > GW or not rs:
                continue
            # STRONGEST SNP-RISK ALLELE 形如 rs123-A；
            if "-" in ea:
                parts = ea.split("-")
                rs, allele = parts[0], parts[-1]
            else:
                allele = ""
            try:
                b = float(beta)
            except ValueError:
                n_bad += 1
                continue
            mm = meta.get(acc, {})
            f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % (
                acc, mm.get("trait", ""), rs, allele, eaf or "", b, se, p, mm.get("pmid", "")))

    print(f"\n落盘 {out}")
    print(f"跳过异常 {n_bad} 行")
    with open(out, encoding="utf-8") as f:
        n = sum(1 for _ in f) - 1
    print(f"工具 SNP 合计 {n}")


if __name__ == "__main__":
    main()
