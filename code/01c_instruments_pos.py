#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L1c · 重出 instruments.tsv（带 chr/pos，供 tabix 定位）
   从已下载的 GWAS Catalog associations 全量导出里重建，列名做多别名容错。"""
import csv
import io
import os
import re
import sys
import zipfile

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
ZIP = os.path.join(DATA, "_gwas_catalog_associations-full.zip")
LO, HI = 90199621, 90201020
GW = 5e-8

BETA_COLS = ("OR or BETA", "OR(BETA)", "BETA", "BETA (TEXT)", "OR (TEXT)")
P_COLS = ("P-VALUE", "PVALUE", "P-VALUE (TEXT)")
EAF_COLS = ("RISK ALLELE FREQUENCY", "RISK ALLELE FREQUENCY (APPROX)")
SNP_COLS = ("SNPS", "SNP_ID_CURRENT")


def pick(cols, names):
    for n in names:
        if n in cols:
            return n
    for c in cols:
        for n in names:
            if n.lower() == c.lower():
                return c
    return None


def main():
    z = zipfile.ZipFile(ZIP)
    names = z.namelist()
    aname = next(n for n in names if "association" in n and n.endswith(".tsv"))
    sname = next((n for n in names if "stud" in n and n.endswith(".tsv")), None)
    print("associations:", aname, "| studies:", sname)

    meta = {}
    if sname:
        with z.open(sname) as fh:
            rd = csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t")
            acol = pick(rd.fieldnames, ("STUDY ACCESSION", "STUDY_ACCESSION"))
            tcol = pick(rd.fieldnames, ("DISEASE/TRAIT", "DISEASE TRAIT"))
            icol = pick(rd.fieldnames, ("INITIAL SAMPLE SIZE",))
            pcol = pick(rd.fieldnames, ("PUBMED ID", "PUBMEDID"))
            for row in rd:
                acc = (row.get(acol) or "").strip()
                m = re.match(r"GCST(\d+)", acc)
                if not m or not (LO <= int(m.group(1)) <= HI):
                    continue
                meta[acc] = ((row.get(tcol) or "").strip(),
                             (row.get(icol) or "").strip(),
                             (row.get(pcol) or "").strip())
        print("区间内研究数:", len(meta))

    rows, skip = [], {"study": 0, "p": 0, "beta": 0, "rs": 0, "pos": 0, "allele": 0}
    n_scan = 0
    with z.open(aname) as fh:
        rd = csv.DictReader(io.TextIOWrapper(fh, "utf-8"), delimiter="\t")
        C = rd.fieldnames
        print("列样例:", C[:16], "…")
        bcol, pcol2 = pick(C, BETA_COLS), pick(C, P_COLS)
        ecol, scol = pick(C, EAF_COLS), pick(C, SNP_COLS)
        chrc, posc = pick(C, ("CHR_ID",)), pick(C, ("CHR_POS",))
        racol = pick(C, ("STRONGEST SNP-RISK ALLELE", "STRONGEST SNP-RISK ALLELE(S)"))
        accl = pick(C, ("STUDY ACCESSION", "STUDY_ACCESSION"))
        print("取列: beta=%s p=%s eaf=%s snp=%s chr=%s pos=%s allele=%s acc=%s"
              % (bcol, pcol2, ecol, scol, chrc, posc, racol, accl))
        for row in rd:
            acc = (row.get(accl) or "").strip()
            m = re.match(r"GCST(\d+)", acc)
            if not m or not (LO <= int(m.group(1)) <= HI):
                continue
            n_scan += 1
            try:
                p = float(row.get(pcol2) or "nan")
            except ValueError:
                skip["p"] += 1
                continue
            if not (p < GW):
                skip["p"] += 1
                continue
            try:
                b = float(row.get(bcol) or "nan")
            except ValueError:
                skip["beta"] += 1
                continue
            ra = (row.get(racol) or "").strip()
            if "-" not in ra:
                skip["allele"] += 1
                continue
            rs, allele = ra.split("-")[0], ra.split("-")[-1]
            if not rs.startswith("rs"):
                rs = (row.get(scol) or "").strip()
            if not rs.startswith("rs"):
                skip["rs"] += 1
                continue
            chrom = (row.get(chrc) or "").strip()
            try:
                pos = int(float(row.get(posc)))
            except (TypeError, ValueError):
                skip["pos"] += 1
                continue
            eaf = (row.get(ecol) or "").strip()
            tcol2 = pick(C, ("DISEASE/TRAIT", "DISEASE TRAIT"))
            t = ((row.get(tcol2) or "").strip() if tcol2 else "")
            ini = (row.get(pick(C, ("INITIAL SAMPLE SIZE",)) or "") or "").strip()
            pmid = (row.get(pick(C, ("PUBMEDID", "PUBMED ID")) or "") or "").strip()
            rows.append((acc, t, rs, allele, eaf, b, p, chrom, pos, ini, pmid))

    if not rows:
        print("❌ 0 行，停止（不当结论）。skip=", skip)
        sys.exit(2)
    outp = os.path.join(DATA, "instruments.tsv")
    with open(outp, "w", encoding="utf-8") as f:
        f.write("accession\ttrait\trsid\tea\teaf\tbeta\tp\tchrom\tpos\tsample\tpmid\n")
        for r in rows:
            f.write("%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n" % r)
    print("\n落盘", outp)
    print("区间内关联行扫描:", n_scan, "→ 保留", len(rows), "| 跳过明细:", skip)
    accs = {r[0] for r in rows}
    print("覆盖代谢物研究数:", len(accs))
    from collections import Counter
    c = Counter(r[0] for r in rows)
    v = sorted(c.values())
    print("每代谢物工具数: min=%d 中位=%d max=%d" % (v[0], v[len(v) // 2], v[-1]))
    # 各终点统计
    print("\n示例:")
    for r in rows[:5]:
        print("  ", r[0], r[1][:34], r[2], r[3], "b=%.3f" % r[5], "p=%.1e" % r[6],
              r[7], r[8], r[9][:26])


if __name__ == "__main__":
    main()
