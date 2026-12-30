#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L1b · 工具变量抽取：从 GWAS Catalog 各代谢物研究的 associations 里
   取 (rsid, effect_allele, EAF, beta, se, p)，过滤 p<5e-8，落 instruments.tsv。
   幂等（每研究缓存）。"""
import json
import os
import re
import time
import urllib.request

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
CACHE = os.path.join(DATA, "_gcst_assoc")
os.makedirs(CACHE, exist_ok=True)

UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/124.0 Safari/537.36")
URL = ("https://www.ebi.ac.uk/gwas/rest/api/studies/{}/associations"
       "?projection=associationByStudy&size=500")
GW = 5e-8
RS = re.compile(r"^(rs\d+)")


def get(url, tries=3, timeout=60):
    for k in range(tries):
        try:
            r = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            return json.loads(urllib.request.urlopen(r, timeout=timeout).read())
        except Exception as e:
            if k == tries - 1:
                return {"__error__": str(e)[:120]}
            time.sleep(2 * (k + 1))
    return {}


def main():
    idx = os.path.join(DATA, "metabolite_gwas_index.tsv")
    accs = []
    with open(idx, encoding="utf-8") as f:
        next(f)
        for ln in f:
            a = ln.split("\t")[0].strip()
            if a.startswith("GCST"):
                accs.append(a)
    print(f"待抽取代谢物研究: {len(accs)}")

    rows, per = [], {}
    for i, acc in enumerate(accs, 1):
        cf = os.path.join(CACHE, acc + ".json")
        if os.path.exists(cf):
            d = json.load(open(cf, encoding="utf-8"))
        else:
            d = get(URL.format(acc))
            json.dump(d, open(cf, "w", encoding="utf-8"), ensure_ascii=False)
            time.sleep(0.25)
        assoc = ((d.get("_embedded") or {}).get("associations")) or []
        n = 0
        for a in assoc:
            p = a.get("pvalue")
            if p is None or float(p) > GW:
                continue
            ra = (a.get("strongestRiskAlleles") or [{}])
            name = ""
            if ra and isinstance(ra, list):
                name = (ra[0].get("riskAlleleName") or "")
            m = RS.match(name)
            if not m:
                continue
            rsid = m.group(1)
            ea = name.split("-")[-1] if "-" in name else ""
            eaf = a.get("riskFrequency")
            beta, se = a.get("betaNum"), a.get("standardError")
            if beta is None or se is None or ea == "":
                continue
            if (a.get("betaDirection") or "") == "decrease":
                beta = -abs(float(beta))
            else:
                beta = abs(float(beta))
            rows.append({"accession": acc, "rsid": rsid, "ea": ea,
                         "eaf": eaf if eaf is not None else "",
                         "beta": float(beta), "se": float(se), "p": float(p)})
            n += 1
        per[acc] = n
        if i % 40 == 0:
            print(f"  … {i}/{len(accs)}  已累计 {len(rows)} 个工具 SNP")

    out = os.path.join(DATA, "instruments.tsv")
    with open(out, "w", encoding="utf-8") as f:
        f.write("accession\trsid\tea\teaf\tbeta\tse\tp\n")
        for r in rows:
            f.write(f'{r["accession"]}\t{r["rsid"]}\t{r["ea"]}\t{r["eaf"]}\t'
                    f'{r["beta"]}\t{r["se"]}\t{r["p"]}\n')
    ns = sorted(per.values())
    print(f"\n落盘 {out}")
    print(f"工具 SNP 合计 {len(rows)}；有工具的代谢物 {sum(1 for v in per.values() if v)}/{len(accs)}")
    if ns:
        print(f"每个代谢物的工具数：min={ns[0]} 中位={ns[len(ns)//2]} max={ns[-1]}")


if __name__ == "__main__":
    main()
