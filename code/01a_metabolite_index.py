#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L1a · 代谢物 GWAS 清点：把 GCST90199621–GCST90201020 区间的代谢物研究
   逐条查 GWAS Catalog REST，落 (accession, trait, 样本量, 报告关联数)。
   纯 curl/urllib，不依赖 tabix。幂等（已缓存即跳过）。"""
import json
import os
import time
import urllib.error
import urllib.request

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
OUT = os.path.join(ROOT, "analysis", "data")
os.makedirs(OUT, exist_ok=True)
CACHE = os.path.join(OUT, "_gcst_meta")
os.makedirs(CACHE, exist_ok=True)

UA = ("Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 "
      "(KHTML, like Gecko) Chrome/124.0 Safari/537.36")
API = "https://www.ebi.ac.uk/gwas/rest/api/studies/{}"


def get(url, tries=3, timeout=45):
    for k in range(tries):
        try:
            r = urllib.request.Request(url, headers={"User-Agent": UA, "Accept": "application/json"})
            return json.loads(urllib.request.urlopen(r, timeout=timeout).read())
        except Exception as e:
            if k == tries - 1:
                return {"__error__": str(e)[:120]}
            time.sleep(1.5 * (k + 1))
    return {}


def main():
    accs = ["GCST%08d" % n for n in range(90199621, 90201021)]
    print(f"候选 GCST: {len(accs)} 个（{accs[0]} … {accs[-1]}）")
    ok, err, rows = 0, 0, []
    for i, acc in enumerate(accs, 1):
        cf = os.path.join(CACHE, acc + ".json")
        if os.path.exists(cf):
            d = json.load(open(cf, encoding="utf-8"))
        else:
            d = get(API.format(acc))
            json.dump(d, open(cf, "w", encoding="utf-8"), ensure_ascii=False)
            time.sleep(0.25)
        if "__error__" in d or not d.get("accessionId"):
            err += 1
            continue
        ok += 1
        dt = d.get("diseaseTrait") or {}
        rows.append({
            "accession": acc,
            "trait": (dt.get("trait") or "").strip(),
            "sample": (d.get("initialSampleSize") or "").strip(),
            "full_pvalue_set": d.get("fullPvalueSet"),
            "snp_count": d.get("snpCount"),
            "pmid": ((d.get("publicationInfo") or {}).get("pubmedId")),
        })
        if i % 40 == 0:
            print(f"  … {i}/{len(accs)}  ok={ok} err={err}")

    with open(os.path.join(OUT, "metabolite_gwas_index.tsv"), "w", encoding="utf-8") as f:
        f.write("accession\ttrait\tsample\tfull_pvalue_set\tsnp_count\tpmid\n")
        for r in rows:
            f.write("\t".join(str(r.get(k, "")) for k in
                              ("accession", "trait", "sample", "full_pvalue_set", "snp_count", "pmid")) + "\n")
    print(f"\n完成：成功 {ok} / 失败 {err} / 共 {len(accs)}")
    print(f"落盘: {os.path.join(OUT, 'metabolite_gwas_index.tsv')}")
    # 抽 10 条看形态
    for r in rows[:10]:
        print("  ", r["accession"], "|", r["trait"][:52], "|", r["sample"][:34])


if __name__ == "__main__":
    main()
