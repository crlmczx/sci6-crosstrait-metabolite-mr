#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""抽验若干代谢物 GWAS 的 meta.yaml（确认同一研究 / 取代谢物名）。
   meta.yaml 仅 ~700 B，无速率限制。"""
import re
import urllib.request

UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/124.0 Safari/537.36"


def subdir(n):
    lo = (n // 1000) * 1000 + 1
    hi = lo + 999
    return "GCST%08d-GCST%08d" % (lo, hi)


def fetch(acc):
    n = int(acc[4:])
    url = ("https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/%s/%s/"
           "%s_buildGRCh38.tsv.gz-meta.yaml" % (subdir(n), acc, acc))
    try:
        req = urllib.request.Request(url, headers={"User-Agent": UA})
        return urllib.request.urlopen(req, timeout=30).read().decode("utf-8", "ignore")
    except Exception as e:
        return "__ERR__ " + str(e)[:80]


for a in ["GCST90199621", "GCST90200000", "GCST90200500", "GCST90201020"]:
    t = fetch(a)
    if t.startswith("__ERR__"):
        print("%s  %s" % (a, t))
        continue
    trait = re.search(r"trait_description:\s*\n\s*-\s*(.+)", t)
    onto = re.search(r"ontology_mapping:\s*\n\s*-\s*(.+)", t)
    samp = re.search(r"sample_size:\s*(\d+)", t)
    harm = re.search(r"is_harmonised:\s*(\w+)", t)
    print("%s | %-38s | %-14s | n=%-7s | harmonised=%s"
          % (a, (trait.group(1).strip() if trait else "?"),
             (onto.group(1).strip() if onto else "?"),
             (samp.group(1) if samp else "?"),
             (harm.group(1) if harm else "?")))
