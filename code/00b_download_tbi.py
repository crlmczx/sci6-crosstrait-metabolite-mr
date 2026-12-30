#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L0b · 下载 FinnGen 各终点的 tabix 索引（.tbi，每个约 1 MB）→ 本地 tabix 秒级取区域"""
import os
import urllib.request

OUT = "/Users/crlmczx/data/hcc_realdat/gwas"
BASE = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
        "finngen_R12_{}.gz.tbi")
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/124.0 Safari/537.36"

EP = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS",
      "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
      "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI",
      "E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS",
      "C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]

ok = 0
for ep in EP:
    d = os.path.join(OUT, "finngen_R12_%s.gz.tbi" % ep)
    if os.path.exists(d) and os.path.getsize(d) > 10000:
        ok += 1
        continue
    try:
        req = urllib.request.Request(BASE.format(ep), headers={"User-Agent": UA})
        with urllib.request.urlopen(req, timeout=180) as r, open(d, "wb") as f:
            f.write(r.read())
        ok += 1
        print("✅ %s  %.1f KB" % (ep, os.path.getsize(d) / 1024))
    except Exception as e:
        print("❌ %s  %s" % (ep, str(e)[:90]))
print("\ntbi 就绪 %d/%d" % (ok, len(EP)))
