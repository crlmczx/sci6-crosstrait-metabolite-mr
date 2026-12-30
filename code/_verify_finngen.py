#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""校验 21 个 FinnGen 终点文件的完整性（本地大小 == 远端 Content-Length）+ tbi 存在"""
import os
import urllib.request

OUT = "/Users/crlmczx/data/hcc_realdat/gwas"
BASE = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
        "finngen_R12_{}.gz")
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/124.0 Safari/537.36"
EP = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS",
      "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
      "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI",
      "E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS",
      "C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE"]

ok = 0
for ep in EP:
    f = os.path.join(OUT, "finngen_R12_%s.gz" % ep)
    tbi = f + ".tbi"
    loc = os.path.getsize(f) if os.path.exists(f) else 0
    try:
        req = urllib.request.Request(BASE.format(ep), headers={"User-Agent": UA},
                                     method="HEAD")
        rem = int(urllib.request.urlopen(req, timeout=40).headers.get("Content-Length", 0))
    except Exception as e:
        rem = -1
    good = (loc == rem) and os.path.exists(tbi)
    ok += good
    print("%-30s %12d / %-12s tbi=%s  %s"
          % (ep, loc, rem, "Y" if os.path.exists(tbi) else "N", "OK" if good else "BAD"))
print("\n完整且带索引: %d / %d" % (ok, len(EP)))
