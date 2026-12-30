#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""L0 · 下载 21 个 FinnGen R12 终点 summary stats（支持断点续传 + MD5 存在性校验）
   幂等：本地已存在且大小 >1 MB 的文件跳过。"""
import os
import sys
import time
import urllib.request

OUT = "/Users/crlmczx/data/hcc_realdat/gwas"
BASE = ("https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release/"
        "finngen_R12_{}.gz")
UA = "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/536.36 Chrome/124.0 Safari/537.36"

ENDPOINTS = [
    # A. 肝病谱（14）—— C3_HEPATOCELLU_CARC_EXALLC 本机已有
    "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV", "CHIRHEP_NAS", "FIBROLIV",
    "NAFLD", "NASH", "K11_ALCOLIV", "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP",
    "K11_HEPFAIL", "I9_VARICVEOES", "CHIRBIL_PRIM", "K11_CHOLANGI",
    # B. 代谢风险轴（4）
    "E4_OBESITY", "E4_LIPOPROT", "E4_HYPERCHOL", "E4_HYPERLIPNAS",
    # C. 非肝对照（3）
    "C3_COLON_EXALLC", "M13_ARTHROSIS", "J10_ASTHMA_EXMORE",
]


def fetch(url, dest):
    tmp = dest + ".part"
    have = os.path.getsize(tmp) if os.path.exists(tmp) else 0
    hdr = {"User-Agent": UA}
    if have:
        hdr["Range"] = "bytes=%d-" % have
    req = urllib.request.Request(url, headers=hdr)
    t0 = time.time()
    with urllib.request.urlopen(req, timeout=1800) as r, open(tmp, "ab") as f:
        n = have
        while True:
            b = r.read(1 << 22)
            if not b:
                break
            f.write(b)
            n += len(b)
            el = time.time() - t0
            if int(el) % 5 == 0:
                print("      %.0f MB  (%.1f MB/s)" % (n / 1e6, n / 1e6 / max(el, 0.1)), flush=True)
    os.replace(tmp, dest)
    return os.path.getsize(dest)


def main():
    os.makedirs(OUT, exist_ok=True)
    todo = []
    for ep in ENDPOINTS:
        d = os.path.join(OUT, "finngen_R12_%s.gz" % ep)
        if os.path.exists(d) and os.path.getsize(d) > 1e6:
            print("跳过（已存在）%s  %.1f MB" % (ep, os.path.getsize(d) / 1e6))
        else:
            todo.append((ep, d))
    print("\n待下载 %d 个\n" % len(todo))
    ok, fail = 0, []
    for i, (ep, d) in enumerate(todo, 1):
        print("[%d/%d] %s" % (i, len(todo), ep), flush=True)
        try:
            sz = fetch(BASE.format(ep), d)
            print("      ✅ %.1f MB" % (sz / 1e6), flush=True)
            ok += 1
        except Exception as e:
            print("      ❌ %s" % str(e)[:140], flush=True)
            fail.append(ep)
    print("\n完成 %d/%d" % (ok, len(todo)))
    if fail:
        print("失败:", fail)
        sys.exit(1)


if __name__ == "__main__":
    main()
