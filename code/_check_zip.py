#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""校验 GWAS Catalog 关联导出 zip 完整性，并打印可用文件与列名。"""
import os
import zipfile

Z = os.path.expanduser(
    "~/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱/analysis/data/"
    "_gwas_catalog_associations-full.zip")
print("大小: %.1f MB (%d B)" % (os.path.getsize(Z) / 1e6, os.path.getsize(Z)))
try:
    z = zipfile.ZipFile(Z)
    bad = z.testzip()
    print("testzip:", "✅ 完整" if bad is None else ("❌ 坏条目 " + str(bad)))
    print("文件数:", len(z.namelist()))
    for n in z.namelist():
        print("  %-58s %10.1f MB" % (n, z.getinfo(n).file_size / 1e6))
except Exception as e:
    print("❌ 打不开:", e)
