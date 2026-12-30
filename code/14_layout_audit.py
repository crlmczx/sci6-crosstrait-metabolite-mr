#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""图件裁切硬检验（几何，不依赖 vision）
判据：PNG 最外 BORDER 像素边框内若存在非白像素 → 内容触达画布边缘 → 判定可能被裁切。
同时对每行/每列统计墨迹范围，输出上下左右留白像素数。
输出：figures/LAYOUT_AUDIT.txt / .json
"""
import json
import os
import sys

import numpy as np
from PIL import Image

FIG = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱/figures"
BORDER = 4
files = sorted(f for f in os.listdir(FIG) if f.endswith(".png") and not f.startswith("_"))
rows, out = [], {}
for f in files:
    im = Image.open(os.path.join(FIG, f)).convert("L")
    a = np.asarray(im)
    ink = a < 245
    if not ink.any():
        out[f] = {"status": "BLANK"}
        continue
    ys, xs = np.where(ink)
    top, bot = int(ys.min()), int(a.shape[0] - 1 - ys.max())
    left, right = int(xs.min()), int(a.shape[1] - 1 - xs.max())
    edge = (ink[:BORDER, :].any() or ink[-BORDER:, :].any()
            or ink[:, :BORDER].any() or ink[:, -BORDER:].any())
    status = "CLIPPED?" if edge else "OK"
    out[f] = {"status": status, "size": [a.shape[1], a.shape[0]],
              "margin_top": top, "margin_bottom": bot,
              "margin_left": left, "margin_right": right}
    rows.append((status, f, a.shape[1], a.shape[0], top, bot, left, right))

print("%-9s %-42s %10s %8s %7s %7s %7s %7s" % ("判定", "文件", "宽", "高", "上", "下", "左", "右"))
print("-" * 104)
for r in rows:
    print("%-9s %-42s %10d %8d %7d %7d %7d %7d" % r)
bad = [r for r in rows if r[0] != "OK"]
print("\n总 %d 张；触边（疑似裁切）：%d 张" % (len(rows), len(bad)))
for r in bad:
    print("  ⚠️ %s  (上%d 下%d 左%d 右%d)" % (r[1], r[4], r[5], r[6], r[7]))
with open(os.path.join(FIG, "LAYOUT_AUDIT.json"), "w", encoding="utf-8") as fh:
    json.dump(out, fh, ensure_ascii=False, indent=2)
with open(os.path.join(FIG, "LAYOUT_AUDIT.txt"), "w", encoding="utf-8") as fh:
    fh.write("%-9s %-42s %10s %8s %7s %7s %7s %7s\n" % ("status", "file", "w", "h", "top", "bot", "left", "right"))
    for r in rows:
        fh.write("%-9s %-42s %10d %8d %7d %7d %7d %7d\n" % r)
    fh.write("\n触边 %d / %d\n" % (len(bad), len(rows)))
sys.exit(0)
