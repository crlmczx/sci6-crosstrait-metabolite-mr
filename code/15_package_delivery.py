#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""交付打包：Mac 本地目录（→ 再同步到 Windows D 盘）
结构：01_交付_正文与补充材料 / 02_图件_13张原像素 / 03_补充材料表_源数据 /
      04_脚本与校验 / 05_参考文献核验 / 06_结果摘要
规则：文件名中 '·' 一律替换为 '_'（SMB 中文名禁忌）；不用 shutil.copy2（copystat Errno 22）
"""
import hashlib
import os
import shutil
import subprocess

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
OUT = "/Users/crlmczx/data/陈仁主任_SCI_6_跨性状代谢物肝病谱_20260930"
SUB = ["01_交付_正文与补充材料", "02_图件_13张原像素", "03_补充材料表_源数据",
       "04_脚本与校验", "05_参考文献核验", "06_结果摘要"]

for s in SUB:
    os.makedirs(os.path.join(OUT, s), exist_ok=True)


def clean(n):
    return n.replace("·", "_").replace("–", "-")


def cp(src, dst_dir, rename=None):
    if not os.path.exists(src):
        print("   ⚠️ 缺:", src)
        return None
    d = os.path.join(dst_dir, clean(rename or os.path.basename(src)))
    with open(src, "rb") as f1, open(d, "wb") as f2:
        shutil.copyfileobj(f1, f2)          # 不用 copy2
    return d


def md5(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


MS = os.path.join(ROOT, "manuscript")
RES = os.path.join(ROOT, "analysis", "results")
SCR = os.path.join(ROOT, "analysis", "scripts")
FIG = os.path.join(ROOT, "figures")

# ---- 01 交付 ----
d1 = os.path.join(OUT, SUB[0])
cp(os.path.join(MS, "SCI_6_正文_含图版_20260930.docx"), d1)
cp(os.path.join(MS, "SCI_6_补充材料SI_单独成册_20260930.docx"), d1)
for mdp in ("Manuscript_v1.md", "SI_Supplementary_Information.md"):
    cp(os.path.join(MS, mdp), d1)
for stem in ("SCI_6_正文_含图版_20260930", "SCI_6_补充材料SI_单独成册_20260930"):
    src = os.path.join(MS, stem + ".docx")
    if os.path.exists(src):
        subprocess.run(["soffice", "--headless", "--convert-to", "pdf", "--outdir",
                        MS, src], capture_output=True, timeout=600)
        cp(os.path.join(MS, stem + ".pdf"), d1)

# ---- 02 图件 ----
d2 = os.path.join(OUT, SUB[1])
for f in sorted(os.listdir(FIG)):
    if f.endswith(".png") and not f.startswith("_"):
        cp(os.path.join(FIG, f), d2)

# ---- 03 源数据 ----
d3 = os.path.join(OUT, SUB[2])
for f in sorted(os.listdir(RES)):
    if f.endswith((".tsv", ".json")):
        cp(os.path.join(RES, f), d3)
cp(os.path.join(ROOT, "analysis", "data", "instruments.tsv"), d3, "instrument_inventory_full.tsv")
cp(os.path.join(RES, "M_T2_significant_pairs.tsv"), d3, "significant_pairs_full.tsv")
cp(os.path.join(RES, "liver_eqtl_snp_gene.tsv"), d3, "liver_eqtl_snp_gene_full.tsv")
cp(os.path.join(RES, "liver_eqtl_chain.tsv"), d3, "liver_eqtl_chain_full.tsv")
cp(os.path.join(RES, "loo_summary.tsv"), d3, "loo_summary_full.tsv")

# ---- 04 脚本 ----
d4 = os.path.join(OUT, SUB[3])
for f in sorted(os.listdir(SCR)):
    if f.endswith((".py", ".sh")):
        cp(os.path.join(SCR, f), d4)
cp(os.path.join(FIG, "LAYOUT_AUDIT.txt"), d4)

# ---- 05 参考文献 ----
d5 = os.path.join(OUT, SUB[4])
for f in ("REF_VERIFY.txt", "REF_VERIFY.json", "REF_LOOKUP.txt"):
    cp(os.path.join(MS, f), d5)

# ---- 06 摘要 ----
d6 = os.path.join(OUT, SUB[5])
for f in ("RESULTS_DIGEST.txt", "RESULTS_DIGEST_v2.txt", "00_spec_lock.md"):
    cp(os.path.join(ROOT, f) if f != "00_spec_lock.md" else os.path.join(ROOT, f), d6)
cp(os.path.join(ROOT, "analysis", "RESULTS_DIGEST_v2.txt"), d6)
cp(os.path.join(ROOT, "00_spec_lock.md"), d6)

# ---- 清单 + MD5 ----
lines = ["SCI_6 交付包 · 陈仁主任 · 生成 2026-09-30", "=" * 70, ""]
tot = 0
for s in SUB:
    d = os.path.join(OUT, s)
    fs = sorted(os.listdir(d))
    lines.append("【%s】 %d 个文件" % (s, len(fs)))
    for f in fs:
        p = os.path.join(d, f)
        sz = os.path.getsize(p)
        tot += 1
        lines.append("  %-64s %9d B  md5=%s" % (f, sz, md5(p)[:12]))
    lines.append("")
lines.append("文件总数：%d" % tot)
with open(os.path.join(OUT, "MANIFEST_清单与MD5.txt"), "w", encoding="utf-8") as fh:
    fh.write("\n".join(lines) + "\n")
print("\n".join(lines[-4:]))
print("\n交付根目录：", OUT)
print("文件总数：", tot)
