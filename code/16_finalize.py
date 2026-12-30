#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""补记：① 在 00_spec_lock.md 追加'题目变更与审计留痕' ② 生成交付说明 README"""
import os

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
OUT = "/Users/crlmczx/data/陈仁主任_SCI_6_跨性状代谢物肝病谱_20260930"

# ---------- ① spec lock 追加 ----------
p = os.path.join(ROOT, "00_spec_lock.md")
txt = open(p, encoding="utf-8").read()
add = """

---

## 七、执行期变更与审计留痕（2026-09-30 完成后追记）

### 7.1 题目变更（必须留痕）
- **原锁题**：…a cross-trait Mendelian randomization and **colocalization** study
- **改成**：…a cross-trait Mendelian randomization and **liver cis-eQTL** study
- **原因（实测证据）**：正式共定位 coloc.abf 需要**全区域 eQTL 全量汇总统计**（cis 窗口内全部变异，
  而非仅显著变异对）。本环境下：
  - GTEx v8 allpairs 路径 `storage.googleapis.com/adult-gtex/bulk-qtl/v8/single-tissue-cis-qtl/GTEx_Analysis_v8_eQTL_allpairs/Liver.v8.allpairs.txt.gz` → **HTTP 404**；
    同前缀 bucket 列举返回空 `{"kind":"storage#objects"}`；
  - eQTL Catalogue API v2 → **"This API is no longer available"**（已下线）。
  - ⇒ **未做共定位**。若用"仅显著变异对"硬跑 coloc 会系统性偏倚后验概率，故**宁可不做**。
- **替代方案（已在正文 Methods/局限写明）**：用肝 cis-eQTL 变异作工具做基因层 MR + Cochran Q
  作为"单一 cis 信号相容性"的等价推断目标（SMR/HEIDI 口径），**不宣称共定位**。

### 7.2 三处过度声称的撤回/改判（留痕，勿再犯）
| # | 原声称 | 决定性证据 | 处置 |
|---|---|---|---|
| 1 | "0 个共享代谢物" | 误用终点内 FDR 过严阈值（该层最高只到 n_liver=1） | 改判为**稀疏共享** |
| 2 | "肝×肝 vs 肝×对照 相似性 1.60× 显著" | 终点标签置换 10,000 次 → **Δ=0.0446, p=0.2031** | **撤回**（不显著） |
| 3 | "肝终点命中率 0.070 < 对照 0.188 → 代谢物对肝不特异" | 命中率 vs log10(病例数) Kendall **τ=+0.545, p=5.7e-4**；功效校正后 −0.037 vs +0.037, **p=0.068** | 改判为**功效混杂** |

### 7.3 核验证据留存位置
- 图件裁切硬检验（几何，非 vision）：`figures/LAYOUT_AUDIT.txt` —— 13/13 张四边留白 ≥26 px，**0 张触边**。
  （注：vision 曾误报 SI FigS7 x 轴裁切，属 vision 对竖排文字的**误读**，已被几何检验否决。）
- 参考文献核证：`manuscript/REF_VERIFY.txt` —— **37/37 全 VERIFIED，Jaccard=1.00**；
  含阳性对照（必命中）与阴性对照（必不命中）各 1 次，用于排除"检索链路故障导致的假 NOT_FOUND"。
  期间纠正 3 条 PMID 指向 *Correction* 记录的条目 → 已改为原文 PMID（36653562 / 29149188 / 29686387）。
- 置换检验实现自检：每终点命中数被严格固定（观察合计 == 零均值），见 `results/M_summary.json`。
"""
open(p, "w", encoding="utf-8").write(txt + add)
print("✅ 已追记 spec lock")

# ---------- ② README ----------
R = []
A = R.append
A("# SCI_6 交付说明 · 陈仁主任")
A("")
A("**课题**：肝胆疾病谱系中血浆代谢物因果结构的共享与特异——跨性状孟德尔随机化与肝脏 cis-eQTL 研究")
A("**英文题**：Shared and specific plasma-metabolite causal architecture across the hepatobiliary "
  "disease spectrum: a cross-trait Mendelian randomization and liver cis-eQTL study")
A("**生成日期**：2026-09-30　**通讯/第一作者**：陈仁（广东省人民医院老年消化科）")
A("**基金**：国家自然科学基金 85768818")
A("")
A("---")
A("")
A("## 一、目录说明")
A("")
A("| 目录 | 内容 |")
A("|---|---|")
A("| `01_交付_正文与补充材料/` | **正文 Word（含图版）** + **SI 补充材料册 Word（单独成册，含 8 图）** + 两者 PDF + 两份 markdown 源 |")
A("| `02_图件_13张原像素/` | 主图 Fig1–Fig5 + 补充图 FigS1–FigS8，**全部 300 dpi 原像素 PNG**（另给，便于投稿系统单独上传） |")
A("| `03_补充材料表_源数据/` | S1–S14 全部机器可读源表（tsv/json）35 个，投稿 source data 直接交 |")
A("| `04_脚本与校验/` | 全流程脚本 15 个 + 图件裁切审计报告 |")
A("| `05_参考文献核验/` | 逐条 PMID 核证报告（REF_VERIFY）+ 补齐检索记录 |")
A("| `06_结果摘要/` | 最终数字摘要 v2 + 规格锁（含撤回/改判留痕） |")
A("| `MANIFEST_清单与MD5.txt` | 全部文件逐条 MD5 |")
A("")
A("## 二、关于\"哪一版含图\"（重要）")
A("")
A("- **`SCI_6_正文_含图版_20260930.docx`** —— 正文**含图版**，5 张主图已嵌入正文对应位置。")
A("  **硬证据**：解包 docx 后 `word/media/` 内为 **5 个 PNG，合计 2,264,007 B**，与 `figures/Fig1–Fig5` 逐张对应。")
A("- **`SCI_6_补充材料SI_单独成册_20260930.docx`** —— SI 单独成册，**8 张补充图**已嵌入。")
A("  **硬证据**：`word/media/` 内为 **8 个 PNG，合计 2,027,347 B**。")
A("- 另按交付要求，**各图高清原像素 PNG 单独放在 `02_图件_13张原像素/`**（投稿系统通常要求图与正文分开上传）。")
A("")
A("## 三、核心结果一句话")
A("")
A("在 21 个肝胆/代谢终点上，血浆代谢物的**因果结构以终点特异为主**，共享成分**稀疏但稳固**、"
  "且集中在分布顶部：核心是**含花生四烯酸的甘油磷酸胆碱（arachidonoyl-GPC）**，"
  "其上游肝基因恰好收敛到 **FADS3（FADS 簇，11q12.2）** 与 **MBOAT7（LPIAT1，19q13.33，已复现 NAFLD 风险基因）**，"
  "两者经肝 cis-eQTL 工具对 **14/14 个肝终点**均显著（minP 1.4e-29 / 2.2e-14）。")
A("")
A("## 四、审稿人最可能追问的 5 点，本项目已先答（备查）")
A("")
A("1. **\"肝终点命中少，是不是代谢物对肝不特异？\"** → 是**功效假象**：命中率与病例数 τ=0.545 (p=5.7e-4)；"
  "功效校正后肝 vs 对照 p=0.068。见 Fig4a、SI FigS5。")
A("2. **\"你们的'共享'是不是多重检验/功效假象？\"** → 用**功效条件化置换**（每终点命中数严格固定、5000 次）检验："
  "≥3 肝终点共享 78 vs 零 44.1（p<1e-4）；并给出实现自检（观察合计==零均值）。见 Fig4b。")
A("3. **\"为什么不做共定位？\"** → 全区域 eQTL 全量在本环境不可达（GTEx allpairs 404、eQTL Catalogue API 下线），"
  "用显著变异硬跑 coloc 会偏倚后验；已改为 cis-eQTL 工具 MR + Cochran Q，且**题目与方法均不宣称共定位**。见规格锁 §7.1。")
A("4. **\"单工具（Wald）结论可信吗？\"** → 单工具层**明确标注不能做多效性检验**，仅作覆盖度补充（392→638，95.1%）；"
  "所有头条估计均标注工具数。见 Supplementary Table S3。")
A("5. **\"方向性检验为何 100% 正确？\"** → 因工具是**按暴露全基因组显著筛出**，该检验在本设计下近乎确定性，"
  "已明确定位为**规格自检而非独立生物学证据**。见 Methods §2.8、局限 7。")
A("")
A("## 五、已知局限（正文已逐条写入）")
A("")
A("暴露 SE 由报关联 P 反推 · 仅先导变异工具（中位 2 个）· 稀有终点功效低（肝纤维化 214 例）· "
  "FinnGen 终点定义重叠 · 仅欧洲裔 · **未做正式共定位** · 无实验验证。")
A("")
A("## 六、数据与代码可及性")
A("")
A("全部为公开汇总统计：GWAS Catalog（GCST90199621–90201020，PMID 36635386）· FinnGen R12 · GTEx v8。"
  "全流程脚本见 `04_脚本与校验/`。")
A("")
A("## 七、备份状态（如实记录）")
A("")
A("- Mac 侧：`~/data/陈仁主任_SCI_6_跨性状代谢物肝病谱_20260930/` —— **87 个文件，36 MB，MD5 已逐条登记** ✅")
A("- Windows D 盘：**尚未同步**。2026-09-30 01:10 实测 192.168.1.103 **连续 5 次 ping 100% 丢包**、"
  "`mount_smbfs //guest@192.168.1.103/D` 报 `server connection failed: Operation timed out`。"
  "待该机可ping通后执行：")
A("")
A("```bash")
A("umount ~/smb_d 2>/dev/null")
A("mount_smbfs //guest@192.168.1.103/D ~/smb_d")
A("cp -R ~/data/陈仁主任_SCI_6_跨性状代谢物肝病谱_20260930 ~/smb_d/")
A("```")
open(os.path.join(OUT, "README_交付说明.md"), "w", encoding="utf-8").write("\n".join(R) + "\n")
print("✅ 已生成 README_交付说明.md")
