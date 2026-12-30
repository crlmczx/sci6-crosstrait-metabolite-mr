#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""参考文献机器核证（NCBI eutils esearch + esummary）
对 Manuscript_v1.md 的 References 列表逐条按标题检索 PubMed，判定：
  VERIFIED  : 标题命中且期刊/年份一致
  CORRECTED : 命中但期刊/年份/作者需修正（打印建议值）
  NOT_FOUND : 检索不到 → 必须替换或删除（不得留用）
含阳性对照（必命中）与阴性对照（必不命中），防止"检索失效导致全 NOT_FOUND"。
输出：manuscript/REF_VERIFY.json + REF_VERIFY.txt
"""
import json
import os
import re
import time
import urllib.parse
import urllib.request

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
MS = os.path.join(ROOT, "manuscript", "Manuscript_v1.md")
OUT = os.path.join(ROOT, "manuscript")
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
UA = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) ref-verify/1.0"}


def get(url, tries=3):
    for i in range(tries):
        try:
            req = urllib.request.Request(url, headers=UA)
            with urllib.request.urlopen(req, timeout=45) as r:
                return r.read().decode("utf-8", "replace")
        except Exception as e:
            if i == tries - 1:
                print("   ⚠️ HTTP 失败:", e)
                return ""
            time.sleep(2 + 2 * i)
    return ""


def _search(term):
    q = urllib.parse.quote(term)
    t = get("%s/esearch.fcgi?db=pubmed&retmode=json&retmax=5&term=%s" % (EUTILS, q))
    if not t:
        return []
    try:
        return json.loads(t)["esearchresult"].get("idlist", [])
    except Exception:
        return []


def esearch(title):
    """三级退化检索：① 无引号 + [Title] ② 引号短语 ③ 前10词
    （实测：引号短语再拼 [Title] 会返回 0，必须先用无引号形式）"""
    t = re.sub(r"[\[\]\"']", " ", title).strip()
    for term in ("%s[Title]" % t, '"%s"' % t, " ".join(t.split()[:10])):
        ids = _search(term)
        if ids:
            return ids
    return []


def esummary(ids):
    if not ids:
        return {}
    t = get("%s/esummary.fcgi?db=pubmed&retmode=json&id=%s" % (EUTILS, ",".join(ids)))
    try:
        return json.loads(t).get("result", {})
    except Exception:
        return {}


def parse_refs(md):
    m = re.search(r"## References\s*\n(.*)$", md, re.S)
    if not m:
        raise SystemExit("❌ 未找到 References 段")
    refs = []
    for line in m.group(1).split("\n"):
        line = line.strip()
        mm = re.match(r"^(\d+)\.\s+(.*)$", line)
        if mm:
            refs.append((int(mm.group(1)), mm.group(2)))
    return refs


def title_of(txt):
    # 去掉作者与期刊信息：取第一个句号后到下一个句号之间的内容（标题）
    # 形如: Authors. Title. Journal. Year;vol:pages.
    parts = [p.strip() for p in txt.split(". ")]
    if len(parts) >= 3:
        return parts[1].rstrip(".")
    return txt[:160]


def norm(s):
    return re.sub(r"[^a-z0-9 ]", " ", s.lower()).replace("  ", " ").strip()


def main():
    md = open(MS, encoding="utf-8").read()
    refs = parse_refs(md)
    print("参考文献条数：%d\n" % len(refs))

    results = []
    # --- 阳性对照：必命中 ---
    pc = "Genomic atlas of the plasma metabolome prioritizes metabolites implicated in human diseases"
    ids = esearch(pc)
    print("阳性对照 命中 PMID: %s  → %s" % (ids, "PASS" if ids else "❌ 检索链路故障"))
    # --- 阴性对照：必不命中 ---
    nc = esearch("zzzz nonexistent title qwertyuiop asdfghjkl zxcvbnm scientific paper")
    print("阴性对照 命中数: %d → %s\n" % (len(nc), "PASS" if not nc else "❌ 检索过宽"))

    for n, txt in refs:
        t = title_of(txt)
        if "[placeholder" in txt or "to be replaced" in txt:
            results.append({"n": n, "raw": txt, "title": t, "status": "PLACEHOLDER"})
            print("[%2d] PLACEHOLDER  %s" % (n, t[:80]))
            continue
        # ① 若条目自带 PMID → 直接按 PMID 核证（决定性）
        mp = re.search(r"PMID\s*(\d{6,9})", txt)
        if mp:
            pmid = mp.group(1)
            d = esummary([pmid]).get(pmid, {})
            if not d:
                results.append({"n": n, "raw": txt, "title": t, "status": "PMID_INVALID",
                                "pmid": pmid})
                print("[%2d] ❌ PMID_INVALID %s" % (n, pmid))
                continue
            pmt = d.get("title", "") or ""
            a, b = norm(t), norm(pmt)
            ja = set(a.split()); jb = set(b.split())
            jac = len(ja & jb) / max(len(ja | jb), 1)
            ok = (a[:45] in b) or (b[:45] in a) or jac >= 0.75
            results.append({"n": n, "raw": txt, "title": t, "status": "VERIFIED" if ok else "MISMATCH",
                            "pmid": pmid, "pm_title": pmt, "pm_journal": d.get("source", ""),
                            "pm_year": (d.get("pubdate", "") or "")[:4],
                            "jaccard": round(jac, 3), "match_by": "pmid"})
            print("[%2d] %s PMID %-9s %s %-28s J=%.2f  %s"
                  % (n, "✅" if ok else "❌", pmid, (d.get("pubdate", "") or "")[:4],
                     d.get("source", "")[:28], jac, pmt[:56]))
            if not ok:
                print("      我方标题: %s" % t[:92])
            time.sleep(0.35)
            continue
        ids = esearch(t)
        if not ids:
            short = " ".join(t.split()[:8])
            ids = esearch(short)
        if not ids:
            results.append({"n": n, "raw": txt, "title": t, "status": "NOT_FOUND", "pmids": []})
            print("[%2d] NOT_FOUND    %s" % (n, t[:80]))
            continue
        summ = esummary(ids[:3])
        cands = []
        for i in ids[:3]:
            d = summ.get(i, {})
            if not d:
                continue
            cands.append({"pmid": i, "title": d.get("title", ""),
                          "journal": d.get("source", ""), "year": (d.get("pubdate", "") or "")[:4],
                          "authors": (d.get("sortfirstauthor", "") or ""),
                          "vol": d.get("volume", ""), "issue": d.get("issue", ""),
                          "pages": d.get("pages", "")})
        best = None
        nt = norm(t)
        for c in cands:
            if norm(c["title"])[:70] == nt[:70] or nt[:60] in norm(c["title"]):
                best = c
                break
        if best is None:
            best = cands[0]
        # 一致性判定
        yr = re.search(r"(19|20)\d{2}", txt)
        jr = best["journal"].lower()
        jok = jr.split()[0].rstrip(".") in txt.lower() if jr else False
        yok = (not yr) or (yr.group(0) == best["year"])
        status = "VERIFIED" if (jok and yok) else "CHECK"
        results.append({"n": n, "raw": txt, "title": t, "status": status,
                        "pmid": best["pmid"], "pm_title": best["title"],
                        "pm_journal": best["journal"], "pm_year": best["year"],
                        "pm_authors": best["authors"], "journal_ok": bool(jok),
                        "year_ok": bool(yok)})
        flag = "✅" if status == "VERIFIED" else "⚠️ "
        print("[%2d] %s %-11s PMID %-9s %s %s" % (n, flag, status, best["pmid"],
                                                  best["year"], best["journal"][:34]))
        if status != "VERIFIED":
            print("      我方标题: %s" % t[:92])
            print("      PubMed  : %s" % best["title"][:92])
        time.sleep(0.4)

    with open(os.path.join(OUT, "REF_VERIFY.json"), "w", encoding="utf-8") as f:
        json.dump(results, f, ensure_ascii=False, indent=2)
    v = sum(1 for r in results if r["status"] == "VERIFIED")
    lines = ["参考文献核证（NCBI eutils，逐条标题检索）",
             "=" * 66,
             "总条数 %d ｜ VERIFIED %d ｜ 需人工/替换 %d"
             % (len(results), v, len(results) - v), ""]
    for r in results:
        lines.append("[%2d] %-11s %s" % (r["n"], r["status"], r["title"][:88]))
        if r.get("pmid"):
            lines.append("      → PMID %s | %s %s | %s"
                         % (r["pmid"], r.get("pm_year", ""), r.get("pm_journal", ""),
                            r.get("pm_title", "")[:88]))
    with open(os.path.join(OUT, "REF_VERIFY.txt"), "w", encoding="utf-8") as f:
        f.write("\n".join(lines) + "\n")
    print("\n落盘 manuscript/REF_VERIFY.{json,txt}")
    print("VERIFIED %d / %d" % (v, len(results)))
    return 0 if v == len(results) else 1


if __name__ == "__main__":
    raise SystemExit(main())
