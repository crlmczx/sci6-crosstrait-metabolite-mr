#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""③ L6 · 代谢物 → 肝基因（GTEx v8 肝 cis-eQTL 落地）· v2
在 v1 基础上补：① 基因符号（取自 egenes）② 阴性对照（位点平移 5Mb 与随机 rsID）
③ cis 窗口合理性（FADS 簇多基因）④ 输出 Fig3 所需长表
输出：results/liver_eqtl_snp_gene.tsv, liver_eqtl_chain.tsv,
      liver_eqtl_gene_summary.tsv, liver_eqtl_audit.json
"""
import gzip
import json
import os

import numpy as np
import pandas as pd

ROOT = "/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱"
DATA = os.path.join(ROOT, "analysis", "data")
RES = os.path.join(ROOT, "analysis", "results")
GTEXD = "/Users/crlmczx/data/hcc_realdat/gtex/eqtl_liver/GTEx_Analysis_v8_eQTL"
PAIRS = os.path.join(GTEXD, "Liver.v8.signif_variant_gene_pairs.txt.gz")
EGENES = os.path.join(GTEXD, "Liver.v8.egenes.txt.gz")

LIVER = ["C3_HEPATOCELLU_CARC_EXALLC", "CIRRHOSIS_BROAD", "K11_FIBROCHIRLIV",
         "CHIRHEP_NAS", "FIBROLIV", "NAFLD", "NASH", "K11_ALCOLIV",
         "AB1_VIRAL_HEPATITIS", "K11_CHRONHEP", "K11_HEPFAIL", "I9_VARICVEOES",
         "CHIRBIL_PRIM", "K11_CHOLANGI"]
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}
FADS_CLUSTER = {"FADS1", "FADS2", "FADS3", "FEN1", "TMEM258", "MYRF"}


def load_symbols():
    sym = {}
    with gzip.open(EGENES, "rt") as f:
        h = f.readline().rstrip("\n").split("\t")
        gi, ni = h.index("gene_id"), h.index("gene_name")
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            sym[c[gi].split(".")[0]] = c[ni]
    return sym


def load_gtex():
    rows = []
    with gzip.open(PAIRS, "rt") as f:
        head = f.readline().rstrip("\n").split("\t")
        gi = head.index("gene_id"); vi = head.index("variant_id")
        ti = head.index("tss_distance"); mi = head.index("maf")
        pi = head.index("pval_nominal"); si = head.index("slope")
        sei = head.index("slope_se")
        for ln in f:
            c = ln.rstrip("\n").split("\t")
            try:
                ch, pos, a0, a1, _b = c[vi].split("_")
            except ValueError:
                continue
            rows.append((ch[3:] if ch.startswith("chr") else ch, int(pos),
                         a0.upper(), a1.upper(), c[gi], int(c[ti]), float(c[mi]),
                         float(c[pi]), float(c[si]), float(c[sei])))
    df = pd.DataFrame(rows, columns=["chrom", "pos", "gtex_ref", "gtex_alt", "gene_id",
                                     "tss_distance", "maf", "pval_nominal",
                                     "slope", "slope_se"])
    df["gene"] = df["gene_id"].str.split(".").str[0]
    return df


def map_sites(inst, g, shift=0):
    """位点匹配 + 等位基因一致性；shift>0 时做坐标平移（阴性对照）"""
    key = {}
    for i, (c, p) in enumerate(zip(g["chrom"], g["pos"])):
        key[(c, p)] = i
    gR = g[["gtex_ref", "gtex_alt"]].to_numpy()
    hits, n_site, n_bad = [], 0, 0
    for r in inst.itertuples():
        k = (str(r.chrom), int(r.pos) + shift)
        if k not in key:
            continue
        n_site += 1
        i = key[k]
        alleles = {gR[i][0], gR[i][1]}
        comp = COMP.get(r.ea)
        if r.ea in alleles:
            sgn = 1.0
        elif comp in alleles:
            sgn = -1.0
        else:
            n_bad += 1
            continue
        hits.append((r.acc, r.trait, r.rsid, str(r.chrom), int(r.pos), r.ea, sgn,
                     float(r.beta), float(r.p), i))
    H = pd.DataFrame(hits, columns=["accession", "trait", "rsid", "chrom", "pos",
                                    "ea", "sign", "beta_exp", "p_exp", "gi"])
    return H, n_site, n_bad


def main():
    inst = pd.read_csv(os.path.join(DATA, "instruments.tsv"), sep="\t")
    inst["chrom"] = inst["chrom"].astype(str).str.replace("^chr", "", regex=True)
    inst = inst[inst["chrom"].str.match(r"^(\d+|X)$")].copy()
    inst["pos"] = pd.to_numeric(inst["pos"], errors="coerce")
    inst = inst.dropna(subset=["pos"])
    inst["pos"] = inst["pos"].astype(int)
    inst["ea"] = inst["ea"].astype(str).str.upper()
    inst = inst.sort_values("p").drop_duplicates(subset=["accession", "chrom", "pos"])
    inst = inst.rename(columns={c: {"accession": "acc"}.get(c, c) for c in inst.columns})
    print("工具位点（代谢物×位点，去重后）：%d" % len(inst))

    sym = load_symbols()
    print("基因符号表：%d" % len(sym))
    g = load_gtex()
    g["symbol"] = g["gene"].map(sym).fillna(g["gene"])
    print("GTEx v8 肝 cis-eQTL：%d 变异-基因对 / %d 基因 / %d 符号"
          % (len(g), g["gene"].nunique(), g["symbol"].nunique()))

    audit = {"n_instrument_sites": int(len(inst)),
             "n_gtex_pairs": int(len(g)), "n_gtex_genes": int(g["gene"].nunique())}

    # ---- 主匹配 ----
    H, n_site, n_bad = map_sites(inst, g, shift=0)
    audit.update({"n_site_matched": int(n_site),
                  "site_match_rate": round(n_site / len(inst), 4),
                  "n_allele_consistent": int(len(H)),
                  "n_allele_inconsistent": int(n_bad)})
    print("主匹配：%d/%d 位点命中（%.1f%%）；等位基因一致 %d / 不一致 %d"
          % (n_site, len(inst), 100 * n_site / len(inst), len(H), n_bad))

    gp = g.iloc[H["gi"].values].reset_index(drop=True)
    chain = pd.concat([H.reset_index(drop=True), gp], axis=1)
    chain["slope_aligned"] = chain["slope"] * chain["sign"]
    chain["ea_is_gtex_alt"] = (chain["ea"] == chain["gtex_alt"])
    chain["is_fads_cluster"] = chain["symbol"].isin(FADS_CLUSTER)
    print("展开变异-基因对：%d（%d 基因 / %d 符号）"
          % (len(chain), chain["gene"].nunique(), chain["symbol"].nunique()))
    chain.to_csv(os.path.join(RES, "liver_eqtl_snp_gene.tsv"), sep="\t", index=False)

    # ---- 阴性对照 A：位点平移 5 Mb ----
    _, n_shift, _ = map_sites(inst, g, shift=5000000)
    # ---- 阴性对照 B：位点近邻偏移（±100–500 kb，避开显著位点） ----
    rng = np.random.default_rng(20260930)
    shuf = inst.copy()
    off = rng.integers(100000, 500001, len(shuf)) * rng.choice([-1, 1], len(shuf))
    shuf["pos"] = shuf["pos"].to_numpy() + off
    Hs, n_shuf, _ = map_sites(shuf, g, shift=0)
    audit.update({"null_shift_5mb_site_hits": int(n_shift),
                  "null_shift_5mb_rate": round(n_shift / len(inst), 4),
                  "null_random_site_hits": int(n_shuf),
                  "null_random_rate": round(n_shuf / len(inst), 4)})
    print("阴性对照：平移5Mb 命中 %d（%.2f%%）· 随机坐标命中 %d（%.2f%%）"
          % (n_shift, 100 * n_shift / len(inst), n_shuf, 100 * n_shuf / len(inst)))

    # ---- 阳性对照：FADS 簇 cis 多基因 + 已知肝 eQTL 位点 ----
    fads = chain[chain["symbol"].isin(FADS_CLUSTER)]
    pc1 = {"n_pairs": int(len(fads)), "genes": sorted(set(fads["symbol"])),
           "n_snps": int(fads["rsid"].nunique()),
           "min_p_eqtl": float(fads["pval_nominal"].min()) if len(fads) else None}
    known = ["rs1260326", "rs174546", "rs174547", "rs174550", "rs2645424",
             "rs738409", "rs58542926", "rs10401969", "rs4846914"]
    pc2 = {rs: int((inst["rsid"] == rs).sum()) for rs in known}
    pc2_hit = {rs: sorted(set(chain.loc[chain["rsid"] == rs, "symbol"]))
               for rs in known if (chain["rsid"] == rs).any()}
    audit["positive_control_fads_cluster"] = pc1
    audit["positive_control_known_loci_present"] = pc2
    audit["positive_control_known_loci_eqtl_genes"] = pc2_hit
    print("\n阳性对照 A · FADS 簇：%d 对 / 基因 %s / %d SNP / minP_eQTL=%.1e"
          % (pc1["n_pairs"], pc1["genes"], pc1["n_snps"], pc1["min_p_eqtl"] or np.nan))
    print("阳性对照 B · 已知代谢/肝位点是否在工具集中：%s" % pc2)
    print("   → 其中命中肝 eQTL 基因：%s" % pc2_hit)

    # ---- 显著肝终点上的链条 ----
    frames = []
    for fn, pcol, bcol in (("mr_fdr.tsv", "ivw_p", "ivw_b"),
                           ("mr_single_iv.tsv", "wald_p", "wald_b")):
        fp = os.path.join(RES, fn)
        if os.path.exists(fp):
            t = pd.read_csv(fp, sep="\t")
            t = t[t["endpoint"].isin(LIVER)][["accession", "trait", "endpoint",
                                              "endpoint_label", pcol, bcol]]
            frames.append(t.rename(columns={pcol: "p_mr", bcol: "b_mr"}))
    mr = pd.concat(frames, ignore_index=True)
    mr["sig_liver"] = mr["p_mr"] < 0.05
    print("\n肝终点 MR 记录：%d（名义显著 %d）" % (len(mr), int(mr["sig_liver"].sum())))

    lg = chain.merge(mr[mr["sig_liver"]], on=["accession", "trait"], how="inner")
    lg["dir_concordant"] = np.sign(lg["b_mr"]) == np.sign(lg["slope_aligned"])
    lg = lg.sort_values("p_mr")
    lg.to_csv(os.path.join(RES, "liver_eqtl_chain.tsv"), sep="\t", index=False)
    audit["n_chain_rows"] = int(len(lg))
    audit["n_chain_metabolites"] = int(lg["accession"].nunique()) if len(lg) else 0
    audit["n_chain_genes"] = int(lg["symbol"].nunique()) if len(lg) else 0
    print("「代谢物→肝基因→肝终点」链：%d 条 / %d 代谢物 / %d 基因 / %d 终点；方向一致 %.1f%%"
          % (len(lg), lg["accession"].nunique(), lg["symbol"].nunique(),
             lg["endpoint"].nunique(), 100 * lg["dir_concordant"].mean()))

    gs = (lg.groupby("symbol")
          .agg(n_metabolites=("accession", "nunique"),
               n_endpoints=("endpoint", "nunique"), n_pairs=("symbol", "size"),
               min_p_mr=("p_mr", "min"), min_p_eqtl=("pval_nominal", "min"),
               metabolites=("trait", lambda s: "; ".join(sorted(set(s))[:4])),
               endpoints=("endpoint_label", lambda s: "; ".join(sorted(set(s))[:4])))
          .sort_values(["n_metabolites", "n_endpoints"], ascending=False))
    gs.to_csv(os.path.join(RES, "liver_eqtl_gene_summary.tsv"), sep="\t")
    print("\n基因级收敛 Top12：")
    for gene, row in gs.head(12).iterrows():
        print("  %-11s 代谢物%2d 终点%2d minP_MR=%.1e minP_eQTL=%.1e | %s"
              % (gene, row["n_metabolites"], row["n_endpoints"], row["min_p_mr"],
                 row["min_p_eqtl"], row["metabolites"][:58]))
    audit["top_genes"] = {g_: int(v) for g_, v in gs["n_metabolites"].head(15).items()}

    # ---- 共享代谢物专查 ----
    keym = pd.read_csv(os.path.join(RES, "sharing_by_metabolite.tsv"), sep="\t")
    keym = keym.sort_values(["n_liver", "n_endpoints_total"], ascending=False).head(10)
    audit["shared_metabolite_chains"] = {}
    print("\n共享代谢物 → 肝 eQTL 靶基因：")
    for acc in keym["accession"]:
        sub = chain[chain["accession"] == acc]
        tr = (keym.loc[keym["accession"] == acc, "trait"].iloc[0]
              if (keym["accession"] == acc).any() else "")
        genes = sorted(set(sub["symbol"]))[:12]
        audit["shared_metabolite_chains"][acc] = {
            "trait": tr, "n_snps": int(sub["rsid"].nunique()), "genes": genes}
        print("  %-14s %-44s %s" % (acc, tr[:42], genes))

    with open(os.path.join(RES, "liver_eqtl_audit.json"), "w", encoding="utf-8") as f:
        json.dump(audit, f, ensure_ascii=False, indent=2)
    print("\n落盘完成 ✅")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
