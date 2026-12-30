#!/usr/bin/env bash
# 8 路并行分块下载 GWAS Catalog 关联全量导出（EBI 单路强限速 → 靠并行提速）
set -u
DEST=/Users/crlmczx/NSFC_CAR-M_HCC_2026/14_SCI_6_跨性状代谢物肝病谱/analysis/data/_gwas_catalog_associations-full.zip
URL="https://ftp.ebi.ac.uk/pub/databases/gwas/releases/latest/gwas-catalog-associations_ontology-annotated-full.zip"
TMP=/tmp/gzparts
N=12
rm -rf "$TMP"; mkdir -p "$TMP"

TOTAL=$(curl -s -I -A "Mozilla/5.0" --max-time 60 "$URL" | grep -i '^content-length' | tr -d '\r' | awk '{print $2}')
echo "远端大小: $TOTAL B"
[ -z "$TOTAL" ] && { echo "❌ 拿不到大小"; exit 1; }

SZ=$(( TOTAL / N + 1 ))
for i in $(seq 0 $((N-1))); do
  a=$(( i * SZ )); b=$(( a + SZ - 1 ))
  [ "$b" -ge "$TOTAL" ] && b=$(( TOTAL - 1 ))
  [ "$a" -ge "$TOTAL" ] && continue
  curl -s -A "Mozilla/5.0" --retry 4 --retry-delay 3 --max-time 2400 \
       -r "${a}-${b}" "$URL" -o "$TMP/p$(printf '%02d' $i).bin" &
done
wait
echo "=== 分块结果 ==="
ls -l "$TMP" | awk 'NR>1{s+=$5} END{print "合计 "s" / "$TOTAL" B"}'

# 按序拼接
: > "$DEST"
for f in $(ls -1 "$TMP"/p*.bin | sort); do cat "$f" >> "$DEST"; done
SZ2=$(stat -f%z "$DEST")
echo "拼接后: $SZ2 B"
if [ "$SZ2" = "$TOTAL" ]; then
  echo "✅ 大小一致"
else
  echo "❌ 大小不符，需重下"
fi
rm -rf "$TMP"
