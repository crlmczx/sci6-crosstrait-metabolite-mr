#!/usr/bin/env bash
# 并行下载 21 个 FinnGen R12 终点（6 并发 curl，逐个校验 Content-Length）
set -u
OUT=/Users/crlmczx/data/hcc_realdat/gwas
BASE="https://storage.googleapis.com/finngen-public-data-r12/summary_stats/release"
UA="Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7) AppleWebKit/537.36 Chrome/124.0 Safari/537.36"

EP="C3_HEPATOCELLU_CARC_EXALLC CIRRHOSIS_BROAD K11_FIBROCHIRLIV CHIRHEP_NAS FIBROLIV NAFLD NASH K11_ALCOLIV AB1_VIRAL_HEPATITIS K11_CHRONHEP K11_HEPFAIL I9_VARICVEOES CHIRBIL_PRIM K11_CHOLANGI E4_OBESITY E4_LIPOPROT E4_HYPERCHOL E4_HYPERLIPNAS C3_COLON_EXALLC M13_ARTHROSIS J10_ASTHMA_EXMORE"

mkdir -p "$OUT/_partial_20260929"
# 清掉截断/部分文件（HCC 完整保留）
for f in $OUT/finngen_R12_*.gz; do
  b=$(basename "$f")
  case "$b" in
    *C3_HEPATOCELLU_CARC_EXALLC*) continue ;;
  esac
  rem=$(curl -s -I -A "$UA" --max-time 25 "$BASE/$b" | grep -i '^content-length' | tr -d '\r' | awk '{print $2}')
  loc=$(stat -f%z "$f" 2>/dev/null || echo 0)
  if [ "$loc" != "$rem" ]; then
    echo "移走不完整: $b  ($loc vs $rem)"
    mv "$f" "$OUT/_partial_20260929/" 2>/dev/null || true
  else
    echo "已完整: $b"
  fi
done

dl_one() {
  ep="$1"
  f="$OUT/finngen_R12_${ep}.gz"
  [ -f "$f" ] && return 0
  for a in 1 2 3; do
    curl -s -A "$UA" --retry 2 --retry-delay 3 --max-time 1800 \
      "$BASE/finngen_R12_${ep}.gz" -o "$f.part" \
      -w "[$ep] HTTP %{http_code} %{size_download} B %{speed_download} B/s\n"
    rem=$(curl -s -I -A "$UA" --max-time 25 "$BASE/finngen_R12_${ep}.gz" | grep -i '^content-length' | tr -d '\r' | awk '{print $2}')
    loc=$(stat -f%z "$f.part" 2>/dev/null || echo 0)
    if [ "$loc" = "$rem" ]; then mv "$f.part" "$f"; echo "[$ep] ✅ 完整 $rem B"; return 0; fi
    echo "[$ep] ⚠️ 第 $a 次不完整 ($loc vs $rem)，重试"
    rm -f "$f.part"
  done
  echo "[$ep] ❌ 三次均失败"
  return 1
}
export -f dl_one
export OUT BASE UA

echo "$EP" | tr ' ' '\n' | xargs -P 6 -I{} bash -c 'dl_one "$@"' _ {}
echo "=== 下载结束 ==="
ls -lh "$OUT"/finngen_R12_*.gz | awk '{print $5"\t"$NF}'
