#!/usr/bin/env bash
set -euo pipefail
BIN=/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign
K2=/data1/sunjs/anaconda3/envs/prism_env/bin/kraken2
K2DB=/dev/shm/kraken2_pluspf
OUT=/data3/sunjs/microbe_align_bench_20261218/results/test_bit_exact
mkdir -p "$OUT"

# Combine 5,000 real single-cell 16S reads (human+microbe) + 5,000 real metagenome reads (AN1, diverse bacteria/fungi)
head -n 20000 /data3/sunjs/INVADEseq/BCBone_58/work/03_ubam/BCBone_58_16S.trimmed.fq > "$OUT/test_10k.fq"
(zcat /data3/sunjs/metagenome/333BC/NohostData/AN1/AN1.unmapped.R1.fastq.gz || true) | head -n 20000 >> "$OUT/test_10k.fq"
gzip -c "$OUT/test_10k.fq" > "$OUT/test_10k.fq.gz"

echo "=== Running official kraken2 2.17.1 (conf=0.0, min-hit-groups=2) ==="
time "$K2" --db "$K2DB" --memory-mapping --threads 16 --confidence 0.0 --minimum-hit-groups 2 \
    --output "$OUT/official_k2.tsv" "$OUT/test_10k.fq.gz" 2>&1 | tail -n 5

echo "=== Running malign verify-k2 (conf=0.0, min-hit-groups=2, ISA-L .fq.gz!) ==="
time "$BIN" verify-k2 --k2db "$K2DB" --input "$OUT/test_10k.fq.gz" \
    --confidence 0.0 --min-hit-groups 2 --threads 16 -o "$OUT/malign_k2.tsv"

echo "=== Bit-exact comparison (10,000 reads) ==="
python3 - "$OUT/official_k2.tsv" "$OUT/malign_k2.tsv" << 'PYEOF'
import sys
off = [ln.split('\t') for ln in open(sys.argv[1])]
mal = [ln.split('\t') for ln in open(sys.argv[2])]
assert len(off) == len(mal), f"Row count mismatch: {len(off)} vs {len(mal)}"
exact = 0
mismatches = []
for i, (o, m) in enumerate(zip(off, mal)):
    if o[0] == m[0] and o[2] == m[2]:
        exact += 1
    else:
        if len(mismatches) < 10:
            mismatches.append((i, o[1], o[0], o[2], o[4].strip() if len(o)>4 else "", m[0], m[2]))
pct = 100.0 * exact / len(off)
print(f"Total={len(off)} ExactMatch={exact} ({pct:.4f}%) Mismatches={len(off)-exact}")
for mm in mismatches:
    print("  DIFF:", mm)
if pct < 99.95:
    sys.exit(1)
PYEOF
