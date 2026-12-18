#!/usr/bin/env bash
set -euo pipefail
# Unit test suite: synthetic edge cases (adapters, TSO, poly-G/A, SDUST low-complexity, 1-mm CB, 1-mm UMI)
BIN=/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign
K2DB=/dev/shm/kraken2_pluspf
HOST=/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs
OUT=/data3/sunjs/microbe_align_bench_20261218/results/test_unit_edge
mkdir -p "$OUT"

python3 - "$OUT" << 'PYEOF'
import os, sys, gzip
out = sys.argv[1]
# Whitelist: 2 true cells
wl = ["ACGTACGTACGTACGT-1", "TTTTCCCCAAAAGGGG-1"]
with open(f"{out}/wl.tsv", "w") as f:
    for b in wl: f.write(b + "\n")

# Grab a real verified bacterial read from TRIAD sim_v04 ground-truth reads
staph_seq = None
with gzip.open("/out1/sunjs/乳腺癌SOP_triad_sim_v04_20261019/reads/sim_R1.fq.gz", "rt") as sf:
    for _ in range(20):
        sf.readline(); seq = sf.readline().strip(); sf.readline(); sf.readline()
        if len(seq) >= 120 and "N" not in seq:
            staph_seq = seq
            break
assert staph_seq is not None
low_comp  = "ATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATATAT"
poly_g    = "GGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGGG"
short_adp = "TCACGACACGAGCTGACGACGCAAGCGTTATCCGGAATTATTGGGCGTAAAGAGATCGGAAGAGCACACGTCTGAACTCCAGTCACAAAAAAAAAAAA" # <60bp after headcrop 20 + adapter trim!

reads = [
    # 1. Exact CB cell 0, UMI_1, clean Staph (after 20bp 16S primer)
    ("ACGTACGTACGTACGT" + "AAAAAAAAAA" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + staph_seq[:100]),
    # 2. 1-mismatch CB cell 0 (pos 0 A->G), 1-mismatch UMI_1 (pos 9 A->T) -> should collapse to SAME 1 UMI!
    ("GCGTACGTACGTACGT" + "AAAAAAAAAT" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + staph_seq[:100]),
    # 3. Exact CB cell 0, DISTINCT UMI_2, clean Staph + Illumina adapter tail at pos 100 -> should trim adapter & count as 2nd UMI!
    ("ACGTACGTACGTACGT" + "CCCCCCCCCC" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + staph_seq[:90] + "AGATCGGAAGAGCACACGTCTGAACTCC"),
    # 4. Exact CB cell 1, UMI_3, low-complexity AT repeat -> must be REJECTED by SDUST!
    ("TTTTCCCCAAAAGGGG" + "GGGGGGGGGG" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + low_comp),
    # 5. Exact CB cell 1, UMI_4, NovaSeq poly-G -> must be REJECTED!
    ("TTTTCCCCAAAAGGGG" + "TTTTTTTTTT" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + poly_g),
    # 6. Exact CB cell 1, UMI_5, adapter read-through leaving <60bp -> must be REJECTED!
    ("TTTTCCCCAAAAGGGG" + "ACACACACAC" + "TTTCTTATATGGG", short_adp),
    # 7. Empty droplet / ambient CB (2+ mismatches from whitelist) -> must NOT enter cell UMI table, counted in ambient_reads!
    ("GGGGGGGGGGGGGGGG" + "ACACACACAC" + "TTTCTTATATGGG", "TCACGACACGAGCTGACGAC" + staph_seq[:100]),
]

with gzip.open(f"{out}/r1.fq.gz", "wt") as f1, gzip.open(f"{out}/r2.fq.gz", "wt") as f2:
    for i, (s1, s2) in enumerate(reads):
        f1.write(f"@r{i}\n{s1}\n+\n{'I'*len(s1)}\n")
        f2.write(f"@r{i}\n{s2}\n+\n{'I'*len(s2)}\n")
PYEOF

OMP_WAIT_POLICY=PASSIVE "$BIN" sc-fastq \
    -1 "$OUT/r1.fq.gz" -2 "$OUT/r2.fq.gz" -w "$OUT/wl.tsv" \
    -o "$OUT/edge" --k2db "$K2DB" --host-sieve "$HOST" --no-tier2 \
    --headcrop 20 --min-len 60 --confidence 0.05 -t 4

cat "$OUT/edge.summary.json"
echo "--- BAC UMI TABLE ---"
cat "$OUT/edge_bac_UMI_table.csv"
echo "--- GENUS QC AUDIT ---"
cat "$OUT/edge.genus_qc_audit.tsv"

python3 - "$OUT/edge.summary.json" "$OUT/edge_bac_UMI_table.csv" << 'PYEOF'
import sys, json, csv
js = json.load(open(sys.argv[1]))
rows = list(csv.reader(open(sys.argv[2])))
assert js["total_reads_processed"] == 7, js
assert js["valid_cell_reads"] == 6, js
assert js["ambient_empty_droplet_reads"] == 1, js
assert js["qc_low_complexity_dust"] >= 1, js
assert js["qc_short_or_bad_umi"] >= 1, js
assert len(rows) == 2, f"Expected 1 positive cell (ACGT..), got {rows}"
assert rows[1][0].startswith("ACGTACGTACGTACGT"), rows
# 1-mm CB + 1-mm UMI collapsed into 1 UMI + distinct UMI_2 = total 2 UMIs!
assert int(rows[1][1]) == 2, f"Expected 2 collapsed UMIs, got {rows}"
print("ALL EDGE-CASE UNIT TESTS PASSED (7/7 assertions)!")
PYEOF

echo "=== NEGATIVE-PATH & ROBUSTNESS REGRESSION TESTS (C5, M2, M3, M7, m1) ==="
python3 - "$BIN" "$K2DB" "$HOST" "$OUT" << 'PYEOF'
import os, sys, gzip, subprocess

BIN, K2DB, HOST, OUT = sys.argv[1:5]

# 1. m1: Unknown CLI flag MUST fail non-zero!
r = subprocess.run([BIN, "verify-k2", "--k2db", K2DB, "-i", f"{OUT}/r1.fq.gz", "-o", f"{OUT}/x.tsv", "--conf", "0.15"],
                   capture_output=True, text=True)
assert r.returncode != 0 and "Unknown argument" in r.stderr, f"m1 failed: rc={r.returncode} err={r.stderr}"

# 2. M3: Truncated .gz file MUST fail non-zero!
raw = open(f"{OUT}/r1.fq.gz", "rb").read()
trunc = f"{OUT}/trunc.fq.gz"
open(trunc, "wb").write(raw[:len(raw)//2])
r = subprocess.run([BIN, "verify-k2", "--k2db", K2DB, "-i", trunc, "-o", f"{OUT}/x.tsv", "-t", "2"],
                   capture_output=True, text=True)
assert r.returncode != 0, f"M3 truncated gz silently succeeded! rc={r.returncode} err={r.stderr}"

# 3. M3: Multi-line wrapped FASTA MUST be concatenated intact!
fa = f"{OUT}/wrapped.fa"
seq = "A"*40 + "C"*40 + "G"*40 + "T"*40
with open(fa, "w") as f:
    f.write(">w1\n" + seq[:60] + "\n" + seq[60:120] + "\n" + seq[120:] + "\n")
r = subprocess.run([BIN, "verify-k2", "--k2db", K2DB, "-i", fa, "-o", f"{OUT}/wrapped.tsv", "-t", "2"],
                   capture_output=True, text=True, check=True)
cols = open(f"{OUT}/wrapped.tsv").read().strip().split("\t")
assert int(cols[3]) == 160, f"M3 multi-line FASTA truncated: got len={cols[3]}"

# 4. M7: Unequal R1/R2 read count MUST fail non-zero!
with open(f"{OUT}/un_r1.fq", "w") as f1, open(f"{OUT}/un_r2.fq", "w") as f2:
    f1.write("@a\n" + "ACGT"*25 + "\n+\n" + "I"*100 + "\n@b\n" + "ACGT"*25 + "\n+\n" + "I"*100 + "\n")
    f2.write("@a\n" + "ACGT"*25 + "\n+\n" + "I"*100 + "\n")
r = subprocess.run([BIN, "meta", "-1", f"{OUT}/un_r1.fq", "-2", f"{OUT}/un_r2.fq", "-o", f"{OUT}/un_out",
                    "--k2db", K2DB, "--no-tier2", "-t", "2"], capture_output=True, text=True)
assert r.returncode != 0, f"M7 R1/R2 mismatch silently succeeded! rc={r.returncode}"

# 5. C5: Missing Tier-2 binary or index MUST fail non-zero!
r = subprocess.run([BIN, "sc-fastq", "-1", f"{OUT}/r1.fq.gz", "-2", f"{OUT}/r2.fq.gz", "-w", f"{OUT}/wl.tsv",
                    "-o", f"{OUT}/bad_t2", "--k2db", K2DB, "--host-sieve", HOST,
                    "--bowtie2", "/nonexistent/bowtie2", "--t2t-bt2", "/nonexistent/idx",
                    "--headcrop", "20", "--min-len", "60", "--confidence", "0.05", "-t", "2"],
                   capture_output=True, text=True)
assert r.returncode != 0, f"C5 missing Tier-2 binary silently succeeded! rc={r.returncode}"

print("ALL 5 NEGATIVE-PATH & ROBUSTNESS REGRESSION TESTS PASSED (5/5)!")
PYEOF
