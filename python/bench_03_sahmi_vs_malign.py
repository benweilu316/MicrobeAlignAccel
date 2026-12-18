#!/usr/bin/env python3
"""
Benchmark Suite 3: Head-to-Head vs Official SAHMI Single-Cell Microbiome Pipeline
Runs on /data1/sunjs/sahmi_test/subsample.bam and synth FASTQs, comparing:
  - Official SAHMI pipeline (Kraken2 + kreport2mpa + extract_microbiome_reads.r x2 + extract_microbiome_output.r + sckmer.r)
  - malign sc-bam / sc-fastq (all-in-one C++20 ISA-L/HTSlib + Tier-1 AVX-512 Host Sieve + Prefetched K2+HLL + Native C++ SAHMI)
"""
import os, sys, json, time, subprocess

BIN   = "/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign"
K2DB  = "/dev/shm/kraken2_pluspf"
HOST  = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
T2T   = "/dev/shm/malign_t2t_bt2/T2T_CHM13"
RDNA  = "/data3/sunjs/microbe_align_bench_20261218/db/human_metazoa_rdna_shield.mmi"
FRDNA = "/data3/sunjs/microbe_align_bench_20261218/db/fungi_rdna_protect.mmi"
OUT   = "/data3/sunjs/microbe_align_bench_20261218/results/bench_03_sahmi_v2"
os.makedirs(OUT, exist_ok=True)

R1 = "/data1/sunjs/sahmi_test/synth/T2_S1_L001_R1_001.fastq.gz"
R2 = "/data1/sunjs/sahmi_test/synth/T2_S1_L001_R2_001.fastq.gz"
THREADS = os.environ.get("MALIGN_THREADS", "12")

# Generate whitelist from R1 barcodes in synth dataset for apples-to-apples SAHMI comparison
wl_path = f"{OUT}/T2_whitelist.tsv"
if not os.path.exists(wl_path):
    import gzip
    bcs = set()
    with gzip.open(R1, "rt") as f:
        for i, ln in enumerate(f):
            if i % 4 == 1:
                bc = ln.strip()[:16]
                if len(bc) == 16 and set(bc) <= set("ACGT"):
                    bcs.add(bc)
    with open(wl_path, "w") as out:
        for bc in sorted(bcs):
            out.write(bc + "\n")
    print(f"Prepared SAHMI synth whitelist: {len(bcs)} unique barcodes", flush=True)

# 1. Run Official SAHMI pipeline (using /dev/shm/kraken2_pluspf --memory-mapping so SAHMI gets fair RAM speed!)
sahmi_dir = f"{OUT}/official_sahmi/"
os.makedirs(sahmi_dir, exist_ok=True)
sahmi_sh = f"""
set -euo pipefail
export PATH="/data1/sunjs/anaconda3/envs/prism_env/bin:/usr/local/bin:/usr/bin:/bin"
export R_LIBS="/data1/sunjs/R/x86_64-pc-linux-gnu-library/4.3:/data1/qingjian/R/x86_64-pc-linux-gnu-library/4.3"
SAHMI=/data1/sunjs/SAHMI
RSCRIPT="/usr/local/bin/Rscript --vanilla"
SAMPLE=T2
OUT={sahmi_dir}

kraken2 --db {K2DB} --memory-mapping --threads {THREADS} --paired --use-names --report-minimizer-data \
  --classified-out ${{OUT}}${{SAMPLE}}#.fq \
  --report ${{OUT}}${{SAMPLE}}.kraken.report.txt \
  --output ${{OUT}}${{SAMPLE}}.kraken.output.txt \
  {R1} {R2} 2>/dev/null

cut -f1-3,6-8 ${{OUT}}${{SAMPLE}}.kraken.report.txt > ${{OUT}}${{SAMPLE}}.kraken.report.std.txt
python3 $SAHMI/functions/kreport2mpa.py -r ${{OUT}}${{SAMPLE}}.kraken.report.std.txt -o ${{OUT}}${{SAMPLE}}.kraken.report.mpa.txt --intermediate-ranks 2>/dev/null

$RSCRIPT $SAHMI/functions/extract_microbiome_reads.r \
  --sample_name ${{SAMPLE}}_1 --fq ${{OUT}}${{SAMPLE}}_1.fq \
  --kraken_report ${{OUT}}${{SAMPLE}}.kraken.report.txt \
  --mpa_report ${{OUT}}${{SAMPLE}}.kraken.report.mpa.txt \
  --out_path "$OUT" >/dev/null 2>&1

$RSCRIPT $SAHMI/functions/extract_microbiome_reads.r \
  --sample_name ${{SAMPLE}}_2 --fq ${{OUT}}${{SAMPLE}}_2.fq \
  --kraken_report ${{OUT}}${{SAMPLE}}.kraken.report.txt \
  --mpa_report ${{OUT}}${{SAMPLE}}.kraken.report.mpa.txt \
  --out_path "$OUT" >/dev/null 2>&1

$RSCRIPT $SAHMI/functions/extract_microbiome_output.r \
  --sample_name $SAMPLE --output_file ${{OUT}}${{SAMPLE}}.kraken.output.txt \
  --kraken_report ${{OUT}}${{SAMPLE}}.kraken.report.txt \
  --mpa_report ${{OUT}}${{SAMPLE}}.kraken.report.mpa.txt \
  --out_path "$OUT" >/dev/null 2>&1

$RSCRIPT $SAHMI/functions/sckmer.r \
  --sample_name $SAMPLE \
  --fa1 ${{OUT}}${{SAMPLE}}_1.fa \
  --fa2 ${{OUT}}${{SAMPLE}}_2.fa \
  --microbiome_output_file ${{OUT}}${{SAMPLE}}.microbiome.output.txt \
  --cb_len 16 --umi_len 10 \
  --kraken_report ${{OUT}}${{SAMPLE}}.kraken.report.txt \
  --mpa_report ${{OUT}}${{SAMPLE}}.kraken.report.mpa.txt \
  --out_path "$OUT" >/dev/null 2>&1
"""
print(f">>> Running Official SAHMI Pipeline (Kraken2 RAM + 4 R scripts, threads={THREADS})...", flush=True)
t0 = time.monotonic()
p = subprocess.run(sahmi_sh, shell=True, capture_output=True, text=True)
t_sahmi = time.monotonic() - t0
if p.returncode != 0:
    print("ERROR Official SAHMI failed rc=", p.returncode, p.stderr[-800:], flush=True)
    sys.exit(1)
sckmer_path = f"{sahmi_dir}T2.sckmer.txt"
assert os.path.exists(sckmer_path) and os.path.getsize(sckmer_path) > 0, "Official SAHMI did not produce T2.sckmer.txt!"
sckmer_lines = sum(1 for _ in open(sckmer_path)) - 1
print(f"<<< Official SAHMI wall clock: {t_sahmi:.3f} s (T2.sckmer.txt rows={sckmer_lines})", flush=True)

# 2. Run malign sc-fastq apples-to-apples (--no-tier2, matching SAHMI which has no Tier-2)
print(">>> Running malign v2.0 sc-fastq (--no-tier2 apples-to-apples vs SAHMI)...", flush=True)
t0 = time.monotonic()
env = os.environ.copy()
env["OMP_WAIT_POLICY"] = "PASSIVE"
p2 = subprocess.run([
    BIN, "sc-fastq", "-1", R1, "-2", R2, "-w", wl_path,
    "-o", f"{OUT}/malign_T2_not2", "--k2db", K2DB, "--host-sieve", HOST,
    "--no-tier2", "--headcrop", "0", "--min-len", "50", "--confidence", "0.0", "-t", THREADS
], capture_output=True, text=True, env=env)
t_malign_not2 = time.monotonic() - t0
if p2.returncode != 0:
    sys.exit(f"malign --no-tier2 FAILED: {p2.stderr}")
print(p2.stderr.strip(), flush=True)
print(f"<<< malign v2.0 (--no-tier2) wall clock: {t_malign_not2:.3f} s | SPEEDUP vs Official SAHMI = {t_sahmi/t_malign_not2:.1f}x", flush=True)

# 3. Run malign sc-fastq WITH full v2.0 Tier-2 (T2A BT2-mm + T2B Vert-rDNA + T2C Fungi)
print(">>> Running malign v2.0 sc-fastq (FULL Tier-2A+2B+2C quality-first)...", flush=True)
t0 = time.monotonic()
p3 = subprocess.run([
    BIN, "sc-fastq", "-1", R1, "-2", R2, "-w", wl_path,
    "-o", f"{OUT}/malign_T2_fullt2", "--k2db", K2DB, "--host-sieve", HOST,
    "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--headcrop", "0", "--min-len", "50", "--confidence", "0.0", "-t", THREADS
], capture_output=True, text=True, env=env)
t_malign_full = time.monotonic() - t0
if p3.returncode != 0:
    sys.exit(f"malign full T2 FAILED: {p3.stderr}")
print(p3.stderr.strip(), flush=True)
print(f"<<< malign v2.0 (FULL Tier-2) wall clock: {t_malign_full:.3f} s | SPEEDUP vs Official SAHMI = {t_sahmi/t_malign_full:.1f}x", flush=True)

# Compare Official SAHMI sckmer taxids vs malign genus_qc_audit
from collections import defaultdict
sahmi_tax = defaultdict(lambda: [0, 0])  # taxid -> [barcodes, total_kmers]
with open(sckmer_path) as f:
    f.readline()
    for ln in f:
        parts = ln.strip().split()
        if len(parts) >= 4:
            tid = parts[1]
            sahmi_tax[tid][0] += 1
            sahmi_tax[tid][1] += int(parts[2])

print(f"\n--- Official SAHMI T2.sckmer.txt top taxids (unique taxids={len(sahmi_tax)}) ---")
for tid, (nbc, km) in sorted(sahmi_tax.items(), key=lambda x: -x[1][0])[:10]:
    print(f"  taxid={tid:10s} barcodes={nbc:5d} total_kmers={km}")

print("\n--- malign v2.0 (--no-tier2) top genera with native SAHMI sckmer_rho & HLL10 ---")
with open(f"{OUT}/malign_T2_not2.genus_qc_audit.tsv") as f:
    for i, ln in enumerate(f):
        if i < 12: print("  " + ln.strip())

print("\n--- malign v2.0 (FULL Tier-2) top genera with native SAHMI sckmer_rho & HLL10 ---")
with open(f"{OUT}/malign_T2_fullt2.genus_qc_audit.tsv") as f:
    for i, ln in enumerate(f):
        if i < 12: print("  " + ln.strip())

load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else -1.0
rep = {
    "version": "2.0",
    "threads": int(THREADS),
    "server_load1m": round(load1, 2),
    "official_sahmi_sec": round(t_sahmi, 3),
    "official_sahmi_sckmer_rows": sckmer_lines,
    "official_sahmi_unique_taxids": len(sahmi_tax),
    "malign_not2_sec": round(t_malign_not2, 3),
    "malign_full_t2_sec": round(t_malign_full, 3),
    "speedup_not2_vs_sahmi": round(t_sahmi / t_malign_not2, 2),
    "speedup_full_t2_vs_sahmi": round(t_sahmi / t_malign_full, 2),
    "summary_not2": json.load(open(f"{OUT}/malign_T2_not2.summary.json")),
    "summary_full_t2": json.load(open(f"{OUT}/malign_T2_fullt2.summary.json")),
}
with open(f"{OUT}/bench_03_v2_summary.json", "w") as f:
    json.dump(rep, f, indent=2)
print(f"\nSaved structured benchmark report to {OUT}/bench_03_v2_summary.json")
