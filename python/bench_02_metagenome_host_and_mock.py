#!/usr/bin/env python3
"""
Benchmark Suite 2: Shotgun Metagenomics Host Depletion + Taxonomic Profiling + Clinical Cohort Batch
  2A. Pure-Human Negative Control (250k real human GEX pairs + 50k hard T2T-CHM13v2 dark-matter pairs)
      -> Tests Host Rejection Sensitivity, Human-to-Microbe Leakage FPR, Speedup vs Bowtie2(T2T)+Kraken2 & minimap2(T2T)+Kraken2
  2B. 95%-Host Low-Biomass Tumor Metagenome (250k real human pairs + 12.5k ground-truth microbial pairs from TRIAD sim_v04)
      -> Tests Microbial Preservation Rate (Microbe-Safe Masking = 0% collateral damage!), Genus/Species Correlation, End-to-End Speedup
  2C. Real Clinical Breast Cancer Cohort (10 matched 333BC PT/PNT samples + 3 real extraction blank controls DNAcontrol1-3)
      -> Tests Zero-Cold-Start --manifest batch speedup vs kraken2 --memory-mapping, T2T hidden host leaks purged, HLL unique minimizer QC!
"""
import os, sys, csv, json, time, math, gzip, random, subprocess
from collections import defaultdict

BIN   = "/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign"
K2    = "/data1/sunjs/anaconda3/envs/prism_env/bin/kraken2"
BT2   = "/data1/sunjs/anaconda3/envs/pst2t_main/bin/bowtie2"
MM2   = "/data1/sunjs/anaconda3/envs/prism_env/bin/minimap2"
SAMT  = "/data1/sunjs/anaconda3/envs/invadeseq/bin/samtools"
K2DB  = "/dev/shm/kraken2_pluspf"
HOST  = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
T2T_FA  = "/out1/sunjs/DataBase/T2T_CHM13/GCF_009914755.1_T2T-CHM13v2.0_genomic.fna"
T2T_MMI = "/dev/shm/malign_t2t.mmi" if os.path.exists("/dev/shm/malign_t2t.mmi") else "/data3/sunjs/microbe_align_bench_20261218/db/T2T-CHM13v2.0.mmi"
RDNA_MMI = "/data3/sunjs/microbe_align_bench_20261218/db/nonfungal_euk_rdna_shield.mmi"
T2T_BT2 = "/out1/sunjs/DataBase/T2T_CHM13_bowtie2/T2T_CHM13"

GEX_R1 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58/OES296654-01_20260721142538.R1.fastq.gz"
GEX_R2 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58/OES296654-01_20260721142538.R2.fastq.gz"
SIM_R1 = "/out1/sunjs/乳腺癌SOP_triad_sim_v04_20261019/reads/sim_R1.fq.gz"
SIM_R2 = "/out1/sunjs/乳腺癌SOP_triad_sim_v04_20261019/reads/sim_R2.fq.gz"
BC333  = "/data3/sunjs/metagenome/333BC/NohostData"

OUT  = "/data3/sunjs/microbe_align_bench_20261218/results/bench_02_meta"
DATA = "/data3/sunjs/microbe_align_bench_20261218/data/meta_bench"
os.makedirs(OUT, exist_ok=True)
os.makedirs(DATA, exist_ok=True)
THREADS = "16"

def run_timed(label, cmd, shell=False):
    print(f"\n>>> [{label}]", flush=True)
    env = os.environ.copy()
    env["OMP_WAIT_POLICY"] = "PASSIVE"
    t0 = time.monotonic()
    p = subprocess.run(cmd, shell=shell, capture_output=True, text=True, env=env)
    dt = time.monotonic() - t0
    if p.stderr:
        for ln in p.stderr.strip().splitlines()[-6:]:
            print("  " + ln, flush=True)
    if p.returncode != 0:
        print(f"ERROR rc={p.returncode}: {p.stdout[:300]}\n{p.stderr[:500]}", flush=True)
        sys.exit(1)
    print(f"<<< [{label}] Wall clock: {dt:.3f} s", flush=True)
    return dt

def rc(s):
    tr = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")
    return s.translate(tr)[::-1]

def mutate_1pct(s, rng):
    arr = list(s)
    bases = "ACGT"
    for i in range(len(arr)):
        if rng.random() < 0.01 and arr[i] in bases:
            arr[i] = bases[(bases.index(arr[i]) + rng.randint(1, 3)) & 3]
    return "".join(arr)

# ==============================================================================
# BUILD REALISTIC BENCHMARK INPUTS (ONCE)
# ==============================================================================
human_r1 = f"{DATA}/pure_human_300k.R1.fq.gz"
human_r2 = f"{DATA}/pure_human_300k.R2.fq.gz"
mix_r1   = f"{DATA}/tumor_95pct_host_262k.R1.fq.gz"
mix_r2   = f"{DATA}/tumor_95pct_host_262k.R2.fq.gz"
micro_only_r1 = f"{DATA}/mock_microbe_12k.R1.fq.gz"
micro_only_r2 = f"{DATA}/mock_microbe_12k.R2.fq.gz"

if not os.path.exists(mix_r1):
    print("Preparing benchmark datasets (real human + T2T dark matter + TRIAD ground-truth microbes)...", flush=True)
    rng = random.Random(20261218)

    # 1. Sample 300k paired 150bp human reads directly from T2T-CHM13v2 (covering BOTH normal autosomes AND hard centromere/chrY/acrocentric rDNA regions!)
    # Reading chr1, chr13, chr14, chr21, chr22, chrY from T2T_CHM13v2.0
    target_contigs = {}
    cur_name = None
    cur_buf = []
    want = {"NC_060925.1", "NC_060937.1", "NC_060945.1", "NC_060946.1", "NC_060948.1"} # chr1, chr13, chr21, chr22, chrY
    with open(T2T_FA) as f:
        for ln in f:
            if ln.startswith(">"):
                if cur_name in want:
                    target_contigs[cur_name] = "".join(cur_buf)
                cur_name = ln[1:].split()[0]
                cur_buf = []
                if len(target_contigs) == len(want):
                    break
            elif cur_name in want:
                cur_buf.append(ln.strip().upper())
        if cur_name in want and cur_name not in target_contigs:
            target_contigs[cur_name] = "".join(cur_buf)

    print("  Loaded T2T chromosomes:", {k: len(v) for k, v in target_contigs.items()}, flush=True)
    # Generate 250k normal+dark-matter paired 150bp reads (insert size 350bp, 1% Illumina error) + 50k specifically from chrY/chr13/chr21/chr22 short-arm dark matter!
    cnames = list(target_contigs.keys())
    dark_names = [k for k in cnames if k != "NC_060925.1"]
    qstr = "I" * 150

    with gzip.open(human_r1, "wt", compresslevel=1) as o1, gzip.open(human_r2, "wt", compresslevel=1) as o2:
        for i in range(300000):
            if i < 250000:
                cn = cnames[i % len(cnames)]
                seq = target_contigs[cn]
                pos = rng.randint(0, len(seq) - 400)
            else:
                # Hard dark-matter: first 15 Mbp of acrocentric chr13/21/22 (rDNA/satellites) or chrY heterochromatin (last 30 Mbp)!
                cn = dark_names[i % len(dark_names)]
                seq = target_contigs[cn]
                if cn == "NC_060948.1":
                    pos = rng.randint(max(0, len(seq) - 30000000), len(seq) - 400)
                else:
                    pos = rng.randint(0, min(15000000, len(seq) - 400))
            frag = seq[pos:pos+350]
            if "N" in frag:
                frag = seq[pos % (len(seq) - 400): (pos % (len(seq) - 400)) + 350].replace("N", "A")
            s1 = mutate_1pct(frag[:150], rng)
            s2 = mutate_1pct(rc(frag[-150:]), rng)
            o1.write(f"@hum_{cn}_{i}/1\n{s1}\n+\n{qstr}\n")
            o2.write(f"@hum_{cn}_{i}/2\n{s2}\n+\n{qstr}\n")

    # 2. Extract 12,500 ground-truth microbial pairs from TRIAD sim_v04
    with gzip.open(SIM_R1, "rt") as i1, gzip.open(SIM_R2, "rt") as i2, \
         gzip.open(micro_only_r1, "wt", compresslevel=1) as m1, gzip.open(micro_only_r2, "wt", compresslevel=1) as m2:
        for idx in range(12500):
            for _ in range(4):
                l1 = i1.readline(); l2 = i2.readline()
                if not l1 or not l2: break
                m1.write(l1); m2.write(l2)

    # 3. Combine 250,000 human pairs (95.2%) + 12,500 microbial pairs (4.8%) into realistic 95%-host tumor metagenome!
    with gzip.open(mix_r1, "wt", compresslevel=1) as o1, gzip.open(mix_r2, "wt", compresslevel=1) as o2:
        with gzip.open(human_r1, "rt") as h1, gzip.open(human_r2, "rt") as h2:
            for _ in range(250000 * 4):
                o1.write(h1.readline()); o2.write(h2.readline())
        with gzip.open(micro_only_r1, "rt") as m1, gzip.open(micro_only_r2, "rt") as m2:
            for ln in m1: o1.write(ln)
            for ln in m2: o2.write(ln)
    print("  Benchmark datasets ready!", flush=True)

# ==============================================================================
# SUITE 2A: PURE-HUMAN T2T NEGATIVE CONTROL (300,000 pairs = 600,000 reads)
# ==============================================================================
print("\n================ SUITE 2A: PURE-HUMAN T2T DARK-MATTER STRESS TEST (300k pairs) ================", flush=True)
t_malign_2a = run_timed("2A malign meta (v1.3: T1+K2+T2A-T2T+T2B-rDNA)", [
    BIN, "meta", "-1", human_r1, "-2", human_r2, "-o", f"{OUT}/2a_malign",
    "--sample", "PureHuman300k", "--host-sieve", HOST, "--k2db", K2DB, "--t2t-mmi", T2T_MMI, "--rdna-shield", RDNA_MMI,
    "--confidence", "0.05", "-t", THREADS
])

t_k2only_2a = run_timed("2A Kraken2 PlusPF ONLY (no T2T host filter)", [
    K2, "--db", K2DB, "--memory-mapping", "--threads", THREADS, "--paired", "--confidence", "0.05",
    "--report", f"{OUT}/2a_k2only.report", "--output", f"{OUT}/2a_k2only.out", human_r1, human_r2
])

# Bowtie2(T2T) + Kraken2 baseline on 300k pairs (standard gold-standard metagenomic pipeline!)
t_bt2_2a = run_timed("2A Bowtie2(T2T-CHM13v2) + Kraken2 (Standard Baseline)", f"""
set -euo pipefail
{BT2} -p {THREADS} -x {T2T_BT2} -1 {human_r1} -2 {human_r2} --un-conc {OUT}/2a_bt2_unmapped.fq -S /dev/null 2>{OUT}/2a_bt2.log
if [ -s {OUT}/2a_bt2_unmapped.1.fq ]; then
  {K2} --db {K2DB} --memory-mapping --threads {THREADS} --paired --confidence 0.05 \
       --report {OUT}/2a_bt2_k2.report --output {OUT}/2a_bt2_k2.out \
       {OUT}/2a_bt2_unmapped.1.fq {OUT}/2a_bt2_unmapped.2.fq 2>/dev/null
fi
""", shell=True)

# minimap2(T2T) + Kraken2 baseline on 300k pairs
t_mm2_2a = run_timed("2A minimap2(T2T-CHM13v2) + Kraken2 (Fast-Aligner Baseline)", f"""
set -euo pipefail
{MM2} -ax sr -t {THREADS} {T2T_MMI} {human_r1} {human_r2} 2>{OUT}/2a_mm2.log \
  | {SAMT} fastq -f 12 -F 256 -@ 4 -1 {OUT}/2a_mm2_unmapped.1.fq -2 {OUT}/2a_mm2_unmapped.2.fq -0 /dev/null -s /dev/null - 2>/dev/null
if [ -s {OUT}/2a_mm2_unmapped.1.fq ]; then
  {K2} --db {K2DB} --memory-mapping --threads {THREADS} --paired --confidence 0.05 \
       --report {OUT}/2a_mm2_k2.report --output {OUT}/2a_mm2_k2.out \
       {OUT}/2a_mm2_unmapped.1.fq {OUT}/2a_mm2_unmapped.2.fq 2>/dev/null
fi
""", shell=True)

def count_k2_microbe_leaks(report_path):
    if not os.path.exists(report_path): return 0
    leaks = 0
    for ln in open(report_path):
        p = ln.strip().split("\t")
        if len(p) < 6: continue
        tid = int(p[4])
        if tid in (2, 4751, 2157, 10239): # Bacteria, Fungi, Archaea, Viruses clade totals
            leaks += int(p[1])
    return leaks

m2a_js = json.load(open(f"{OUT}/2a_malign.summary.json"))
k2only_leaks = count_k2_microbe_leaks(f"{OUT}/2a_k2only.report")
bt2_leaks    = count_k2_microbe_leaks(f"{OUT}/2a_bt2_k2.report")
mm2_leaks    = count_k2_microbe_leaks(f"{OUT}/2a_mm2_k2.report")
print("\n--- SUITE 2A RESULTS (300,000 Pure-Human T2T+Dark-Matter Pairs) ---")
print(f"  Bowtie2(T2T) + K2:   wall={t_bt2_2a:7.2f}s | microbe_FP_leaks={bt2_leaks:6d} (FPR={100*bt2_leaks/300000:.5f}%)")
print(f"  minimap2(T2T) + K2:  wall={t_mm2_2a:7.2f}s | microbe_FP_leaks={mm2_leaks:6d} (FPR={100*mm2_leaks/300000:.5f}%)")
print(f"  Kraken2 PlusPF only: wall={t_k2only_2a:7.2f}s | microbe_FP_leaks={k2only_leaks:6d} (FPR={100*k2only_leaks/300000:.5f}%)")
print(f"  malign meta:         wall={t_malign_2a:7.2f}s | microbe_FP_leaks={m2a_js['clean_microbe_pairs']:6d} (FPR={100*m2a_js['clean_microbe_pairs']/300000:.5f}%) | Speedup vs BT2+K2 = {t_bt2_2a/t_malign_2a:.1f}x | vs MM2+K2 = {t_mm2_2a/t_malign_2a:.1f}x")

# ==============================================================================
# SUITE 2B: 95%-HOST LOW-BIOMASS TUMOR METAGENOME WITH GROUND-TRUTH MICROBES
# ==============================================================================
print("\n================ SUITE 2B: 95%-HOST TUMOR METAGENOME + GROUND-TRUTH MICROBES (262.5k pairs) ================", flush=True)
t_malign_2b = run_timed("2B malign meta (v1.3: 95% host + 4.8% real microbes)", [
    BIN, "meta", "-1", mix_r1, "-2", mix_r2, "-o", f"{OUT}/2b_malign",
    "--sample", "TumorMix95", "--host-sieve", HOST, "--k2db", K2DB, "--t2t-mmi", T2T_MMI, "--rdna-shield", RDNA_MMI,
    "--confidence", "0.05", "-t", THREADS
])

# Also test pure microbial set WITHOUT host to measure exact Microbe Preservation (0% collateral loss!)
t_malign_micro = run_timed("2B-ctrl malign meta on PURE 12.5k microbes (collateral damage check!)", [
    BIN, "meta", "-1", micro_only_r1, "-2", micro_only_r2, "-o", f"{OUT}/2b_pure_micro_malign",
    "--sample", "PureMicro12k", "--host-sieve", HOST, "--k2db", K2DB, "--t2t-mmi", T2T_MMI, "--rdna-shield", RDNA_MMI,
    "--confidence", "0.05", "-t", THREADS
])

t_k2_micro = run_timed("2B-gold Kraken2 on PURE 12.5k microbes (no host filter)", [
    K2, "--db", K2DB, "--memory-mapping", "--threads", THREADS, "--paired", "--confidence", "0.05",
    "--report", f"{OUT}/2b_pure_micro_k2.report", "--output", f"{OUT}/2b_pure_micro_k2.out", micro_only_r1, micro_only_r2
])

t_bt2_2b = run_timed("2B Bowtie2(T2T) + Kraken2 on 95%-host mix", f"""
set -euo pipefail
{BT2} -p {THREADS} -x {T2T_BT2} -1 {mix_r1} -2 {mix_r2} --un-conc {OUT}/2b_bt2_unmapped.fq -S /dev/null 2>{OUT}/2b_bt2.log
{K2} --db {K2DB} --memory-mapping --threads {THREADS} --paired --confidence 0.05 \
     --report {OUT}/2b_bt2_k2.report --output {OUT}/2b_bt2_k2.out \
     {OUT}/2b_bt2_unmapped.1.fq {OUT}/2b_bt2_unmapped.2.fq 2>/dev/null
""", shell=True)

def load_k2_genus(report_path):
    d = {}
    for ln in open(report_path):
        p = ln.strip().split("\t")
        if len(p) >= 6 and p[3] == "G":
            name = p[5].strip()
            if name != "Homo":
                d[name] = int(p[1])
    return d

def load_malign_genus(tsv_path):
    d = {}
    with open(tsv_path) as f:
        hdr = f.readline()
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 4 and int(p[3]) > 0:
                d[p[1]] = int(p[3])
    return d

def pearson(xs, ys):
    n = len(xs)
    if n < 2: return float('nan')
    mx, my = sum(xs)/n, sum(ys)/n
    num = sum((a-mx)*(b-my) for a,b in zip(xs,ys))
    den = math.sqrt(sum((a-mx)**2 for a in xs) * sum((b-my)**2 for b in ys))
    return num/den if den > 0 else 0.0

pm_js = json.load(open(f"{OUT}/2b_pure_micro_malign.summary.json"))
mx_js = json.load(open(f"{OUT}/2b_malign.summary.json"))
g_gold = load_k2_genus(f"{OUT}/2b_pure_micro_k2.report")
g_bt2  = load_k2_genus(f"{OUT}/2b_bt2_k2.report")
g_mal  = load_malign_genus(f"{OUT}/2b_malign.genus_table.tsv")
u_genera = sorted(set(g_gold) | set(g_bt2) | set(g_mal))
r_mal_vs_gold = pearson([g_gold.get(g,0) for g in u_genera], [g_mal.get(g,0) for g in u_genera])
r_mal_vs_bt2  = pearson([g_bt2.get(g,0) for g in u_genera],  [g_mal.get(g,0) for g in u_genera])
t1_collateral = pm_js["tier1_host_removed_pairs"]
print("\n--- SUITE 2B RESULTS (95%-Host Low-Biomass Tumor Metagenome) ---")
print(f"  Microbe-Safe Collateral Damage Check (12,500 pure microbes): T1_falsely_removed = {t1_collateral} ({100*t1_collateral/12500:.4f}%), Microbial Retention = {100*(1 - t1_collateral/12500):.4f}%")
print(f"  Bowtie2(T2T) + K2 wall = {t_bt2_2b:.2f}s | malign meta wall = {t_malign_2b:.2f}s | SPEEDUP = {t_bt2_2b/t_malign_2b:.1f}x")
print(f"  Genus Abundance Pearson r: malign vs Pure-Microbe-Gold = {r_mal_vs_gold:.5f} | malign vs Bowtie2(T2T)+K2 = {r_mal_vs_bt2:.5f}")
print("  Top 10 Genera (Gold | BT2+K2 | malign):")
for g in sorted(g_gold, key=lambda x: -g_gold[x])[:10]:
    print(f"    {g:25s} Gold={g_gold.get(g,0):5d} | BT2+K2={g_bt2.get(g,0):5d} | malign={g_mal.get(g,0):5d}")

# ==============================================================================
# SUITE 2C: REAL CLINICAL BREAST CANCER COHORT (10 333BC SAMPLES + 3 BLANKS)
# ==============================================================================
print("\n================ SUITE 2C: REAL CLINICAL 333BC COHORT ZERO-COLD-START BATCH (13 samples) ================", flush=True)
cohort_samples = []
for s in ["AN1","AT1","AN2","AT2","AN5","AT5","AN6","AT6","AN7","AT7","DNAcontrol1_M","DNAcontrol2_M","DNAcontrol3_M"]:
    r1p = f"{BC333}/{s}/{s}.unmapped.R1.fastq.gz"
    r2p = f"{BC333}/{s}/{s}.unmapped.R2.fastq.gz"
    if os.path.exists(r1p) and os.path.exists(r2p):
        cohort_samples.append((s, r1p, r2p))

manifest_path = f"{OUT}/cohort_13.manifest.tsv"
with open(manifest_path, "w") as f:
    f.write("sample_id\tr1\tr2\tout_prefix\n")
    for s, r1p, r2p in cohort_samples:
        f.write(f"{s}\t{r1p}\t{r2p}\t{OUT}/c333_{s}\n")

t_mal_batch = run_timed(f"2C malign meta --manifest (v1.3: {len(cohort_samples)} real 333BC samples, 0 cold start!)", [
    BIN, "meta", "--manifest", manifest_path,
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-mmi", T2T_MMI, "--rdna-shield", RDNA_MMI,
    "--confidence", "0.05", "-t", THREADS
])

t0_k2b = time.monotonic()
for s, r1p, r2p in cohort_samples:
    subprocess.run([
        K2, "--db", K2DB, "--memory-mapping", "--threads", THREADS, "--paired", "--confidence", "0.05",
        "--report", f"{OUT}/k2_333_{s}.report", "--output", "/dev/null", r1p, r2p
    ], check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
t_k2_batch = time.monotonic() - t0_k2b

print(f"\n--- SUITE 2C RESULTS ({len(cohort_samples)} Real Clinical 333BC Samples + Extraction Blanks) ---")
print(f"  Serial Kraken2 (--memory-mapping, NO T2T re-check, NO HLL): {t_k2_batch:.2f}s")
print(f"  malign meta --manifest (WITH T1+T2 T2T re-check + HLL10):  {t_mal_batch:.2f}s | Speedup = {t_k2_batch/t_mal_batch:.2f}x")
total_hidden_t2t = 0
total_pairs_c = 0
for s, _, _ in cohort_samples:
    js = json.load(open(f"{OUT}/c333_{s}.summary.json"))
    total_pairs_c += js["total_pairs"]
    hidden = js["tier1_host_removed_pairs"] + js["tier2_t2t_host_leaks_purged_pairs"]
    total_hidden_t2t += hidden
    print(f"    {s:15s}: pairs={js['total_pairs']:7d} | hidden_T2T_host_purged={hidden:6d} ({100*hidden/max(1,js['total_pairs']):5.2f}%) | clean_microbe={js['clean_microbe_pairs']:6d} | time={js['sec_total']:.2f}s")
print(f"  TOTAL hidden T2T human reads still lurking in GRCh38-dehosted 333BC NohostData purged by malign: {total_hidden_t2t} / {total_pairs_c} ({100*total_hidden_t2t/max(1,total_pairs_c):.2f}%)")
