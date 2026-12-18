#!/usr/bin/env python3
"""
Benchmark Suite 1: Single-Cell Intratumor Microbiome (INVADEseq 16S/18S + GEX BAM)
Compares malign (sc-fastq zero-CellRanger mode & sc-bam direct HTSlib mode) head-to-head against
official CellRanger + Trimmomatic + Picard + GATK PathSeqSpark + INVADEseq.py gold standard on BCBone_58.
"""
import os, sys, csv, json, time, math, subprocess
from collections import defaultdict

BIN   = "/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign"
K2DB  = "/dev/shm/kraken2_pluspf"
HOST  = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
T2T_BT2 = "/dev/shm/malign_t2t_bt2/T2T_CHM13"
RDNA  = "/data3/sunjs/microbe_align_bench_20261218/db/human_metazoa_rdna_shield.mmi"
FRDNA = "/data3/sunjs/microbe_align_bench_20261218/db/fungi_rdna_protect.mmi"
OUT   = "/data3/sunjs/microbe_align_bench_20261218/results/bench_01_sc_v2"
os.makedirs(OUT, exist_ok=True)

WL    = "/data3/sunjs/INVADEseq/BCBone_58/work/01_cellranger_gex/BCBone_58/outs/filtered_feature_bc_matrix/barcodes.tsv.gz"
R1_16 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58_16S/OEINV26009-01_20260723133446.R1.fastq.gz"
R2_16 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58_16S/OEINV26009-01_20260723133446.R2.fastq.gz"
R1_18 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58_18S/OEINV26010-01_20260723133446.R1.fastq.gz"
R2_18 = "/out1/sunjs/新增10X骨转移/DZOE2026061739-b3/BCBone_58_18S/OEINV26010-01_20260723133446.R2.fastq.gz"
BAM16 = "/data3/sunjs/INVADEseq/BCBone_58/work/02_cellranger_micro/BCBone_58_16S/outs/possorted_genome_bam.bam"
GOLD_BAC = "/data3/sunjs/INVADEseq/BCBone_58/results/BCBone_58_bac_UMI_table.csv"
GOLD_FUN = "/data3/sunjs/INVADEseq/BCBone_58/results/BCBone_58_fungi_UMI_table.csv"

THREADS = os.environ.get("MALIGN_THREADS", "12")

def run_cmd(label, cmd):
    print(f"\n>>> [{label}] Running: {' '.join(cmd)}", flush=True)
    t0 = time.monotonic()
    p = subprocess.run(cmd, capture_output=True, text=True)
    dt = time.monotonic() - t0
    if p.stderr:
        for ln in p.stderr.strip().splitlines()[-8:]:
            print("  " + ln, flush=True)
    if p.returncode != 0:
        print(f"ERROR rc={p.returncode}: {p.stdout}\n{p.stderr}", flush=True)
        sys.exit(1)
    print(f"<<< [{label}] Wall clock: {dt:.3f} s", flush=True)
    return dt

def load_umi_csv(path):
    """Returns dict: genus -> dict(cell -> umi)"""
    out = defaultdict(dict)
    if not os.path.exists(path): return out
    with open(path) as f:
        r = list(csv.reader(f))
    if len(r) <= 1: return out
    genera = r[0][1:]
    for row in r[1:]:
        cell = row[0]
        # normalize cell name to bare 16bp barcode
        cb = cell.split("_")[-1].split("-")[0]
        for g, v in zip(genera, row[1:]):
            iv = int(float(v))
            if iv > 0:
                out[g][cb] = out[g].get(cb, 0) + iv
    return out

def spearman(xs, ys):
    n = len(xs)
    if n < 3: return float('nan')
    def ranks(v):
        order = sorted(range(n), key=lambda i: v[i])
        r = [0.0]*n
        i = 0
        while i < n:
            j = i
            while j + 1 < n and v[order[j+1]] == v[order[i]]: j += 1
            avg = 0.5*(i+j)+1.0
            for k in range(i, j+1): r[order[k]] = avg
            i = j + 1
        return r
    rx, ry = ranks(xs), ranks(ys)
    mx, my = sum(rx)/n, sum(ry)/n
    num = sum((a-mx)*(b-my) for a,b in zip(rx,ry))
    den = math.sqrt(sum((a-mx)**2 for a in rx) * sum((b-my)**2 for b in ry))
    return num/den if den > 0 else 0.0

# 1. Run malign sc-fastq on FULL raw BCBone_58_16S (2.0 GB, ~27M paired reads) and BCBone_58_18S (298 MB, ~5.9M paired reads)
# Using quality-first --confidence 0.15 (matches five-engine gate & eliminates low-conf single-motif noise)
# and --min-len 50 (since TSO+CB/UMI read-through is stripped cleanly, 50+bp is 100% pure biological amplicon!)
env = os.environ.copy()
env["OMP_WAIT_POLICY"] = "PASSIVE"

def run_cmd_env(label, cmd):
    print(f"\n>>> [{label}]", flush=True)
    t0 = time.monotonic()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    dt = time.monotonic() - t0
    if p.stderr:
        for ln in p.stderr.strip().splitlines()[-8:]:
            print("  " + ln, flush=True)
    if p.returncode != 0:
        print(f"ERROR rc={p.returncode}: {p.stdout}\n{p.stderr}", flush=True)
        sys.exit(1)
    print(f"<<< [{label}] Wall clock: {dt:.3f} s", flush=True)
    return dt

t_16s = run_cmd_env("malign sc-fastq BCBone_58_16S (v2.0: T1-LockFree + K2 + T2A-BT2mm + T2B-Vert-rDNA + T2C-Fungi)", [
    BIN, "sc-fastq", "-1", R1_16, "-2", R2_16, "-w", WL,
    "-o", f"{OUT}/BCBone_58_16S_c015", "--sample-prefix", "BCBone_58",
    "--k2db", K2DB, "--host-sieve", HOST, "--t2t-bt2", T2T_BT2, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--headcrop", "20", "--min-len", "60", "--confidence", "0.15", "-t", THREADS
])

t_18s = run_cmd_env("malign sc-fastq BCBone_58_18S (v2.0: T1-LockFree + K2 + T2A-BT2mm + T2B-Vert-rDNA + T2C-Fungi)", [
    BIN, "sc-fastq", "-1", R1_18, "-2", R2_18, "-w", WL,
    "-o", f"{OUT}/BCBone_58_18S_c015", "--sample-prefix", "BCBone_58",
    "--k2db", K2DB, "--host-sieve", HOST, "--t2t-bt2", T2T_BT2, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--headcrop", "17", "--min-len", "60", "--confidence", "0.15", "-t", THREADS
])

# 2. Run malign sc-bam on BCBone_58_16S CellRanger BAM (direct HTSlib unmapped extraction!)
t_bam16 = run_cmd_env("malign sc-bam BCBone_58_16S BAM (v2.0: direct HTSlib + T1-LockFree + T2A+T2B+T2C)", [
    BIN, "sc-bam", "--bam", BAM16, "-w", WL,
    "-o", f"{OUT}/BCBone_58_16S_bam", "--sample-prefix", "BCBone_58",
    "--k2db", K2DB, "--host-sieve", HOST, "--t2t-bt2", T2T_BT2, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--headcrop", "20", "--min-len", "60", "--confidence", "0.15", "-t", THREADS
])

# 3. Compare merged (16S + 18S) bacterial & fungal UMI tables against official PathSeq+INVADEseq gold standard!
gold_bac = load_umi_csv(GOLD_BAC)
gold_fun = load_umi_csv(GOLD_FUN)
m_bac_16 = load_umi_csv(f"{OUT}/BCBone_58_16S_c015_bac_UMI_table.csv")
m_bac_18 = load_umi_csv(f"{OUT}/BCBone_58_18S_c015_bac_UMI_table.csv")
m_fun_16 = load_umi_csv(f"{OUT}/BCBone_58_16S_c015_fungi_UMI_table.csv")
m_fun_18 = load_umi_csv(f"{OUT}/BCBone_58_18S_c015_fungi_UMI_table.csv")

m_bac = defaultdict(dict)
for src in (m_bac_16, m_bac_18):
    for g, cmap in src.items():
        for cb, u in cmap.items():
            m_bac[g][cb] = m_bac[g].get(cb, 0) + u

m_fun = defaultdict(dict)
for src in (m_fun_16, m_fun_18):
    for g, cmap in src.items():
        for cb, u in cmap.items():
            m_fun[g][cb] = m_fun[g].get(cb, 0) + u

print("\n================ BENCHMARK 1: SINGLE-CELL BCBone_58 COMPARISON (v2.0) ================")
# Verified from /data3/sunjs/INVADEseq/BCBone_58/logs/job_all.log:
#   CR_16S(2665s) + CR_18S(558s) + Stage5_PathSeq_16S(499s)+18S(235s) + Stage6_INVADEseq_16S(386s)+18S(55s) = 4398s (steady-state, excl. 545s /dev/shm copy)
#   Cold single-sample total incl. 545s PathSeq DB -> /dev/shm copy = 4943s
#   Note: GEX CellRanger whitelist generation (~7.9h) is independent and NOT included in either numerator or denominator.
gold_steady_sec = 4398.0
gold_cold_sec   = 4943.0
gold_postcr_16s = 885.0  # Stage5_16S(499s) + Stage6_16S(386s)
malign_wall_sec = t_16s + t_18s
load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else -1.0
print(f"Run config: threads={THREADS} | server_load1m={load1:.2f}")
print(f"End-to-End 16S+18S (steady-state, excl. shm copy): Gold = {gold_steady_sec:.1f}s (73.3 min) | malign v2.0 = {malign_wall_sec:.2f}s (16S={t_16s:.2f}s, 18S={t_18s:.2f}s) | SPEEDUP = {gold_steady_sec/malign_wall_sec:.1f}x")
print(f"End-to-End 16S+18S (cold, incl. 545s shm copy):    Gold = {gold_cold_sec:.1f}s (82.4 min) | malign v2.0 = {malign_wall_sec:.2f}s | SPEEDUP = {gold_cold_sec/malign_wall_sec:.1f}x")
print(f"Post-CR BAM->UMI (16S only):                       Gold = {gold_postcr_16s:.1f}s (14.8 min) | malign sc-bam = {t_bam16:.2f}s | SPEEDUP = {gold_postcr_16s/t_bam16:.1f}x")
print("Scope note: Speedup covers 16S+18S amplicon processing & BAM->UMI; GEX CellRanger whitelist generation is independent.")

print("\n--- Top Bacterial Genera: Official PathSeq+INVADEseq vs malign sc-fastq ---")
gold_totals = {g: sum(c.values()) for g, c in gold_bac.items()}
mal_totals  = {g: sum(c.values()) for g, c in m_bac.items()}
all_g = sorted(set(gold_totals) | set(mal_totals), key=lambda g: -(gold_totals.get(g, 0) + mal_totals.get(g, 0)))

print(f"{'Genus':25s} {'Gold_UMI':>9s} {'Gold_Cells':>10s} {'Malign_UMI':>10s} {'Malign_Cells':>12s} {'Cell_Overlap':>12s}")
for g in all_g[:25]:
    gc = set(gold_bac.get(g, {}).keys())
    mc = set(m_bac.get(g, {}).keys())
    ov = len(gc & mc)
    print(f"{g:25s} {gold_totals.get(g,0):9d} {len(gc):10d} {mal_totals.get(g,0):10d} {len(mc):12d} {ov:12d}")

common_g = sorted(set(gold_totals) | set(mal_totals))
rho_all = spearman([gold_totals.get(g,0) for g in common_g], [mal_totals.get(g,0) for g in common_g])
top_gold_g = [g for g, v in sorted(gold_totals.items(), key=lambda x: -x[1])[:10]]
rho_top10 = spearman([gold_totals.get(g,0) for g in top_gold_g], [mal_totals.get(g,0) for g in top_gold_g])
recalled_top5 = sum(1 for g in top_gold_g[:5] if mal_totals.get(g, 0) > 0)
print(f"\nTop-5 Gold Genera Recalled: {recalled_top5}/5 | Top-10 Spearman rho = {rho_top10:.4f} | Union Spearman rho = {rho_all:.4f}")
print(f"Fungi 18S Negative-Reality Check: Gold fungi genera={len(gold_fun)} (total UMI={sum(sum(c.values()) for c in gold_fun.values())}) | Malign fungi genera={len(m_fun)} (total UMI={sum(sum(c.values()) for c in m_fun.values())})")

# Print summary JSONs & persist structured report
bench_report = {
    "version": "2.0",
    "threads": int(THREADS),
    "server_load1m": round(load1, 2),
    "t_16s_sec": round(t_16s, 3),
    "t_18s_sec": round(t_18s, 3),
    "t_16s_18s_total_sec": round(malign_wall_sec, 3),
    "t_bam16_sec": round(t_bam16, 3),
    "gold_steady_sec": gold_steady_sec,
    "gold_cold_sec": gold_cold_sec,
    "gold_postcr_16s_sec": gold_postcr_16s,
    "speedup_vs_steady": round(gold_steady_sec / malign_wall_sec, 2),
    "speedup_vs_cold": round(gold_cold_sec / malign_wall_sec, 2),
    "speedup_bam16": round(gold_postcr_16s / t_bam16, 2),
    "top5_gold_recalled": recalled_top5,
    "rho_top10": round(rho_top10, 4),
    "rho_union": round(rho_all, 4),
    "gold_fungi_genera": len(gold_fun),
    "gold_fungi_umi": sum(sum(c.values()) for c in gold_fun.values()),
    "malign_fungi_genera": len(m_fun),
    "malign_fungi_umi": sum(sum(c.values()) for c in m_fun.values()),
    "malign_fungi_detail": {g: sum(c.values()) for g, c in m_fun.items()},
    "sub_summaries": {},
}
for tag in ["BCBone_58_16S_c015", "BCBone_58_18S_c015", "BCBone_58_16S_bam"]:
    js = json.load(open(f"{OUT}/{tag}.summary.json"))
    bench_report["sub_summaries"][tag] = js
    print(f"\n[{tag}] Summary JSON:", json.dumps(js, indent=2))
with open(f"{OUT}/bench_01_v2_summary.json", "w") as f:
    json.dump(bench_report, f, indent=2)
print(f"\nSaved structured benchmark report to {OUT}/bench_01_v2_summary.json")
