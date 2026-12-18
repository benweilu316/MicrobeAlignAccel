#!/usr/bin/env python3
"""
Fast Re-verification of malign v1.3 on Suite 2A/2B/2C (comparing against ALREADY-RUN Bowtie2/minimap2/Kraken2
baselines on disk) + Suite 2D: Realistic 2.625M-pair (5.25M reads, 787.5 Mbp, 95%-host) Large Metagenome Scale Test!
"""
import os, sys, json, time, math, subprocess

BIN   = "/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign"
K2DB  = "/dev/shm/kraken2_pluspf"
HOST  = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
T2T   = "/dev/shm/malign_t2t_bt2/T2T_CHM13"
RDNA  = "/data3/sunjs/microbe_align_bench_20261218/db/human_metazoa_rdna_shield.mmi"
FRDNA = "/data3/sunjs/microbe_align_bench_20261218/db/fungi_rdna_protect.mmi"
OUT   = "/data3/sunjs/microbe_align_bench_20261218/results/bench_02_meta"
DATA  = "/data3/sunjs/microbe_align_bench_20261218/data/meta_bench"
THREADS = os.environ.get("MALIGN_THREADS", "12")

env = os.environ.copy()
env["OMP_WAIT_POLICY"] = "PASSIVE"

def run_m(label, cmd):
    print(f"\n>>> [{label}]", flush=True)
    t0 = time.monotonic()
    p = subprocess.run(cmd, capture_output=True, text=True, env=env)
    dt = time.monotonic() - t0
    for ln in p.stderr.strip().splitlines()[-8:]:
        print("  " + ln, flush=True)
    if p.returncode != 0:
        sys.exit(f"FAILED: {p.stderr}")
    print(f"<<< [{label}] Wall clock: {dt:.3f} s", flush=True)
    return dt

def load_k2_genus(path):
    d = {}
    for ln in open(path):
        p = ln.strip().split("\t")
        if len(p) >= 6 and p[3] == "G" and p[5].strip() != "Homo":
            d[p[5].strip()] = int(p[1])
    return d

def load_mal_genus(path):
    d = {}
    with open(path) as f:
        f.readline()
        for ln in f:
            p = ln.strip().split("\t")
            if len(p) >= 4 and int(p[3]) > 0:
                d[p[1]] = int(p[3])
    return d

def pearson(xs, ys):
    n = len(xs)
    mx, my = sum(xs)/n, sum(ys)/n
    num = sum((a-mx)*(b-my) for a,b in zip(xs,ys))
    den = math.sqrt(sum((a-mx)**2 for a in xs) * sum((b-my)**2 for b in ys))
    return num/den if den > 0 else 0.0

# 1. Re-run 2A, 2B, 2B-ctrl, 2C with malign v1.3 (length-invariant SDUST + /dev/shm T2T.mmi + rDNA shield!)
t_2a = run_m("2A v2.0 PureHuman300k", [
    BIN, "meta", "-1", f"{DATA}/pure_human_300k.R1.fq.gz", "-2", f"{DATA}/pure_human_300k.R2.fq.gz",
    "-o", f"{OUT}/2a_malign_v20", "--sample", "PureHuman300k",
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--confidence", "0.05", "-t", THREADS
])

t_2b = run_m("2B v2.0 TumorMix95 (262.5k pairs)", [
    BIN, "meta", "-1", f"{DATA}/tumor_95pct_host_262k.R1.fq.gz", "-2", f"{DATA}/tumor_95pct_host_262k.R2.fq.gz",
    "-o", f"{OUT}/2b_malign_v20", "--sample", "TumorMix95",
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--confidence", "0.05", "-t", THREADS
])

t_2b_pure = run_m("2B-ctrl v2.0 PureMicro12k (collateral damage check!)", [
    BIN, "meta", "-1", f"{DATA}/mock_microbe_12k.R1.fq.gz", "-2", f"{DATA}/mock_microbe_12k.R2.fq.gz",
    "-o", f"{OUT}/2b_pure_v20", "--sample", "PureMicro12k",
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--confidence", "0.05", "-t", THREADS
])

# Generate isolated v2.0 manifest so v1.3 outputs remain intact
mf_v20 = f"{OUT}/cohort_13_v20.manifest.tsv"
with open(f"{OUT}/cohort_13.manifest.tsv") as fin, open(mf_v20, "w") as fout:
    fout.write(fin.readline())
    for ln in fin:
        parts = ln.rstrip("\n").split("\t")
        if len(parts) == 4:
            parts[3] = parts[3].replace("/c333_", "/c333_v20_")
            fout.write("\t".join(parts) + "\n")

t_2c = run_m("2C v2.0 13-sample Real 333BC Clinical Batch (0 cold start + 1x shared Tier-2)", [
    BIN, "meta", "--manifest", mf_v20,
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--confidence", "0.05", "-t", THREADS
])

# 2. Build 10x multi-member gzip realistic large tumor metagenome (2,625,000 pairs = 5.25M reads = 787.5 Mbp, 95% host!)
# Multi-member gzip concatenation is valid RFC 1952 gzip and tests ISA-L multi-member streaming!
big_r1 = f"{DATA}/tumor_95pct_2.625M.R1.fq.gz"
big_r2 = f"{DATA}/tumor_95pct_2.625M.R2.fq.gz"
if not os.path.exists(big_r1):
    subprocess.run(f"cat {' '.join([f'{DATA}/tumor_95pct_host_262k.R1.fq.gz']*10)} > {big_r1}", shell=True, check=True)
    subprocess.run(f"cat {' '.join([f'{DATA}/tumor_95pct_host_262k.R2.fq.gz']*10)} > {big_r2}", shell=True, check=True)

t_2d_16 = run_m(f"2D v2.0 LARGE 2.625M-pair (5.25M reads, 95% host) @ {THREADS} threads", [
    BIN, "meta", "-1", big_r1, "-2", big_r2,
    "-o", f"{OUT}/2d_large_v20", "--sample", f"TumorMix2.6M_{THREADS}T",
    "--host-sieve", HOST, "--k2db", K2DB, "--t2t-bt2", T2T, "--rdna-shield", RDNA, "--fungi-rdna", FRDNA,
    "--confidence", "0.05", "-t", THREADS
])

t_2d_not2 = run_m(f"2D v2.0 LARGE 2.625M-pair (Tier-1+K2+HLL, --no-tier2) @ {THREADS} threads", [
    BIN, "meta", "-1", big_r1, "-2", big_r2,
    "-o", f"{OUT}/2d_large_t1only_v20", "--sample", f"TumorMix2.6M_{THREADS}T_T1",
    "--host-sieve", HOST, "--k2db", K2DB, "--no-tier2",
    "--confidence", "0.05", "-t", THREADS
])

# Compare 2B accuracy v2.0 vs Pure-Microbe Gold & Bowtie2(T2T)+Kraken2
g_gold = load_k2_genus(f"{OUT}/2b_pure_micro_k2.report")
g_bt2  = load_k2_genus(f"{OUT}/2b_bt2_k2.report")
g_v20  = load_mal_genus(f"{OUT}/2b_malign_v20.genus_table.tsv")
u = sorted(set(g_gold) | set(g_bt2) | set(g_v20))
r_gold = pearson([g_gold.get(g,0) for g in u], [g_v20.get(g,0) for g in u])
r_bt2  = pearson([g_bt2.get(g,0) for g in u],  [g_v20.get(g,0) for g in u])

js_2a = json.load(open(f"{OUT}/2a_malign_v20.summary.json"))
js_2b = json.load(open(f"{OUT}/2b_malign_v20.summary.json"))
js_2p = json.load(open(f"{OUT}/2b_pure_v20.summary.json"))
js_2d = json.load(open(f"{OUT}/2d_large_v20.summary.json"))
js_2d_not2 = json.load(open(f"{OUT}/2d_large_t1only_v20.summary.json"))

load1 = os.getloadavg()[0] if hasattr(os, "getloadavg") else -1.0
print(f"\n================ MALIGN v2.0 METAGENOME SUMMARY (threads={THREADS}, load1m={load1:.2f}) ================")
print(f"2A PureHuman300k:  wall={t_2a:.2f}s (vs BT2+K2 75.12s -> {75.12/t_2a:.1f}x) | FP_leaks={js_2a['clean_microbe_pairs']} (FPR={100*js_2a['clean_microbe_pairs']/300000:.5f}%)")
print(f"2B TumorMix95:     wall={t_2b:.2f}s (vs BT2+K2 66.03s -> {66.03/t_2b:.1f}x) | PureMicro T1_collateral={js_2p['tier1_host_removed_pairs']}/12500 ({100*js_2p['tier1_host_removed_pairs']/12500:.4f}%), T2_purged={js_2p['tier2_t2t_host_leaks_purged_pairs']}/12500 ({100*js_2p['tier2_t2t_host_leaks_purged_pairs']/12500:.4f}%) | clean_microbe={js_2b['clean_microbe_pairs']} (Gold K2={sum(g_gold.values())} genus-lvl)")
print(f"2B Pearson r:      vs Pure-Microbe Gold = {r_gold:.5f} | vs Bowtie2(T2T)+K2 = {r_bt2:.5f}")
for g in sorted(g_gold, key=lambda x: -g_gold[x])[:10]:
    print(f"    {g:22s} Gold={g_gold.get(g,0):5d} | BT2+K2={g_bt2.get(g,0):5d} | malign_v2.0={g_v20.get(g,0):5d} ({100*g_v20.get(g,0)/max(1,g_gold.get(g,0)):5.1f}%)")
print(f"2C 13-Sample 333BC: wall={t_2c:.2f}s (vs Serial K2 RAM 42.60s -> {42.60/t_2c:.2f}x, WITH full T1+T2A+T2B+T2C+HLL!)")
c333_tot_pairs = 0
c333_tot_hidden = 0
c333_samples = []
with open(mf_v20) as f:
    f.readline()
    for ln in f:
        sid, _, _, pref = ln.strip().split("\t")
        sj = json.load(open(f"{pref}.summary.json"))
        hid = sj["tier1_host_removed_pairs"] + sj["tier2_t2t_host_leaks_purged_pairs"]
        c333_tot_pairs += sj["total_pairs"]
        c333_tot_hidden += hid
        c333_samples.append({"sample": sid, "pairs": sj["total_pairs"], "t1_host": sj["tier1_host_removed_pairs"], "t2_purged": sj["tier2_t2t_host_leaks_purged_pairs"], "clean_microbe": sj["clean_microbe_pairs"], "sec": sj["sec_total"]})
        print(f"    {sid:15s}: pairs={sj['total_pairs']:7d} | hidden_host={hid:6d} ({100*hid/max(1,sj['total_pairs']):5.2f}%) | clean_microbe={sj['clean_microbe_pairs']:6d} | sec={sj['sec_total']:.2f}s")
print(f"  333BC Total hidden T2T/rDNA host purged: {c333_tot_hidden}/{c333_tot_pairs} ({100*c333_tot_hidden/max(1,c333_tot_pairs):.2f}%)")
bt2_est_2625k = 66.033 * 10.0 # linear scaling from 262.5k Bowtie2(T2T)+K2
print(f"2D Large 2.625M pairs (5.25M reads, 95% host): malign_v2.0 WITH full T2A+T2B+T2C = {t_2d_16:.2f}s (vs BT2+K2 ~{bt2_est_2625k:.0f}s -> {bt2_est_2625k/t_2d_16:.1f}x!) | T1+K2+HLL = {t_2d_not2:.2f}s ({bt2_est_2625k/t_2d_not2:.1f}x!)")
print(f"2D Large throughput: {js_2d['throughput_pairs_per_sec']:.0f} pairs/s ({2*js_2d['throughput_pairs_per_sec']:.0f} reads/s)")

report = {
    "version": "2.0",
    "threads": int(THREADS),
    "server_load1m": round(load1, 2),
    "2A": {"wall_sec": round(t_2a, 3), "speedup_vs_bt2_k2": round(75.12 / t_2a, 2), "fp_leaks": js_2a["clean_microbe_pairs"], "fpr_pct": round(100 * js_2a["clean_microbe_pairs"] / 300000.0, 5), "summary": js_2a},
    "2B": {"wall_sec": round(t_2b, 3), "speedup_vs_bt2_k2": round(66.03 / t_2b, 2), "pure_t1_collateral": js_2p["tier1_host_removed_pairs"], "pure_t2_purged": js_2p["tier2_t2t_host_leaks_purged_pairs"], "pearson_vs_gold": round(r_gold, 5), "pearson_vs_bt2": round(r_bt2, 5), "summary": js_2b, "pure_summary": js_2p},
    "2C": {"wall_sec": round(t_2c, 3), "speedup_vs_serial_k2": round(42.60 / t_2c, 2), "total_pairs": c333_tot_pairs, "total_hidden_host": c333_tot_hidden, "hidden_host_pct": round(100 * c333_tot_hidden / max(1, c333_tot_pairs), 2), "samples": c333_samples},
    "2D": {"wall_full_t2_sec": round(t_2d_16, 3), "wall_no_t2_sec": round(t_2d_not2, 3), "speedup_full_t2_vs_est_bt2": round(bt2_est_2625k / t_2d_16, 2), "speedup_no_t2_vs_est_bt2": round(bt2_est_2625k / t_2d_not2, 2), "throughput_pairs_per_sec": round(js_2d["throughput_pairs_per_sec"], 1), "summary_full": js_2d, "summary_not2": js_2d_not2},
}
with open(f"{OUT}/bench_02_v2_summary.json", "w") as f:
    json.dump(report, f, indent=2)
print(f"\nSaved structured benchmark report to {OUT}/bench_02_v2_summary.json")
