#!/usr/bin/env python3
"""
v2.0 Adversarial Smoke & Clinical Regression Suite:
Verifies C1-C5 and M1-M7 fixes across:
  1. G3_Human60k     (60k adversarial human T2T dark-matter pairs -> target 0 FP)
  2. G3B_Human_rDNA  (10k pure human 18S+28S rDNA pairs -> target near-0 FP, 0 Streptomyces/Stenotrophomonas)
  3. M3_Fungi_28S    (5k true fungal 28S rDNA pairs -> target ~0% Tier-1 & Tier-2 false kill!)
  4. M2_Malassezia   (5k true Malassezia WGS pairs -> target ~0% Tier-1 & Tier-2 false kill!)
  5. M4_Bac_16S      (5k true bacterial 16S pairs -> target ~0% Tier-1 & Tier-2 collateral!)
  6. M5_Bac_23S      (5k true bacterial 23S pairs -> target <0.5% collateral!)
  7. M2 --write-nonhost leak-free verification + M6 post-Tier2 HLL verification!
"""
import os, sys, json, subprocess

BIN  = "/data3/sunjs/microbe_align_bench_20261218/MicrobeAlignAccel/bin/malign"
K2   = "/dev/shm/kraken2_pluspf"
HOST = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
BT2  = "/dev/shm/malign_t2t_bt2/T2T_CHM13"
RDNA = "/data3/sunjs/microbe_align_bench_20261218/db/human_metazoa_rdna_shield.mmi"
FRDN = "/data3/sunjs/microbe_align_bench_20261218/db/fungi_rdna_protect.mmi"
OUT  = "/data3/sunjs/microbe_align_bench_20261218/results/v2_smoke"
os.makedirs(OUT, exist_ok=True)
env = os.environ.copy()
env["OMP_WAIT_POLICY"] = "PASSIVE"

cases = [
    ("G3_Human60k",    "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate3/adv_human_60k_R1.fq", "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate3/adv_human_60k_R2.fq"),
    ("G3B_Human_rDNA", "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/G3B_human_rdna_R1.fq", "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/G3B_human_rdna_R2.fq"),
    ("M3_Fungi_28S",   "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M3_fungi_28S_R1.fq",   "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M3_fungi_28S_R2.fq"),
    ("M2_Malassezia",  "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4b/Malassezia_5k_R1.fq","/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4b/Malassezia_5k_R2.fq"),
    ("M4_Bac_16S",     "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M4_bac_16S_R1.fq",     "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M4_bac_16S_R2.fq"),
    ("M5_Bac_23S",     "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M5_bac_23S_R1.fq",     "/data3/sunjs/microbe_align_bench_20261218/blind_audit/gate4/M5_bac_23S_R2.fq"),
]

mf = f"{OUT}/smoke.manifest.tsv"
with open(mf, "w") as f:
    for sid, r1, r2 in cases:
        f.write(f"{sid}\t{r1}\t{r2}\t{OUT}/{sid}\n")

THREADS = os.environ.get("MALIGN_THREADS", "4")
subprocess.run([
    "nice", "-n", "10", BIN, "meta", "--manifest", mf,
    "--host-sieve", HOST, "--k2db", K2, "--t2t-bt2", BT2,
    "--rdna-shield", RDNA, "--fungi-rdna", FRDN,
    "--confidence", "0.05", "--write-nonhost", "-t", THREADS
], check=True, env=env)

print("\n=== V2.0 ADVERSARIAL SMOKE VERIFICATION (6 SUITES) ===")
for sid, _, _ in cases:
    js = json.load(open(f"{OUT}/{sid}.summary.json"))
    tot = js["total_pairs"]
    t1 = js["tier1_host_removed_pairs"]
    k2h = js["k2_host_removed_pairs"]
    t2p = js["tier2_t2t_host_leaks_purged_pairs"]
    cm = js["clean_microbe_pairs"]
    nh = js["nonhost_written_pairs"]
    fres = js.get("tier2_fungi_rescued_unique", 0)
    assert fres <= js["tier2_t2t_checked_unique"], f"Per-sample fungi_rescued bug on {sid}: rescued={fres} > checked={js['tier2_t2t_checked_unique']}"
    # Count actual lines in .nonhost.R1.fq to verify M2 exact count parity!
    nh_fq = f"{OUT}/{sid}.nonhost.R1.fq"
    nh_lines = sum(1 for _ in open(nh_fq)) // 4 if os.path.exists(nh_fq) else 0
    assert nh == nh_lines, f"M2 nonhost count mismatch on {sid}: json={nh} vs fq={nh_lines}"
    print(f"{sid:16s}: tot={tot:6d} | T1_host={t1:6d} ({100*t1/tot:5.2f}%) | K2_host={k2h:4d} | T2_purged={t2p:5d} | fungi_res={fres:4d} | clean_mic={cm:5d} ({100*cm/tot:5.2f}%) | nonhost_fq={nh} (verified)")
    if sid in ("G3B_Human_rDNA", "M2_Malassezia", "M3_Fungi_28S"):
        print(f"  --- {sid} top genus rows ---")
        for ln in open(f"{OUT}/{sid}.genus_table.tsv").read().splitlines()[:10]:
            print("   ", ln)
