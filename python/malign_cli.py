#!/usr/bin/env python3
"""
Unified High-Level CLI for MicrobeAlignAccel (malign)
Zero-boilerplate wrapper with auto-detected sunjs RAM/T2T databases, safe thread auto-scaling,
16S+18S dual-library cell-barcode merging, and optional Sylph ANI cross-validation.
"""
import os, sys, csv, json, time, argparse, subprocess
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_BIN  = os.path.normpath(os.path.join(HERE, "..", "bin", "malign"))
DEFAULT_K2DB = "/dev/shm/kraken2_pluspf"
DEFAULT_HOST = "/data3/sunjs/microbe_align_bench_20261218/db/human_t2t_grch38_microbesafe.mhs"
def _bt2_exists(prefix):
    return os.path.exists(prefix + ".1.bt2") or os.path.exists(prefix + ".1.bt2l")

def _append_tier2_args(cmd, args):
    if args.no_tier2:
        cmd += ["--no-tier2"]
        return
    if args.t2t_bt2:
        if not _bt2_exists(args.t2t_bt2):
            sys.exit(f"ERROR: Tier-2A Bowtie2 index missing: {args.t2t_bt2}.1.bt2(l) (pass --no-tier2 to disable)")
        cmd += ["--t2t-bt2", args.t2t_bt2]
    if args.rdna_shield:
        if not os.path.exists(args.rdna_shield):
            sys.exit(f"ERROR: Tier-2B rDNA shield index missing: {args.rdna_shield} (pass --no-tier2 to disable)")
        cmd += ["--rdna-shield", args.rdna_shield]
    if args.fungi_rdna:
        if not os.path.exists(args.fungi_rdna):
            sys.exit(f"ERROR: Tier-2C fungal rDNA protect index missing: {args.fungi_rdna} (pass --no-tier2 to disable)")
        cmd += ["--fungi-rdna", args.fungi_rdna]

DEFAULT_T2T_BT2 = "/dev/shm/malign_t2t_bt2/T2T_CHM13" if _bt2_exists("/dev/shm/malign_t2t_bt2/T2T_CHM13") else "/out1/sunjs/DataBase/T2T_CHM13_bowtie2/T2T_CHM13"
DEFAULT_RDNA    = "/data3/sunjs/microbe_align_bench_20261218/db/human_metazoa_rdna_shield.mmi"
DEFAULT_FUNGI_RDNA = "/data3/sunjs/microbe_align_bench_20261218/db/fungi_rdna_protect.mmi"
DEFAULT_SYLPH_BIN = "/out1/sunjs/conda_envs/sylph_env/bin/sylph"
DEFAULT_SYLPH_DB  = "/out1/sunjs/pathseq-t2t/databases/sylph/gtdb-r226-c200-dbv1.syldb"

def auto_threads(requested):
    if requested > 0:
        return requested
    try:
        ncpu = os.cpu_count() or 16
        load1 = os.getloadavg()[0]
        avail = max(4, int(ncpu - load1 - 4))
        return min(32, avail)
    except Exception:
        return 16

def merge_umi_csvs(csv_paths, out_path):
    """Row-sum merge multiple barcode x genus CSV tables (e.g. 16S + 18S from same sample)."""
    cells = defaultdict(lambda: defaultdict(int))
    all_genera = set()
    for p in csv_paths:
        if not os.path.exists(p): continue
        with open(p) as f:
            rows = list(csv.reader(f))
        if len(rows) <= 1: continue
        genera = rows[0][1:]
        all_genera.update(genera)
        for row in rows[1:]:
            cb = row[0]
            for g, v in zip(genera, row[1:]):
                iv = int(float(v))
                if iv > 0:
                    cells[cb][g] += iv
    sorted_genera = sorted(all_genera, key=lambda g: -sum(c.get(g, 0) for c in cells.values()))
    with open(out_path, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["cell"] + sorted_genera)
        for cb in sorted(cells.keys()):
            w.writerow([cb] + [cells[cb].get(g, 0) for g in sorted_genera])

def cmd_invadeseq(args):
    os.makedirs(args.outdir, exist_ok=True)
    th = str(auto_threads(args.threads))
    bac_csvs, fun_csvs = [], []

    libs = []
    if args.r1_16s and args.r2_16s:
        libs.append(("16S", args.r1_16s, args.r2_16s, args.headcrop_16s))
    if args.r1_18s and args.r2_18s:
        libs.append(("18S", args.r1_18s, args.r2_18s, args.headcrop_18s))
    if not libs:
        sys.exit("ERROR: provide at least --r1-16s/--r2-16s or --r1-18s/--r2-18s")

    for tag, r1, r2, hc in libs:
        pref = os.path.join(args.outdir, f"{args.sample}_{tag}")
        cmd = [
            args.bin, "sc-fastq", "-1", r1, "-2", r2, "-w", args.whitelist,
            "-o", pref, "--sample-prefix", args.sample,
            "--k2db", args.k2db, "--host-sieve", args.host_sieve,
            "--cb-len", str(args.cb_len), "--umi-len", str(args.umi_len),
            "--bio-read", str(args.bio_read), "--headcrop", str(hc),
            "--min-len", str(args.min_len), "--confidence", str(args.confidence),
            "-t", th
        ]
        _append_tier2_args(cmd, args)
        env = os.environ.copy()
        env["OMP_WAIT_POLICY"] = "PASSIVE"
        subprocess.run(cmd, check=True, env=env)
        bac_csvs.append(f"{pref}_bac_UMI_table.csv")
        fun_csvs.append(f"{pref}_fungi_UMI_table.csv")

    merge_umi_csvs(bac_csvs, os.path.join(args.outdir, f"{args.sample}_bac_UMI_table.csv"))
    merge_umi_csvs(fun_csvs, os.path.join(args.outdir, f"{args.sample}_fungi_UMI_table.csv"))
    print(f"[malign_cli] Merged INVADEseq tables written to {args.outdir}/{args.sample}_{{bac,fungi}}_UMI_table.csv")

def cmd_meta(args):
    os.makedirs(os.path.dirname(os.path.abspath(args.out)) if args.out else ".", exist_ok=True)
    th = str(auto_threads(args.threads))
    cmd = [args.bin, "meta", "--k2db", args.k2db, "--host-sieve", args.host_sieve,
           "--confidence", str(args.confidence), "-t", th]
    if args.manifest:
        cmd += ["--manifest", args.manifest]
    else:
        cmd += ["-1", args.r1, "-2", args.r2, "-o", args.out, "--sample", args.sample]
    _append_tier2_args(cmd, args)
    if args.write_nonhost or args.with_sylph:
        cmd += ["--write-nonhost"]
    env = os.environ.copy()
    env["OMP_WAIT_POLICY"] = "PASSIVE"
    subprocess.run(cmd, check=True, env=env)

    # Optional Sylph ANI species confirmation on clean non-host FASTQs
    if args.with_sylph and not args.manifest and os.path.exists(DEFAULT_SYLPH_BIN) and os.path.exists(DEFAULT_SYLPH_DB):
        nh1 = args.out + ".nonhost.R1.fq"
        nh2 = args.out + ".nonhost.R2.fq"
        if os.path.exists(nh1) and os.path.getsize(nh1) > 0:
            sylph_out = args.out + ".sylph_ani.tsv"
            subprocess.run([
                DEFAULT_SYLPH_BIN, "profile", DEFAULT_SYLPH_DB, "-1", nh1, "-2", nh2,
                "-t", th, "-o", sylph_out
            ], check=True)
            print(f"[malign_cli] Sylph GTDB-r226 ANI profile written to {sylph_out}")

def main():
    ap = argparse.ArgumentParser(description="MicrobeAlignAccel unified CLI")
    sub = ap.add_subparsers(dest="cmd", required=True)

    p1 = sub.add_parser("invadeseq", help="End-to-end single-cell INVADEseq 16S+18S direct from raw FASTQs")
    p1.add_argument("--sample", required=True)
    p1.add_argument("--whitelist", required=True)
    p1.add_argument("--outdir", required=True)
    p1.add_argument("--r1-16s", default=""); p1.add_argument("--r2-16s", default="")
    p1.add_argument("--r1-18s", default=""); p1.add_argument("--r2-18s", default="")
    p1.add_argument("--cb-len", type=int, default=16); p1.add_argument("--umi-len", type=int, default=10)
    p1.add_argument("--bio-read", type=int, default=2)
    p1.add_argument("--headcrop-16s", type=int, default=20); p1.add_argument("--headcrop-18s", type=int, default=17)
    p1.add_argument("--min-len", type=int, default=60); p1.add_argument("--confidence", type=float, default=0.15)
    p1.add_argument("--bin", default=DEFAULT_BIN); p1.add_argument("--k2db", default=DEFAULT_K2DB)
    p1.add_argument("--host-sieve", default=DEFAULT_HOST); p1.add_argument("--t2t-bt2", default=DEFAULT_T2T_BT2)
    p1.add_argument("--rdna-shield", default=DEFAULT_RDNA); p1.add_argument("--fungi-rdna", default=DEFAULT_FUNGI_RDNA)
    p1.add_argument("--no-tier2", action="store_true"); p1.add_argument("-t", "--threads", type=int, default=0)
    p1.set_defaults(func=cmd_invadeseq)

    p2 = sub.add_parser("meta", help="Shotgun metagenomics dehost + classify + HLL + T2T Tier-2 (+ optional Sylph)")
    p2.add_argument("-1", "--r1", default=""); p2.add_argument("-2", "--r2", default="")
    p2.add_argument("-o", "--out", default=""); p2.add_argument("--sample", default="sample")
    p2.add_argument("--manifest", default="")
    p2.add_argument("--confidence", type=float, default=0.05)
    p2.add_argument("--write-nonhost", action="store_true")
    p2.add_argument("--with-sylph", action="store_true")
    p2.add_argument("--bin", default=DEFAULT_BIN); p2.add_argument("--k2db", default=DEFAULT_K2DB)
    p2.add_argument("--host-sieve", default=DEFAULT_HOST); p2.add_argument("--t2t-bt2", default=DEFAULT_T2T_BT2)
    p2.add_argument("--rdna-shield", default=DEFAULT_RDNA); p2.add_argument("--fungi-rdna", default=DEFAULT_FUNGI_RDNA)
    p2.add_argument("--no-tier2", action="store_true"); p2.add_argument("-t", "--threads", type=int, default=0)
    p2.set_defaults(func=cmd_meta)

    args = ap.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()
