#!/usr/bin/env python3
"""
Builds three taxonomically pure, self-audited rDNA reference sets for MicrobeAlignAccel v2.0:
  1. human_metazoa_rdna_shield.{fa,mmi}  (Tier-2B): STRICT Vertebrata / Craniata (Human/Mammal/Vertebrate)
     18S+28S rDNA ONLY (~10-15 MB, 0.05s load!).
     - Excludes ALL Fungi, ALL Plants/Archaeplastida, ALL Invertebrates/Arthropoda/Protists (which harbor
       endosymbiont/GenBank-mislabeled bacterial 16S/23S), ALL Bacteria, ALL Chloroplast/Mitochondria.
     - Cross-sanitized against Bacteria 16S+23S (purges any sequence with >=50bp @ >=80% bacterial match).
  2. fungi_rdna_protect.{fa,mmi}         (Tier-1 protect + Tier-2C competitive fungal rescue):
     - STRICT SILVA 138 SSU (18S) + SILVA 138.1 LSU (28S) Fungi sequences (10,391 seqs).
  3. bac_rdna_protect.fa                 (Tier-1 protect only):
     - SILVA 138.1 Bacteria LSU (23S) + SILVA 138 Bacteria SSU (16S) (440,850 seqs).
"""
import os
import sys
import subprocess

LSU_FA = "/data3/sunjs/INVADEseq/cperf_unified_20261209/ref/silva1381_lsu_nr99_dna.fa"
SSU_FA = "/out1/sunjs/DataBase/16S_refs_v8/silva138_nr99_seqs.fasta"
SSU_TX = "/out1/sunjs/DataBase/16S_refs_v8/silva138_nr99_taxonomy.tsv"
MM2    = "/data1/sunjs/anaconda3/envs/prism_env/bin/minimap2"
OUT_DIR = "/data3/sunjs/microbe_align_bench_20261218/db"

os.makedirs(OUT_DIR, exist_ok=True)

METAZOA_FA  = f"{OUT_DIR}/human_metazoa_rdna_shield.fa"
METAZOA_MMI = f"{OUT_DIR}/human_metazoa_rdna_shield.mmi"
FUNGI_FA    = f"{OUT_DIR}/fungi_rdna_protect.fa"
FUNGI_MMI   = f"{OUT_DIR}/fungi_rdna_protect.mmi"
BAC_FA      = f"{OUT_DIR}/bac_rdna_protect.fa"

FUNGI_PHYLA = {
    "p__Ascomycota", "p__Basidiomycota", "p__Mucoromycota", "p__Chytridiomycota",
    "p__Zoopagomycota", "p__Blastocladiomycota", "p__Cryptomycota", "p__Microsporidia",
    "p__Aphelidea", "p__Neocallimastigomycota", "p__LKM15"
}

BANNED_HOST_SUBSTRS = (
    "archaeplastida", "chloroplast", "plastid", "mitochondri", "cyanobacter",
    "fungi", "mycota", "ascomyc", "basidiomyc", "candida", "aspergill", "malassez",
    "saccharomyc", "bacteria", "archaea", "viridiplantae", "streptophyta", "chlorophyta",
    "embryophyta", "magnoliophyta", "rhodophyta", "alveolata", "stramenopiles", "rhizaria",
    "amoebozoa", "excavata", "arthropoda", "arachnida", "insecta", "platyhelminthes"
)

def stream_fasta(path):
    hdr = None
    chunks = []
    with open(path) as f:
        for ln in f:
            if ln.startswith(">"):
                if hdr is not None:
                    yield hdr, "".join(chunks)
                hdr = ln.strip()
                chunks = []
            else:
                s = ln.strip().upper().replace("U", "T")
                if s:
                    chunks.append(s)
    if hdr is not None:
        yield hdr, "".join(chunks)

# 1. Load SILVA 138 SSU taxonomy table
vert_ssu_ids = {}
fungi_ssu_ids = {}
bac_ssu_ids = set()

if os.path.exists(SSU_TX):
    with open(SSU_TX) as f:
        for ln in f:
            parts = ln.rstrip("\n").split("\t")
            if len(parts) < 2:
                continue
            sid, tax = parts[0].strip(), parts[1].strip()
            low = tax.lower()
            if "d__Bacteria" in tax:
                if "chloroplast" not in low and "mitochondria" not in low:
                    bac_ssu_ids.add(sid)
                continue
            if "d__Eukaryota" not in tax:
                continue
            toks = [x.strip() for x in tax.split(";")]
            ph = toks[1] if len(toks) > 1 else ""
            if ph in FUNGI_PHYLA:
                fungi_ssu_ids[sid] = tax
            elif ph == "p__Vertebrata":
                if not any(b in low for b in BANNED_HOST_SUBSTRS):
                    vert_ssu_ids[sid] = tax

n_vert_lsu = n_vert_ssu = 0
n_fun_lsu = n_fun_ssu = 0
n_bac_lsu = n_bac_ssu = 0

build_bac = not (os.path.exists(BAC_FA) and os.path.getsize(BAC_FA) > 500_000_000)
build_fun = not (os.path.exists(FUNGI_MMI) and os.path.getsize(FUNGI_MMI) > 50_000_000)

with open(METAZOA_FA, "w") as fm:
    ff = open(FUNGI_FA, "w") if build_fun else None
    fb = open(BAC_FA, "w") if build_bac else None
    try:
        # A. SILVA 138.1 LSU (28S / 23S) -> STRICT Vertebrata/Craniata for host shield
        if os.path.exists(LSU_FA):
            for hdr, seq in stream_fasta(LSU_FA):
                if len(seq) < 200:
                    continue
                low = hdr.lower()
                if (";Metazoa;" in hdr and (";Vertebrata;" in hdr or ";Craniata;" in hdr or ";Chordata;" in hdr)):
                    if not any(b in low for b in BANNED_HOST_SUBSTRS):
                        fm.write(f"{hdr}\n{seq}\n")
                        n_vert_lsu += 1
                elif ff and ";Fungi;" in hdr and "Eukaryota;" in hdr:
                    if "chloroplast" not in low and "mitochondri" not in low:
                        ff.write(f"{hdr}\n{seq}\n")
                        n_fun_lsu += 1
                elif fb and "Bacteria;" in hdr:
                    if "chloroplast" not in low and "mitochondri" not in low:
                        fb.write(f"{hdr}\n{seq}\n")
                        n_bac_lsu += 1

        # B. SILVA 138 SSU (18S / 16S)
        if os.path.exists(SSU_FA):
            for hdr, seq in stream_fasta(SSU_FA):
                if len(seq) < 200:
                    continue
                sid = hdr[1:].split()[0]
                if sid in vert_ssu_ids:
                    fm.write(f">{sid} {vert_ssu_ids[sid]}\n{seq}\n")
                    n_vert_ssu += 1
                elif ff and sid in fungi_ssu_ids:
                    ff.write(f">{sid} {fungi_ssu_ids[sid]}\n{seq}\n")
                    n_fun_ssu += 1
                elif fb and sid in bac_ssu_ids:
                    fb.write(f">{sid}\n{seq}\n")
                    n_bac_ssu += 1
    finally:
        if ff: ff.close()
        if fb: fb.close()

print(f"[build_rdna_shield] Vertebrata/Chordata rDNA shield: {n_vert_lsu} LSU + {n_vert_ssu} SSU = {n_vert_lsu + n_vert_ssu} seqs -> {METAZOA_FA}", flush=True)

# Strict self-audit
bad = 0
with open(METAZOA_FA) as f:
    for ln in f:
        if ln.startswith(">"):
            low = ln.lower()
            if any(b in low for b in BANNED_HOST_SUBSTRS):
                bad += 1
if bad > 0:
    raise RuntimeError(f"Self-audit FAILED: {bad} banned headers in {METAZOA_FA}")

# Cross-sanitize against Bacteria 16S+23S (catch ANY >=50bp @ >=80% bacterial mislabel!)
print("[build_rdna_shield] Cross-checking Vertebrata shield against Bacteria 16S/23S...", flush=True)
p = subprocess.Popen(
    [MM2, "-k", "15", "-w", "5", "-c", "--secondary=no", "-t", "12", BAC_FA, METAZOA_FA],
    stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True
)
bac_contam_ids = set()
for ln in p.stdout:
    c = ln.split("\t")
    if len(c) < 11:
        continue
    qname = c[0]
    nmatch = int(c[9])
    alen = int(c[10])
    if nmatch >= 50 and alen > 0 and (nmatch / alen) >= 0.80:
        bac_contam_ids.add(qname)
p.wait()
if p.returncode != 0:
    raise RuntimeError(f"minimap2 cross-check failed rc={p.returncode}")

if bac_contam_ids:
    clean_tmp = METAZOA_FA + ".clean"
    kept = 0
    with open(clean_tmp, "w") as out:
        for hdr, seq in stream_fasta(METAZOA_FA):
            qid = hdr[1:].split()[0]
            if qid in bac_contam_ids:
                continue
            out.write(f"{hdr}\n{seq}\n")
            kept += 1
    os.replace(clean_tmp, METAZOA_FA)
    print(f"[build_rdna_shield] Purged {len(bac_contam_ids)} bacterial-homologous seqs from Vertebrata shield; {kept} pure seqs remain.", flush=True)
else:
    print("[build_rdna_shield] 0 bacterial-homologous seqs in Vertebrata shield.", flush=True)

subprocess.run([MM2, "-k", "15", "-w", "5", "-t", "12", "-d", METAZOA_MMI, METAZOA_FA], check=True)
print(f"[build_rdna_shield] Built {METAZOA_MMI} ({os.path.getsize(METAZOA_MMI)/1e6:.1f} MB)", flush=True)
if build_fun:
    subprocess.run([MM2, "-k", "15", "-w", "5", "-t", "12", "-d", FUNGI_MMI, FUNGI_FA], check=True)
    print(f"[build_rdna_shield] Built {FUNGI_MMI} ({os.path.getsize(FUNGI_MMI)/1e6:.1f} MB)", flush=True)
