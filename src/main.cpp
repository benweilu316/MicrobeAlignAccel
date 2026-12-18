#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cerrno>
#include <ctime>
#include <string>
#include <vector>
#include <iostream>
#include <fstream>
#include <sstream>
#include <omp.h>
#include "fast_io.hpp"
#include "qc_trim.hpp"
#include "host_sieve.hpp"
#include "kraken2_fast.hpp"
#include "tier2_verify.hpp"
#include "sc_pipeline.hpp"
#include "meta_pipeline.hpp"

using namespace malign;

static void print_usage() {
    std::fprintf(stderr,
        "malign v2.0 - Ultra-Fast Quality-First Microbial Alignment, Host Depletion & Single-Cell Engine\n"
        "Usage:\n"
        "  malign build-host  --refs <fa1[,fa2,...]> -o <out.mhs> [--mask-k2db <k2db>] [--extra-protect-fasta <fa1[,fa2,...]>] [--protect-log2-blocks 26] [--log2-blocks 25] [-t 16]\n"
        "  malign meta        -1 <R1.fq.gz> -2 <R2.fq.gz> -o <prefix> [--host-sieve <host.mhs>] [--k2db <k2db>] [--t2t-bt2 <idx>] [--rdna-shield <mmi>] [--fungi-rdna <mmi>] [--manifest <tsv>] [-t 16]\n"
        "  malign sc-fastq    -1 <R1.fq.gz> -2 <R2.fq.gz> -w <barcodes.tsv.gz> -o <prefix> --k2db <k2db> [--host-sieve <host.mhs>] [--t2t-bt2 <idx>] [--rdna-shield <mmi>] [--fungi-rdna <mmi>] [--headcrop 20] [-t 16]\n"
        "  malign sc-bam      --bam <possorted.bam> -w <barcodes.tsv.gz> -o <prefix> --k2db <k2db> [--host-sieve <host.mhs>] [--t2t-bt2 <idx>] [--rdna-shield <mmi>] [--fungi-rdna <mmi>] [-t 16]\n"
        "  malign verify-k2   --k2db <k2db> --input <reads.fa/fq> -o <out.tsv> [--confidence 0.0] [--min-hit-groups 2] [-t 16]\n"
    );
}

static bool require_val(int i, int argc, const std::string& flag) {
    if (i + 1 >= argc) {
        std::fprintf(stderr, "[ERROR] Missing value for option: %s\n", flag.c_str());
        return false;
    }
    return true;
}

static bool parse_int_strict(const char* s, const std::string& flag, int& out) {
    if (!s || *s == '\0') { std::fprintf(stderr, "[ERROR] Empty integer for %s\n", flag.c_str()); return false; }
    errno = 0;
    char* end = nullptr;
    long long v = std::strtoll(s, &end, 10);
    if (errno == ERANGE || end == s || *end != '\0' || v < INT32_MIN || v > INT32_MAX) {
        std::fprintf(stderr, "[ERROR] Invalid integer for %s: '%s'\n", flag.c_str(), s);
        return false;
    }
    out = static_cast<int>(v);
    return true;
}

static bool parse_u64_strict(const char* s, const std::string& flag, uint64_t& out) {
    if (!s || *s == '\0' || *s == '-') { std::fprintf(stderr, "[ERROR] Invalid unsigned integer for %s: '%s'\n", flag.c_str(), s ? s : ""); return false; }
    errno = 0;
    char* end = nullptr;
    unsigned long long v = std::strtoull(s, &end, 10);
    if (errno == ERANGE || end == s || *end != '\0') {
        std::fprintf(stderr, "[ERROR] Invalid unsigned integer for %s: '%s'\n", flag.c_str(), s);
        return false;
    }
    out = static_cast<uint64_t>(v);
    return true;
}

static bool parse_double_strict(const char* s, const std::string& flag, double& out) {
    if (!s || *s == '\0') { std::fprintf(stderr, "[ERROR] Empty float for %s\n", flag.c_str()); return false; }
    errno = 0;
    char* end = nullptr;
    double v = std::strtod(s, &end);
    if (errno == ERANGE || end == s || *end != '\0' || !std::isfinite(v)) {
        std::fprintf(stderr, "[ERROR] Invalid finite float for %s: '%s'\n", flag.c_str(), s);
        return false;
    }
    out = v;
    return true;
}

static void split_csv_arg(const char* val, std::vector<std::string>& out) {
    std::stringstream ss(val);
    std::string item;
    while (std::getline(ss, item, ',')) {
        if (!item.empty()) out.push_back(item);
    }
}

// Build Microbe-Safe Single-Cache-Line AVX-512 Blocked Bloom Host Sieve (.mhs)
// Protects BOTH Kraken2 non-host 31-mers AND all 31-mers from --extra-protect-fasta (e.g., Fungi WGS + Fungi/Bac rDNA)!
static int cmd_build_host(int argc, char** argv) {
    std::vector<std::string> refs;
    std::vector<std::string> extra_protect_refs;
    std::string out_path;
    std::string mask_k2db_path;
    int threads = 16;
    uint64_t k = 31, w = 11, log2_blocks = 25, protect_log2_blocks = 26;

    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--refs" || a == "-r") { if (!require_val(i, argc, a)) return 1; split_csv_arg(argv[++i], refs); }
        else if (a == "--extra-protect-fasta") { if (!require_val(i, argc, a)) return 1; split_csv_arg(argv[++i], extra_protect_refs); }
        else if (a == "--protect-log2-blocks") { if (!require_val(i, argc, a) || !parse_u64_strict(argv[++i], a, protect_log2_blocks)) return 1; }
        else if (a == "-o" || a == "--out") { if (!require_val(i, argc, a)) return 1; out_path = argv[++i]; }
        else if (a == "--mask-k2db") { if (!require_val(i, argc, a)) return 1; mask_k2db_path = argv[++i]; }
        else if (a == "--log2-blocks") { if (!require_val(i, argc, a) || !parse_u64_strict(argv[++i], a, log2_blocks)) return 1; }
        else if (a == "-k") { if (!require_val(i, argc, a) || !parse_u64_strict(argv[++i], a, k)) return 1; }
        else if (a == "-w") { if (!require_val(i, argc, a) || !parse_u64_strict(argv[++i], a, w)) return 1; }
        else if (a == "-t" || a == "--threads") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, threads)) return 1; }
        else { std::fprintf(stderr, "[ERROR] Unknown argument for build-host: %s\n", a.c_str()); return 1; }
    }
    if (refs.empty() || out_path.empty()) { print_usage(); return 1; }
    if (threads < 1 || k < 15 || k > 31 || w < 1 || w > 31 ||
        log2_blocks < 10 || log2_blocks > 30 || protect_log2_blocks < 10 || protect_log2_blocks > 30) {
        std::fprintf(stderr, "[ERROR] Invalid build-host numeric parameter (threads>=1, 15<=k<=31, 1<=w<=31, 10<=log2-blocks<=30)\n");
        return 1;
    }

    struct timespec t0{}, t1{};
    clock_gettime(CLOCK_MONOTONIC, &t0);
    omp_set_num_threads(threads);

    Kraken2FastDB k2db;
    bool do_mask = false;
    if (!mask_k2db_path.empty()) {
        std::fprintf(stderr, "[build-host] Opening Kraken2 DB for Microbe-Safe Masking: %s\n", mask_k2db_path.c_str());
        k2db.open(mask_k2db_path);
        do_mask = true;
    }

    // Optional build-time AVX-512 Protect-Bloom holding ALL canonical k-mers of Fungi WGS / Fungi rDNA / Bac rDNA
    HostSieve protect_bloom;
    bool use_protect = false;
    if (!extra_protect_refs.empty()) {
        protect_bloom.create_empty(k, 1, protect_log2_blocks);
        use_protect = true;
        std::fprintf(stderr, "[build-host] Building %.2f GiB temporary Protect-Bloom from %zu FASTA(s)...\n",
                     (protect_bloom.header().num_blocks * 64.0) / (1024.0 * 1024.0 * 1024.0), extra_protect_refs.size());
        const int K = static_cast<int>(k);
        const uint64_t KMASK = (1ULL << (2 * K)) - 1ULL;
        const int rshift = 2 * (K - 1);
        uint64_t prot_kmers = 0;

        auto insert_protect_batch = [&](std::vector<std::string>& contigs) {
            if (contigs.empty()) return;
            struct Slice { const std::string* s; size_t beg; size_t len; };
            std::vector<Slice> slices;
            constexpr size_t SLICE_LEN = 1024 * 1024;
            for (const auto& c : contigs) {
                for (size_t pos = 0; pos < c.size(); pos += SLICE_LEN) {
                    size_t len = std::min(SLICE_LEN + static_cast<size_t>(k), c.size() - pos);
                    if (len >= k) slices.push_back({&c, pos, len});
                }
            }
            #pragma omp parallel reduction(+:prot_kmers)
            {
                std::vector<uint64_t> hbuf;
                hbuf.reserve(4096);
                auto flush_p = [&]() {
                    constexpr size_t PF = 24;
                    for (size_t i = 0; i < hbuf.size(); ++i) {
                        if (i + PF < hbuf.size()) protect_bloom.prefetch_hash(hbuf[i + PF]);
                        protect_bloom.insert_hash_atomic(hbuf[i]);
                    }
                    prot_kmers += hbuf.size();
                    hbuf.clear();
                };
                #pragma omp for schedule(dynamic, 1)
                for (size_t si = 0; si < slices.size(); ++si) {
                    const char* seq = slices[si].s->data() + slices[si].beg;
                    const size_t len = slices[si].len;
                    uint64_t fwd = 0, rev = 0;
                    int valid = 0;
                    for (size_t i = 0; i < len; ++i) {
                        uint8_t b = BASE2BIT[static_cast<uint8_t>(seq[i])];
                        if (b < 4) {
                            fwd = ((fwd << 2) | b) & KMASK;
                            rev = (rev >> 2) | (static_cast<uint64_t>(b ^ 3u) << rshift);
                            valid++;
                            if (valid >= K) {
                                uint64_t can = (fwd < rev) ? fwd : rev;
                                hbuf.push_back(splitmix64(can));
                                if (hbuf.size() >= 4096) flush_p();
                            }
                        } else {
                            valid = 0; fwd = 0; rev = 0;
                        }
                    }
                    flush_p();
                }
            }
            contigs.clear();
        };

        for (const auto& ppath : extra_protect_refs) {
            std::fprintf(stderr, "[build-host]   Protect-FASTA: %s\n", ppath.c_str());
            FastLineReader rd(ppath);
            std::string line, cur;
            std::vector<std::string> batch_contigs;
            size_t batch_bp = 0;
            while (rd.getline(line)) {
                if (line.empty()) continue;
                if (line[0] == '>') {
                    if (!cur.empty()) {
                        batch_bp += cur.size();
                        batch_contigs.push_back(std::move(cur));
                        cur.clear();
                        if (batch_bp >= 256ULL * 1024 * 1024) {
                            insert_protect_batch(batch_contigs);
                            batch_bp = 0;
                        }
                    }
                } else {
                    cur.append(line);
                }
            }
            if (!cur.empty()) batch_contigs.push_back(std::move(cur));
            insert_protect_batch(batch_contigs);
        }
        std::fprintf(stderr, "[build-host] Protect-Bloom ready (%llu k-mers indexed).\n", (unsigned long long)prot_kmers);
    }

    HostSieve sieve;
    sieve.create_empty(k, w, log2_blocks);
    std::fprintf(stderr, "[build-host] Allocated %.2f GiB AVX-512 Blocked Bloom (blocks=%llu, k=%llu, w=%llu, threads=%d)\n",
                 (sieve.header().num_blocks * 64.0) / (1024.0 * 1024.0 * 1024.0),
                 (unsigned long long)sieve.header().num_blocks, (unsigned long long)k, (unsigned long long)w, threads);

    uint64_t total_inserted = 0;
    uint64_t total_masked = 0;
    uint64_t total_bp = 0;

    auto process_contigs = [&](std::vector<std::string>& contigs) {
        if (contigs.empty()) return;
        struct Slice { const std::string* s; size_t beg; size_t len; };
        std::vector<Slice> slices;
        constexpr size_t SLICE_LEN = 2 * 1024 * 1024;
        const size_t ovl = static_cast<size_t>(k + w);
        for (const auto& c : contigs) {
            total_bp += c.size();
            for (size_t pos = 0; pos < c.size(); pos += SLICE_LEN) {
                size_t len = std::min(SLICE_LEN + ovl, c.size() - pos);
                if (len >= k + w - 1) slices.push_back({&c, pos, len});
            }
        }

        const int K = static_cast<int>(k);
        const int W = static_cast<int>(w);
        const uint64_t KMASK = (1ULL << (2 * K)) - 1ULL;
        const uint64_t TOGGLE = sieve.header().toggle_mask;
        const int rshift = 2 * (K - 1);

        #pragma omp parallel reduction(+:total_inserted, total_masked)
        {
            struct CandMin { uint64_t fwd; uint64_t rev; uint64_t hash; };
            std::vector<CandMin> cands;
            cands.reserve(4096);
            std::vector<uint64_t> slots;
            std::vector<uint32_t> cks;
            std::vector<uint8_t> prot_hit;
            slots.reserve(4096);
            cks.reserve(4096);
            prot_hit.reserve(4096);

            auto flush_cands = [&]() {
                if (cands.empty()) return;
                prot_hit.assign(cands.size(), 0);
                if (use_protect) {
                    constexpr size_t PF = 24;
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (i + PF < cands.size()) protect_bloom.prefetch_hash(cands[i + PF].hash);
                        if (protect_bloom.query_hash(cands[i].hash)) prot_hit[i] = 1;
                    }
                }

                if (!do_mask) {
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (prot_hit[i]) { total_masked++; continue; }
                        sieve.insert_hash_atomic(cands[i].hash);
                        total_inserted++;
                    }
                } else {
                    const uint64_t smask = k2db.opts().spaced_seed_mask;
                    const uint64_t cap = k2db.capacity();
                    const uint32_t kshift = k2db.key_shift(); // fixes M5: dynamic key_shift for any DB!
                    slots.resize(cands.size());
                    cks.resize(cands.size());
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (prot_hit[i]) continue;
                        uint64_t f1 = cands[i].fwd & smask;
                        uint64_t r1 = cands[i].rev & smask;
                        uint64_t key = (f1 < r1) ? f1 : r1;
                        uint64_t hc = Kraken2FastDB::fmix64(key);
                        slots[i] = hc % cap;
                        cks[i] = static_cast<uint32_t>(hc >> kshift);
                    }
                    constexpr size_t PF = 24;
                    for (size_t i = 0; i < cands.size(); ++i) {
                        if (prot_hit[i]) { total_masked++; continue; }
                        if (i + PF < cands.size() && !prot_hit[i + PF]) {
                            k2db.prefetch_slot(slots[i + PF]);
                        }
                        uint32_t tid = k2db.probe_slot(slots[i], cks[i]);
                        if (tid != 0 && !k2db.is_human_or_chordata_host(tid)) {
                            total_masked++;
                        } else {
                            sieve.insert_hash_atomic(cands[i].hash);
                            total_inserted++;
                        }
                    }
                }
                cands.clear();
            };

            #pragma omp for schedule(dynamic, 1)
            for (size_t si = 0; si < slices.size(); ++si) {
                const char* seq = slices[si].s->data() + slices[si].beg;
                const size_t len = slices[si].len;
                struct Entry { uint64_t score; uint64_t hash; uint64_t fwd; uint64_t rev; int pos; };
                Entry dq[32];
                int head = 0, tail = 0;
                uint64_t fwd = 0, rev = 0;
                int valid = 0, kpos = 0;
                uint64_t last_h = UINT64_MAX;

                for (size_t i = 0; i < len; ++i) {
                    uint8_t b = BASE2BIT[static_cast<uint8_t>(seq[i])];
                    if (b < 4) {
                        fwd = ((fwd << 2) | b) & KMASK;
                        rev = (rev >> 2) | (static_cast<uint64_t>(b ^ 3u) << rshift);
                        valid++;
                        if (valid >= K) {
                            uint64_t can = (fwd < rev) ? fwd : rev;
                            uint64_t h = splitmix64(can);
                            uint64_t sc = h ^ TOGGLE;
                            while (tail > head && dq[(tail - 1) & 31].score >= sc) tail--;
                            dq[tail & 31] = {sc, h, fwd, rev, kpos};
                            tail++;
                            if (dq[head & 31].pos <= kpos - W) head++;
                            if (kpos >= W - 1) {
                                const auto& best = dq[head & 31];
                                if (best.hash != last_h) {
                                    cands.push_back({best.fwd, best.rev, best.hash});
                                    last_h = best.hash;
                                    if (cands.size() >= 4096) flush_cands();
                                }
                            }
                            kpos++;
                        }
                    } else {
                        valid = 0; fwd = 0; rev = 0; head = 0; tail = 0; kpos = 0; last_h = UINT64_MAX;
                    }
                }
                flush_cands();
            }
        }
        contigs.clear();
    };

    for (const auto& rpath : refs) {
        std::fprintf(stderr, "[build-host] Streaming FASTA: %s\n", rpath.c_str());
        FastLineReader rd(rpath);
        std::string line, cur;
        std::vector<std::string> batch_contigs;
        size_t batch_bp = 0;
        while (rd.getline(line)) {
            if (line.empty()) continue;
            if (line[0] == '>') {
                if (!cur.empty()) {
                    batch_bp += cur.size();
                    batch_contigs.push_back(std::move(cur));
                    cur.clear();
                    if (batch_bp >= 512ULL * 1024 * 1024) {
                        process_contigs(batch_contigs);
                        batch_bp = 0;
                    }
                }
            } else {
                cur.append(line);
            }
        }
        if (!cur.empty()) batch_contigs.push_back(std::move(cur));
        process_contigs(batch_contigs);
    }

    sieve.header_mut().inserted_keys = total_inserted;
    sieve.header_mut().masked_microbe = total_masked;
    std::fprintf(stderr, "[build-host] Saving index to %s ...\n", out_path.c_str());
    sieve.save(out_path);

    clock_gettime(CLOCK_MONOTONIC, &t1);
    double elapsed = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    std::fprintf(stderr, "[build-host] DONE in %.2fs | bp=%.2f Gbp | inserted=%llu | microbe_safe_masked=%llu (%.3f%% protected)\n",
                 elapsed, total_bp / 1e9, (unsigned long long)total_inserted, (unsigned long long)total_masked,
                 (total_inserted + total_masked) > 0 ? 100.0 * total_masked / (total_inserted + total_masked) : 0.0);
    return 0;
}

static int cmd_verify_k2(int argc, char** argv) {
    std::string k2_path, in_path, out_path;
    double conf = 0.0;
    int min_hg = 2;
    int threads = 16;
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--k2db") { if (!require_val(i, argc, a)) return 1; k2_path = argv[++i]; }
        else if (a == "--input" || a == "-i") { if (!require_val(i, argc, a)) return 1; in_path = argv[++i]; }
        else if (a == "-o" || a == "--out") { if (!require_val(i, argc, a)) return 1; out_path = argv[++i]; }
        else if (a == "--confidence") { if (!require_val(i, argc, a) || !parse_double_strict(argv[++i], a, conf)) return 1; }
        else if (a == "--min-hit-groups") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, min_hg)) return 1; }
        else if (a == "-t" || a == "--threads") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, threads)) return 1; }
        else { std::fprintf(stderr, "[ERROR] Unknown argument for verify-k2: %s\n", a.c_str()); return 1; }
    }
    if (k2_path.empty() || in_path.empty() || out_path.empty()) { print_usage(); return 1; }
    if (threads < 1 || !std::isfinite(conf) || conf < 0.0 || conf > 1.0 || min_hg < 0) {
        std::fprintf(stderr, "[ERROR] Invalid verify-k2 numeric parameter\n");
        return 1;
    }

    struct timespec t0{}, t1{};
    clock_gettime(CLOCK_MONOTONIC, &t0);
    omp_set_num_threads(threads);

    Kraken2FastDB db;
    db.open(k2_path);
    FastLineReader rd(in_path);
    std::vector<FastqRecord> batch;
    FILE* out = std::fopen(out_path.c_str(), "w");
    if (!out) throw std::runtime_error("Cannot open " + out_path);

    uint64_t total = 0, classified = 0;
    while (read_fastq_batch(rd, batch, 65536) > 0) {
        size_t n = batch.size();
        total += n;
        std::vector<uint64_t> ext_tids(n, 0);

        #pragma omp parallel
        {
            std::vector<Kraken2FastDB::MinimizerJob> jobs;
            std::vector<uint32_t> totals;
            std::vector<std::pair<uint32_t, uint32_t>> hits;
            jobs.reserve(4096);
            constexpr size_t CHUNK = 128;

            #pragma omp for schedule(dynamic, 4)
            for (size_t base = 0; base < n; base += CHUNK) {
                size_t end = std::min(base + CHUNK, n);
                size_t m = end - base;
                jobs.clear();
                totals.resize(m);
                for (size_t j = 0; j < m; ++j) {
                    totals[j] = db.extract_k2_jobs(batch[base + j].seq.data(), batch[base + j].seq.size(), static_cast<uint32_t>(j), jobs);
                }
                db.execute_jobs_prefetched(jobs);
                size_t ji = 0;
                for (size_t j = 0; j < m; ++j) {
                    hits.clear();
                    while (ji < jobs.size() && jobs[ji].read_idx == j) {
                        if (jobs[ji].result_tid != 0) hits.push_back({jobs[ji].result_tid, jobs[ji].weight});
                        ji++;
                    }
                    Kraken2FastDB::ReadClassResult res;
                    db.resolve_read_hits(hits, totals[j], conf, min_hg, res);
                    ext_tids[base + j] = (res.taxid != 0) ? db.ext_id(res.taxid) : 0;
                }
            }
        }
        for (size_t i = 0; i < n; ++i) {
            if (ext_tids[i] != 0) classified++;
            std::fprintf(out, "%c\t%s\t%llu\t%zu\n",
                         ext_tids[i] ? 'C' : 'U', batch[i].id.c_str(),
                         (unsigned long long)ext_tids[i], batch[i].seq.size());
        }
    }
    std::fclose(out);
    clock_gettime(CLOCK_MONOTONIC, &t1);
    double sec = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    std::fprintf(stderr, "[verify-k2] DONE in %.3fs | reads=%llu (classified=%llu) | %.0f reads/s\n",
                 sec, (unsigned long long)total, (unsigned long long)classified, sec > 0 ? total / sec : 0.0);
    return 0;
}

static int cmd_sc(int argc, char** argv, bool bam_mode) {
    SCConfig cfg;
    std::string k2_path, host_path;
    cfg.qc.min_len = 60;
    cfg.qc.trim_amplicon_primers = true; // ON in single-cell INVADEseq 16S/18S mode
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-1") { if (!require_val(i, argc, a)) return 1; cfg.r1_path = argv[++i]; }
        else if (a == "-2") { if (!require_val(i, argc, a)) return 1; cfg.r2_path = argv[++i]; }
        else if (a == "--bam") { if (!require_val(i, argc, a)) return 1; cfg.bam_path = argv[++i]; }
        else if (a == "-w" || a == "--whitelist") { if (!require_val(i, argc, a)) return 1; cfg.whitelist_path = argv[++i]; }
        else if (a == "-o" || a == "--out") { if (!require_val(i, argc, a)) return 1; cfg.out_prefix = argv[++i]; }
        else if (a == "--sample-prefix") { if (!require_val(i, argc, a)) return 1; cfg.sample_prefix = argv[++i]; }
        else if (a == "--k2db") { if (!require_val(i, argc, a)) return 1; k2_path = argv[++i]; }
        else if (a == "--host-sieve") { if (!require_val(i, argc, a)) return 1; host_path = argv[++i]; }
        else if (a == "--t2t-bt2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.t2t_bt2 = argv[++i]; }
        else if (a == "--t2t-mmi") { if (!require_val(i, argc, a)) return 1; cfg.tier2.t2t_mmi = argv[++i]; }
        else if (a == "--rdna-shield") { if (!require_val(i, argc, a)) return 1; cfg.tier2.rdna_mmi = argv[++i]; }
        else if (a == "--fungi-rdna") { if (!require_val(i, argc, a)) return 1; cfg.tier2.fungi_rdna_mmi = argv[++i]; }
        else if (a == "--minimap2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.minimap2_bin = argv[++i]; }
        else if (a == "--bowtie2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.bowtie2_bin = argv[++i]; }
        else if (a == "--no-tier2") cfg.enable_tier2 = false;
        else if (a == "--cb-len") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.cb_len)) return 1; }
        else if (a == "--umi-len") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.umi_len)) return 1; }
        else if (a == "--bio-read") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.bio_read)) return 1; }
        else if (a == "--headcrop") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.qc.headcrop)) return 1; }
        else if (a == "--min-len") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.qc.min_len)) return 1; }
        else if (a == "--min-qual") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.qc.min_qual)) return 1; }
        else if (a == "--no-adapter-trim") cfg.qc.trim_adapters = false;
        else if (a == "--no-dust") cfg.qc.dust_filter = false;
        else if (a == "--confidence") { if (!require_val(i, argc, a) || !parse_double_strict(argv[++i], a, cfg.k2_confidence)) return 1; }
        else if (a == "--min-hit-groups") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.k2_min_hit_groups)) return 1; }
        else if (a == "--host-min-hits") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.tier1_host_min_hits)) return 1; }
        else if (a == "-t" || a == "--threads") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.threads)) return 1; cfg.tier2.threads = cfg.threads; }
        else { std::fprintf(stderr, "[ERROR] Unknown argument for %s: %s\n", bam_mode ? "sc-bam" : "sc-fastq", a.c_str()); return 1; }
    }
    if (k2_path.empty() || cfg.whitelist_path.empty() || cfg.out_prefix.empty()) { print_usage(); return 1; }
    if (!bam_mode && (cfg.r1_path.empty() || cfg.r2_path.empty())) { print_usage(); return 1; }
    if (bam_mode && cfg.bam_path.empty()) { print_usage(); return 1; }
    if (cfg.threads < 1 || cfg.qc.headcrop < 0 || cfg.qc.min_len < 1 || cfg.qc.min_qual < 0 ||
        cfg.k2_min_hit_groups < 0 || cfg.tier1_host_min_hits < 1 ||
        cfg.cb_len < 1 || cfg.cb_len > 32 || cfg.umi_len < 1 || cfg.umi_len > 32 ||
        (cfg.bio_read != 1 && cfg.bio_read != 2) ||
        !std::isfinite(cfg.k2_confidence) || cfg.k2_confidence < 0.0 || cfg.k2_confidence > 1.0) {
        std::fprintf(stderr, "[ERROR] Invalid single-cell numeric parameter\n");
        return 1;
    }

    Kraken2FastDB k2db;
    k2db.open(k2_path);
    HostSieve sieve;
    if (!host_path.empty()) sieve.open_mmap(host_path);
    run_single_cell_pipeline(cfg, host_path.empty() ? nullptr : &sieve, k2db);
    return 0;
}

static int cmd_meta(int argc, char** argv) {
    MetaConfig cfg;
    std::string r1, r2, out_prefix, sample_id = "sample", manifest_path;
    std::string k2_path, host_path;
    cfg.qc.min_len = 50;
    cfg.qc.trim_amplicon_primers = false; // OFF in shotgun metagenomics (fixes m3!)
    for (int i = 2; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "-1") { if (!require_val(i, argc, a)) return 1; r1 = argv[++i]; }
        else if (a == "-2") { if (!require_val(i, argc, a)) return 1; r2 = argv[++i]; }
        else if (a == "-o" || a == "--out") { if (!require_val(i, argc, a)) return 1; out_prefix = argv[++i]; }
        else if (a == "--sample") { if (!require_val(i, argc, a)) return 1; sample_id = argv[++i]; }
        else if (a == "--manifest") { if (!require_val(i, argc, a)) return 1; manifest_path = argv[++i]; }
        else if (a == "--k2db") { if (!require_val(i, argc, a)) return 1; k2_path = argv[++i]; }
        else if (a == "--host-sieve") { if (!require_val(i, argc, a)) return 1; host_path = argv[++i]; }
        else if (a == "--t2t-bt2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.t2t_bt2 = argv[++i]; }
        else if (a == "--t2t-mmi") { if (!require_val(i, argc, a)) return 1; cfg.tier2.t2t_mmi = argv[++i]; }
        else if (a == "--rdna-shield") { if (!require_val(i, argc, a)) return 1; cfg.tier2.rdna_mmi = argv[++i]; }
        else if (a == "--fungi-rdna") { if (!require_val(i, argc, a)) return 1; cfg.tier2.fungi_rdna_mmi = argv[++i]; }
        else if (a == "--minimap2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.minimap2_bin = argv[++i]; }
        else if (a == "--bowtie2") { if (!require_val(i, argc, a)) return 1; cfg.tier2.bowtie2_bin = argv[++i]; }
        else if (a == "--no-tier2") cfg.enable_tier2 = false;
        else if (a == "--tier2-max-unique") { uint64_t u = 0; if (!require_val(i, argc, a) || !parse_u64_strict(argv[++i], a, u)) return 1; cfg.tier2_max_unique = static_cast<size_t>(u); }
        else if (a == "--write-nonhost") cfg.write_nonhost_fq = true;
        else if (a == "--min-len") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.qc.min_len)) return 1; }
        else if (a == "--min-qual") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.qc.min_qual)) return 1; }
        else if (a == "--no-adapter-trim") cfg.qc.trim_adapters = false;
        else if (a == "--no-dust") cfg.qc.dust_filter = false;
        else if (a == "--confidence") { if (!require_val(i, argc, a) || !parse_double_strict(argv[++i], a, cfg.k2_confidence)) return 1; }
        else if (a == "--min-hit-groups") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.k2_min_hit_groups)) return 1; }
        else if (a == "--host-min-hits") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.tier1_host_min_hits)) return 1; }
        else if (a == "--host-pair-hits") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.tier1_pair_min_hits)) return 1; }
        else if (a == "-t" || a == "--threads") { if (!require_val(i, argc, a) || !parse_int_strict(argv[++i], a, cfg.threads)) return 1; cfg.tier2.threads = cfg.threads; }
        else { std::fprintf(stderr, "[ERROR] Unknown argument for meta: %s\n", a.c_str()); return 1; }
    }

    if (cfg.threads < 1 || cfg.qc.min_len < 1 || cfg.qc.min_qual < 0 || cfg.k2_min_hit_groups < 0 ||
        cfg.tier1_host_min_hits < 1 || cfg.tier1_pair_min_hits < 1 || cfg.tier2_max_unique < 1 ||
        !std::isfinite(cfg.k2_confidence) || cfg.k2_confidence < 0.0 || cfg.k2_confidence > 1.0) {
        std::fprintf(stderr, "[ERROR] Invalid meta numeric parameter\n");
        return 1;
    }
    std::vector<MetaSampleSpec> samples;
    if (!manifest_path.empty()) {
        std::ifstream fin(manifest_path);
        if (!fin) throw std::runtime_error("Cannot open manifest: " + manifest_path);
        std::string line;
        size_t lineno = 0;
        while (std::getline(fin, line)) {
            lineno++;
            if (!line.empty() && line.back() == '\r') line.pop_back();
            if (line.empty() || line[0] == '#') continue;
            std::vector<std::string> cols;
            size_t pos = 0;
            while (true) {
                size_t tab = line.find('\t', pos);
                if (tab == std::string::npos) {
                    cols.push_back(line.substr(pos));
                    break;
                }
                cols.push_back(line.substr(pos, tab - pos));
                pos = tab + 1;
            }
            if (cols.size() != 4 || cols[0].empty() || cols[1].empty() || cols[2].empty() || cols[3].empty()) {
                std::fprintf(stderr, "[ERROR] Malformed manifest %s line %zu (expected 4 non-empty tab columns: sample_id, r1, r2, out_prefix)\n",
                             manifest_path.c_str(), lineno);
                return 1;
            }
            if (cols[0] == "sample_id" && cols[1] == "r1") continue;
            samples.push_back({std::move(cols[0]), std::move(cols[1]), std::move(cols[2]), std::move(cols[3])});
        }
        if (samples.empty()) {
            std::fprintf(stderr, "[ERROR] Manifest contains 0 valid sample rows: %s\n", manifest_path.c_str());
            return 1;
        }
    } else {
        if (r1.empty() || r2.empty() || out_prefix.empty()) { print_usage(); return 1; }
        samples.push_back({sample_id, r1, r2, out_prefix});
    }

    HostSieve sieve;
    if (!host_path.empty()) sieve.open_mmap(host_path);
    Kraken2FastDB k2db;
    if (!k2_path.empty()) k2db.open(k2_path);

    run_meta_batch(samples, cfg, host_path.empty() ? nullptr : &sieve, k2_path.empty() ? nullptr : &k2db);
    return 0;
}

int main(int argc, char** argv) {
    try {
        if (argc < 2) { print_usage(); return 1; }
        std::string cmd = argv[1];
        if (cmd == "build-host")     return cmd_build_host(argc, argv);
        else if (cmd == "verify-k2") return cmd_verify_k2(argc, argv);
        else if (cmd == "sc-fastq")  return cmd_sc(argc, argv, false);
        else if (cmd == "sc-bam")    return cmd_sc(argc, argv, true);
        else if (cmd == "meta")      return cmd_meta(argc, argv);
        else { std::fprintf(stderr, "[ERROR] Unknown subcommand: %s\n", cmd.c_str()); print_usage(); return 1; }
    } catch (const std::exception& e) {
        std::fprintf(stderr, "[FATAL] %s\n", e.what());
        return 2;
    }
}
