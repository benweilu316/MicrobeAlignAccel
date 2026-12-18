#pragma once
#include <cstdint>
#include <cstdio>
#include <cmath>
#include <cstring>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <omp.h>
#include <htslib/sam.h>
#include "fast_io.hpp"
#include "qc_trim.hpp"
#include "host_sieve.hpp"
#include "kraken2_fast.hpp"
#include "tier2_verify.hpp"

namespace malign {

struct SCConfig {
    std::string r1_path;
    std::string r2_path;
    std::string bam_path;          // if non-empty -> sc-bam mode; else sc-fastq mode
    std::string whitelist_path;    // GEX filtered_feature_bc_matrix/barcodes.tsv(.gz)
    std::string sample_prefix;     // optional prefix e.g. "BCBone_58"
    std::string out_prefix;

    int cb_len = 16;
    int umi_len = 10;
    int bio_read = 2;              // 2 for 10x (R2=amplicon), 1 for SeekGene DD5 (R1=amplicon)
    bool allow_1mm_cb = true;
    bool umi_1mm_collapse = true;

    QCConfig qc;
    int tier1_host_min_hits = 2;   // >=2 exclusive human minimizers -> Tier-1 lock-free reject
    double k2_confidence = 0.15;   // quality-first default for low-biomass SC
    int k2_min_hit_groups = 2;
    bool enable_tier2 = true;
    Tier2Config tier2;
    int threads = 16;
};

inline bool encode_2bit(const char* s, int len, uint64_t& out) {
    if (len <= 0 || len > 32) return false;
    uint64_t v = 0;
    for (int i = 0; i < len; ++i) {
        uint8_t b = BASE2BIT[static_cast<uint8_t>(s[i])];
        if (b >= 4) return false;
        v = (v << 2) | b;
    }
    out = v;
    return true;
}

inline uint64_t hash_seq64(std::string_view s) {
    uint64_t h = 0x9e3779b97f4a7c15ULL ^ (s.size() * 0xbf58476d1ce4e5b9ULL);
    const uint8_t* p = reinterpret_cast<const uint8_t*>(s.data());
    size_t n = s.size();
    while (n >= 8) {
        uint64_t v;
        std::memcpy(&v, p, 8);
        h = splitmix64(h ^ v);
        p += 8; n -= 8;
    }
    uint64_t tail = 0;
    for (size_t i = 0; i < n; ++i) tail |= static_cast<uint64_t>(p[i]) << (i * 8);
    return splitmix64(h ^ tail);
}

class BarcodeWhitelist {
public:
    void load(const std::string& path, int cb_len, bool allow_1mm) {
        cb_len_ = cb_len;
        barcodes_.clear();
        exact_map_.clear();
        mm1_map_.clear();
        FastLineReader rd(path);
        std::string line;
        while (rd.getline(line)) {
            if (line.empty()) continue;
            std::string raw = line;
            size_t tab = raw.find_first_of("\t, ");
            if (tab != std::string::npos) raw.resize(tab);
            std::string core = raw;
            size_t dash = core.find('-');
            if (dash != std::string::npos) core.resize(dash);
            if (static_cast<int>(core.size()) != cb_len) continue;
            uint64_t code = 0;
            if (!encode_2bit(core.data(), cb_len, code)) continue;
            uint32_t cid = static_cast<uint32_t>(barcodes_.size());
            barcodes_.push_back(raw);
            exact_map_[code] = cid;
        }
        if (allow_1mm && !barcodes_.empty()) {
            mm1_map_.reserve(barcodes_.size() * static_cast<size_t>(cb_len) * 3);
            constexpr uint32_t AMBIG = UINT32_MAX;
            for (const auto& kv : exact_map_) {
                uint64_t base = kv.first;
                uint32_t cid = kv.second;
                for (int pos = 0; pos < cb_len; ++pos) {
                    int shift = 2 * pos;
                    for (uint64_t alt = 1; alt <= 3; ++alt) {
                        uint64_t nb = base ^ (alt << shift);
                        if (exact_map_.count(nb)) continue;
                        auto it = mm1_map_.find(nb);
                        if (it == mm1_map_.end()) mm1_map_.emplace(nb, cid);
                        else if (it->second != cid) it->second = AMBIG;
                    }
                }
            }
        }
    }

    inline uint32_t lookup(const char* s) const {
        uint64_t code = 0;
        if (encode_2bit(s, cb_len_, code)) {
            auto it = exact_map_.find(code);
            if (it != exact_map_.end()) return it->second;
            if (!mm1_map_.empty()) {
                auto it2 = mm1_map_.find(code);
                if (it2 != mm1_map_.end() && it2->second != UINT32_MAX) return it2->second;
            }
            return UINT32_MAX;
        }
        if (mm1_map_.empty()) return UINT32_MAX;
        int npos = -1;
        uint64_t base = 0;
        for (int i = 0; i < cb_len_; ++i) {
            uint8_t b = BASE2BIT[static_cast<uint8_t>(s[i])];
            if (b >= 4) {
                if (npos >= 0) return UINT32_MAX;
                npos = i;
                base <<= 2;
            } else {
                base = (base << 2) | b;
            }
        }
        if (npos < 0) return UINT32_MAX;
        int shift = 2 * (cb_len_ - 1 - npos);
        uint32_t found = UINT32_MAX;
        for (uint64_t alt = 0; alt < 4; ++alt) {
            uint64_t cand = base | (alt << shift);
            auto it = exact_map_.find(cand);
            if (it != exact_map_.end()) {
                if (found != UINT32_MAX) return UINT32_MAX;
                found = it->second;
            }
        }
        return found;
    }

    size_t size() const { return barcodes_.size(); }
    const std::string& name(uint32_t cid) const { return barcodes_[cid]; }

private:
    int cb_len_ = 16;
    std::vector<std::string> barcodes_;
    std::unordered_map<uint64_t, uint32_t> exact_map_;
    std::unordered_map<uint64_t, uint32_t> mm1_map_;
};

inline double spearman_corr(const std::vector<double>& x, const std::vector<double>& y) {
    size_t n = x.size();
    if (n < 3 || y.size() != n) return 0.0;
    auto to_ranks = [](const std::vector<double>& v) {
        size_t m = v.size();
        std::vector<size_t> idx(m);
        std::iota(idx.begin(), idx.end(), 0);
        std::sort(idx.begin(), idx.end(), [&](size_t a, size_t b) { return v[a] < v[b]; });
        std::vector<double> r(m);
        size_t i = 0;
        while (i < m) {
            size_t j = i;
            while (j + 1 < m && v[idx[j + 1]] == v[idx[i]]) j++;
            double avg = 0.5 * static_cast<double>(i + j) + 1.0;
            for (size_t k = i; k <= j; ++k) r[idx[k]] = avg;
            i = j + 1;
        }
        return r;
    };
    auto rx = to_ranks(x);
    auto ry = to_ranks(y);
    double mx = 0.0, my = 0.0;
    for (size_t i = 0; i < n; ++i) { mx += rx[i]; my += ry[i]; }
    mx /= n; my /= n;
    double num = 0.0, dx2 = 0.0, dy2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        double a = rx[i] - mx, b = ry[i] - my;
        num += a * b; dx2 += a * a; dy2 += b * b;
    }
    if (dx2 <= 0.0 || dy2 <= 0.0) return 0.0;
    return num / std::sqrt(dx2 * dy2);
}

inline uint32_t collapse_umis(std::unordered_map<uint64_t, uint32_t>& umi_counts, int umi_len, bool do_1mm) {
    if (umi_counts.empty()) return 0;
    if (!do_1mm || umi_counts.size() == 1) return static_cast<uint32_t>(umi_counts.size());
    std::vector<std::pair<uint64_t, uint32_t>> items(umi_counts.begin(), umi_counts.end());
    std::sort(items.begin(), items.end(), [](const auto& a, const auto& b) {
        return (a.second != b.second) ? (a.second > b.second) : (a.first < b.first);
    });
    std::unordered_set<uint64_t> absorbed;
    uint32_t distinct = 0;
    for (const auto& kv : items) {
        if (absorbed.count(kv.first)) continue;
        distinct++;
        for (int pos = 0; pos < umi_len; ++pos) {
            int sh = 2 * pos;
            for (uint64_t alt = 1; alt <= 3; ++alt) {
                uint64_t nb = kv.first ^ (alt << sh);
                auto it = umi_counts.find(nb);
                if (it != umi_counts.end() && it->second <= (kv.second + 1) / 2 + 1) {
                    absorbed.insert(nb);
                }
            }
        }
    }
    return distinct;
}

struct SCOccurrence {
    uint32_t cell_id;
    uint64_t umi_code;
};

struct UniqueSeqEntry {
    std::string seq;
    uint32_t total_reads = 0;
    uint32_t cell_reads = 0;
    uint32_t ambient_reads = 0;
    std::vector<SCOccurrence> cell_occ;
};

inline void run_single_cell_pipeline(
    const SCConfig& cfg,
    const HostSieve* host_sieve,
    const Kraken2FastDB& k2db
) {
    struct timespec t_start{}, t_io{}, t_cls{}, t_t2{}, t_end{};
    clock_gettime(CLOCK_MONOTONIC, &t_start);

    omp_set_num_threads(cfg.threads);
    BarcodeWhitelist wl;
    wl.load(cfg.whitelist_path, cfg.cb_len, cfg.allow_1mm_cb);
    std::fprintf(stderr, "[SC] Loaded whitelist: %zu true cells (1-mm correction=%s)\n",
                 wl.size(), cfg.allow_1mm_cb ? "ON" : "OFF");

    constexpr size_t NSHARDS = 64;
    struct Shard {
        std::mutex mu;
        std::unordered_map<uint64_t, uint32_t> hash_to_id;
        std::unordered_map<std::string, uint32_t> col_map;
        std::vector<UniqueSeqEntry> entries;
    };
    std::vector<Shard> shards(NSHARDS);

    const bool use_host_sieve = (host_sieve && host_sieve->is_loaded());

    uint64_t total_reads = 0;
    uint64_t valid_cb_reads = 0;
    uint64_t ambient_reads = 0;
    uint64_t qc_short = 0;
    uint64_t qc_dust = 0;
    uint64_t t1_host_reads = 0;
    uint64_t bam_mapped_skipped = 0;

    // Shared lock-free OpenMP batch processor:
    // Runs QC Trim + AVX-512 Tier-1 Host Sieve BEFORE sequence collapsing!
    // Eliminates >97% human reads before touching any hash table or mutex (~50x less contention & RAM!)
    auto process_bio_batch = [&](const std::vector<std::string>& seqs,
                                 const std::vector<std::string>& quals,
                                 const std::vector<uint32_t>& cids,
                                 const std::vector<uint64_t>& umis,
                                 const std::vector<uint8_t>& bad_meta) {
        const size_t n = seqs.size();
        uint64_t b_short = 0, b_dust = 0, b_t1 = 0;

        #pragma omp parallel reduction(+:b_short,b_dust,b_t1)
        {
            struct LocalRec { uint64_t h; uint32_t bidx; uint32_t start; uint32_t len; uint32_t cid; uint64_t umi; };
            std::vector<std::vector<LocalRec>> local_bins(NSHARDS);
            std::vector<uint64_t> min_buf;
            std::vector<HostSieve::BatchQuerySlot> h_slots;
            std::vector<uint16_t> h_hits;
            std::vector<TrimSlice> ts_chunk;
            std::vector<uint32_t> alive_idx;
            min_buf.reserve(64);
            h_slots.reserve(4096);

            constexpr size_t CHUNK = 128;
            #pragma omp for schedule(dynamic, 4)
            for (size_t base = 0; base < n; base += CHUNK) {
                size_t end = std::min(base + CHUNK, n);
                size_t m = end - base;
                ts_chunk.resize(m);
                alive_idx.clear();

                for (size_t j = 0; j < m; ++j) {
                    size_t idx = base + j;
                    if (bad_meta[idx]) { b_short++; continue; }
                    TrimSlice ts = trim_and_qc(seqs[idx], quals[idx], cfg.qc);
                    if (ts.reason == QCRejectReason::TOO_SHORT) { b_short++; continue; }
                    if (ts.reason == QCRejectReason::LOW_COMPLEXITY) { b_dust++; continue; }
                    ts_chunk[j] = ts;
                    alive_idx.push_back(static_cast<uint32_t>(j));
                }
                if (alive_idx.empty()) continue;

                // LOCK-FREE PRE-COLLAPSE TIER-1 AVX-512 HOST SIEVE!
                if (use_host_sieve) {
                    h_slots.clear();
                    h_hits.assign(alive_idx.size(), 0);
                    for (size_t ai = 0; ai < alive_idx.size(); ++ai) {
                        size_t j = alive_idx[ai];
                        size_t idx = base + j;
                        min_buf.clear();
                        host_sieve->extract_minimizers(seqs[idx].data() + ts_chunk[j].start, ts_chunk[j].len, min_buf);
                        for (uint64_t mh : min_buf) h_slots.push_back({static_cast<uint32_t>(ai), mh});
                    }
                    host_sieve->count_hits_batch(h_slots, h_hits);
                    for (size_t ai = 0; ai < alive_idx.size(); ++ai) {
                        if (h_hits[ai] >= cfg.tier1_host_min_hits) {
                            b_t1++;
                            continue;
                        }
                        size_t j = alive_idx[ai];
                        size_t idx = base + j;
                        std::string_view sv(seqs[idx].data() + ts_chunk[j].start, ts_chunk[j].len);
                        uint64_t h = hash_seq64(sv);
                        local_bins[h & (NSHARDS - 1)].push_back({
                            h, static_cast<uint32_t>(idx),
                            static_cast<uint32_t>(ts_chunk[j].start), static_cast<uint32_t>(ts_chunk[j].len),
                            cids[idx], umis[idx]
                        });
                    }
                } else {
                    for (uint32_t j : alive_idx) {
                        size_t idx = base + j;
                        std::string_view sv(seqs[idx].data() + ts_chunk[j].start, ts_chunk[j].len);
                        uint64_t h = hash_seq64(sv);
                        local_bins[h & (NSHARDS - 1)].push_back({
                            h, static_cast<uint32_t>(idx),
                            static_cast<uint32_t>(ts_chunk[j].start), static_cast<uint32_t>(ts_chunk[j].len),
                            cids[idx], umis[idx]
                        });
                    }
                }
            }

            // Only the tiny ~2% surviving non-host reads ever touch shard locks!
            for (size_t s = 0; s < NSHARDS; ++s) {
                if (local_bins[s].empty()) continue;
                auto& shard = shards[s];
                std::lock_guard<std::mutex> lk(shard.mu);
                for (const auto& rec : local_bins[s]) {
                    std::string_view sv(seqs[rec.bidx].data() + rec.start, rec.len);
                    uint32_t uid = UINT32_MAX;
                    auto it = shard.hash_to_id.find(rec.h);
                    if (it != shard.hash_to_id.end()) {
                        if (shard.entries[it->second].seq == sv) {
                            uid = it->second;
                        } else {
                            std::string key(sv);
                            auto cit = shard.col_map.find(key);
                            if (cit != shard.col_map.end()) uid = cit->second;
                            else {
                                uid = static_cast<uint32_t>(shard.entries.size());
                                shard.col_map.emplace(std::move(key), uid);
                                UniqueSeqEntry e; e.seq.assign(sv);
                                shard.entries.push_back(std::move(e));
                            }
                        }
                    } else {
                        uid = static_cast<uint32_t>(shard.entries.size());
                        shard.hash_to_id.emplace(rec.h, uid);
                        UniqueSeqEntry e; e.seq.assign(sv);
                        shard.entries.push_back(std::move(e));
                    }
                    auto& entry = shard.entries[uid];
                    entry.total_reads++;
                    if (rec.cid != UINT32_MAX) {
                        entry.cell_reads++;
                        entry.cell_occ.push_back({rec.cid, rec.umi});
                    } else {
                        entry.ambient_reads++;
                    }
                }
            }
        }
        qc_short += b_short;
        qc_dust += b_dust;
        t1_host_reads += b_t1;
    };

    if (cfg.bam_path.empty()) {
        // ==================== MODE A: DIRECT FASTQ (ZERO-CELLRANGER!) ====================
        AsyncPairedFastqReader reader(cfg.r1_path, cfg.r2_path, 65536, 3);
        std::unique_ptr<FastqPairBatch> batch;
        std::vector<uint32_t> cids;
        std::vector<uint64_t> umis;
        std::vector<uint8_t> bad_meta;

        while (reader.next_batch(batch)) {
            const size_t n = batch->size();
            total_reads += n;
            cids.resize(n);
            umis.resize(n);
            bad_meta.assign(n, 0);
            uint64_t b_valid = 0, b_amb = 0;

            #pragma omp parallel for schedule(static) reduction(+:b_valid,b_amb)
            for (size_t i = 0; i < n; ++i) {
                const std::string& bc_read = (cfg.bio_read == 2) ? batch->seq1[i] : batch->seq2[i];
                if (static_cast<int>(bc_read.size()) < cfg.cb_len + cfg.umi_len) {
                    bad_meta[i] = 1;
                    continue;
                }
                uint32_t cid = wl.lookup(bc_read.data());
                uint64_t umi_code = 0;
                bool umi_ok = encode_2bit(bc_read.data() + cfg.cb_len, cfg.umi_len, umi_code);
                if (cid != UINT32_MAX) {
                    if (!umi_ok) { bad_meta[i] = 1; continue; }
                    b_valid++;
                } else {
                    b_amb++;
                }
                cids[i] = cid;
                umis[i] = umi_code;
            }
            valid_cb_reads += b_valid;
            ambient_reads += b_amb;

            const auto& bio_seqs  = (cfg.bio_read == 2) ? batch->seq2  : batch->seq1;
            const auto& bio_quals = (cfg.bio_read == 2) ? batch->qual2 : batch->qual1;
            process_bio_batch(bio_seqs, bio_quals, cids, umis, bad_meta);
        }
    } else {
        // ==================== MODE B: DIRECT HTSLIB MULTI-THREADED GEX BAM ====================
        samFile* fp = sam_open(cfg.bam_path.c_str(), "r");
        if (!fp) throw std::runtime_error("Cannot open BAM: " + cfg.bam_path);
        hts_set_threads(fp, std::min(cfg.threads, 16));
        bam_hdr_t* hdr = sam_hdr_read(fp);
        if (!hdr) { sam_close(fp); throw std::runtime_error("Failed reading BAM header"); }

        bam1_t* b = bam_init1();
        static const char NT16[] = "=ACMGRSVTWYHKDBN";
        constexpr size_t BSIZE = 65536;
        std::vector<std::string> seqs, quals;
        std::vector<uint32_t> cids;
        std::vector<uint64_t> umis;
        std::vector<uint8_t> bad_meta;
        seqs.reserve(BSIZE); quals.reserve(BSIZE);
        cids.reserve(BSIZE); umis.reserve(BSIZE); bad_meta.reserve(BSIZE);

        auto flush_bam = [&]() {
            if (seqs.empty()) return;
            process_bio_batch(seqs, quals, cids, umis, bad_meta);
            seqs.clear(); quals.clear(); cids.clear(); umis.clear(); bad_meta.clear();
        };

        int sam_ret = 0;
        while ((sam_ret = sam_read1(fp, hdr, b)) >= 0) {
            if (!(b->core.flag & BAM_FUNMAP)) {
                bam_mapped_skipped++;
                continue;
            }
            total_reads++;
            uint8_t* cb_aux = bam_aux_get(b, "CB");
            uint8_t* ub_aux = bam_aux_get(b, "UB");
            uint32_t cid = UINT32_MAX;
            uint64_t umi_code = 0;
            bool bad_umi = false;
            if (cb_aux && ub_aux) {
                const char* cb_str = bam_aux2Z(cb_aux);
                const char* ub_str = bam_aux2Z(ub_aux);
                if (cb_str && ub_str && static_cast<int>(std::strlen(cb_str)) >= cfg.cb_len &&
                    static_cast<int>(std::strlen(ub_str)) >= cfg.umi_len) {
                    cid = wl.lookup(cb_str);
                    if (cid != UINT32_MAX) {
                        if (!encode_2bit(ub_str, cfg.umi_len, umi_code)) {
                            bad_umi = true;
                        }
                    }
                }
            }
            if (bad_umi) { qc_short++; continue; }
            if (cid != UINT32_MAX) valid_cb_reads++;
            else ambient_reads++;

            int lq = b->core.l_qseq;
            if (lq < cfg.qc.min_len) { qc_short++; continue; }
            std::string sb(lq, 'N'), qb(lq, 'I');
            const uint8_t* qseq = bam_get_seq(b);
            const uint8_t* qqual = bam_get_qual(b);
            for (int i = 0; i < lq; ++i) {
                sb[i] = NT16[bam_seqi(qseq, i)];
                if (qqual[0] != 255) qb[i] = static_cast<char>(qqual[i] + 33);
            }
            seqs.push_back(std::move(sb));
            quals.push_back(std::move(qb));
            cids.push_back(cid);
            umis.push_back(umi_code);
            bad_meta.push_back(0);
            if (seqs.size() >= BSIZE) flush_bam();
        }
        if (sam_ret < -1) {
            bam_destroy1(b);
            bam_hdr_destroy(hdr);
            sam_close(fp);
            throw std::runtime_error("Corrupt or truncated BAM stream (sam_read1=" + std::to_string(sam_ret) + "): " + cfg.bam_path);
        }
        flush_bam();
        bam_destroy1(b);
        bam_hdr_destroy(hdr);
        sam_close(fp);
    }

    // Flatten surviving non-host unique sequences
    std::vector<UniqueSeqEntry> uniq_seqs;
    size_t total_uniq = 0;
    for (auto& s : shards) total_uniq += s.entries.size();
    uniq_seqs.reserve(total_uniq);
    for (auto& s : shards) {
        s.hash_to_id.clear();
        s.col_map.clear();
        for (auto& e : s.entries) uniq_seqs.push_back(std::move(e));
        s.entries.clear();
    }
    clock_gettime(CLOCK_MONOTONIC, &t_io);
    double sec_io = (t_io.tv_sec - t_start.tv_sec) + (t_io.tv_nsec - t_start.tv_nsec) * 1e-9;
    std::fprintf(stderr, "[SC] Stage 1 (IO+CB+QC+Tier1Host+Collapse): %.2fs | total=%llu (T1_host=%llu) -> %zu non-host unique seqs!\n",
                 sec_io, (unsigned long long)total_reads, (unsigned long long)t1_host_reads, uniq_seqs.size());

    const bool do_tier2 = cfg.enable_tier2 &&
        (!cfg.tier2.t2t_bt2.empty() || !cfg.tier2.t2t_mmi.empty() || !cfg.tier2.rdna_mmi.empty());

    // ==================== STAGE 2: BATCH-PREFETCHED KRAKEN2 ON SURVIVING NON-HOST SEQS ====================
    std::vector<Kraken2FastDB::ReadClassResult> cls_res(uniq_seqs.size());

    #pragma omp parallel
    {
        std::vector<Kraken2FastDB::MinimizerJob> k2_jobs;
        std::vector<uint32_t> k2_totals;
        std::vector<std::pair<uint32_t, uint32_t>> read_hits;
        k2_jobs.reserve(8192);

        constexpr size_t CHUNK = 256;
        #pragma omp for schedule(dynamic, 4)
        for (size_t base = 0; base < uniq_seqs.size(); base += CHUNK) {
            size_t end = std::min(base + CHUNK, uniq_seqs.size());
            size_t m = end - base;
            k2_jobs.clear();
            k2_totals.resize(m);
            for (size_t j = 0; j < m; ++j) {
                k2_totals[j] = k2db.extract_k2_jobs(uniq_seqs[base + j].seq.data(), uniq_seqs[base + j].seq.size(), static_cast<uint32_t>(j), k2_jobs);
            }
            if (k2_jobs.empty()) continue;
            k2db.execute_jobs_prefetched(k2_jobs);

            size_t ji = 0;
            for (size_t j = 0; j < m; ++j) {
                size_t jstart = ji;
                read_hits.clear();
                while (ji < k2_jobs.size() && k2_jobs[ji].read_idx == j) {
                    if (k2_jobs[ji].result_tid != 0) read_hits.push_back({k2_jobs[ji].result_tid, k2_jobs[ji].weight});
                    ji++;
                }
                auto& res = cls_res[base + j];
                k2db.resolve_read_hits(read_hits, k2_totals[j], cfg.k2_confidence, cfg.k2_min_hit_groups, res);
                bool fungi_t2_eligible = (do_tier2 && k2db.kingdom_of(res.taxid) == KingdomCode::FUNGI && res.host_kmers < res.taxon_kmers);
                if (res.taxid != 0 && k2db.is_microbe(res.taxid) && (res.host_kmers == 0 || fungi_t2_eligible)) {
                    res.hit_hashes.clear();
                    for (size_t jj = jstart; jj < ji; ++jj) {
                        if (k2_jobs[jj].result_tid != 0) res.hit_hashes.push_back(k2_jobs[jj].hc);
                    }
                }
            }
        }
    }
    clock_gettime(CLOCK_MONOTONIC, &t_cls);
    double sec_cls = (t_cls.tv_sec - t_io.tv_sec) + (t_cls.tv_nsec - t_io.tv_nsec) * 1e-9;

    // ==================== STAGE 3: TIER-2 EXACT T2T-CHM13v2 + rDNA SHIELD VERIFICATION ====================
    std::vector<uint32_t> cand_uindices;
    std::vector<std::string> cand_seqs;
    std::vector<uint8_t> cand_is_fungi;
    uint64_t k2_host_reads = 0;
    for (size_t u = 0; u < uniq_seqs.size(); ++u) {
        const auto& r = cls_res[u];
        bool fungi_t2_eligible = (do_tier2 && k2db.kingdom_of(r.taxid) == KingdomCode::FUNGI && r.host_kmers < r.taxon_kmers);
        if (r.taxid != 0 && (k2db.is_human_or_chordata_host(r.taxid) || (r.host_kmers > 0 && !fungi_t2_eligible))) {
            k2_host_reads += uniq_seqs[u].total_reads;
            continue;
        }
        if (r.taxid != 0 && k2db.is_microbe(r.taxid) && k2db.genus_of(r.taxid) != 0) {
            cand_uindices.push_back(static_cast<uint32_t>(u));
            cand_seqs.push_back(uniq_seqs[u].seq);
            cand_is_fungi.push_back(k2db.kingdom_of(r.taxid) == KingdomCode::FUNGI ? 1 : 0);
        }
    }

    Tier2Stats t2_stats{};
    std::vector<uint8_t> t2_host_flags;
    if (cfg.enable_tier2 && (!cfg.tier2.t2t_bt2.empty() || !cfg.tier2.t2t_mmi.empty() || !cfg.tier2.rdna_mmi.empty()) && !cand_seqs.empty()) {
        t2_host_flags = run_tier2_host_verify(cand_seqs, cfg.tier2, t2_stats, &cand_is_fungi);
    } else {
        t2_host_flags.assign(cand_seqs.size(), 0);
    }
    clock_gettime(CLOCK_MONOTONIC, &t_t2);

    // ==================== STAGE 4: UMI COLLAPSE + HLL + NATIVE C++ SAHMI + REPORT ====================
    struct GenusAgg {
        uint32_t genus_int = 0;
        KingdomCode kingdom = KingdomCode::OTHER;
        uint64_t total_reads = 0;
        uint64_t cell_reads = 0;
        uint64_t ambient_reads = 0;
        uint64_t tier2_leaks_purged = 0;
        double conf_sum = 0.0;
        HLL10 hll;
        std::unordered_map<uint32_t, std::unordered_map<uint64_t, uint32_t>> cell_umis;
        std::unordered_map<uint32_t, std::unordered_set<uint64_t>> cell_kmers;
        std::unordered_map<uint32_t, uint32_t> cell_read_cnt;
    };
    std::unordered_map<uint32_t, GenusAgg> genera;
    uint64_t t2_leaks_total_reads = 0;
    uint64_t final_microbe_cell_reads = 0;

    for (size_t ci = 0; ci < cand_uindices.size(); ++ci) {
        uint32_t u = cand_uindices[ci];
        const auto& e = uniq_seqs[u];
        const auto& r = cls_res[u];
        uint32_t gid = k2db.genus_of(r.taxid);
        auto& ga = genera[gid];
        ga.genus_int = gid;
        ga.kingdom = k2db.kingdom_of(r.taxid);

        if (t2_host_flags[ci]) {
            ga.tier2_leaks_purged += e.total_reads;
            t2_leaks_total_reads += e.total_reads;
            continue;
        }
        ga.total_reads += e.total_reads;
        ga.cell_reads += e.cell_reads;
        ga.ambient_reads += e.ambient_reads;
        ga.conf_sum += static_cast<double>(r.confidence) * e.total_reads;
        for (uint64_t h : r.hit_hashes) ga.hll.add(h);

        final_microbe_cell_reads += e.cell_reads;
        for (const auto& occ : e.cell_occ) {
            ga.cell_umis[occ.cell_id][occ.umi_code]++;
            ga.cell_read_cnt[occ.cell_id]++;
            if (ga.cell_kmers.size() <= 1000 || ga.cell_kmers.count(occ.cell_id)) {
                auto& ks = ga.cell_kmers[occ.cell_id];
                for (uint64_t h : r.hit_hashes) ks.insert(h);
            }
        }
    }

    struct GenusReportRow {
        uint32_t gid;
        std::string name;
        std::string kingdom;
        uint64_t total_reads;
        uint64_t cell_reads;
        uint64_t ambient_reads;
        uint64_t total_umi;
        uint64_t pos_cells;
        double uniq_minimizers;
        double mean_conf;
        double sahmi_r;
        double cell_enrichment;
        uint64_t t2_leaks;
        std::unordered_map<uint32_t, uint32_t> cell_umi_final;
    };
    std::vector<GenusReportRow> rows;
    rows.reserve(genera.size());
    double valid_frac = std::max(1.0, static_cast<double>(valid_cb_reads));
    double amb_frac   = std::max(1.0, static_cast<double>(ambient_reads));

    for (auto& kv : genera) {
        auto& ga = kv.second;
        if (ga.total_reads == 0 && ga.tier2_leaks_purged == 0) continue;
        GenusReportRow row{};
        row.gid = ga.genus_int;
        row.name = k2db.name_of(ga.genus_int);
        row.kingdom = kingdom_name(ga.kingdom);
        row.total_reads = ga.total_reads;
        row.cell_reads = ga.cell_reads;
        row.ambient_reads = ga.ambient_reads;
        row.t2_leaks = ga.tier2_leaks_purged;
        row.uniq_minimizers = ga.hll.estimate();
        row.mean_conf = (ga.total_reads > 0) ? (ga.conf_sum / ga.total_reads) : 0.0;

        uint64_t sum_umi = 0;
        for (auto& ck : ga.cell_umis) {
            uint32_t ucnt = collapse_umis(ck.second, cfg.umi_len, cfg.umi_1mm_collapse);
            if (ucnt > 0) {
                row.cell_umi_final[ck.first] = ucnt;
                sum_umi += ucnt;
            }
        }
        row.total_umi = sum_umi;
        row.pos_cells = row.cell_umi_final.size();

        std::vector<double> vx, vy;
        vx.reserve(ga.cell_kmers.size());
        vy.reserve(ga.cell_kmers.size());
        for (const auto& ck : ga.cell_kmers) {
            vx.push_back(static_cast<double>(ga.cell_read_cnt[ck.first]));
            vy.push_back(static_cast<double>(ck.second.size()));
        }
        row.sahmi_r = (vx.size() >= 3) ? spearman_corr(vx, vy) : 0.0;

        double r_cell = (static_cast<double>(ga.cell_reads) + 0.5) / valid_frac;
        double r_amb  = (static_cast<double>(ga.ambient_reads) + 0.5) / amb_frac;
        row.cell_enrichment = r_cell / r_amb;

        rows.push_back(std::move(row));
    }
    std::sort(rows.begin(), rows.end(), [](const auto& a, const auto& b) {
        if (a.total_umi != b.total_umi) return a.total_umi > b.total_umi;
        return a.total_reads > b.total_reads;
    });

    {
        std::string p = cfg.out_prefix + ".genus_qc_audit.tsv";
        FILE* fp = std::fopen(p.c_str(), "w");
        if (!fp) throw std::runtime_error("Cannot write " + p);
        std::fprintf(fp, "kingdom\tgenus\ttaxid\ttotal_UMI\tn_pos_cell\tcell_reads\tambient_reads\tcell_vs_ambient_OR\tuniq_minimizers_HLL\tmean_confidence\tsahmi_sckmer_rho\ttier2_t2t_host_leaks_purged\tqc_verdict\n");
        for (const auto& r : rows) {
            const char* verdict = "PASS_HIGH_CONF";
            if (r.total_umi == 0 && r.t2_leaks > 0) verdict = "PURGED_HOST_LEAK";
            else if (r.total_umi == 0) verdict = "AMBIENT_ONLY";
            else if (r.t2_leaks >= 5 && r.t2_leaks > r.total_reads) verdict = "WARN_HOST_CONTAM_TAXON";
            else if (r.total_reads >= 20 && r.uniq_minimizers < 30.0) verdict = "WARN_LOW_KMER_DIVERSITY";
            else if (r.mean_conf < 0.15) verdict = "WARN_LOW_CONF";
            std::fprintf(fp, "%s\t%s\t%llu\t%llu\t%llu\t%llu\t%llu\t%.3f\t%.1f\t%.4f\t%.4f\t%llu\t%s\n",
                         r.kingdom.c_str(), r.name.c_str(), (unsigned long long)k2db.ext_id(r.gid),
                         (unsigned long long)r.total_umi, (unsigned long long)r.pos_cells,
                         (unsigned long long)r.cell_reads, (unsigned long long)r.ambient_reads,
                         r.cell_enrichment, r.uniq_minimizers, r.mean_conf, r.sahmi_r,
                         (unsigned long long)r.t2_leaks, verdict);
        }
        std::fclose(fp);
    }

    auto write_umi_csv = [&](const std::string& suffix, const std::string& target_kingdom) {
        std::vector<const GenusReportRow*> sel;
        std::unordered_set<uint32_t> active_cells;
        for (const auto& r : rows) {
            if (r.total_umi == 0) continue;
            if (!target_kingdom.empty() && r.kingdom != target_kingdom) continue;
            sel.push_back(&r);
            for (const auto& ck : r.cell_umi_final) active_cells.insert(ck.first);
        }
        std::vector<uint32_t> cells(active_cells.begin(), active_cells.end());
        std::sort(cells.begin(), cells.end());
        std::string p = cfg.out_prefix + suffix;
        FILE* fp = std::fopen(p.c_str(), "w");
        if (!fp) throw std::runtime_error("Cannot write " + p);
        std::fprintf(fp, "cell");
        for (const auto* r : sel) std::fprintf(fp, ",%s", r->name.c_str());
        std::fprintf(fp, "\n");
        for (uint32_t cid : cells) {
            if (!cfg.sample_prefix.empty()) std::fprintf(fp, "%s_%s", cfg.sample_prefix.c_str(), wl.name(cid).c_str());
            else std::fprintf(fp, "%s", wl.name(cid).c_str());
            for (const auto* r : sel) {
                auto it = r->cell_umi_final.find(cid);
                std::fprintf(fp, ",%u", (it == r->cell_umi_final.end()) ? 0u : it->second);
            }
            std::fprintf(fp, "\n");
        }
        std::fclose(fp);
    };
    write_umi_csv("_bac_UMI_table.csv", "Bacteria");
    write_umi_csv("_fungi_UMI_table.csv", "Fungi");
    write_umi_csv("_all_UMI_table.csv", "");

    clock_gettime(CLOCK_MONOTONIC, &t_end);
    double sec_total = (t_end.tv_sec - t_start.tv_sec) + (t_end.tv_nsec - t_start.tv_nsec) * 1e-9;

    {
        std::string p = cfg.out_prefix + ".summary.json";
        FILE* fp = std::fopen(p.c_str(), "w");
        if (fp) {
            std::fprintf(fp, "{\n");
            std::fprintf(fp, "  \"mode\": \"%s\",\n", cfg.bam_path.empty() ? "sc-fastq" : "sc-bam");
            std::fprintf(fp, "  \"threads\": %d,\n", cfg.threads);
            std::fprintf(fp, "  \"bam_mapped_skipped\": %llu,\n", (unsigned long long)bam_mapped_skipped);
            std::fprintf(fp, "  \"total_reads_processed\": %llu,\n", (unsigned long long)total_reads);
            std::fprintf(fp, "  \"valid_cell_reads\": %llu,\n", (unsigned long long)valid_cb_reads);
            std::fprintf(fp, "  \"ambient_empty_droplet_reads\": %llu,\n", (unsigned long long)ambient_reads);
            std::fprintf(fp, "  \"qc_short_or_bad_umi\": %llu,\n", (unsigned long long)qc_short);
            std::fprintf(fp, "  \"qc_low_complexity_dust\": %llu,\n", (unsigned long long)qc_dust);
            std::fprintf(fp, "  \"unique_nonhost_clean_seqs\": %zu,\n", uniq_seqs.size());
            std::fprintf(fp, "  \"tier1_host_sieve_removed_reads\": %llu,\n", (unsigned long long)t1_host_reads);
            std::fprintf(fp, "  \"k2_host_removed_reads\": %llu,\n", (unsigned long long)k2_host_reads);
            std::fprintf(fp, "  \"tier2_t2t_checked_unique_seqs\": %zu,\n", t2_stats.unique_seqs_checked);
            std::fprintf(fp, "  \"tier2_t2t_flagged_unique_seqs\": %zu,\n", t2_stats.unique_seqs_flagged_host);
            std::fprintf(fp, "  \"tier2_rdna_shield_flagged_unique_seqs\": %zu,\n", t2_stats.unique_seqs_flagged_rdna);
            std::fprintf(fp, "  \"tier2_fungi_rescued_unique_seqs\": %zu,\n", t2_stats.unique_seqs_fungi_rescued);
            std::fprintf(fp, "  \"tier2_t2t_host_leaks_purged_reads\": %llu,\n", (unsigned long long)t2_leaks_total_reads);
            std::fprintf(fp, "  \"final_microbe_cell_reads\": %llu,\n", (unsigned long long)final_microbe_cell_reads);
            std::fprintf(fp, "  \"n_genera_detected\": %zu,\n", rows.size());
            std::fprintf(fp, "  \"sec_io_qc_t1_collapse\": %.3f,\n", sec_io);
            std::fprintf(fp, "  \"sec_k2\": %.3f,\n", sec_cls);
            std::fprintf(fp, "  \"sec_tier2_t2t\": %.3f,\n", t2_stats.elapsed_sec);
            std::fprintf(fp, "  \"sec_total\": %.3f,\n", sec_total);
            std::fprintf(fp, "  \"throughput_reads_per_sec\": %.1f\n", sec_total > 0 ? total_reads / sec_total : 0.0);
            std::fprintf(fp, "}\n");
            std::fclose(fp);
        }
    }

    std::fprintf(stderr, "[SC] DONE in %.2fs (IO+QC+T1=%.2fs, K2=%.2fs, T2-T2T=%.2fs) | %.0f reads/s | T1_host=%llu | K2_host=%llu | T2_leaks_purged=%llu | microbe_cell_reads=%llu\n",
                 sec_total, sec_io, sec_cls, t2_stats.elapsed_sec,
                 sec_total > 0 ? total_reads / sec_total : 0.0,
                 (unsigned long long)t1_host_reads, (unsigned long long)k2_host_reads,
                 (unsigned long long)t2_leaks_total_reads, (unsigned long long)final_microbe_cell_reads);
}

} // namespace malign
