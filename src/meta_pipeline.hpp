#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <atomic>
#include <string>
#include <vector>
#include <unordered_map>
#include <unordered_set>
#include <algorithm>
#include <stdexcept>
#include <omp.h>
#include "fast_io.hpp"
#include "qc_trim.hpp"
#include "host_sieve.hpp"
#include "kraken2_fast.hpp"
#include "tier2_verify.hpp"

namespace malign {

struct MetaSampleSpec {
    std::string sample_id;
    std::string r1_path;
    std::string r2_path;
    std::string out_prefix;
};

struct MetaConfig {
    QCConfig qc;
    int tier1_host_min_hits = 2;      // >=2 exclusive human minimizers on either mate -> reject pair
    int tier1_pair_min_hits = 3;      // OR >=3 combined across R1+R2 -> reject pair
    double k2_confidence = 0.05;      // Kraken2 confidence threshold
    int k2_min_hit_groups = 2;
    bool enable_tier2 = true;         // Tier-2 exact T2T-CHM13v2 + Vertebrata rDNA + Competitive Fungi Rescue
    size_t tier2_max_unique = 2000000;// safety cap for massive gut samples; emits explicit warning + JSON flag if hit
    Tier2Config tier2;
    bool write_nonhost_fq = false;    // emit clean post-Tier2 non-host paired FASTQ for downstream Sylph/HUMAnN
    int threads = 16;
};

struct MetaTaxStat {
    uint64_t reads = 0;
    double conf_sum = 0.0;
    HLL10 hll;
};

// Candidate microbial pair held until Tier-2 verifies BOTH R1 and R2 mates,
// ensuring exact per-(taxid, seq1, seq2) tracking and post-Tier2 HLL10 accumulation (fixes M1 & M6!).
struct MetaPairCand {
    uint32_t taxid = 0;
    uint64_t pair_count = 0;
    double conf_sum = 0.0;
    std::string seq1;
    std::string seq2;
    std::vector<uint64_t> hit_hashes;
};

inline uint64_t hash_meta_pair(uint32_t taxid, std::string_view s1, std::string_view s2) {
    uint64_t h = splitmix64(static_cast<uint64_t>(taxid) ^ (s1.size() * 0xbf58476d1ce4e5b9ULL) ^ (s2.size() * 0x94d049bb133111ebULL));
    auto mix = [&](std::string_view s) {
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
        h = splitmix64(h ^ tail);
    };
    mix(s1);
    h = splitmix64(h ^ 0x517cc1b727220a95ULL);
    mix(s2);
    return h;
}

struct MetaSampleState {
    MetaSampleSpec spec;
    uint64_t total_pairs = 0;
    uint64_t qc_dropped = 0;
    uint64_t t1_host_pairs = 0;
    uint64_t k2_host_pairs = 0;
    uint64_t k2_unclass_pairs = 0;
    uint64_t k2_microbe_pairs = 0;
    uint64_t k2_other_pairs = 0;
    uint64_t nonhost_written = 0;
    bool tier2_truncated = false;
    double sec_stream = 0.0;
    std::unordered_map<uint32_t, MetaTaxStat> merged_taxa; // holds overflow or non-Tier2 pairs initially; finalized post-Tier2
    std::vector<MetaPairCand> cand_pairs;
};

// Stage 1: Stream & classify one metagenomic sample (dehost + K2 + collect BOTH mates for Tier-2)
inline MetaSampleState stream_one_meta_sample(
    const MetaSampleSpec& sp,
    const MetaConfig& cfg,
    const HostSieve* host_sieve,
    const Kraken2FastDB* k2db
) {
    struct timespec t0{}, t1{};
    clock_gettime(CLOCK_MONOTONIC, &t0);

    MetaSampleState st;
    st.spec = sp;

    const bool do_tier2 = (k2db != nullptr && cfg.enable_tier2 &&
                           (!cfg.tier2.t2t_bt2.empty() || !cfg.tier2.t2t_mmi.empty() || !cfg.tier2.rdna_mmi.empty()));

    FILE* fq1_out = nullptr;
    FILE* fq2_out = nullptr;
    std::vector<char> obuf1, obuf2;
    if (cfg.write_nonhost_fq) {
        fq1_out = std::fopen((sp.out_prefix + ".nonhost.R1.fq").c_str(), "wb");
        fq2_out = std::fopen((sp.out_prefix + ".nonhost.R2.fq").c_str(), "wb");
        if (!fq1_out || !fq2_out) {
            if (fq1_out) std::fclose(fq1_out);
            if (fq2_out) std::fclose(fq2_out);
            throw std::runtime_error("Cannot open nonhost FASTQ outputs for " + sp.out_prefix);
        }
        obuf1.resize(4 * 1024 * 1024);
        obuf2.resize(4 * 1024 * 1024);
        std::setvbuf(fq1_out, obuf1.data(), _IOFBF, obuf1.size());
        std::setvbuf(fq2_out, obuf2.data(), _IOFBF, obuf2.size());
    }

    const int nthreads = cfg.threads;
    omp_set_num_threads(nthreads);

    std::vector<std::unordered_map<uint32_t, MetaTaxStat>> tl_taxa(nthreads);
    std::vector<std::unordered_map<uint64_t, size_t>> tl_cand_idx(nthreads);
    std::vector<std::vector<MetaPairCand>> tl_cands(nthreads);
    std::atomic<size_t> global_cand_cnt{0};
    std::atomic<bool> truncated_flag{false};

    AsyncPairedFastqReader reader(sp.r1_path, sp.r2_path, 32768, 3);
    std::unique_ptr<FastqPairBatch> batch;

    while (reader.next_batch(batch)) {
        const size_t n = batch->size();
        st.total_pairs += n;

        std::vector<uint8_t> keep_nonhost(n, 0);
        std::vector<TrimSlice> ts1_all(n), ts2_all(n);
        uint64_t b_qc = 0, b_t1 = 0, b_k2h = 0, b_unc = 0, b_mic = 0, b_oth = 0;

        #pragma omp parallel reduction(+:b_qc,b_t1,b_k2h,b_unc,b_mic,b_oth)
        {
            int tid = omp_get_thread_num();
            auto& my_taxa = tl_taxa[tid];
            auto& my_cidx = tl_cand_idx[tid];
            auto& my_cands = tl_cands[tid];

            std::vector<uint64_t> min_buf;
            std::vector<HostSieve::BatchQuerySlot> h_slots;
            std::vector<uint16_t> h_hits1, h_hits2;
            std::vector<Kraken2FastDB::MinimizerJob> k2_jobs;
            std::vector<uint32_t> k2_totals;
            std::vector<uint32_t> k2_pindices;
            std::vector<std::pair<uint32_t, uint32_t>> pair_hits;
            min_buf.reserve(64);
            h_slots.reserve(4096);
            k2_jobs.reserve(8192);

            constexpr size_t CHUNK = 128;
            #pragma omp for schedule(dynamic, 4)
            for (size_t base = 0; base < n; base += CHUNK) {
                size_t end = std::min(base + CHUNK, n);
                size_t m = end - base;

                std::vector<uint8_t> qc_ok(m, 0);
                for (size_t j = 0; j < m; ++j) {
                    size_t idx = base + j;
                    TrimSlice s1 = trim_and_qc(batch->seq1[idx], batch->qual1[idx], cfg.qc);
                    TrimSlice s2 = trim_and_qc(batch->seq2[idx], batch->qual2[idx], cfg.qc);
                    ts1_all[idx] = s1;
                    ts2_all[idx] = s2;
                    if (s1.reason == QCRejectReason::PASS || s2.reason == QCRejectReason::PASS) {
                        qc_ok[j] = 1;
                    } else {
                        b_qc++;
                    }
                }

                std::vector<uint8_t> is_t1_host(m, 0);
                if (host_sieve && host_sieve->is_loaded()) {
                    h_slots.clear();
                    h_hits1.assign(m, 0);
                    h_hits2.assign(m, 0);
                    for (size_t j = 0; j < m; ++j) {
                        if (!qc_ok[j]) continue;
                        size_t idx = base + j;
                        if (ts1_all[idx].reason == QCRejectReason::PASS) {
                            min_buf.clear();
                            host_sieve->extract_minimizers(batch->seq1[idx].data() + ts1_all[idx].start, ts1_all[idx].len, min_buf);
                            for (uint64_t h : min_buf) h_slots.push_back({static_cast<uint32_t>(j), h});
                        }
                    }
                    host_sieve->count_hits_batch(h_slots, h_hits1);

                    h_slots.clear();
                    for (size_t j = 0; j < m; ++j) {
                        if (!qc_ok[j] || h_hits1[j] >= cfg.tier1_host_min_hits) continue;
                        size_t idx = base + j;
                        if (ts2_all[idx].reason == QCRejectReason::PASS) {
                            min_buf.clear();
                            host_sieve->extract_minimizers(batch->seq2[idx].data() + ts2_all[idx].start, ts2_all[idx].len, min_buf);
                            for (uint64_t h : min_buf) h_slots.push_back({static_cast<uint32_t>(j), h});
                        }
                    }
                    host_sieve->count_hits_batch(h_slots, h_hits2);

                    for (size_t j = 0; j < m; ++j) {
                        if (!qc_ok[j]) continue;
                        if (h_hits1[j] >= cfg.tier1_host_min_hits ||
                            h_hits2[j] >= cfg.tier1_host_min_hits ||
                            (h_hits1[j] + h_hits2[j]) >= cfg.tier1_pair_min_hits) {
                            is_t1_host[j] = 1;
                            b_t1++;
                        }
                    }
                }

                if (!k2db) {
                    for (size_t j = 0; j < m; ++j) {
                        if (qc_ok[j] && !is_t1_host[j]) keep_nonhost[base + j] = 1;
                    }
                    continue;
                }

                k2_jobs.clear();
                k2_totals.clear();
                k2_pindices.clear();
                for (size_t j = 0; j < m; ++j) {
                    if (!qc_ok[j] || is_t1_host[j]) continue;
                    size_t idx = base + j;
                    uint32_t li = static_cast<uint32_t>(k2_pindices.size());
                    uint32_t tot = 0;
                    if (ts1_all[idx].reason == QCRejectReason::PASS) {
                        tot += k2db->extract_k2_jobs(batch->seq1[idx].data() + ts1_all[idx].start, ts1_all[idx].len, li, k2_jobs);
                    }
                    if (ts2_all[idx].reason == QCRejectReason::PASS) {
                        tot += k2db->extract_k2_jobs(batch->seq2[idx].data() + ts2_all[idx].start, ts2_all[idx].len, li, k2_jobs);
                    }
                    k2_totals.push_back(tot);
                    k2_pindices.push_back(static_cast<uint32_t>(idx));
                }
                if (k2_pindices.empty()) continue;
                k2db->execute_jobs_prefetched(k2_jobs);

                size_t ji = 0;
                for (size_t li = 0; li < k2_pindices.size(); ++li) {
                    size_t jstart = ji;
                    pair_hits.clear();
                    while (ji < k2_jobs.size() && k2_jobs[ji].read_idx == li) {
                        if (k2_jobs[ji].result_tid != 0) {
                            pair_hits.push_back({k2_jobs[ji].result_tid, k2_jobs[ji].weight});
                        }
                        ji++;
                    }
                    Kraken2FastDB::ReadClassResult res;
                    k2db->resolve_read_hits(pair_hits, k2_totals[li], cfg.k2_confidence, cfg.k2_min_hit_groups, res);
                    size_t idx = k2_pindices[li];

                    if (res.taxid == 0) {
                        b_unc++;
                        keep_nonhost[idx] = 1;
                    } else if (k2db->is_human_or_chordata_host(res.taxid) ||
                               (res.host_kmers > 0 && !(do_tier2 && k2db->kingdom_of(res.taxid) == KingdomCode::FUNGI && res.host_kmers < res.taxon_kmers))) {
                        b_k2h++;
                    } else if (k2db->is_microbe(res.taxid)) {
                        b_mic++;
                        keep_nonhost[idx] = 1;

                        const auto& s1 = ts1_all[idx];
                        const auto& s2 = ts2_all[idx];
                        std::string_view sv1 = (s1.reason == QCRejectReason::PASS)
                            ? std::string_view(batch->seq1[idx].data() + s1.start, s1.len) : std::string_view{};
                        std::string_view sv2 = (s2.reason == QCRejectReason::PASS)
                            ? std::string_view(batch->seq2[idx].data() + s2.start, s2.len) : std::string_view{};

                        bool deferred_to_tier2 = false;
                        if (do_tier2) {
                            uint64_t pk = hash_meta_pair(res.taxid, sv1, sv2);
                            auto it = my_cidx.find(pk);
                            if (it != my_cidx.end() &&
                                my_cands[it->second].taxid == res.taxid &&
                                my_cands[it->second].seq1 == sv1 &&
                                my_cands[it->second].seq2 == sv2) {
                                my_cands[it->second].pair_count++;
                                my_cands[it->second].conf_sum += res.confidence;
                                deferred_to_tier2 = true;
                            } else if (global_cand_cnt.load(std::memory_order_relaxed) < cfg.tier2_max_unique) {
                                size_t cur_n = global_cand_cnt.fetch_add(1, std::memory_order_relaxed);
                                if (cur_n < cfg.tier2_max_unique) {
                                    MetaPairCand mc;
                                    mc.taxid = res.taxid;
                                    mc.pair_count = 1;
                                    mc.conf_sum = res.confidence;
                                    mc.seq1.assign(sv1);
                                    mc.seq2.assign(sv2);
                                    mc.hit_hashes.reserve(ji - jstart);
                                    for (size_t jj = jstart; jj < ji; ++jj) {
                                        if (k2_jobs[jj].result_tid != 0) mc.hit_hashes.push_back(k2_jobs[jj].hc);
                                    }
                                    size_t pos = my_cands.size();
                                    my_cands.push_back(std::move(mc));
                                    if (it == my_cidx.end()) my_cidx.emplace(pk, pos);
                                    deferred_to_tier2 = true;
                                } else {
                                    truncated_flag.store(true, std::memory_order_relaxed);
                                }
                            } else {
                                truncated_flag.store(true, std::memory_order_relaxed);
                            }
                        }

                        if (!deferred_to_tier2) {
                            auto& ts = my_taxa[res.taxid];
                            ts.reads++;
                            ts.conf_sum += res.confidence;
                            for (size_t jj = jstart; jj < ji; ++jj) {
                                if (k2_jobs[jj].result_tid != 0) ts.hll.add(k2_jobs[jj].hc);
                            }
                        }
                    } else {
                        b_oth++;
                    }
                }
            }
        }

        st.qc_dropped += b_qc;
        st.t1_host_pairs += b_t1;
        st.k2_host_pairs += b_k2h;
        st.k2_unclass_pairs += b_unc;
        st.k2_microbe_pairs += b_mic;
        st.k2_other_pairs += b_oth;

        // Bounds-safe non-host FASTQ writer (only counts pairs actually emitted; purged post-Tier2 below!)
        if (cfg.write_nonhost_fq) {
            for (size_t i = 0; i < n; ++i) {
                if (!keep_nonhost[i]) continue;
                const auto& s1 = ts1_all[i];
                const auto& s2 = ts2_all[i];
                if (s1.reason == QCRejectReason::PASS && s2.reason == QCRejectReason::PASS &&
                    s1.len > 0 && s2.len > 0 &&
                    s1.start + s1.len <= batch->seq1[i].size() && s1.start + s1.len <= batch->qual1[i].size() &&
                    s2.start + s2.len <= batch->seq2[i].size() && s2.start + s2.len <= batch->qual2[i].size()) {
                    std::fprintf(fq1_out, "@%s/1\n%.*s\n+\n%.*s\n",
                                 batch->id[i].c_str(),
                                 (int)s1.len, batch->seq1[i].data() + s1.start,
                                 (int)s1.len, batch->qual1[i].data() + s1.start);
                    std::fprintf(fq2_out, "@%s/2\n%.*s\n+\n%.*s\n",
                                 batch->id[i].c_str(),
                                 (int)s2.len, batch->seq2[i].data() + s2.start,
                                 (int)s2.len, batch->qual2[i].data() + s2.start);
                    st.nonhost_written++;
                }
            }
        }
    }

    if (fq1_out) std::fclose(fq1_out);
    if (fq2_out) std::fclose(fq2_out);

    st.tier2_truncated = truncated_flag.load();
    if (st.tier2_truncated) {
        std::fprintf(stderr, "[WARN] [META:%s] tier2_max_unique (%zu) cap reached; excess pairs bypassed Tier-2.\n",
                     sp.sample_id.c_str(), cfg.tier2_max_unique);
    }

    size_t total_c = 0;
    for (int t = 0; t < nthreads; ++t) {
        for (const auto& kv : tl_taxa[t]) {
            auto& dst = st.merged_taxa[kv.first];
            dst.reads += kv.second.reads;
            dst.conf_sum += kv.second.conf_sum;
            dst.hll.merge(kv.second.hll);
        }
        total_c += tl_cands[t].size();
    }
    st.cand_pairs.reserve(total_c);
    for (int t = 0; t < nthreads; ++t) {
        for (auto& mc : tl_cands[t]) st.cand_pairs.push_back(std::move(mc));
        tl_cands[t].clear();
        tl_cand_idx[t].clear();
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    st.sec_stream = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    return st;
}

// Post-Tier2 purge for --write-nonhost paired FASTQs so leaked Tier-2 sequences NEVER reach Sylph/downstream!
inline uint64_t purge_nonhost_fastq_leaks(
    const std::string& out_prefix,
    const std::unordered_set<std::string>& leaks
) {
    if (leaks.empty()) return UINT64_MAX; // caller keeps existing count
    std::string p1 = out_prefix + ".nonhost.R1.fq";
    std::string p2 = out_prefix + ".nonhost.R2.fq";
    std::string t1 = p1 + ".clean.tmp";
    std::string t2 = p2 + ".clean.tmp";
    TempFileGuard g1(t1);
    TempFileGuard g2(t2);

    FastLineReader r1(p1);
    FastLineReader r2(p2);
    FILE* o1 = std::fopen(t1.c_str(), "wb");
    FILE* o2 = std::fopen(t2.c_str(), "wb");
    if (!o1 || !o2) {
        if (o1) std::fclose(o1);
        if (o2) std::fclose(o2);
        throw std::runtime_error("Cannot open clean temp nonhost FASTQ for " + out_prefix);
    }
    std::vector<char> b1(2 * 1024 * 1024), b2(2 * 1024 * 1024);
    std::setvbuf(o1, b1.data(), _IOFBF, b1.size());
    std::setvbuf(o2, b2.data(), _IOFBF, b2.size());

    std::string h1, s1, pl1, q1, h2, s2, pl2, q2;
    uint64_t kept = 0;
    try {
        while (r1.getline(h1) && r2.getline(h2)) {
            if (!r1.getline(s1) || !r1.getline(pl1) || !r1.getline(q1)) break;
            if (!r2.getline(s2) || !r2.getline(pl2) || !r2.getline(q2)) break;
            if (leaks.count(s1) || leaks.count(s2)) continue;
            std::fprintf(o1, "%s\n%s\n%s\n%s\n", h1.c_str(), s1.c_str(), pl1.c_str(), q1.c_str());
            std::fprintf(o2, "%s\n%s\n%s\n%s\n", h2.c_str(), s2.c_str(), pl2.c_str(), q2.c_str());
            kept++;
        }
    } catch (...) {
        std::fclose(o1);
        std::fclose(o2);
        throw;
    }
    if (std::fclose(o1) != 0 || std::fclose(o2) != 0) {
        throw std::runtime_error("Write/close failed for clean temp nonhost FASTQ: " + out_prefix);
    }
    if (std::rename(t1.c_str(), p1.c_str()) != 0) {
        throw std::runtime_error("Failed to atomically replace nonhost R1 FASTQ: " + p1);
    }
    g1.path.clear();
    if (std::rename(t2.c_str(), p2.c_str()) != 0) {
        throw std::runtime_error("Failed to atomically replace nonhost R2 FASTQ: " + p2);
    }
    g2.path.clear();
    return kept;
}

// Process a batch of 1..N metagenome samples:
// - Loads HostSieve & Kraken2 .k2d ONCE (zero cold start!)
// - Pools BOTH R1 and R2 deduplicated microbial candidate mates across ALL samples and runs Tier-2 ONCE!
// - Accumulates HLL10 & finalizes --write-nonhost STRICTLY AFTER Tier-2 leak purging!
inline void run_meta_batch(
    const std::vector<MetaSampleSpec>& samples,
    const MetaConfig& cfg,
    const HostSieve* host_sieve,
    const Kraken2FastDB* k2db
) {
    std::vector<MetaSampleState> states;
    states.reserve(samples.size());
    for (const auto& sp : samples) {
        states.push_back(stream_one_meta_sample(sp, cfg, host_sieve, k2db));
    }

    // Batched Single-Load Tier-2 Exact T2T-CHM13v2 + Vertebrata rDNA + Competitive Fungi Rescue across ALL mates!
    Tier2Stats t2_stats{};
    std::unordered_set<std::string> global_t2_leaks;
    std::unordered_set<std::string> global_t2_rescued;
    if (k2db && cfg.enable_tier2 && (!cfg.tier2.t2t_bt2.empty() || !cfg.tier2.t2t_mmi.empty() || !cfg.tier2.rdna_mmi.empty())) {
        std::unordered_map<std::string, uint8_t> uniq_fungi;
        auto add_mate = [&](const std::string& seq, uint8_t isf) {
            if (seq.empty()) return;
            auto it = uniq_fungi.find(seq);
            if (it == uniq_fungi.end()) uniq_fungi.emplace(seq, isf);
            else if (!isf) it->second = 0; // conservative: if any bacterial call shares this mate, treat as non-fungal
        };
        for (const auto& st : states) {
            for (const auto& mc : st.cand_pairs) {
                uint8_t isf = (k2db->kingdom_of(mc.taxid) == KingdomCode::FUNGI) ? 1 : 0;
                add_mate(mc.seq1, isf);
                add_mate(mc.seq2, isf);
            }
        }
        if (!uniq_fungi.empty()) {
            std::vector<std::string> all_cseqs;
            std::vector<uint8_t> all_isfungi;
            all_cseqs.reserve(uniq_fungi.size());
            all_isfungi.reserve(uniq_fungi.size());
            for (const auto& kv : uniq_fungi) {
                all_cseqs.push_back(kv.first);
                all_isfungi.push_back(kv.second);
            }
            std::vector<uint8_t> rescued_flags;
            auto flags = run_tier2_host_verify(all_cseqs, cfg.tier2, t2_stats, &all_isfungi, &rescued_flags);
            for (size_t i = 0; i < flags.size(); ++i) {
                if (flags[i]) global_t2_leaks.insert(std::move(all_cseqs[i]));
                else if (rescued_flags[i]) global_t2_rescued.insert(std::move(all_cseqs[i]));
            }
        }
    }
    double t2_amortized = states.empty() ? 0.0 : (t2_stats.elapsed_sec / states.size());

    // Finalize & write per-sample reports STRICTLY AFTER Tier-2 filtering
    for (auto& st : states) {
        std::unordered_map<uint32_t, uint64_t> t2_purged_by_tax;
        uint64_t t2_purged_total = 0;
        std::unordered_set<std::string> sample_checked_mates;
        std::unordered_set<std::string> sample_flagged_mates;
        std::unordered_set<std::string> sample_rescued_mates;

        for (const auto& mc : st.cand_pairs) {
            if (!mc.seq1.empty()) sample_checked_mates.insert(mc.seq1);
            if (!mc.seq2.empty()) sample_checked_mates.insert(mc.seq2);
            bool leak1 = !mc.seq1.empty() && global_t2_leaks.count(mc.seq1);
            bool leak2 = !mc.seq2.empty() && global_t2_leaks.count(mc.seq2);
            if (leak1) sample_flagged_mates.insert(mc.seq1);
            if (leak2) sample_flagged_mates.insert(mc.seq2);
            if (!mc.seq1.empty() && global_t2_rescued.count(mc.seq1)) sample_rescued_mates.insert(mc.seq1);
            if (!mc.seq2.empty() && global_t2_rescued.count(mc.seq2)) sample_rescued_mates.insert(mc.seq2);

            if (leak1 || leak2) {
                t2_purged_by_tax[mc.taxid] += mc.pair_count;
                t2_purged_total += mc.pair_count;
                // Ensure purged taxon still appears in audit table with clean_pairs=0, tier2_purged>0
                (void)st.merged_taxa[mc.taxid];
            } else {
                // Clean surviving pair -> accumulate reads, confidence, AND exact post-Tier2 HLL10!
                auto& dst = st.merged_taxa[mc.taxid];
                dst.reads += mc.pair_count;
                dst.conf_sum += mc.conf_sum;
                for (uint64_t h : mc.hit_hashes) dst.hll.add(h);
            }
        }
        size_t s_checked = sample_checked_mates.size();
        size_t s_flagged = sample_flagged_mates.size();
        size_t s_rescued = sample_rescued_mates.size();
        st.cand_pairs.clear();
        st.cand_pairs.shrink_to_fit();

        // Post-Tier2 purge of --write-nonhost paired FASTQs
        if (cfg.write_nonhost_fq && st.nonhost_written > 0 && !global_t2_leaks.empty()) {
            uint64_t cleaned = purge_nonhost_fastq_leaks(st.spec.out_prefix, global_t2_leaks);
            if (cleaned != UINT64_MAX) st.nonhost_written = cleaned;
        }

        if (k2db) {
            struct RankRow {
                uint32_t tid;
                KingdomCode kc;
                uint64_t reads = 0;
                uint64_t t2_purged = 0;
                double conf_sum = 0.0;
                HLL10 hll;
            };
            std::unordered_map<uint32_t, RankRow> genus_map, species_map;
            for (const auto& kv : st.merged_taxa) {
                uint32_t tid = kv.first;
                uint64_t clean_r = kv.second.reads;
                uint64_t purged = 0;
                auto pit = t2_purged_by_tax.find(tid);
                if (pit != t2_purged_by_tax.end()) purged = pit->second;

                uint32_t gid = k2db->genus_of(tid);
                if (gid != 0) {
                    auto& g = genus_map[gid];
                    g.tid = gid; g.kc = k2db->kingdom_of(tid);
                    g.reads += clean_r; g.t2_purged += purged;
                    g.conf_sum += kv.second.conf_sum;
                    if (clean_r > 0) g.hll.merge(kv.second.hll);
                }
                uint32_t sid = k2db->species_of(tid);
                if (sid != 0) {
                    auto& s = species_map[sid];
                    s.tid = sid; s.kc = k2db->kingdom_of(tid);
                    s.reads += clean_r; s.t2_purged += purged;
                    s.conf_sum += kv.second.conf_sum;
                    if (clean_r > 0) s.hll.merge(kv.second.hll);
                }
            }

            auto write_rank_table = [&](const std::string& path, const std::unordered_map<uint32_t, RankRow>& mp) {
                std::vector<const RankRow*> vec;
                vec.reserve(mp.size());
                uint64_t sum_clean = 0;
                for (const auto& kv : mp) {
                    if (kv.second.reads > 0 || kv.second.t2_purged > 0) {
                        vec.push_back(&kv.second);
                        sum_clean += kv.second.reads;
                    }
                }
                std::sort(vec.begin(), vec.end(), [](const RankRow* a, const RankRow* b) {
                    if (a->reads != b->reads) return a->reads > b->reads;
                    return a->tid < b->tid;
                });
                FILE* fp = std::fopen(path.c_str(), "w");
                if (!fp) throw std::runtime_error("Cannot write " + path);
                std::fprintf(fp, "kingdom\ttaxon\ttaxid\tclean_pairs\trel_abund_pct\tuniq_minimizers_HLL\tminimizers_per_pair\tmean_confidence\ttier2_t2t_leaks_purged\tqc_verdict\n");
                for (const auto* r : vec) {
                    double rel = sum_clean > 0 ? 100.0 * r->reads / sum_clean : 0.0;
                    double hll = r->reads > 0 ? r->hll.estimate() : 0.0;
                    double mpr = r->reads > 0 ? hll / r->reads : 0.0;
                    double mc  = r->reads > 0 ? r->conf_sum / r->reads : 0.0;
                    const char* verdict = "PASS_HIGH_CONF";
                    if (r->reads == 0) verdict = "PURGED_HOST_LEAK";
                    else if (r->t2_purged >= 5 && r->t2_purged > r->reads) verdict = "WARN_HOST_CONTAM_TAXON";
                    else if (r->reads >= 10 && hll < 25.0) verdict = "WARN_LOW_KMER_DIVERSITY";
                    else if (mc < 0.15) verdict = "WARN_LOW_CONF";
                    std::fprintf(fp, "%s\t%s\t%llu\t%llu\t%.4f\t%.1f\t%.2f\t%.4f\t%llu\t%s\n",
                                 kingdom_name(r->kc), k2db->name_of(r->tid), (unsigned long long)k2db->ext_id(r->tid),
                                 (unsigned long long)r->reads, rel, hll, mpr, mc, (unsigned long long)r->t2_purged, verdict);
                }
                std::fclose(fp);
            };
            write_rank_table(st.spec.out_prefix + ".genus_table.tsv", genus_map);
            write_rank_table(st.spec.out_prefix + ".species_table.tsv", species_map);
        }

        double sec_total = st.sec_stream + t2_amortized;
        uint64_t clean_mic = (st.k2_microbe_pairs > t2_purged_total) ? (st.k2_microbe_pairs - t2_purged_total) : 0;
        {
            FILE* fp = std::fopen((st.spec.out_prefix + ".summary.json").c_str(), "w");
            if (fp) {
                std::fprintf(fp, "{\n");
                std::fprintf(fp, "  \"sample_id\": \"%s\",\n", st.spec.sample_id.c_str());
                std::fprintf(fp, "  \"threads\": %d,\n", cfg.threads);
                std::fprintf(fp, "  \"total_pairs\": %llu,\n", (unsigned long long)st.total_pairs);
                std::fprintf(fp, "  \"qc_dropped_pairs\": %llu,\n", (unsigned long long)st.qc_dropped);
                std::fprintf(fp, "  \"tier1_host_removed_pairs\": %llu,\n", (unsigned long long)st.t1_host_pairs);
                std::fprintf(fp, "  \"k2_host_removed_pairs\": %llu,\n", (unsigned long long)st.k2_host_pairs);
                std::fprintf(fp, "  \"tier2_t2t_checked_unique\": %zu,\n", s_checked);
                std::fprintf(fp, "  \"tier2_t2t_flagged_unique\": %zu,\n", s_flagged);
                std::fprintf(fp, "  \"tier2_fungi_rescued_unique\": %zu,\n", s_rescued);
                std::fprintf(fp, "  \"tier2_truncated\": %s,\n", st.tier2_truncated ? "true" : "false");
                std::fprintf(fp, "  \"tier2_t2t_host_leaks_purged_pairs\": %llu,\n", (unsigned long long)t2_purged_total);
                std::fprintf(fp, "  \"clean_microbe_pairs\": %llu,\n", (unsigned long long)clean_mic);
                std::fprintf(fp, "  \"unclassified_pairs\": %llu,\n", (unsigned long long)st.k2_unclass_pairs);
                std::fprintf(fp, "  \"nonhost_written_pairs\": %llu,\n", (unsigned long long)st.nonhost_written);
                std::fprintf(fp, "  \"sec_stream_dehost_classify\": %.3f,\n", st.sec_stream);
                std::fprintf(fp, "  \"sec_tier2_t2t_amortized\": %.3f,\n", t2_amortized);
                std::fprintf(fp, "  \"sec_total\": %.3f,\n", sec_total);
                std::fprintf(fp, "  \"throughput_pairs_per_sec\": %.1f\n", sec_total > 0 ? st.total_pairs / sec_total : 0.0);
                std::fprintf(fp, "}\n");
                std::fclose(fp);
            }
        }
        std::fprintf(stderr, "[META:%s] stream=%.2fs + T2_amort=%.2fs = %.2fs | pairs=%llu (%.0f pairs/s) | T1_host=%llu | K2_host=%llu | T2_leaks=%llu | clean_microbe=%llu\n",
                     st.spec.sample_id.c_str(), st.sec_stream, t2_amortized, sec_total,
                     (unsigned long long)st.total_pairs, sec_total > 0 ? st.total_pairs / sec_total : 0.0,
                     (unsigned long long)st.t1_host_pairs, (unsigned long long)st.k2_host_pairs,
                     (unsigned long long)t2_purged_total, (unsigned long long)clean_mic);
    }
    if (samples.size() > 1) {
        std::fprintf(stderr, "[META-BATCH] %zu samples | Shared Tier-2 checked %zu unique mates, flagged host=%zu rdna=%zu fungi_rescued=%zu in %.2fs\n",
                     samples.size(), t2_stats.unique_seqs_checked, t2_stats.unique_seqs_flagged_host,
                     t2_stats.unique_seqs_flagged_rdna, t2_stats.unique_seqs_fungi_rescued, t2_stats.elapsed_sec);
    }
}

} // namespace malign
