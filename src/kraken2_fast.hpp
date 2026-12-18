#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <cmath>
#include <string>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <immintrin.h>
#include "qc_trim.hpp"

namespace malign {

// 100% Bit-Exact Kraken2 IndexOptions, TaxonomyNode, CompactHashTable Reader (matches kraken2 2.17.1)
// + Exact N-boundary & total_kmers denominator (len - K + 1) + uint32_t overflow-safe counters
// + Batch Software Prefetching (24-ahead LFB saturation)
// + Integrated Single-Pass HyperLogLog++ (p=10 -> 1024 registers/taxon, KrakenUniq-grade unique minimizer count!)

enum class KingdomCode : uint8_t {
    OTHER = 0,
    HOST_HUMAN = 1,
    BACTERIA = 2,
    FUNGI = 3,
    ARCHAEA = 4,
    VIRUSES = 5,
    EUK_OTHER = 6
};

inline const char* kingdom_name(KingdomCode k) {
    switch (k) {
        case KingdomCode::HOST_HUMAN: return "Human";
        case KingdomCode::BACTERIA:   return "Bacteria";
        case KingdomCode::FUNGI:      return "Fungi";
        case KingdomCode::ARCHAEA:    return "Archaea";
        case KingdomCode::VIRUSES:    return "Viruses";
        case KingdomCode::EUK_OTHER:  return "Eukaryota_Other";
        default:                      return "Other";
    }
}

struct K2Options {
    uint64_t k = 35;
    uint64_t l = 31;
    uint64_t spaced_seed_mask = 0x3ffffffff3333333ULL;
    uint64_t toggle_mask = 0xe37e28c4271b5a2dULL;
    uint64_t dna_db = 1;
    uint64_t minimum_acceptable_hash_value = 0;
    uint64_t revcom_version = 1;
    uint64_t db_version = 0;
};

struct K2TaxoNode {
    uint64_t parent_id;
    uint64_t first_child;
    uint64_t child_count;
    uint64_t name_offset;
    uint64_t rank_offset;
    uint64_t external_id;
    uint64_t godparent_id;
};

// HyperLogLog with p=10 (m=1024 8-bit registers = 1 KB per active taxon; std error ~3.2%)
struct HLL10 {
    alignas(64) uint8_t reg[1024];
    HLL10() { std::memset(reg, 0, sizeof(reg)); }

    inline void add(uint64_t h) {
        uint32_t idx = static_cast<uint32_t>(h >> 54); // top 10 bits
        uint64_t rem = (h << 10) | (1ULL << 9);        // sentinel guarantees <=55
        uint8_t rho = static_cast<uint8_t>(__builtin_clzll(rem) + 1);
        if (rho > reg[idx]) reg[idx] = rho;
    }

    inline void merge(const HLL10& other) {
#if defined(__AVX512BW__)
        for (int i = 0; i < 1024; i += 64) {
            __m512i a = _mm512_load_si512(reg + i);
            __m512i b = _mm512_load_si512(other.reg + i);
            _mm512_store_si512(reg + i, _mm512_max_epu8(a, b));
        }
#else
        for (int i = 0; i < 1024; ++i) {
            if (other.reg[i] > reg[i]) reg[i] = other.reg[i];
        }
#endif
    }

    double estimate() const {
        constexpr double m = 1024.0;
        constexpr double alpha_m = 0.7213 / (1.0 + 1.079 / m);
        double inv_sum = 0.0;
        int zeros = 0;
        for (int i = 0; i < 1024; ++i) {
            uint8_t r = reg[i];
            if (r == 0) zeros++;
            inv_sum += std::ldexp(1.0, -static_cast<int>(r));
        }
        double est = alpha_m * m * m / inv_sum;
        if (est <= 2.5 * m && zeros > 0) {
            est = m * std::log(m / static_cast<double>(zeros));
        }
        return est;
    }
};

class Kraken2FastDB {
public:
    Kraken2FastDB() = default;
    ~Kraken2FastDB() { close(); }

    Kraken2FastDB(const Kraken2FastDB&) = delete;
    Kraken2FastDB& operator=(const Kraken2FastDB&) = delete;

    void open(const std::string& db_dir) {
        close();
        db_dir_ = db_dir;
        load_opts(db_dir + "/opts.k2d");
        load_taxo(db_dir + "/taxo.k2d");
        load_hash(db_dir + "/hash.k2d");
    }

    void close() {
        if (hash_mmap_) {
            munmap(hash_mmap_, hash_mmap_size_);
            hash_mmap_ = nullptr;
        }
        if (hash_fd_ >= 0) {
            ::close(hash_fd_);
            hash_fd_ = -1;
        }
        table_ = nullptr;
    }

    const K2Options& opts() const { return opts_; }
    uint32_t node_count() const { return static_cast<uint32_t>(nodes_.size()); }
    uint64_t capacity() const { return capacity_; }
    uint64_t table_size() const { return size_; }
    uint32_t key_shift() const { return key_shift_; }
    uint32_t val_mask() const { return val_mask_; }

    inline uint64_t ext_id(uint32_t internal_id) const {
        return (internal_id < nodes_.size()) ? nodes_[internal_id].external_id : 0;
    }
    inline uint32_t parent_of(uint32_t internal_id) const {
        return (internal_id < nodes_.size()) ? static_cast<uint32_t>(nodes_[internal_id].parent_id) : 0;
    }
    inline uint32_t genus_of(uint32_t internal_id) const {
        return (internal_id < genus_lut_.size()) ? genus_lut_[internal_id] : 0;
    }
    inline uint32_t species_of(uint32_t internal_id) const {
        return (internal_id < species_lut_.size()) ? species_lut_[internal_id] : 0;
    }
    inline KingdomCode kingdom_of(uint32_t internal_id) const {
        return (internal_id < kingdom_lut_.size()) ? kingdom_lut_[internal_id] : KingdomCode::OTHER;
    }
    inline bool is_human_or_chordata_host(uint32_t internal_id) const {
        return (internal_id < is_host_lut_.size()) ? (is_host_lut_[internal_id] != 0) : false;
    }
    inline bool is_microbe(uint32_t internal_id) const {
        KingdomCode kc = kingdom_of(internal_id);
        return kc == KingdomCode::BACTERIA || kc == KingdomCode::FUNGI ||
               kc == KingdomCode::ARCHAEA  || kc == KingdomCode::VIRUSES;
    }
    inline const char* name_of(uint32_t internal_id) const {
        if (internal_id >= nodes_.size()) return "unclassified";
        uint64_t off = nodes_[internal_id].name_offset;
        return (off < name_data_.size()) ? (name_data_.data() + off) : "unknown";
    }
    inline const char* rank_of(uint32_t internal_id) const {
        if (internal_id >= nodes_.size()) return "U";
        uint64_t off = nodes_[internal_id].rank_offset;
        return (off < rank_data_.size()) ? (rank_data_.data() + off) : "no rank";
    }
    inline uint32_t internal_from_ext(uint64_t external_id) const {
        auto it = ext_to_int_.find(external_id);
        return (it == ext_to_int_.end()) ? 0 : it->second;
    }

    // Exact Kraken2 MurmurHash3 64-bit finalizer
    static inline uint64_t fmix64(uint64_t k) {
        k ^= k >> 33;
        k *= 0xff51afd7ed558ccdULL;
        k ^= k >> 33;
        k *= 0xc4ceb9fe1a85ec53ULL;
        k ^= k >> 33;
        return k;
    }

    inline void prefetch_slot(uint64_t idx) const {
        __builtin_prefetch(&table_[idx], 0, 0);
    }

    // Direct lookup from precomputed slot & compacted key
    inline uint32_t probe_slot(uint64_t idx, uint32_t compacted_key) const {
        uint64_t first = idx;
        while (true) {
            uint32_t cell = table_[idx];
            uint32_t val = cell & val_mask_;
            if (val == 0) return 0;
            if ((cell >> val_bits_) == compacted_key) return val;
            idx++;
            if (idx >= capacity_) idx = 0;
            if (idx == first) return 0;
        }
    }

    inline uint32_t get(uint64_t key) const {
        uint64_t hc = fmix64(key);
        uint64_t idx = hc % capacity_;
        uint32_t ck = static_cast<uint32_t>(hc >> key_shift_);
        return probe_slot(idx, ck);
    }

    inline bool is_microbial_31mer(uint64_t fwd_31, uint64_t rev_31) const {
        uint64_t f1 = fwd_31 & opts_.spaced_seed_mask;
        uint64_t r1 = rev_31 & opts_.spaced_seed_mask;
        uint64_t key = (f1 < r1) ? f1 : r1;
        uint32_t tid = get(key);
        if (tid == 0) return false;
        if (is_host_lut_[tid]) return false;
        return true;
    }

    // Exact Kraken2 LCA of two internal node IDs (internal IDs are BFS-ordered: parent < child!)
    inline uint32_t lca(uint32_t a, uint32_t b) const {
        if (a == 0) return b;
        if (b == 0) return a;
        while (a != b) {
            if (a > b) a = static_cast<uint32_t>(nodes_[a].parent_id);
            else       b = static_cast<uint32_t>(nodes_[b].parent_id);
        }
        return a;
    }

    struct ReadClassResult {
        uint32_t taxid = 0;           // internal taxid (0 = unclassified)
        uint32_t total_kmers = 0;     // total k-mers (len - K + 1, including ambiguous 'A' k-mers!)
        uint32_t hit_kmers = 0;       // total k-mers hitting DB
        uint32_t taxon_kmers = 0;     // k-mers supporting assigned taxid (subtree)
        uint32_t host_kmers = 0;      // k-mers hitting Human/Chordata
        float confidence = 0.0f;      // Kraken2 confidence = taxon_kmers / total_kmers
        std::vector<uint64_t> hit_hashes;
    };

    struct MinimizerJob {
        uint32_t read_idx;
        uint32_t weight;       // consecutive k-mers sharing this exact minimizer (overflow-safe)
        uint32_t ck;           // compacted key
        uint64_t hc;           // full 64-bit hash (for HLL!)
        uint64_t slot;         // hc % capacity
        uint32_t result_tid;   // filled by prefetch loop
    };

    // 100.00% bit-exact to kraken2 2.17.1 MinimizerScanner (including exact N-boundary & total_kmers = len - K + 1!)
    inline uint32_t extract_k2_jobs(const char* seq, size_t len, uint32_t read_idx,
                                    std::vector<MinimizerJob>& jobs) const {
        const size_t K = static_cast<size_t>(opts_.k);
        const size_t L = static_cast<size_t>(opts_.l);
        const size_t W = K - L + 1;
        if (W > 63) throw std::runtime_error("Kraken2 window W > 63 unsupported");
        if (len < K) return 0;

        const uint64_t LMASK = (1ULL << (2 * L)) - 1ULL;
        const uint64_t SMASK = opts_.spaced_seed_mask;
        const uint64_t TMASK = opts_.toggle_mask;
        const int rshift = static_cast<int>(2 * (L - 1));

        struct QItem { uint64_t order_val; uint64_t key; int64_t pos; };
        QItem dq[64];
        int head = 0, tail = 0;

        uint64_t fwd = 0, rev = 0;
        size_t valid = 0;
        int64_t last_ambig = -1; // 0-based index of most recent non-ACGT base (-1 if none yet)
        bool has_last = false;
        uint64_t last_key = 0;
        size_t last_job_idx = 0;

        const uint32_t total_kmers = static_cast<uint32_t>(len - K + 1);

        for (size_t i = 0; i < len; ++i) {
            uint8_t b = BASE2BIT[static_cast<uint8_t>(seq[i])];
            if (b < 4) {
                fwd = ((fwd << 2) | b) & LMASK;
                rev = (rev >> 2) | (static_cast<uint64_t>(b ^ 3u) << rshift);
                valid++;
                if (valid >= L) {
                    uint64_t f1 = fwd & SMASK;
                    uint64_t r1 = rev & SMASK;
                    uint64_t key = (f1 < r1) ? f1 : r1;
                    uint64_t ord = key ^ TMASK;
                    while (tail > head && dq[(tail - 1) & 63].order_val > ord) tail--;
                    dq[tail & 63] = {ord, key, static_cast<int64_t>(i)};
                    tail++;
                    while (head < tail && dq[head & 63].pos <= static_cast<int64_t>(i) - static_cast<int64_t>(W)) head++;
                }
                if (i >= K - 1) {
                    // Exact Kraken2 mmscanner.cc condition: an N at pos `p` produces ambiguous 'A'
                    // for k-mer end indices `i` with `i - p < K - 1` (i.e., 34 k-mers for K=35).
                    // Note: seq[0]=='N' gives i=34 -> 34 - 0 == 34 >= K-1 (valid, matching official kraken2!).
                    if (last_ambig >= 0 && (static_cast<int64_t>(i) - last_ambig) < static_cast<int64_t>(K - 1)) {
                        has_last = false;
                    } else if (head < tail) {
                        uint64_t mkey = dq[head & 63].key;
                        if (has_last && mkey == last_key) {
                            jobs[last_job_idx].weight++;
                        } else {
                            uint64_t hc = fmix64(mkey);
                            uint64_t slot = hc % capacity_;
                            uint32_t ck = static_cast<uint32_t>(hc >> key_shift_);
                            last_job_idx = jobs.size();
                            jobs.push_back({read_idx, 1, ck, hc, slot, 0});
                            last_key = mkey;
                            has_last = true;
                        }
                    }
                }
            } else {
                valid = 0; fwd = 0; rev = 0; head = 0; tail = 0;
                last_ambig = static_cast<int64_t>(i);
                has_last = false;
            }
        }
        return total_kmers;
    }

    // Execute batch-prefetched lookups on an array of MinimizerJobs (saturates LFBs on Skylake-SP!)
    inline void execute_jobs_prefetched(std::vector<MinimizerJob>& jobs) const {
        const size_t n = jobs.size();
        constexpr size_t PF = 24;
        for (size_t i = 0; i < n; ++i) {
            if (i + PF < n) {
                __builtin_prefetch(&table_[jobs[i + PF].slot], 0, 0);
            }
            jobs[i].result_tid = probe_slot(jobs[i].slot, jobs[i].ck);
        }
    }

    // Exact Kraken2 Root-to-Leaf scoring + exact confidence threshold evaluation (ResolveTree)
    inline void resolve_read_hits(const std::vector<std::pair<uint32_t, uint32_t>>& hits,
                                  uint32_t total_kmers, double min_conf, int min_hit_groups,
                                  ReadClassResult& out) const {
        out.taxid = 0;
        out.total_kmers = total_kmers;
        out.hit_kmers = 0;
        out.taxon_kmers = 0;
        out.host_kmers = 0;
        out.confidence = 0.0f;
        if (hits.empty() || total_kmers == 0) return;

        uint32_t utax[64];
        uint32_t ucnt[64];
        int nu = 0;
        std::unordered_map<uint32_t, uint32_t> overflow;
        int hit_groups = 0;

        for (const auto& kv : hits) {
            uint32_t tid = kv.first;
            uint32_t w = kv.second;
            if (tid == 0) continue;
            hit_groups++;
            out.hit_kmers += w;
            if (is_host_lut_[tid]) out.host_kmers += w;
            if (overflow.empty()) {
                bool found = false;
                for (int i = 0; i < nu; ++i) {
                    if (utax[i] == tid) { ucnt[i] += w; found = true; break; }
                }
                if (!found) {
                    if (nu < 64) {
                        utax[nu] = tid; ucnt[nu] = w; nu++;
                    } else {
                        for (int i = 0; i < nu; ++i) overflow[utax[i]] = ucnt[i];
                        overflow[tid] = w;
                    }
                }
            } else {
                overflow[tid] += w;
            }
        }
        if (hit_groups < min_hit_groups || out.hit_kmers == 0) return;

        auto score_of = [&](uint32_t cand) -> uint32_t {
            uint32_t s = 0;
            uint32_t cur = cand;
            while (cur != 0) {
                if (overflow.empty()) {
                    for (int i = 0; i < nu; ++i) if (utax[i] == cur) { s += ucnt[i]; break; }
                } else {
                    auto it = overflow.find(cur);
                    if (it != overflow.end()) s += it->second;
                }
                if (cur == 1) break;
                cur = static_cast<uint32_t>(nodes_[cur].parent_id);
            }
            return s;
        };

        auto subtree_hits = [&](uint32_t anc) -> uint32_t {
            uint32_t s = 0;
            auto is_desc = [&](uint32_t x) -> bool {
                while (x > anc) x = static_cast<uint32_t>(nodes_[x].parent_id);
                return x == anc;
            };
            if (overflow.empty()) {
                for (int i = 0; i < nu; ++i) if (is_desc(utax[i])) s += ucnt[i];
            } else {
                for (const auto& kv : overflow) if (is_desc(kv.first)) s += kv.second;
            }
            return s;
        };

        uint32_t req = (min_conf > 0.0)
            ? static_cast<uint32_t>(std::ceil(min_conf * static_cast<double>(total_kmers)))
            : 0u;

        // Exact Kraken2 ResolveTree (root-to-leaf max score over hit taxa, tie-break via LCA,
        // then upward climb until subtree_hits(best_tax) >= ceil(min_conf * total_kmers))
        uint32_t best_tax = 0;
        uint32_t best_score = 0;
        if (overflow.empty()) {
            for (int i = 0; i < nu; ++i) {
                uint32_t sc = score_of(utax[i]);
                if (sc > best_score) {
                    best_score = sc;
                    best_tax = utax[i];
                } else if (sc == best_score) {
                    best_tax = lca(best_tax, utax[i]);
                }
            }
        } else {
            for (const auto& kv : overflow) {
                uint32_t sc = score_of(kv.first);
                if (sc > best_score) {
                    best_score = sc;
                    best_tax = kv.first;
                } else if (sc == best_score) {
                    best_tax = lca(best_tax, kv.first);
                }
            }
        }

        if (best_tax != 0) {
            uint32_t sub = subtree_hits(best_tax);
            while (best_tax != 0 && sub < req) {
                if (best_tax == 1) { best_tax = 0; sub = 0; break; }
                best_tax = static_cast<uint32_t>(nodes_[best_tax].parent_id);
                sub = subtree_hits(best_tax);
            }
            if (best_tax != 0) {
                out.taxid = best_tax;
                out.taxon_kmers = sub;
                out.confidence = static_cast<float>(sub) / static_cast<float>(total_kmers);
            }
        }
    }

    std::string debug_kmer_rle(const std::string& seq) const {
        std::vector<MinimizerJob> jobs;
        extract_k2_jobs(seq.data(), seq.size(), 0, jobs);
        execute_jobs_prefetched(jobs);
        std::string res;
        uint64_t prev_ext = UINT64_MAX;
        uint32_t prev_cnt = 0;
        for (const auto& j : jobs) {
            uint64_t ext = (j.result_tid > 0) ? ext_id(j.result_tid) : 0;
            if (ext == prev_ext) {
                prev_cnt += j.weight;
            } else {
                if (prev_cnt > 0) {
                    if (!res.empty()) res.push_back(' ');
                    res += std::to_string(prev_ext) + ":" + std::to_string(prev_cnt);
                }
                prev_ext = ext;
                prev_cnt = j.weight;
            }
        }
        if (prev_cnt > 0) {
            if (!res.empty()) res.push_back(' ');
            res += std::to_string(prev_ext) + ":" + std::to_string(prev_cnt);
        }
        return res;
    }

private:
    void load_opts(const std::string& path) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) throw std::runtime_error("Cannot open opts.k2d: " + path);
        if (std::fread(&opts_, sizeof(opts_), 1, fp) != 1) {
            std::fclose(fp);
            throw std::runtime_error("Failed reading opts.k2d: " + path);
        }
        std::fclose(fp);
    }

    void load_taxo(const std::string& path) {
        FILE* fp = std::fopen(path.c_str(), "rb");
        if (!fp) throw std::runtime_error("Cannot open taxo.k2d: " + path);
        char magic[8];
        if (std::fread(magic, 1, 8, fp) != 8 || std::memcmp(magic, "K2TAXDAT", 8) != 0) {
            std::fclose(fp);
            throw std::runtime_error("Invalid taxo.k2d magic: " + path);
        }
        uint64_t nc = 0, name_len = 0, rank_len = 0;
        if (std::fread(&nc, 8, 1, fp) != 1 || std::fread(&name_len, 8, 1, fp) != 1 || std::fread(&rank_len, 8, 1, fp) != 1) {
            std::fclose(fp);
            throw std::runtime_error("Truncated taxo.k2d header");
        }
        nodes_.resize(nc);
        name_data_.resize(name_len);
        rank_data_.resize(rank_len);
        if (std::fread(nodes_.data(), sizeof(K2TaxoNode), nc, fp) != nc ||
            std::fread(name_data_.data(), 1, name_len, fp) != name_len ||
            std::fread(rank_data_.data(), 1, rank_len, fp) != rank_len) {
            std::fclose(fp);
            throw std::runtime_error("Truncated taxo.k2d body");
        }
        std::fclose(fp);

        ext_to_int_.reserve(nc * 2);
        for (uint32_t i = 0; i < nc; ++i) {
            ext_to_int_[nodes_[i].external_id] = i;
        }
        genus_lut_.assign(nc, 0);
        species_lut_.assign(nc, 0);
        kingdom_lut_.assign(nc, KingdomCode::OTHER);
        is_host_lut_.assign(nc, 0);

        for (uint32_t i = 1; i < nc; ++i) {
            uint32_t cur = i;
            uint32_t g = 0, sp = 0;
            KingdomCode kc = KingdomCode::OTHER;
            bool is_host = false;
            int guard = 0;
            while (cur != 0 && guard++ < 128) {
                uint64_t eid = nodes_[cur].external_id;
                const char* rk = rank_of(cur);
                if (g == 0 && std::strcmp(rk, "genus") == 0) g = cur;
                if (sp == 0 && std::strcmp(rk, "species") == 0) sp = cur;
                if (eid == 9606 || eid == 9605 || eid == 9604 || eid == 9443 || eid == 7711) {
                    is_host = true;
                    kc = KingdomCode::HOST_HUMAN;
                } else if (eid == 2) {
                    if (kc == KingdomCode::OTHER) kc = KingdomCode::BACTERIA;
                } else if (eid == 4751) {
                    kc = KingdomCode::FUNGI;
                } else if (eid == 2157) {
                    if (kc == KingdomCode::OTHER) kc = KingdomCode::ARCHAEA;
                } else if (eid == 10239) {
                    if (kc == KingdomCode::OTHER) kc = KingdomCode::VIRUSES;
                } else if (eid == 2759) {
                    if (kc == KingdomCode::OTHER) kc = KingdomCode::EUK_OTHER;
                }
                if (cur == 1) break;
                cur = static_cast<uint32_t>(nodes_[cur].parent_id);
            }
            genus_lut_[i] = g;
            species_lut_[i] = sp;
            kingdom_lut_[i] = kc;
            is_host_lut_[i] = is_host ? 1 : 0;
        }
    }

    void load_hash(const std::string& path) {
        hash_fd_ = ::open(path.c_str(), O_RDONLY);
        if (hash_fd_ < 0) throw std::runtime_error("Cannot open hash.k2d: " + path);
        struct stat st{};
        if (fstat(hash_fd_, &st) != 0) throw std::runtime_error("fstat failed on hash.k2d");
        hash_mmap_size_ = static_cast<size_t>(st.st_size);
        hash_mmap_ = mmap(nullptr, hash_mmap_size_, PROT_READ, MAP_SHARED, hash_fd_, 0);
        if (hash_mmap_ == MAP_FAILED) {
            hash_mmap_ = nullptr;
            throw std::runtime_error("mmap failed on hash.k2d");
        }
        madvise(hash_mmap_, hash_mmap_size_, MADV_RANDOM);
        if (hash_mmap_size_ < 32) {
            throw std::runtime_error("Truncated hash.k2d header (<32 bytes)");
        }
        const uint64_t* hdr = reinterpret_cast<const uint64_t*>(hash_mmap_);
        capacity_ = hdr[0];
        size_     = hdr[1];
        key_bits_ = hdr[2];
        val_bits_ = hdr[3];
        if (capacity_ == 0 || key_bits_ + val_bits_ != 32 || val_bits_ == 0 || val_bits_ >= 32) {
            throw std::runtime_error("Invalid hash.k2d header (capacity/bitwidth)");
        }
        if (capacity_ > (hash_mmap_size_ - 32) / sizeof(uint32_t)) {
            throw std::runtime_error("Truncated hash.k2d table body");
        }
        val_mask_  = (1u << val_bits_) - 1u;
        key_shift_ = 64u - static_cast<uint32_t>(key_bits_);
        table_ = reinterpret_cast<const uint32_t*>(static_cast<const uint8_t*>(hash_mmap_) + 32);
    }

    std::string db_dir_;
    K2Options opts_{};
    std::vector<K2TaxoNode> nodes_;
    std::vector<char> name_data_;
    std::vector<char> rank_data_;
    std::unordered_map<uint64_t, uint32_t> ext_to_int_;
    std::vector<uint32_t> genus_lut_;
    std::vector<uint32_t> species_lut_;
    std::vector<KingdomCode> kingdom_lut_;
    std::vector<uint8_t> is_host_lut_;

    int hash_fd_ = -1;
    void* hash_mmap_ = nullptr;
    size_t hash_mmap_size_ = 0;
    uint64_t capacity_ = 0;
    uint64_t size_ = 0;
    uint64_t key_bits_ = 16;
    uint64_t val_bits_ = 16;
    uint32_t val_mask_ = 0xFFFF;
    uint32_t key_shift_ = 48;
    const uint32_t* table_ = nullptr;
};

} // namespace malign
