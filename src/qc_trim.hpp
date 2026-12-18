#pragma once
#include <cstdint>
#include <cstring>
#include <string>
#include <string_view>
#include <array>
#include <algorithm>

namespace malign {

struct QCConfig {
    int headcrop = 0;                   // e.g., 20 for 16S primer, 17 for 18S primer
    int min_len = 50;                   // minimum clean sequence length after trimming
    int min_qual = 15;                  // 4bp sliding window mean Phred threshold (Trimmomatic-style)
    bool trim_adapters = true;          // Illumina TruSeq + Nextera + 10x TSO
    bool trim_amplicon_primers = false; // 16S/18S primer RC anchors (ON for sc-fastq/sc-bam, OFF for shotgun meta)
    bool dust_filter = true;            // length-invariant triplet SDUST low-complexity filter
    double max_dust_score = 2.0;        // maps to P_tri <= 0.15 (equiv. SDUST=20 at W=64; high-GC safe)
    bool trim_poly = true;              // 3' poly-A/T/G tail trimming (>=10bp homopolymer)
};

enum class QCRejectReason : uint8_t {
    PASS = 0,
    TOO_SHORT = 1,
    LOW_COMPLEXITY = 2,
    HIGH_N = 3
};

// Fast 2-bit DNA encoding: A=0, C=1, G=2, T=3, invalid=4
alignas(64) inline constexpr uint8_t BASE2BIT[256] = {
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4, // A,C,G,T (U=ambig, matching K2 DNA)
    4,0,4,1,4,4,4,2,4,4,4,4,4,4,4,4, 4,4,4,4,3,4,4,4,4,4,4,4,4,4,4,4, // a,c,g,t (u=ambig, matching K2 DNA)
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
    4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4, 4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,4,
};

struct AdapterAnchor {
    const char* seq;
    size_t len;
};

inline constexpr AdapterAnchor ADAPTER_ANCHORS[] = {
    {"AGATCGGAAGAGC", 13}, // 0: Illumina TruSeq Universal / Index (allows 1-mm)
    {"GATCGGAAGAGCG", 13}, // 1: Shifted TruSeq
    {"CTGTCTCTTATAC", 13}, // 2: Nextera Transposase
    {"AGATGTGTATAAG", 13}, // 3: Nextera RC
    {"AAGCAGTGGTATC", 13}, // 4: 10x TSO forward
    {"CCCATGTACTCTG", 13}, // 5: 10x TSO RC
    {"TTTCTTATATGGG", 13}, // 6: 10x 5' TSO core
    {"CCCATATAAGAAA", 13}, // 7: 10x 5' TSO RC (allows 1-mm)
    {"GTGACTGGAGTTC", 13}, // 8: TruSeq R2
    {"TACACTCTTTCCC", 13}, // 9: TruSeq R1
    {"GTCGTCAGCTCGT", 13}, // 10: RC of 16S primer (amplicon-only)
    {"AGGAAAAGAAACC", 13}, // 11: RC of 18S primer (amplicon-only)
};

// L2-cache-resident 64KB 8-mer bitmask lookup table (1 array load per base -> 20-50x faster!)
struct AdapterLUT {
    uint16_t mask[65536];

    AdapterLUT() {
        std::memset(mask, 0, sizeof(mask));
        auto enc8 = [](const char* s) -> uint16_t {
            uint16_t w = 0;
            for (int i = 0; i < 8; ++i) w = static_cast<uint16_t>((w << 2) | BASE2BIT[static_cast<uint8_t>(s[i])]);
            return w;
        };
        constexpr size_t NA = sizeof(ADAPTER_ANCHORS) / sizeof(ADAPTER_ANCHORS[0]);
        for (size_t a = 0; a < NA; ++a) {
            uint16_t w = enc8(ADAPTER_ANCHORS[a].seq);
            mask[w] |= static_cast<uint16_t>(1u << a);
            if (a == 0 || a == 7) {
                for (int p = 0; p < 8; ++p) {
                    int sh = 2 * p;
                    for (uint16_t alt = 1; alt <= 3; ++alt) {
                        mask[w ^ (alt << sh)] |= static_cast<uint16_t>(1u << a);
                    }
                }
            }
        }
    }
};

inline const AdapterLUT& get_adapter_lut() {
    static const AdapterLUT lut;
    return lut;
}

// Single-pass O(L) adapter/TSO scanner using L2-cached 8-mer table!
inline size_t find_adapter_pos(const char* seq, size_t len, bool include_amplicon_primers = false) {
    if (len < 11) return len;
    const uint16_t* lut = get_adapter_lut().mask;
    const uint16_t allowed_mask = include_amplicon_primers ? 0x0FFFu : 0x03FFu;
    uint16_t w = 0;
    int valid = 0;

    for (size_t i = 0; i < len; ++i) {
        uint8_t b = BASE2BIT[static_cast<uint8_t>(seq[i])];
        if (b < 4) {
            w = static_cast<uint16_t>((w << 2) | b);
            valid++;
            if (valid >= 8) {
                uint16_t m = static_cast<uint16_t>(lut[w] & allowed_mask);
                if (__builtin_expect(m != 0, 0)) {
                    size_t start = i - 7;
                    size_t rem = len - start;
                    if (rem >= 10) {
                        while (m) {
                            int a = __builtin_ctz(m);
                            m &= static_cast<uint16_t>(m - 1);
                            const char* pat = ADAPTER_ANCHORS[a].seq;
                            size_t cmp_len = std::min<size_t>(rem, 11);
                            int mm = 0;
                            int max_mm = (a == 0 || a == 7) ? 1 : 0;
                            for (size_t j = 0; j < cmp_len; ++j) {
                                mm += ((seq[start + j] & ~32) != pat[j]);
                                if (mm > max_mm) break;
                            }
                            if (mm <= max_mm) return start;
                        }
                    }
                }
            }
        } else {
            valid = 0;
            w = 0;
        }
    }
    return len;
}

// Length-invariant SDUST-equivalent 64-bin triplet collision probability (high-GC bacteria safe!)
inline bool passes_complexity(const char* seq, size_t len, double max_dust_score) {
    if (len < 20) return false;
    uint32_t tri[64] = {0};
    uint32_t base_cnt[4] = {0, 0, 0, 0};
    uint32_t n_cnt = 0;
    uint32_t valid_tri = 0;
    uint32_t code = 0;
    int run_valid = 0;
    for (size_t i = 0; i < len; ++i) {
        uint8_t b = BASE2BIT[static_cast<uint8_t>(seq[i])];
        if (b < 4) {
            base_cnt[b]++;
            code = ((code << 2) | b) & 63u;
            run_valid++;
            if (run_valid >= 3) {
                tri[code]++;
                valid_tri++;
            }
        } else {
            n_cnt++;
            run_valid = 0;
        }
    }
    if (n_cnt * 10 > len) return false;
    uint32_t max_b = std::max({base_cnt[0], base_cnt[1], base_cnt[2], base_cnt[3]});
    if (max_b * 5 > len * 4) return false;
    if (valid_tri < 10) return false;
    double sum_pairs = 0.0;
    for (int i = 0; i < 64; ++i) {
        uint32_t c = tri[i];
        if (c > 1) sum_pairs += 0.5 * static_cast<double>(c) * static_cast<double>(c - 1);
    }
    double total_pairs = 0.5 * static_cast<double>(valid_tri) * static_cast<double>(valid_tri - 1);
    double p_tri = sum_pairs / total_pairs;
    double p_thresh = max_dust_score * 0.075;
    return p_tri <= p_thresh;
}

struct TrimSlice {
    size_t start = 0;
    size_t len = 0;
    QCRejectReason reason = QCRejectReason::PASS;
};

inline TrimSlice trim_and_qc(std::string_view seq, std::string_view qual, const QCConfig& cfg) {
    size_t start = static_cast<size_t>(cfg.headcrop);
    size_t end = seq.size();
    if (start >= end) return {0, 0, QCRejectReason::TOO_SHORT};

    // 1. Quality trimming (leading/trailing Q3 + 4bp sliding window Q15)
    if (qual.size() == seq.size() && cfg.min_qual > 0) {
        while (start < end && (qual[start] - 33) < 3) start++;
        while (end > start && (qual[end - 1] - 33) < 3) end--;
        if (end - start >= 4) {
            int wsum = (qual[start]-33) + (qual[start+1]-33) + (qual[start+2]-33) + (qual[start+3]-33);
            const int thresh = cfg.min_qual * 4;
            if (wsum < thresh) {
                end = start;
            } else {
                for (size_t i = start + 4; i < end; ++i) {
                    wsum += (qual[i] - 33) - (qual[i - 4] - 33);
                    if (wsum < thresh) {
                        end = i - 3;
                        break;
                    }
                }
            }
        }
    }
    if (end <= start || static_cast<int>(end - start) < cfg.min_len) {
        return {start, 0, QCRejectReason::TOO_SHORT};
    }

    // 2. Single-pass 8-mer LUT 3' Adapter / TSO read-through trimming
    if (cfg.trim_adapters) {
        size_t apos = find_adapter_pos(seq.data() + start, end - start, cfg.trim_amplicon_primers);
        end = start + apos;
    }

    // 3. 3' Poly-A / Poly-T / Poly-G tail trimming (>=10bp tail with <=1 mismatch)
    if (cfg.trim_poly && end > start + 10) {
        for (char pc : {'A', 'T', 'G'}) {
            size_t tail = end;
            int mm = 0;
            size_t run = 0;
            while (tail > start) {
                char c = seq[tail - 1];
                if (c == pc || c == (pc | 32)) {
                    tail--; run++;
                } else if (mm == 0 && tail > start + 1 && (seq[tail - 2] == pc || seq[tail - 2] == (pc | 32))) {
                    mm++; tail--; run++;
                } else {
                    break;
                }
            }
            if (run >= 10) {
                end = tail;
                break;
            }
        }
    }

    size_t clean_len = (end > start) ? (end - start) : 0;
    if (static_cast<int>(clean_len) < cfg.min_len) {
        return {start, 0, QCRejectReason::TOO_SHORT};
    }

    // 4. Low-complexity DUST + N filter
    if (cfg.dust_filter) {
        if (!passes_complexity(seq.data() + start, clean_len, cfg.max_dust_score)) {
            return {start, 0, QCRejectReason::LOW_COMPLEXITY};
        }
    }

    return {start, clean_len, QCRejectReason::PASS};
}

} // namespace malign
