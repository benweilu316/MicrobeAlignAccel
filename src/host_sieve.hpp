#pragma once
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <string>
#include <vector>
#include <stdexcept>
#include <sys/mman.h>
#include <sys/stat.h>
#include <fcntl.h>
#include <unistd.h>
#include <immintrin.h>
#include "qc_trim.hpp"

namespace malign {

// 64-bit SplitMix64 fast bijective hash
static inline uint64_t splitmix64(uint64_t x) {
    x += 0x9e3779b97f4a7c15ULL;
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

// Fast 64-bit bit-reversal of 2-bit DNA k-mer (k <= 31)
static inline uint64_t revcomp_kmer(uint64_t x, int k) {
    // Complement all 2-bit pairs
    x = ~x;
    // Swap 2-bit pairs in parallel
    x = ((x & 0x3333333333333333ULL) << 2)  | ((x >> 2)  & 0x3333333333333333ULL);
    x = ((x & 0x0F0F0F0F0F0F0F0FULL) << 4)  | ((x >> 4)  & 0x0F0F0F0F0F0F0F0FULL);
    x = ((x & 0x00FF00FF00FF00FFULL) << 8)  | ((x >> 8)  & 0x00FF00FF00FF00FFULL);
    x = ((x & 0x0000FFFF0000FFFFULL) << 16) | ((x >> 16) & 0x0000FFFF0000FFFFULL);
    x = (x << 32) | (x >> 32);
    return x >> (64 - 2 * k);
}

// On-disk header for Microbe-Safe Host Sieve (.mhs)
// Layout: [4096-byte aligned header] + [num_blocks * 64-byte aligned Cache-Line AVX-512 Blocked Bloom array]
struct HostSieveHeader {
    char magic[8];           // "MHSB512\0"
    uint64_t version;        // 1
    uint64_t k;              // 31
    uint64_t w;              // 11 (window of w consecutive k-mers -> ~5.2e8 minimizers for 3.1Gb)
    uint64_t num_blocks;     // power of 2, default 2^25 = 33,554,432 blocks = 2.00 GiB
    uint64_t inserted_keys;  // total exclusive host minimizers inserted
    uint64_t masked_microbe; // total human minimizers masked out due to microbial homology
    uint64_t toggle_mask;    // XOR mask for pseudo-random minimizer selection
};

// Single-Cache-Line (512-bit = 64B) Register-Split AVX-512 Blocked Bloom Filter
// 1 DRAM fetch per query, 2 AVX-512 instructions per query, ~6.7e-6 single-minimizer FPR at 2.0 GiB!
class HostSieve {
public:
    HostSieve() = default;
    ~HostSieve() { close(); }

    HostSieve(const HostSieve&) = delete;
    HostSieve& operator=(const HostSieve&) = delete;

    // Allocate empty writable filter for index building
    void create_empty(uint64_t k = 31, uint64_t w = 11, uint64_t log2_blocks = 25) {
        if (k < 15 || k > 31 || w < 1 || w > 31 || log2_blocks < 10 || log2_blocks > 30) {
            throw std::runtime_error("Invalid HostSieve parameters (15<=k<=31, 1<=w<=31, 10<=log2_blocks<=30)");
        }
        close();
        std::memset(&hdr_, 0, sizeof(hdr_));
        std::memcpy(hdr_.magic, "MHSB512", 8);
        hdr_.version = 1;
        hdr_.k = k;
        hdr_.w = w;
        hdr_.num_blocks = 1ULL << log2_blocks;
        hdr_.toggle_mask = 0xe37e28c4271b5a2dULL;
        block_mask_ = hdr_.num_blocks - 1;
        owned_size_ = hdr_.num_blocks * 64ULL;
        void* ptr = nullptr;
        if (posix_memalign(&ptr, 4096, owned_size_) != 0 || !ptr) {
            throw std::runtime_error("Failed to allocate HostSieve memory");
        }
        std::memset(ptr, 0, owned_size_);
        blocks_ = reinterpret_cast<uint64_t*>(ptr);
        is_owned_ = true;
        loaded_ = true;
    }

    // Read-only zero-copy mmap open
    void open_mmap(const std::string& path) {
        close();
        fd_ = ::open(path.c_str(), O_RDONLY);
        if (fd_ < 0) throw std::runtime_error("Cannot open HostSieve: " + path);
        struct stat st{};
        if (fstat(fd_, &st) != 0) throw std::runtime_error("fstat failed: " + path);
        mmap_size_ = static_cast<size_t>(st.st_size);
        if (mmap_size_ < 4096) throw std::runtime_error("HostSieve too small: " + path);
        mmap_ptr_ = mmap(nullptr, mmap_size_, PROT_READ, MAP_SHARED, fd_, 0);
        if (mmap_ptr_ == MAP_FAILED) {
            mmap_ptr_ = nullptr;
            throw std::runtime_error("mmap failed on HostSieve: " + path);
        }
        madvise(mmap_ptr_, mmap_size_, MADV_RANDOM);
        std::memcpy(&hdr_, mmap_ptr_, sizeof(hdr_));
        if (std::memcmp(hdr_.magic, "MHSB512", 7) != 0) {
            throw std::runtime_error("Invalid HostSieve magic: " + path);
        }
        if (hdr_.num_blocks == 0 || (hdr_.num_blocks & (hdr_.num_blocks - 1)) != 0 ||
            hdr_.k < 15 || hdr_.k > 31 || hdr_.w < 1 || hdr_.w > 31 ||
            hdr_.num_blocks > (SIZE_MAX - 4096) / 64ULL ||
            4096 + hdr_.num_blocks * 64ULL != mmap_size_) {
            throw std::runtime_error("HostSieve header/size invalid: " + path);
        }
        block_mask_ = hdr_.num_blocks - 1;
        blocks_ = reinterpret_cast<uint64_t*>(static_cast<uint8_t*>(mmap_ptr_) + 4096);
        is_owned_ = false;
        loaded_ = true;
    }

    void save(const std::string& path) const {
        if (!loaded_ || !blocks_) throw std::runtime_error("HostSieve not initialized");
        FILE* fp = std::fopen(path.c_str(), "wb");
        if (!fp) throw std::runtime_error("Cannot write HostSieve: " + path);
        alignas(4096) uint8_t page[4096] = {0};
        std::memcpy(page, &hdr_, sizeof(hdr_));
        if (std::fwrite(page, 1, 4096, fp) != 4096) throw std::runtime_error("Header write failed");
        const size_t total = hdr_.num_blocks * 64ULL;
        const uint8_t* p = reinterpret_cast<const uint8_t*>(blocks_);
        size_t written = 0;
        while (written < total) {
            size_t chunk = std::min<size_t>(64ULL * 1024 * 1024, total - written);
            if (std::fwrite(p + written, 1, chunk, fp) != chunk) {
                std::fclose(fp);
                throw std::runtime_error("HostSieve body write failed");
            }
            written += chunk;
        }
        std::fclose(fp);
    }

    void close() {
        if (is_owned_ && blocks_) {
            std::free(blocks_);
        }
        if (mmap_ptr_) {
            munmap(mmap_ptr_, mmap_size_);
        }
        if (fd_ >= 0) {
            ::close(fd_);
        }
        blocks_ = nullptr;
        mmap_ptr_ = nullptr;
        fd_ = -1;
        loaded_ = false;
        is_owned_ = false;
    }

    bool is_loaded() const { return loaded_; }
    const HostSieveHeader& header() const { return hdr_; }
    HostSieveHeader& header_mut() { return hdr_; }

    // Atomic thread-safe insertion into 512-bit cache-line block (8 x 64-bit lanes, 1 bit per lane)
    inline void insert_hash_atomic(uint64_t h) {
        uint64_t blk = h & block_mask_;
        uint64_t h2 = splitmix64(h ^ 0x517cc1b727220a95ULL);
        uint64_t* dst = blocks_ + (blk << 3);
        // Extract 8 independent 6-bit positions (0..63) from h2 (48 bits) and h (top bits)
        uint64_t b0 = (h2 >> 0)  & 63ULL;
        uint64_t b1 = (h2 >> 6)  & 63ULL;
        uint64_t b2 = (h2 >> 12) & 63ULL;
        uint64_t b3 = (h2 >> 18) & 63ULL;
        uint64_t b4 = (h2 >> 24) & 63ULL;
        uint64_t b5 = (h2 >> 30) & 63ULL;
        uint64_t b6 = (h2 >> 36) & 63ULL;
        uint64_t b7 = (h2 >> 42) & 63ULL;
        __atomic_fetch_or(&dst[0], 1ULL << b0, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[1], 1ULL << b1, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[2], 1ULL << b2, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[3], 1ULL << b3, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[4], 1ULL << b4, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[5], 1ULL << b5, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[6], 1ULL << b6, __ATOMIC_RELAXED);
        __atomic_fetch_or(&dst[7], 1ULL << b7, __ATOMIC_RELAXED);
    }

    inline void prefetch_hash(uint64_t h) const {
        uint64_t blk = h & block_mask_;
        __builtin_prefetch(blocks_ + (blk << 3), 0, 0);
    }

    // Ultra-fast branchless AVX-512 single-cache-line membership test!
    inline bool query_hash(uint64_t h) const {
        uint64_t blk = h & block_mask_;
        uint64_t h2 = splitmix64(h ^ 0x517cc1b727220a95ULL);
        const uint64_t* src = blocks_ + (blk << 3);
#if defined(__AVX512F__)
        const __m512i shifts = _mm512_set_epi64(
            (h2 >> 42) & 63ULL, (h2 >> 36) & 63ULL, (h2 >> 30) & 63ULL, (h2 >> 24) & 63ULL,
            (h2 >> 18) & 63ULL, (h2 >> 12) & 63ULL, (h2 >> 6)  & 63ULL, (h2 >> 0)  & 63ULL
        );
        const __m512i mask = _mm512_sllv_epi64(_mm512_set1_epi64(1ULL), shifts);
        const __m512i data = _mm512_load_si512(reinterpret_cast<const void*>(src));
        return _mm512_test_epi64_mask(data, mask) == 0xFF;
#else
        uint64_t hit =
            ((src[0] >> ((h2 >> 0)  & 63ULL)) & 1ULL) &
            ((src[1] >> ((h2 >> 6)  & 63ULL)) & 1ULL) &
            ((src[2] >> ((h2 >> 12) & 63ULL)) & 1ULL) &
            ((src[3] >> ((h2 >> 18) & 63ULL)) & 1ULL) &
            ((src[4] >> ((h2 >> 24) & 63ULL)) & 1ULL) &
            ((src[5] >> ((h2 >> 30) & 63ULL)) & 1ULL) &
            ((src[6] >> ((h2 >> 36) & 63ULL)) & 1ULL) &
            ((src[7] >> ((h2 >> 42) & 63ULL)) & 1ULL);
        return hit != 0;
#endif
    }

    // Extract deduplicated canonical minimizer hashes for a sequence into caller buffer (zero heap alloc)
    inline void extract_minimizers(const char* seq, size_t len, std::vector<uint64_t>& out_hashes) const {
        const int K = static_cast<int>(hdr_.k);
        const int W = static_cast<int>(hdr_.w);
        const uint64_t KMASK = (1ULL << (2 * K)) - 1ULL;
        const uint64_t TOGGLE = hdr_.toggle_mask;
        if (static_cast<int>(len) < K + W - 1) return;

        // Ring buffer for monotonic queue sliding window minimum (O(L) exact!)
        struct Entry { uint64_t score; uint64_t hash; int pos; };
        Entry dq[32]; // W <= 31
        int head = 0, tail = 0;

        uint64_t fwd = 0, rev = 0;
        const int rshift = 2 * (K - 1);
        int valid = 0;
        int kpos = 0;
        uint64_t last_emitted = UINT64_MAX;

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
                    dq[tail & 31] = {sc, h, kpos};
                    tail++;
                    if (dq[head & 31].pos <= kpos - W) head++;
                    if (kpos >= W - 1) {
                        uint64_t mh = dq[head & 31].hash;
                        if (mh != last_emitted) {
                            out_hashes.push_back(mh);
                            last_emitted = mh;
                        }
                    }
                    kpos++;
                }
            } else {
                valid = 0; fwd = 0; rev = 0; head = 0; tail = 0; kpos = 0; last_emitted = UINT64_MAX;
            }
        }
    }

    // Batch-prefetched host-hit counter across a batch of reads (hides DRAM latency across 64 reads!)
    struct BatchQuerySlot {
        uint32_t read_idx;
        uint64_t hash;
    };

    inline void count_hits_batch(const std::vector<BatchQuerySlot>& slots, std::vector<uint16_t>& hit_counts) const {
        const size_t n = slots.size();
        constexpr size_t PF = 24;
        for (size_t i = 0; i < n; ++i) {
            if (i + PF < n) {
                prefetch_hash(slots[i + PF].hash);
            }
            if (query_hash(slots[i].hash)) {
                hit_counts[slots[i].read_idx]++;
            }
        }
    }

private:
    HostSieveHeader hdr_{};
    uint64_t block_mask_ = 0;
    uint64_t* blocks_ = nullptr;
    void* mmap_ptr_ = nullptr;
    size_t mmap_size_ = 0;
    size_t owned_size_ = 0;
    int fd_ = -1;
    bool loaded_ = false;
    bool is_owned_ = false;
};

} // namespace malign
