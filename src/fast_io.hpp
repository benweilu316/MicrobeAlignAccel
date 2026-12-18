#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>
#include <stdexcept>
#include <memory>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <deque>
#include <isa-l/igzip_lib.h>

namespace malign {

struct FastqRecord {
    std::string id;
    std::string seq;
    std::string qual;
};

struct FastqPairBatch {
    std::vector<std::string> id;
    std::vector<std::string> seq1;
    std::vector<std::string> qual1;
    std::vector<std::string> seq2;
    std::vector<std::string> qual2;
    void clear() {
        id.clear(); seq1.clear(); qual1.clear(); seq2.clear(); qual2.clear();
    }
    size_t size() const { return seq1.size(); }
};

// High-speed streaming reader supporting plain text and multi-member .gz via Intel ISA-L (SIMD AVX-512)
// with strict CRC32/ISIZE/truncation error detection and 1-line pushback for multi-line FASTA.
class FastLineReader {
public:
    explicit FastLineReader(const std::string& path, size_t buf_sz = 4 * 1024 * 1024)
        : path_(path), in_buf_(buf_sz), out_buf_(buf_sz), out_pos_(0), out_len_(0), eof_(false) {
        fp_ = std::fopen(path.c_str(), "rb");
        if (!fp_) throw std::runtime_error("Cannot open input file: " + path);
        uint8_t magic[2] = {0, 0};
        size_t nr = std::fread(magic, 1, 2, fp_);
        std::fseek(fp_, 0, SEEK_SET);
        is_gz_ = (nr == 2 && magic[0] == 0x1f && magic[1] == 0x8b);
        if (is_gz_) {
            isal_inflate_init(&state_);
            state_.crc_flag = ISAL_GZIP_NO_HDR_VER;
            in_avail_ = 0;
            in_pos_ = 0;
            need_hdr_ = true;
            in_member_ = false;
        }
    }

    ~FastLineReader() {
        if (fp_) std::fclose(fp_);
    }

    FastLineReader(const FastLineReader&) = delete;
    FastLineReader& operator=(const FastLineReader&) = delete;

    const std::string& path() const { return path_; }

    inline void ungetline(std::string&& s) {
        peek_line_ = std::move(s);
        has_peek_ = true;
    }

    // Reads next line (stripping trailing \r and \n, including split \r\n across chunk boundaries).
    inline bool getline(std::string& line) {
        if (__builtin_expect(has_peek_, 0)) {
            line = std::move(peek_line_);
            has_peek_ = false;
            return true;
        }
        if (__builtin_expect(out_pos_ < out_len_, 1)) {
            const char* base = reinterpret_cast<const char*>(out_buf_.data());
            const void* nl = std::memchr(base + out_pos_, '\n', out_len_ - out_pos_);
            if (__builtin_expect(nl != nullptr, 1)) {
                size_t nl_idx = static_cast<const char*>(nl) - base;
                size_t seg_len = nl_idx - out_pos_;
                if (seg_len > 0 && base[nl_idx - 1] == '\r') seg_len--;
                line.assign(base + out_pos_, seg_len);
                out_pos_ = nl_idx + 1;
                return true;
            }
        }
        line.clear();
        while (true) {
            if (out_pos_ < out_len_) {
                const char* base = reinterpret_cast<const char*>(out_buf_.data());
                const void* nl = std::memchr(base + out_pos_, '\n', out_len_ - out_pos_);
                if (nl) {
                    size_t nl_idx = static_cast<const char*>(nl) - base;
                    size_t seg_len = nl_idx - out_pos_;
                    line.append(base + out_pos_, seg_len);
                    if (!line.empty() && line.back() == '\r') line.pop_back();
                    out_pos_ = nl_idx + 1;
                    return true;
                } else {
                    line.append(base + out_pos_, out_len_ - out_pos_);
                    out_pos_ = out_len_;
                }
            }
            if (!refill()) {
                if (!line.empty()) {
                    if (line.back() == '\r') line.pop_back();
                    return true;
                }
                return false;
            }
        }
    }

private:
    bool refill_input() {
        if (in_avail_ > 0 && in_pos_ > 0) {
            std::memmove(in_buf_.data(), in_buf_.data() + in_pos_, in_avail_);
        }
        in_pos_ = 0;
        size_t space = in_buf_.size() - in_avail_;
        if (space == 0) return true;
        size_t nr = std::fread(in_buf_.data() + in_avail_, 1, space, fp_);
        if (nr == 0 && std::ferror(fp_)) {
            throw std::runtime_error("I/O read error on: " + path_);
        }
        in_avail_ += nr;
        return in_avail_ > 0;
    }

    bool refill() {
        if (eof_) return false;
        out_pos_ = 0;
        out_len_ = 0;
        if (!is_gz_) {
            size_t nr = std::fread(out_buf_.data(), 1, out_buf_.size(), fp_);
            if (nr == 0) {
                if (std::ferror(fp_)) throw std::runtime_error("I/O read error on: " + path_);
                eof_ = true;
                return false;
            }
            out_len_ = nr;
            return true;
        }
        // Intel ISA-L multi-member gzip streaming inflate with strict truncation & CRC32 error checks
        while (out_len_ == 0) {
            if (in_avail_ < 65536 && !std::feof(fp_)) {
                refill_input();
            }
            if (in_avail_ == 0) {
                if (in_member_) {
                    throw std::runtime_error("Truncated gzip stream (premature EOF inside member): " + path_);
                }
                eof_ = true;
                return false;
            }
            if (need_hdr_) {
                // Skip optional trailing zero-padding bytes between members
                while (in_avail_ > 0 && in_buf_[in_pos_] == 0) {
                    in_pos_++; in_avail_--;
                    if (in_avail_ == 0 && !std::feof(fp_)) refill_input();
                }
                if (in_avail_ == 0) { eof_ = true; return false; }
                isal_inflate_reset(&state_);
                state_.crc_flag = ISAL_GZIP_NO_HDR_VER;
                state_.next_in = in_buf_.data() + in_pos_;
                state_.avail_in = static_cast<uint32_t>(in_avail_);
                isal_gzip_header_init(&gz_hdr_);
                int ret = isal_read_gzip_header(&state_, &gz_hdr_);
                if (ret == ISAL_END_INPUT) {
                    size_t prev_avail = in_avail_;
                    if (!std::feof(fp_) && refill_input() && in_avail_ > prev_avail) continue;
                    throw std::runtime_error("Truncated gzip header at EOF: " + path_);
                }
                if (ret != ISAL_DECOMP_OK) {
                    throw std::runtime_error("ISA-L gzip header error on " + path_ + " code=" + std::to_string(ret));
                }
                size_t consumed = in_avail_ - state_.avail_in;
                in_pos_ += consumed;
                in_avail_ = state_.avail_in;
                need_hdr_ = false;
                in_member_ = true;
            }
            state_.next_in = in_buf_.data() + in_pos_;
            state_.avail_in = static_cast<uint32_t>(in_avail_);
            state_.next_out = out_buf_.data();
            state_.avail_out = static_cast<uint32_t>(out_buf_.size());
            int ret = isal_inflate(&state_);
            if (ret != ISAL_DECOMP_OK) {
                throw std::runtime_error("ISA-L inflate/CRC error on " + path_ + " code=" + std::to_string(ret));
            }
            size_t consumed = in_avail_ - state_.avail_in;
            in_pos_ += consumed;
            in_avail_ = state_.avail_in;
            out_len_ = out_buf_.size() - state_.avail_out;
            if (state_.block_state == ISAL_BLOCK_FINISH) {
                need_hdr_ = true;
                in_member_ = false;
            } else if (out_len_ == 0 && consumed == 0) {
                size_t prev_avail = in_avail_;
                if (std::feof(fp_) || !refill_input() || in_avail_ == prev_avail) {
                    throw std::runtime_error("Truncated or corrupt gzip stream (missing trailer/CRC): " + path_);
                }
            }
        }
        return out_len_ > 0;
    }

    std::string path_;
    FILE* fp_ = nullptr;
    bool is_gz_ = false;
    bool need_hdr_ = true;
    bool in_member_ = false;
    struct inflate_state state_{};
    struct isal_gzip_header gz_hdr_{};
    std::vector<uint8_t> in_buf_;
    size_t in_pos_ = 0;
    size_t in_avail_ = 0;
    std::vector<uint8_t> out_buf_;
    size_t out_pos_ = 0;
    size_t out_len_ = 0;
    bool eof_ = false;
    bool has_peek_ = false;
    std::string peek_line_;
};

// Reads a batch of single-end FASTQ or multi-line wrapped FASTA records with strict format validation.
inline size_t read_fastq_batch(FastLineReader& r, std::vector<FastqRecord>& batch, size_t max_reads) {
    batch.clear();
    batch.reserve(max_reads);
    std::string h, s, p, q, tmp;
    while (batch.size() < max_reads) {
        if (!r.getline(h)) break;
        if (h.empty()) continue;
        if (h[0] == '@') {
            if (!r.getline(s) || !r.getline(p) || !r.getline(q)) {
                throw std::runtime_error("Truncated FASTQ record in: " + r.path());
            }
            if (p.empty() || p[0] != '+') {
                throw std::runtime_error("Malformed FASTQ separator (expected '+') in: " + r.path());
            }
            if (s.size() != q.size()) {
                throw std::runtime_error("FASTQ seq/qual length mismatch in: " + r.path());
            }
            size_t sp = h.find_first_of(" \t");
            std::string id = (sp == std::string::npos) ? h.substr(1) : h.substr(1, sp - 1);
            batch.push_back({std::move(id), std::move(s), std::move(q)});
        } else if (h[0] == '>') {
            s.clear();
            while (r.getline(tmp)) {
                if (!tmp.empty() && tmp[0] == '>') {
                    r.ungetline(std::move(tmp));
                    break;
                }
                if (!tmp.empty()) s.append(tmp);
            }
            size_t sp = h.find_first_of(" \t");
            std::string id = (sp == std::string::npos) ? h.substr(1) : h.substr(1, sp - 1);
            batch.push_back({std::move(id), std::move(s), std::string()});
        } else {
            throw std::runtime_error("Malformed FASTQ/FASTA header (expected '@' or '>') in: " + r.path());
        }
    }
    return batch.size();
}

// Asynchronous dual-thread paired-end FASTQ(.gz) reader:
// Thread 1 decodes R1 with ISA-L, Thread 2 decodes R2 with ISA-L simultaneously,
// validating strict 4-line FASTQ structure and exact R1/R2 read count parity.
class AsyncPairedFastqReader {
public:
    AsyncPairedFastqReader(const std::string& r1_path, const std::string& r2_path,
                           size_t batch_size = 65536, size_t max_queued = 3)
        : r1_path_(r1_path), r2_path_(r2_path), batch_size_(batch_size), max_queued_(max_queued) {
        prod_thread_ = std::thread(&AsyncPairedFastqReader::producer_loop, this);
    }

    ~AsyncPairedFastqReader() {
        stop_ = true;
        cv_prod_.notify_all();
        if (prod_thread_.joinable()) prod_thread_.join();
    }

    bool next_batch(std::unique_ptr<FastqPairBatch>& out) {
        if (out) {
            std::lock_guard<std::mutex> lk(mu_);
            if (free_pool_.size() < max_queued_ + 2) {
                free_pool_.push_back(std::move(out));
            } else {
                out.reset();
            }
        }
        std::unique_lock<std::mutex> lk(mu_);
        cv_cons_.wait(lk, [&]() { return !queue_.empty() || done_ || err_; });
        if (err_) std::rethrow_exception(err_);
        if (queue_.empty()) return false;
        out = std::move(queue_.front());
        queue_.pop_front();
        cv_prod_.notify_one();
        return true;
    }

private:
    static bool read_one_fastq_strict(FastLineReader& f, std::string& h, std::string& seq, std::string& qual) {
        while (true) {
            if (!f.getline(h)) return false;
            if (!h.empty()) break;
        }
        if (h[0] != '@') {
            throw std::runtime_error("Malformed FASTQ header (expected '@', got '" + h.substr(0, 16) + "') in: " + f.path());
        }
        std::string p;
        if (!f.getline(seq) || !f.getline(p) || !f.getline(qual)) {
            throw std::runtime_error("Truncated FASTQ record in: " + f.path());
        }
        if (p.empty() || p[0] != '+') {
            throw std::runtime_error("Malformed FASTQ '+' line in: " + f.path());
        }
        if (seq.size() != qual.size()) {
            throw std::runtime_error("FASTQ seq/qual length mismatch in: " + f.path());
        }
        return true;
    }

    void producer_loop() {
        try {
            FastLineReader f1(r1_path_);
            FastLineReader f2(r2_path_);
            while (!stop_) {
                std::unique_ptr<FastqPairBatch> b;
                {
                    std::lock_guard<std::mutex> lk(mu_);
                    if (!free_pool_.empty()) {
                        b = std::move(free_pool_.back());
                        free_pool_.pop_back();
                    }
                }
                if (!b) b = std::make_unique<FastqPairBatch>();
                b->id.resize(batch_size_);
                b->seq1.resize(batch_size_);
                b->qual1.resize(batch_size_);
                b->seq2.resize(batch_size_);
                b->qual2.resize(batch_size_);

                size_t n1 = 0, n2 = 0;
                std::exception_ptr e1 = nullptr, e2 = nullptr;

                std::thread t2([&]() {
                    try {
                        std::string h;
                        while (n2 < batch_size_) {
                            if (!read_one_fastq_strict(f2, h, b->seq2[n2], b->qual2[n2])) break;
                            n2++;
                        }
                    } catch (...) { e2 = std::current_exception(); }
                });

                try {
                    std::string h;
                    while (n1 < batch_size_) {
                        if (!read_one_fastq_strict(f1, h, b->seq1[n1], b->qual1[n1])) break;
                        size_t sp = h.find_first_of(" \t");
                        if (sp == std::string::npos) b->id[n1].assign(h.data() + 1, h.size() - 1);
                        else b->id[n1].assign(h.data() + 1, sp - 1);
                        n1++;
                    }
                } catch (...) { e1 = std::current_exception(); }

                t2.join();
                if (e1) std::rethrow_exception(e1);
                if (e2) std::rethrow_exception(e2);
                if (n1 != n2) {
                    throw std::runtime_error("Paired-end FASTQ read count mismatch: R1=" + std::to_string(n1) +
                                             " vs R2=" + std::to_string(n2) + " (" + r1_path_ + " vs " + r2_path_ + ")");
                }
                if (n1 == 0) break;
                b->id.resize(n1);
                b->seq1.resize(n1);
                b->qual1.resize(n1);
                b->seq2.resize(n1);
                b->qual2.resize(n1);

                std::unique_lock<std::mutex> lk(mu_);
                cv_prod_.wait(lk, [&]() { return queue_.size() < max_queued_ || stop_; });
                if (stop_) break;
                queue_.push_back(std::move(b));
                cv_cons_.notify_one();
            }
        } catch (...) {
            std::lock_guard<std::mutex> lk(mu_);
            err_ = std::current_exception();
        }
        {
            std::lock_guard<std::mutex> lk(mu_);
            done_ = true;
        }
        cv_cons_.notify_all();
    }

    std::string r1_path_, r2_path_;
    size_t batch_size_, max_queued_;
    std::thread prod_thread_;
    std::mutex mu_;
    std::condition_variable cv_prod_, cv_cons_;
    std::deque<std::unique_ptr<FastqPairBatch>> queue_;
    std::vector<std::unique_ptr<FastqPairBatch>> free_pool_;
    bool done_ = false;
    bool stop_ = false;
    std::exception_ptr err_ = nullptr;
};

} // namespace malign
