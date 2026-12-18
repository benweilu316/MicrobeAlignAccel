#pragma once
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <string>
#include <vector>
#include <unordered_set>
#include <stdexcept>
#include <algorithm>
#include <unistd.h>
#include <fcntl.h>
#include <sys/wait.h>
#include <sys/stat.h>

namespace malign {

struct Tier2Config {
    std::string minimap2_bin = "/data1/sunjs/anaconda3/envs/prism_env/bin/minimap2";
    std::string bowtie2_bin  = "/data1/sunjs/anaconda3/envs/pst2t_main/bin/bowtie2";
    std::string t2t_bt2 = "";       // Tier-2A preferred: bowtie2 --mm T2T-CHM13v2.0 (~0.25s zero-deserialization)
    std::string t2t_mmi = "";       // Tier-2A fallback: minimap2 T2T-CHM13v2.0.mmi
    std::string rdna_mmi = "";      // Tier-2B: PURE Vertebrata/Human 18S+28S rDNA shield (~10MB, 0.05s!)
    std::string fungi_rdna_mmi = "";// Tier-2C: PURE SILVA Fungi 18S+28S competitive rescue (~78MB, 0.05s!)
    int threads = 16;
    // Stratified non-fungal thresholds:
    //   1) Short/strict: >=50bp (or >=75% of short read) @ >=90% identity
    //   2) Long/divergent: >=75bp @ >=80% identity (catches clinical 103-128bp @ 82-89.8% human 18S/28S leaks!)
    int min_match_bp = 50;
    double min_frac_short = 0.75;
    double min_identity = 0.90;
    int div_min_match_bp = 75;
    double div_min_identity = 0.80;
    // Fungal non-rDNA protection threshold (for short conserved eukaryotic housekeeping motifs):
    int fungi_nonrdna_min_bp = 80;
    double fungi_nonrdna_min_frac = 0.75;
    double fungi_nonrdna_min_ident = 0.94;
};

struct Tier2Stats {
    size_t unique_seqs_checked = 0;
    size_t unique_seqs_flagged_host = 0;
    size_t unique_seqs_flagged_rdna = 0;
    size_t unique_seqs_fungi_rescued = 0;
    double elapsed_sec = 0.0;
};

struct TempFileGuard {
    std::string path;
    explicit TempFileGuard(std::string p) : path(std::move(p)) {}
    ~TempFileGuard() { if (!path.empty()) std::remove(path.c_str()); }
    TempFileGuard(const TempFileGuard&) = delete;
    TempFileGuard& operator=(const TempFileGuard&) = delete;
};

inline bool file_readable(const std::string& p) {
    return !p.empty() && ::access(p.c_str(), R_OK) == 0;
}

inline bool file_executable(const std::string& p) {
    return !p.empty() && ::access(p.c_str(), X_OK) == 0;
}

inline std::string read_small_file(const std::string& p, size_t max_bytes = 2048) {
    FILE* fp = std::fopen(p.c_str(), "rb");
    if (!fp) return "";
    std::string out(max_bytes, '\0');
    size_t n = std::fread(out.data(), 1, max_bytes, fp);
    std::fclose(fp);
    out.resize(n);
    return out;
}

// Safe zero-shell subprocess runner using fork + execvp + pipe (stdout) + temp file (stderr).
// Guarantees strict non-zero exit code detection (never silently returns 0 on missing bin/index!).
template <typename LineFn>
inline void run_subprocess_lines(const std::vector<std::string>& argv, const std::string& err_tmp, LineFn&& on_line) {
    if (argv.empty()) throw std::runtime_error("Empty subprocess argv");
    if (!file_executable(argv[0])) {
        throw std::runtime_error("Tier-2 executable missing or not executable: " + argv[0]);
    }

    int pfd[2];
    if (::pipe(pfd) != 0) throw std::runtime_error("pipe() failed for Tier-2 subprocess");

    pid_t pid = ::fork();
    if (pid < 0) {
        ::close(pfd[0]);
        ::close(pfd[1]);
        throw std::runtime_error("fork() failed for Tier-2 subprocess");
    }
    if (pid == 0) {
        ::close(pfd[0]);
        ::dup2(pfd[1], STDOUT_FILENO);
        ::close(pfd[1]);
        int efd = ::open(err_tmp.c_str(), O_WRONLY | O_CREAT | O_TRUNC, 0600);
        if (efd >= 0) {
            ::dup2(efd, STDERR_FILENO);
            ::close(efd);
        }
        std::vector<char*> cargs;
        cargs.reserve(argv.size() + 1);
        for (const auto& s : argv) cargs.push_back(const_cast<char*>(s.c_str()));
        cargs.push_back(nullptr);
        ::execvp(cargs[0], cargs.data());
        _exit(127);
    }

    ::close(pfd[1]);
    FILE* fp = ::fdopen(pfd[0], "r");
    if (!fp) {
        ::close(pfd[0]);
        int st = 0;
        ::waitpid(pid, &st, 0);
        throw std::runtime_error("fdopen() failed for Tier-2 pipe");
    }

    char* line = nullptr;
    size_t cap = 0;
    ssize_t nread = 0;
    try {
        while ((nread = ::getline(&line, &cap, fp)) > 0) {
            while (nread > 0 && (line[nread - 1] == '\n' || line[nread - 1] == '\r')) {
                line[--nread] = '\0';
            }
            on_line(line, static_cast<size_t>(nread));
        }
    } catch (...) {
        std::free(line);
        std::fclose(fp);
        int st = 0;
        ::waitpid(pid, &st, 0);
        throw;
    }
    std::free(line);
    std::fclose(fp);

    int status = 0;
    if (::waitpid(pid, &status, 0) < 0) {
        throw std::runtime_error("waitpid() failed for Tier-2 tool: " + argv[0]);
    }
    if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) {
        int code = WIFEXITED(status) ? WEXITSTATUS(status) : -WTERMSIG(status);
        std::string err_msg = read_small_file(err_tmp);
        throw std::runtime_error("Tier-2 aligner failed (" + argv[0] + ", exit=" + std::to_string(code) + "): " + err_msg);
    }
}

struct BestAlignHit {
    int nmatch = 0;
    double ident = 0.0;
};

inline bool hits_stratified_host(int nmatch, double ident, int qlen, const Tier2Config& cfg) {
    int req_bp = std::min(cfg.min_match_bp, static_cast<int>(qlen * cfg.min_frac_short));
    if (nmatch >= req_bp && ident >= cfg.min_identity) return true;
    if (nmatch >= cfg.div_min_match_bp && ident >= cfg.div_min_identity) return true;
    return false;
}

inline void collect_bowtie2_hits(
    const std::string& tmp_fa,
    const std::string& bt2_idx,
    const std::string& err_tmp,
    size_t n_seqs,
    const Tier2Config& cfg,
    std::vector<BestAlignHit>& best_hits
) {
    if (bt2_idx.empty()) return;
    if (!file_readable(bt2_idx + ".1.bt2") && !file_readable(bt2_idx + ".1.bt2l")) {
        throw std::runtime_error("Tier-2A Bowtie2 index missing: " + bt2_idx + ".1.bt2(l)");
    }
    std::vector<std::string> argv = {
        cfg.bowtie2_bin, "--mm", "--very-sensitive-local", "--no-unal", "--no-hd",
        "-p", std::to_string(cfg.threads), "-f", "-x", bt2_idx, "-U", tmp_fa
    };
    run_subprocess_lines(argv, err_tmp, [&](char* line, size_t) {
        if (line[0] == '@' || line[0] == '\0') return;
        char* p = line;
        char* f[12] = {nullptr};
        int nf = 0;
        while (nf < 11 && p) {
            f[nf++] = p;
            char* tab = std::strchr(p, '\t');
            if (tab) { *tab = '\0'; p = tab + 1; }
            else { p = nullptr; break; }
        }
        if (nf < 10) return;
        int flag = std::atoi(f[1]);
        if (flag & 4) return;
        size_t qidx = static_cast<size_t>(std::strtoull(f[0], nullptr, 10));
        if (qidx >= n_seqs) return;

        int alen = 0, num = 0;
        for (const char* c = f[5]; *c; ++c) {
            if (*c >= '0' && *c <= '9') num = num * 10 + (*c - '0');
            else {
                if (*c == 'M' || *c == '=' || *c == 'X' || *c == 'I' || *c == 'D') alen += num;
                num = 0;
            }
        }
        if (alen <= 0) return;
        int nm = 0;
        if (p) {
            const char* nm_pos = std::strstr(p, "NM:i:");
            if (nm_pos) nm = std::atoi(nm_pos + 5);
        }
        int nmatch = std::max(0, alen - nm);
        double ident = static_cast<double>(nmatch) / static_cast<double>(alen);
        if (nmatch > best_hits[qidx].nmatch || (nmatch == best_hits[qidx].nmatch && ident > best_hits[qidx].ident)) {
            best_hits[qidx] = {nmatch, ident};
        }
    });
}

inline void collect_minimap2_hits(
    const std::string& tmp_fa,
    const std::string& mmi_path,
    const std::vector<std::string>& extra_args,
    const std::string& err_tmp,
    size_t n_seqs,
    const Tier2Config& cfg,
    std::vector<BestAlignHit>& best_hits
) {
    if (mmi_path.empty()) return;
    if (!file_readable(mmi_path)) {
        throw std::runtime_error("Tier-2 minimap2 index missing: " + mmi_path);
    }
    std::vector<std::string> argv;
    argv.push_back(cfg.minimap2_bin);
    for (const auto& a : extra_args) argv.push_back(a);
    argv.push_back("-t");
    argv.push_back(std::to_string(cfg.threads));
    argv.push_back(mmi_path);
    argv.push_back(tmp_fa);

    run_subprocess_lines(argv, err_tmp, [&](char* line, size_t) {
        char* cols[12];
        int nc = 0;
        char* p = line;
        while (nc < 12 && p) {
            cols[nc++] = p;
            char* tab = std::strchr(p, '\t');
            if (tab) { *tab = '\0'; p = tab + 1; }
            else break;
        }
        if (nc < 11) return;
        size_t qidx = static_cast<size_t>(std::strtoull(cols[0], nullptr, 10));
        if (qidx >= n_seqs) return;
        int nmatch = std::atoi(cols[9]);
        int alen   = std::atoi(cols[10]);
        if (alen <= 0) return;
        double ident = static_cast<double>(nmatch) / static_cast<double>(alen);
        if (nmatch > best_hits[qidx].nmatch || (nmatch == best_hits[qidx].nmatch && ident > best_hits[qidx].ident)) {
            best_hits[qidx] = {nmatch, ident};
        }
    });
}

inline void write_subset_fasta(const std::string& path, const std::vector<std::string>& seqs,
                               const std::vector<size_t>& indices) {
    FILE* fp = std::fopen(path.c_str(), "wb");
    if (!fp) throw std::runtime_error("Cannot create Tier-2 temp FASTA: " + path);
    static thread_local std::vector<char> wbuf(4 * 1024 * 1024);
    std::setvbuf(fp, wbuf.data(), _IOFBF, wbuf.size());
    for (size_t idx : indices) {
        std::fprintf(fp, ">%zu\n%s\n", idx, seqs[idx].c_str());
    }
    std::fclose(fp);
}

// Three-Layer Competitive Tier-2 Exact Verification on deduplicated candidate microbial sequences:
//   - Tier-2A: Human T2T-CHM13v2.0 (bowtie2 --mm --very-sensitive-local; fallback minimap2 -x sr)
//   - Tier-2B: PURE Vertebrata/Human 18S+28S rDNA shield (minimap2 -k 15 -w 5 -c; zero plants/fungi/bacteria)
//   - Tier-2C: Competitive Fungal rDNA Rescue (ONLY on fungal seqs hitting T2T; preserves >99.5% true
//              Fungi 28S/Malassezia while purging true human 18S/28S rDNA leaks misclassified as Fungi!)
inline std::vector<uint8_t> run_tier2_host_verify(
    const std::vector<std::string>& seqs,
    const Tier2Config& cfg,
    Tier2Stats& stats,
    const std::vector<uint8_t>* is_fungi_mask = nullptr,
    std::vector<uint8_t>* out_fungi_rescued = nullptr
) {
    std::vector<uint8_t> is_host(seqs.size(), 0);
    if (out_fungi_rescued) out_fungi_rescued->assign(seqs.size(), 0);
    stats = {};
    if (seqs.empty() || (cfg.t2t_bt2.empty() && cfg.t2t_mmi.empty() && cfg.rdna_mmi.empty())) return is_host;

    stats.unique_seqs_checked = seqs.size();
    struct timespec t0{}, t1{};
    clock_gettime(CLOCK_MONOTONIC, &t0);

    std::string base_tmp = "/tmp/malign_t2_" + std::to_string(::getpid()) + "_" + std::to_string(t0.tv_nsec);
    TempFileGuard fa_all(base_tmp + "_all.fa");
    TempFileGuard fa_rdna(base_tmp + "_rdna.fa");
    TempFileGuard fa_fungi(base_tmp + "_fungi.fa");
    TempFileGuard err_tmp(base_tmp + ".err");

    // Write full candidate set for Tier-2A
    {
        FILE* fp = std::fopen(fa_all.path.c_str(), "wb");
        if (!fp) throw std::runtime_error("Cannot create Tier-2 temp FASTA: " + fa_all.path);
        static thread_local std::vector<char> wbuf(4 * 1024 * 1024);
        std::setvbuf(fp, wbuf.data(), _IOFBF, wbuf.size());
        for (size_t i = 0; i < seqs.size(); ++i) {
            std::fprintf(fp, ">%zu\n%s\n", i, seqs[i].c_str());
        }
        std::fclose(fp);
    }

    // Tier-2A: Human T2T-CHM13v2.0
    std::vector<BestAlignHit> t2t_hits(seqs.size());
    if (!cfg.t2t_bt2.empty()) {
        collect_bowtie2_hits(fa_all.path, cfg.t2t_bt2, err_tmp.path, seqs.size(), cfg, t2t_hits);
    } else if (!cfg.t2t_mmi.empty()) {
        collect_minimap2_hits(fa_all.path, cfg.t2t_mmi, {"-x", "sr", "-c", "--secondary=no"},
                              err_tmp.path, seqs.size(), cfg, t2t_hits);
    }

    std::vector<size_t> fungi_cand_indices;
    std::vector<size_t> rdna_query_indices;
    rdna_query_indices.reserve(seqs.size());

    for (size_t i = 0; i < seqs.size(); ++i) {
        int qlen = static_cast<int>(seqs[i].size());
        bool is_fun = (is_fungi_mask && (*is_fungi_mask)[i] != 0);
        bool hit_t2t = hits_stratified_host(t2t_hits[i].nmatch, t2t_hits[i].ident, qlen, cfg);
        if (!is_fun) {
            if (hit_t2t) {
                is_host[i] |= 1;
                stats.unique_seqs_flagged_host++;
            } else {
                rdna_query_indices.push_back(i);
            }
        } else {
            // Query ALL fungal candidates against Vertebrata rDNA too so variant human rDNA
            // that misses Bowtie2 T2T still enters competitive Tier-2C rescue!
            if (hit_t2t) fungi_cand_indices.push_back(i);
            if (!cfg.rdna_mmi.empty()) rdna_query_indices.push_back(i);
        }
    }

    // Tier-2B: PURE Vertebrata/Human 18S+28S rDNA Shield (on unflagged non-fungi + fungal candidates)
    std::vector<BestAlignHit> meta_hits(seqs.size());
    if (!cfg.rdna_mmi.empty() && !rdna_query_indices.empty()) {
        write_subset_fasta(fa_rdna.path, seqs, rdna_query_indices);
        collect_minimap2_hits(fa_rdna.path, cfg.rdna_mmi, {"-k", "15", "-w", "5", "-c", "--secondary=no"},
                              err_tmp.path, seqs.size(), cfg, meta_hits);
        for (size_t i : rdna_query_indices) {
            bool is_fun = (is_fungi_mask && (*is_fungi_mask)[i] != 0);
            int qlen = static_cast<int>(seqs[i].size());
            bool hit_meta = hits_stratified_host(meta_hits[i].nmatch, meta_hits[i].ident, qlen, cfg);
            if (is_fun) {
                if (hit_meta && !hits_stratified_host(t2t_hits[i].nmatch, t2t_hits[i].ident, qlen, cfg)) {
                    fungi_cand_indices.push_back(i);
                }
                continue; // handled competitively in Tier-2C!
            }
            if (hit_meta) {
                if (is_host[i] == 0) stats.unique_seqs_flagged_rdna++;
                is_host[i] |= 2;
            }
        }
    }

    // Tier-2C: Competitive Fungal rDNA Rescue (ONLY on the small subset of Fungal seqs hitting T2T or Vertebrata rDNA!)
    if (!fungi_cand_indices.empty()) {
        std::vector<BestAlignHit> fungi_hits(seqs.size());
        if (!cfg.fungi_rdna_mmi.empty()) {
            write_subset_fasta(fa_fungi.path, seqs, fungi_cand_indices);
            collect_minimap2_hits(fa_fungi.path, cfg.fungi_rdna_mmi, {"-k", "15", "-w", "5", "-c", "--secondary=no"},
                                  err_tmp.path, seqs.size(), cfg, fungi_hits);
        }
        for (size_t i : fungi_cand_indices) {
            int qlen = static_cast<int>(seqs[i].size());
            const auto& th = t2t_hits[i];
            const auto& mh = meta_hits[i];
            const auto& fh = fungi_hits[i];

            bool purge_as_host = false;
            if (fh.nmatch > 0) {
                // Conserved eukaryotic rDNA region: purge if Human/Vertebrata beats Fungi on length
                // at >= equal identity, OR significantly longer alignment (>=15bp longer at >= ident-1%).
                bool t2t_wins  = ((th.nmatch > fh.nmatch + 1) && (th.ident >= fh.ident)) ||
                                 ((th.nmatch >= fh.nmatch + 15) && (th.ident >= fh.ident - 0.01));
                bool meta_wins = ((mh.nmatch > fh.nmatch + 1) && (mh.ident >= fh.ident)) ||
                                 ((mh.nmatch >= fh.nmatch + 15) && (mh.ident >= fh.ident - 0.01));
                purge_as_host = (t2t_wins || meta_wins);
            } else {
                // Non-rDNA T2T alignment on a Fungi-classified read: require strong full-length human match
                // so short conserved eukaryotic housekeeping motifs (50-65bp histone/tRNA) are protected;
                // OR if it hit Vertebrata rDNA with zero Fungi rDNA homology, purge as vertebrate rDNA leak!
                int req_long = std::max(cfg.fungi_nonrdna_min_bp, static_cast<int>(qlen * cfg.fungi_nonrdna_min_frac));
                bool strong_t2t = (th.nmatch >= req_long && th.ident >= cfg.fungi_nonrdna_min_ident);
                bool pure_vert_rdna = hits_stratified_host(mh.nmatch, mh.ident, qlen, cfg);
                purge_as_host = (strong_t2t || pure_vert_rdna);
            }

            if (purge_as_host) {
                if (hits_stratified_host(th.nmatch, th.ident, qlen, cfg)) {
                    is_host[i] |= 1;
                    stats.unique_seqs_flagged_host++;
                } else {
                    is_host[i] |= 2;
                    stats.unique_seqs_flagged_rdna++;
                }
            } else {
                stats.unique_seqs_fungi_rescued++;
                if (out_fungi_rescued) (*out_fungi_rescued)[i] = 1;
            }
        }
    }

    clock_gettime(CLOCK_MONOTONIC, &t1);
    stats.elapsed_sec = (t1.tv_sec - t0.tv_sec) + (t1.tv_nsec - t0.tv_nsec) * 1e-9;
    return is_host;
}

} // namespace malign
