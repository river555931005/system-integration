/**
 * @file real_genome.cpp
 * @brief ms-r-index on a REAL open-source genome (SARS-CoV-2, NCBI).
 *
 * Two experiments:
 *   A. Real reference (NC_045512.2, 29,903 bp) + simulated shared SNPs ->
 *      equal-length, properly homologous collection (the paper's substitution
 *      model on a REAL genomic sequence). Reports r_ref of the real genome.
 *   B. A real collection of 80 complete SARS-CoV-2 genomes from NCBI (real
 *      variants, including indels). Sequences are uppercased and truncated to a
 *      common length (a fixed 5' coordinate window); because they are NOT
 *      multiple-aligned, indels limit the collapse benefit -- an honest test of
 *      the paper's stated alignment requirement.
 *
 * Every configuration is checked for query correctness against a naive baseline.
 */
#include "../include/ms_r_index.hpp"
#include <chrono>
#include <random>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <algorithm>

using namespace msridx;
using clk = std::chrono::steady_clock;
static double ms_since(clk::time_point t0) {
    return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

// Read a FASTA file; return one string per record, uppercased, letters only.
static std::vector<std::string> read_fasta(const std::string& path) {
    std::vector<std::string> seqs;
    std::ifstream in(path);
    std::string line, cur;
    bool have = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] == '>') {
            if (have) seqs.push_back(cur);
            cur.clear(); have = true;
        } else {
            for (char c : line) {
                if (c >= 'a' && c <= 'z') c = char(c - 'a' + 'A');
                if (c >= 'A' && c <= 'Z') cur += c;
            }
        }
    }
    if (have) seqs.push_back(cur);
    return seqs;
}

static uint64_t naive_count(const std::vector<std::string>& S, const std::string& p) {
    uint64_t t = 0;
    for (const auto& s : S) { size_t q = 0; while ((q = s.find(p, q)) != std::string::npos) { ++t; ++q; } }
    return t;
}

// r_ref = number of BWT runs of a single sequence (build a 1-string index).
static size_t r_ref_of(const std::string& ref) {
    MsRIndex idx; idx.build({ref});
    return idx.r_concat();
}

static void report(int k, uint64_t N, size_t rcat, size_t rcol, size_t V,
                   size_t r_ref, double build_ms, bool ok) {
    std::cout << std::left << std::fixed << std::setprecision(2)
              << std::setw(5)  << k
              << std::setw(11) << N
              << std::setw(10) << rcat
              << std::setw(11) << rcol
              << std::setw(8)  << r_ref
              << std::setw(7)  << (rcat ? double(rcol)/double(rcat) : 0.0)
              << std::setw(8)  << V
              << std::setw(11) << build_ms
              << (ok ? "yes" : "NO") << "\n";
}

// Generate k haplotypes from a real reference using a fixed shared catalog of
// SNP sites (chr-like): catalog size D = L*snp/maf, each carried w.p. maf.
static std::vector<std::string> simulate(const std::string& ref, int k,
                                         double snp, std::mt19937& rng,
                                         double maf = 0.4) {
    static const char A[4] = {'A','C','G','T'};
    int D = std::max(1, (int)(ref.size() * snp / maf));
    std::uniform_int_distribution<int> pos(0, (int)ref.size() - 1);
    std::vector<int> site(D); std::vector<char> alt(D);
    for (int s = 0; s < D; ++s) {
        int p = pos(rng); char c; do { c = A[rng()%4]; } while (c == ref[p]);
        site[s] = p; alt[s] = c;
    }
    std::bernoulli_distribution carry(maf);
    std::vector<std::string> H;
    for (int i = 0; i < k; ++i) {
        std::string s = ref;
        for (int j = 0; j < D; ++j) if (carry(rng)) s[site[j]] = alt[j];
        H.push_back(s);
    }
    return H;
}

static bool spot_check(MsRIndex& idx, const std::vector<std::string>& H,
                       const std::string& src, std::mt19937& rng) {
    if (src.size() < 40) return true;
    std::uniform_int_distribution<int> sd(0, (int)src.size() - 32);
    for (int q = 0; q < 12; ++q) {
        std::string p = src.substr(sd(rng), 32);
        if (idx.count(p) != naive_count(H, p)) return false;
    }
    return true;
}

int main() {
    std::mt19937 rng(20260607);

    // ---------- Part A: real reference + simulated shared SNPs ----------
    auto refrec = read_fasta("data/sarscov2_ref.fasta");
    if (refrec.empty()) { std::cerr << "missing data/sarscov2_ref.fasta\n"; return 1; }
    std::string ref = refrec[0];
    size_t rref = r_ref_of(ref);
    std::cout << "=== Part A: REAL reference (SARS-CoV-2 NC_045512.2, "
              << ref.size() << " bp) + simulated shared SNPs (0.1%) ===\n";
    std::cout << "r_ref (real genome) = " << rref
              << "   [random DNA of equal length would have ~"
              << "much larger r]\n\n";
    std::cout << std::left << std::setw(5) << "k" << std::setw(11) << "N"
              << std::setw(10) << "r_concat" << std::setw(11) << "r_collapse"
              << std::setw(8) << "r_ref" << std::setw(7) << "ratio"
              << std::setw(8) << "V" << std::setw(11) << "build(ms)" << "ok\n";
    std::cout << std::string(78, '-') << "\n";
    for (int k : {10, 30, 60, 94}) {
        std::mt19937 hr(1000 + k);
        auto H = simulate(ref, k, 0.001, hr);
        auto t0 = clk::now();
        MsRIndex idx; idx.build(H);
        double bms = ms_since(t0);
        auto st = idx.stats();
        bool ok = spot_check(idx, H, ref, rng);
        report(k, st.total_length, st.r_concat, st.r_collapse, st.num_variants,
               rref, bms, ok);
    }

    // ---------- Part B: real collection (real variants, unaligned) ----------
    auto raw = read_fasta("data/sarscov2_collection.fasta");
    // Keep good-quality sequences (few non-ACGT), then truncate to a common
    // length window (the genomes share a 5' start, so position 0 ~ aligns).
    std::vector<std::string> good;
    for (auto& s : raw) {
        if (s.size() < 29000) continue;
        size_t bad = 0; for (char c : s) if (c!='A'&&c!='C'&&c!='G'&&c!='T') ++bad;
        if (bad * 100 > s.size()) continue;           // >1% non-ACGT -> drop
        for (char& c : s) if (c!='A'&&c!='C'&&c!='G'&&c!='T') c = 'A'; // map IUPAC/N
        good.push_back(std::move(s));
    }
    size_t L = SIZE_MAX;
    for (auto& s : good) L = std::min(L, s.size());
    for (auto& s : good) s.resize(L);
    std::cout << "\n=== Part B: REAL collection of " << good.size()
              << " SARS-CoV-2 genomes (NCBI), real variants, truncated to L="
              << L << " (UNALIGNED) ===\n";
    std::cout << std::left << std::setw(5) << "k" << std::setw(11) << "N"
              << std::setw(10) << "r_concat" << std::setw(11) << "r_collapse"
              << std::setw(8) << "r_ref" << std::setw(7) << "ratio"
              << std::setw(8) << "V" << std::setw(11) << "build(ms)" << "ok\n";
    std::cout << std::string(78, '-') << "\n";
    size_t rref_b = good.empty() ? 0 : r_ref_of(good[0]);
    std::vector<int> ks;
    for (int k : {10, 30, 60, (int)good.size()}) if (k <= (int)good.size()) ks.push_back(k);
    for (int k : ks) {
        std::vector<std::string> H(good.begin(), good.begin() + k);
        auto t0 = clk::now();
        MsRIndex idx; idx.build(H);
        double bms = ms_since(t0);
        auto st = idx.stats();
        bool ok = spot_check(idx, H, H[0], rng);
        report(k, st.total_length, st.r_concat, st.r_collapse, st.num_variants,
               rref_b, bms, ok);
    }
    return 0;
}
