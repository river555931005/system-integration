/**
 * @file benchmark.cpp
 * @brief End-to-end benchmark on synthetic chr20-like pangenome data.
 *
 * Generates a fixed reference and k haplotypes with a human-like SNP rate
 * (~0.1%), then measures, for growing k:
 *   - construction time via build() (prefix-doubling SA) and build_via_pfp()
 *     (PFP dictionary-only merge),
 *   - r_concat, r_collapse (k-independence), variant count V, index size,
 *   - PFP dictionary / parse sizes (repetition-aware compression),
 *   - count and locate query throughput,
 *   - a correctness spot-check (count/locate vs naive on sampled patterns).
 *
 * The reference is random DNA, which is a WORST case for the number of BWT runs
 * (real genomes are repetitive and compress far better); the k-independence of
 * r_collapse and the PFP compression shown here are therefore conservative.
 */

#include "../include/ms_r_index.hpp"
#include "../include/pfp.hpp"

#include <chrono>
#include <random>
#include <string>
#include <vector>
#include <set>
#include <iostream>
#include <iomanip>

using namespace msridx;
using clk = std::chrono::steady_clock;
static double ms_since(clk::time_point t0) {
    return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

static std::string random_dna(uint64_t len, std::mt19937& rng) {
    static const char A[4] = {'A', 'C', 'G', 'T'};
    std::string s(len, 'A');
    for (uint64_t i = 0; i < len; ++i) s[i] = A[rng() % 4];
    return s;
}

// k haplotypes drawn from a SHARED catalog of common variant sites (chr20-like:
// most variation occurs at a fixed set of polymorphic sites with a fixed
// alternate allele). Each haplotype carries each catalog allele independently
// with probability `maf`. Because the catalog is fixed, the number of DISTINCT
// variant sites saturates as k grows -> r_collapse approaches k-independence
// (the paper's r_collapse <= r_ref + O(D) regime).
static std::vector<std::string> make_haplotypes(const std::string& ref, int k,
                                                double snp_rate, std::mt19937& rng,
                                                double maf = 0.4) {
    static const char A[4] = {'A', 'C', 'G', 'T'};
    int n_sites = std::max(1, (int)(ref.size() * snp_rate / maf)); // catalog size
    std::uniform_int_distribution<int> pos(0, (int)ref.size() - 1);
    std::vector<int> site;
    std::vector<char> alt;
    for (int s = 0; s < n_sites; ++s) {
        int p = pos(rng);
        char c; do { c = A[rng() % 4]; } while (c == ref[p]);
        site.push_back(p);
        alt.push_back(c);
    }
    std::bernoulli_distribution carry(maf);
    std::vector<std::string> H;
    for (int i = 0; i < k; ++i) {
        std::string s = ref;
        for (int s2 = 0; s2 < n_sites; ++s2)
            if (carry(rng)) s[site[s2]] = alt[s2];
        H.push_back(s);
    }
    return H;
}

static uint64_t naive_count(const std::vector<std::string>& S, const std::string& p) {
    uint64_t t = 0;
    for (const auto& s : S) { size_t q = 0; while ((q = s.find(p, q)) != std::string::npos) { ++t; ++q; } }
    return t;
}

int main(int argc, char** argv) {
    uint64_t L = (argc > 1) ? std::stoull(argv[1]) : 10000; // reference length
    double snp = (argc > 2) ? std::stod(argv[2]) : 0.001;   // SNP rate (~0.1%)
    std::vector<int> ks = {10, 30, 60, 94};

    std::mt19937 rng(20260603);
    std::string ref = random_dna(L, rng);

    std::cout << "chr20-like synthetic benchmark\n";
    std::cout << "reference length L = " << L << ", SNP rate = " << snp
              << " (" << (int)(L * snp) << " SNPs/haplotype)\n\n";

    std::cout << std::left
              << std::setw(5)  << "k"
              << std::setw(11) << "N"
              << std::setw(10) << "r_concat"
              << std::setw(11) << "r_colla."
              << std::setw(7)  << "ratio"
              << std::setw(8)  << "V"
              << std::setw(11) << "idx(KB)"
              << std::setw(12) << "build(ms)"
              << std::setw(12) << "pfp(ms)"
              << std::setw(11) << "|D|"
              << std::setw(11) << "|P|"
              << std::setw(10) << "cnt(us)"
              << std::setw(10) << "loc(us)"
              << "ok\n";
    std::cout << std::string(128, '-') << "\n";

    for (int k : ks) {
        std::mt19937 hrng(1000 + k);
        auto H = make_haplotypes(ref, k, snp, hrng);

        // build() (prefix-doubling)
        auto t0 = clk::now();
        MsRIndex idx;
        idx.build(H);
        double build_ms = ms_since(t0);
        auto st = idx.stats();

        // build_via_pfp() (PFP dictionary-only merge)
        t0 = clk::now();
        MsRIndex idxp;
        idxp.build_via_pfp(H, 10, 100);
        double pfp_ms = ms_since(t0);

        // PFP parse sizes on the indexed text.
        std::string T;
        for (const auto& s : H) { T += s; T += '\x01'; }
        PFPParser parser;
        parser.parse(T, 10, 100);
        PFPStats ps = parser.stats();

        // Query benchmark: random length-32 patterns drawn from the reference.
        const int Q = 200, plen = 32;
        std::vector<std::string> pats;
        std::uniform_int_distribution<int> sd(0, (int)ref.size() - plen);
        for (int q = 0; q < Q; ++q) pats.push_back(ref.substr(sd(hrng), plen));

        t0 = clk::now();
        uint64_t csum = 0;
        for (const auto& p : pats) csum += idx.count(p);
        double cnt_us = ms_since(t0) * 1000.0 / Q;

        const int QL = 40; // locate is heavier; sample fewer
        t0 = clk::now();
        uint64_t lsum = 0;
        for (int q = 0; q < QL; ++q) lsum += idx.locate(pats[q]).size();
        double loc_us = ms_since(t0) * 1000.0 / QL;

        // Correctness spot-check: count/locate vs naive, and build vs build_via_pfp.
        bool ok = true;
        for (int q = 0; q < 10; ++q) {
            const auto& p = pats[q];
            if (idx.count(p) != naive_count(H, p)) ok = false;
            if (idx.count(p) != idxp.count(p)) ok = false;
            if (idx.locate(p) != idxp.locate(p)) ok = false;
            if (idx.list_documents(p) != idxp.list_documents(p)) ok = false;
        }
        (void)csum; (void)lsum;

        std::cout << std::left << std::fixed << std::setprecision(2)
                  << std::setw(5)  << k
                  << std::setw(11) << st.total_length
                  << std::setw(10) << st.r_concat
                  << std::setw(11) << st.r_collapse
                  << std::setw(7)  << st.compression_ratio
                  << std::setw(8)  << st.num_variants
                  << std::setw(11) << (st.space_bytes / 1024)
                  << std::setw(12) << build_ms
                  << std::setw(12) << pfp_ms
                  << std::setw(11) << ps.dict_size
                  << std::setw(11) << ps.num_phrases
                  << std::setw(10) << cnt_us
                  << std::setw(10) << loc_us
                  << (ok ? "yes" : "NO") << "\n";
    }
    return 0;
}
