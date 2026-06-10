/**
 * @file compare_baseline.cpp
 * @brief Head-to-head: ms-r-index vs a plain run-length r-index baseline
 *        (Gagie--Navarro--Prezza style, plain_rindex.hpp) and the eBWT r-index
 *        run count, on IDENTICAL synthetic pangenome data.
 *
 * Addresses the review point that the named rivals (plain r-index over the
 * concatenation; eBWT r-index) were never benchmarked. We measure, for growing
 * k, the competing space proxies (r_concat vs r_eBWT vs r_collapse+V) and the
 * count-query throughput of the baseline vs the ms-r-index, with a 3-way
 * correctness check (baseline == ms-r-index == naive).
 */

#include "../include/ms_r_index.hpp"
#include "../include/ebwt.hpp"
#include "plain_rindex.hpp"

#include <chrono>
#include <random>
#include <string>
#include <vector>
#include <iostream>
#include <iomanip>

using namespace msridx;
using clk = std::chrono::steady_clock;
static double us_per(clk::time_point t0, int q) {
    return std::chrono::duration<double, std::micro>(clk::now() - t0).count() / q;
}

static std::string random_dna(uint64_t len, std::mt19937& rng) {
    static const char A[4] = {'A', 'C', 'G', 'T'};
    std::string s(len, 'A');
    for (uint64_t i = 0; i < len; ++i) s[i] = A[rng() % 4];
    return s;
}

// Shared-catalog haplotypes (chr20-like): fixed polymorphic sites, each carried
// independently with frequency maf -> r_collapse saturates as k grows.
static std::vector<std::string> make_haplotypes(const std::string& ref, int k,
                                                double snp_rate, std::mt19937& rng,
                                                double maf = 0.4) {
    static const char A[4] = {'A', 'C', 'G', 'T'};
    int n_sites = std::max(1, (int)(ref.size() * snp_rate / maf));
    std::uniform_int_distribution<int> pos(0, (int)ref.size() - 1);
    std::vector<int> site; std::vector<char> alt;
    for (int s = 0; s < n_sites; ++s) {
        int p = pos(rng);
        char c; do { c = A[rng() % 4]; } while (c == ref[p]);
        site.push_back(p); alt.push_back(c);
    }
    std::bernoulli_distribution carry(maf);
    std::vector<std::string> H;
    for (int i = 0; i < k; ++i) {
        std::string s = ref;
        for (int s2 = 0; s2 < n_sites; ++s2) if (carry(rng)) s[site[s2]] = alt[s2];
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
    uint64_t L = (argc > 1) ? std::stoull(argv[1]) : 2000;
    double snp = (argc > 2) ? std::stod(argv[2]) : 0.01;
    std::vector<int> ks = {10, 30, 60, 94};

    std::mt19937 rng(20260609);
    std::string ref = random_dna(L, rng);

    std::cout << "Baseline comparison: ms-r-index vs plain r-index vs eBWT r-index\n";
    std::cout << "reference L=" << L << ", SNP rate=" << snp << "\n\n";
    std::cout << std::left
              << std::setw(5)  << "k"     << std::setw(10) << "N"
              << std::setw(10) << "r_conc" << std::setw(10) << "r_eBWT"
              << std::setw(10) << "r_coll" << std::setw(8)  << "V"
              << std::setw(12) << "rcoll+V"
              << std::setw(11) << "cnt_plain" << std::setw(11) << "cnt_ms"
              << std::setw(9)  << "speedup" << "ok\n";
    std::cout << std::string(105, '-') << "\n";

    for (int k : ks) {
        std::mt19937 hrng(1000 + k);
        auto H = make_haplotypes(ref, k, snp, hrng);

        MsRIndex idx; idx.build(H);
        auto st = idx.stats();

        // Plain r-index over the concatenation (separators + terminator).
        std::string T;
        for (const auto& s : H) { T += s; T += '\x01'; }
        T += '\x00';
        PlainRIndex base; base.build(T);

        // eBWT run count (the eBWT r-index space proxy).
        EBWTResult eb = build_ebwt(H);
        size_t r_ebwt = eb.num_runs();

        // Query set: length-24 patterns from the reference.
        const int Q = 500, plen = 24;
        std::vector<std::string> pats;
        std::uniform_int_distribution<int> sd(0, (int)ref.size() - plen);
        for (int q = 0; q < Q; ++q) pats.push_back(ref.substr(sd(hrng), plen));

        auto t0 = clk::now(); uint64_t a = 0;
        for (const auto& p : pats) a += base.count(p);
        double cnt_plain = us_per(t0, Q);

        t0 = clk::now(); uint64_t b = 0;
        for (const auto& p : pats) b += idx.count(p);
        double cnt_ms = us_per(t0, Q);

        // 3-way correctness: baseline == ms-r-index == naive.
        bool ok = (a == b);
        for (int q = 0; q < 20 && ok; ++q) {
            uint64_t nv = naive_count(H, pats[q]);
            if (base.count(pats[q]) != nv || idx.count(pats[q]) != nv) ok = false;
        }

        std::cout << std::left << std::fixed << std::setprecision(2)
                  << std::setw(5)  << k << std::setw(10) << st.total_length
                  << std::setw(10) << st.r_concat << std::setw(10) << r_ebwt
                  << std::setw(10) << st.r_collapse << std::setw(8) << st.num_variants
                  << std::setw(12) << (st.r_collapse + st.num_variants)
                  << std::setw(11) << cnt_plain << std::setw(11) << cnt_ms
                  << std::setw(9)  << (cnt_plain / cnt_ms)
                  << (ok ? "yes" : "NO") << "\n";
    }
    return 0;
}
