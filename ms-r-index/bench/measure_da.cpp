/**
 * @file measure_da.cpp
 * @brief Empirical compressibility of the document array DA, in support of
 *        Conjecture (repetitive-collection compression of the listing index).
 *
 * For reference-aligned, substitution-only collections with a SHARED variant
 * catalog (chr20-like: variants concentrated at D fixed polymorphic columns),
 * we vary k and measure how the document array compresses:
 *
 *   - runs(DA)  : number of maximal equal-value runs in DA. Expected Theta(N)
 *                 (DA is NOT run-length compressible -- the motivation for the
 *                 conjecture).
 *   - z(DA)     : greedy LZ77 phrase count of DA -- a standard repetitiveness
 *                 measure that lower-bounds grammar size; grammar/LZ document
 *                 listing (Cobas-Navarro) uses O(z polylog) space.
 *
 * The hypothesis (Conjecture) is that z(DA) is governed by r_collapse + D + k
 * -- k-independent in its dominant (r_collapse) term and FAR below r_concat and
 * N -- so a grammar-compressed listing index is asymptotically dominated by the
 * O(r_collapse + V)-word core.
 *
 * Output: a CSV-style table to stdout.
 */

#include "../include/ms_r_index.hpp"

#include <iostream>
#include <vector>
#include <string>
#include <random>
#include <cstdint>
#include <unordered_map>

using namespace msridx;

// Shared-catalog generation: fixed reference, D fixed polymorphic columns; each
// string independently carries the alt allele at each catalog site w.p. f.
static std::vector<std::string> gen_shared_catalog(const std::string& ref, int k,
                                                   int D, double f,
                                                   std::mt19937& rng) {
    const std::string alpha = "ACGT";
    std::uniform_int_distribution<int> pos_dist(0, (int)ref.size() - 1);
    std::uniform_real_distribution<double> coin(0.0, 1.0);

    std::vector<int> sites;
    {
        std::vector<int> used(ref.size(), 0);
        for (int d = 0; d < D; ++d) {
            int p;
            do { p = pos_dist(rng); } while (used[p]);
            used[p] = 1;
            sites.push_back(p);
        }
    }
    // Pre-pick a fixed alt allele per site (shared across strings).
    std::vector<char> alt(sites.size());
    for (size_t s = 0; s < sites.size(); ++s) {
        char o = ref[sites[s]], r;
        do { r = alpha[rng() % 4]; } while (r == o);
        alt[s] = r;
    }

    std::vector<std::string> out;
    for (int i = 0; i < k; ++i) {
        std::string s = ref;
        for (size_t si = 0; si < sites.size(); ++si)
            if (coin(rng) < f) s[sites[si]] = alt[si];
        out.push_back(s);
    }
    return out;
}

static size_t count_runs(const std::vector<uint32_t>& a) {
    if (a.empty()) return 0;
    size_t r = 1;
    for (size_t i = 1; i < a.size(); ++i) if (a[i] != a[i - 1]) ++r;
    return r;
}

// Greedy LZ77 phrase count (non-overlapping source window), bucketed by the
// first symbol for speed. A repetitiveness proxy / grammar-size lower bound.
static size_t lz77_phrases(const std::vector<uint32_t>& a) {
    const size_t n = a.size();
    std::unordered_map<uint32_t, std::vector<size_t>> occ;  // symbol -> positions
    size_t z = 0, i = 0;
    while (i < n) {
        size_t best = 0;
        auto it = occ.find(a[i]);
        if (it != occ.end()) {
            for (size_t j : it->second) {
                // match a[j..] vs a[i..], require source window [j, j+L) within [0,i)
                size_t L = 0;
                while (i + L < n && j + L < i && a[j + L] == a[i + L]) ++L;
                if (L > best) best = L;
            }
        }
        size_t step = (best == 0) ? 1 : best;
        // register the positions consumed by this phrase
        for (size_t t = 0; t < step; ++t) occ[a[i + t]].push_back(i + t);
        i += step;
        ++z;
    }
    return z;
}

int main(int argc, char** argv) {
    int n = (argc > 1) ? std::atoi(argv[1]) : 100;   // reference length
    int D = (argc > 2) ? std::atoi(argv[2]) : 10;    // variant catalog size
    double f = (argc > 3) ? std::atof(argv[3]) : 0.3;

    std::mt19937 rng(12345);
    const std::string alpha = "ACGT";
    std::string ref;
    for (int i = 0; i < n; ++i) ref += alpha[rng() % 4];

    std::cout << "k,N,r_concat,r_collapse,V,D,runs_DA,z_DA,z_C,M_incidence,"
                 "zDA_over_rconcat,zC_over_N,M_over_N\n";

    for (int k : {2, 4, 8, 16, 32, 64, 128}) {
        auto strings = gen_shared_catalog(ref, k, D, f, rng);
        MsRIndex idx;
        idx.build(strings);
        auto st = idx.stats();
        const auto& da = idx.doc_rmq().da();

        size_t runsDA = count_runs(da);
        size_t zDA = lz77_phrases(da);
        // z(C): C is incompressible (Theorem E motivation); M: run incidence size.
        std::vector<uint32_t> Cvals(idx.doc_rmq().c().size());
        for (size_t p = 0; p < Cvals.size(); ++p)
            Cvals[p] = (uint32_t)(idx.doc_rmq().c()[p] + 1);  // shift -1 -> 0
        size_t zC = lz77_phrases(Cvals);
        uint64_t M = idx.run_incidence_size();

        std::cout << k << "," << st.total_length << "," << st.r_concat << ","
                  << st.r_collapse << "," << st.num_variants << "," << D << ","
                  << runsDA << "," << zDA << "," << zC << "," << M << ","
                  << (double)zDA / std::max<size_t>(st.r_concat, 1) << ","
                  << (double)zC / std::max<uint64_t>(st.total_length, 1) << ","
                  << (double)M / std::max<uint64_t>(st.total_length, 1) << "\n";
    }
    return 0;
}
