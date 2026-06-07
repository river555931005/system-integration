/**
 * @file real_genome_aligned.cpp
 * @brief Part C: aligned-then-collapse on the REAL SARS-CoV-2 collection.
 *
 * Part B (real_genome.cpp) showed that collapsing RAW, unaligned real genomes is
 * counterproductive: indels shift coordinates so offset grouping mis-groups
 * non-homologous columns. Here we first project every genome onto REFERENCE
 * coordinates via a banded global (edit-distance) alignment to NC_045512.2,
 * yielding an equal-length, column-homologous collection -- the "fixed
 * alignment" the paper's model assumes -- and then build the index. Collapse
 * should recover its benefit.
 *
 * Projection convention (standard reference projection): a reference position
 * aligned to a substituted/identical base takes that base; a reference position
 * deleted in the genome is filled with the reference base; genome insertions
 * relative to the reference are dropped (they have no reference column).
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
#include <cstdint>
#include <numeric>

using namespace msridx;
using clk = std::chrono::steady_clock;
static double ms_since(clk::time_point t0) {
    return std::chrono::duration<double, std::milli>(clk::now() - t0).count();
}

static std::vector<std::string> read_fasta(const std::string& path) {
    std::vector<std::string> seqs; std::ifstream in(path);
    std::string line, cur; bool have = false;
    while (std::getline(in, line)) {
        if (!line.empty() && line[0] == '>') { if (have) seqs.push_back(cur); cur.clear(); have = true; }
        else for (char c : line) { if (c>='a'&&c<='z') c=char(c-'a'+'A'); if (c>='A'&&c<='Z') cur+=c; }
    }
    if (have) seqs.push_back(cur);
    return seqs;
}

static uint64_t naive_count(const std::vector<std::string>& S, const std::string& p) {
    uint64_t t = 0;
    for (const auto& s : S) { size_t q=0; while ((q=s.find(p,q))!=std::string::npos){++t;++q;} }
    return t;
}
static size_t r_ref_of(const std::string& ref) { MsRIndex idx; idx.build({ref}); return idx.r_concat(); }

/**
 * Banded global alignment of genome G to reference R; project G onto R's
 * coordinates. Returns a string of length |R|. `edits` receives the edit
 * distance. Returns false if the band was too narrow (alignment unreliable).
 */
static bool project_to_ref(const std::string& R, const std::string& G,
                           std::string& proj, int& edits, int band = 600) {
    const int n = (int)R.size(), m = (int)G.size();
    const int W = std::max(band, std::abs(n - m) + 200);
    const int width = 2 * W + 1;
    const int INF = 1 << 29;
    // d = j - i in [-W, W]; column index c = d + W.
    std::vector<int> prev(width, INF), cur(width, INF);
    std::vector<uint8_t> tb((size_t)(n + 1) * width, 3); // 0 diag,1 up(del),2 left(ins)
    auto at = [&](int i, int c) -> uint8_t& { return tb[(size_t)i * width + c]; };

    // i = 0 row: f(0,j) = j (all insertions), j = d (since i=0 -> j=d)
    for (int d = 0; d <= W && d <= m; ++d) { prev[d + W] = d; at(0, d + W) = 2; }
    prev[0 + W] = 0; at(0, W) = 3;

    for (int i = 1; i <= n; ++i) {
        std::fill(cur.begin(), cur.end(), INF);
        for (int d = -W; d <= W; ++d) {
            int j = i + d; if (j < 0 || j > m) continue;
            int c = d + W; int best = INF; uint8_t dir = 3;
            if (j == 0) { best = i; dir = 1; cur[c] = best; at(i, c) = dir; continue; }
            // diagonal: f(i-1,j-1), same d, prev row
            if (prev[c] < INF) {
                int v = prev[c] + (R[i-1] == G[j-1] ? 0 : 1);
                if (v < best) { best = v; dir = 0; }
            }
            // up (deletion in G): f(i-1,j), d+1 in prev row
            if (d + 1 <= W && prev[c + 1] < INF) {
                int v = prev[c + 1] + 1; if (v < best) { best = v; dir = 1; }
            }
            // left (insertion in G): f(i,j-1), d-1 in current row
            if (d - 1 >= -W && cur[c - 1] < INF) {
                int v = cur[c - 1] + 1; if (v < best) { best = v; dir = 2; }
            }
            cur[c] = best; at(i, c) = dir;
        }
        std::swap(prev, cur);
    }
    int end_d = m - n;
    if (end_d < -W || end_d > W) return false;
    edits = prev[end_d + W];
    if (edits >= INF) return false;

    // Traceback from (n, m).
    proj.assign(n, 'A');
    int i = n, j = m;
    while (i > 0 || j > 0) {
        int c = (j - i) + W;
        if (c < 0 || c >= width) return false; // ran off band
        uint8_t dir = at(i, c);
        if (i > 0 && j > 0 && dir == 0) { proj[i-1] = G[j-1]; --i; --j; }
        else if (i > 0 && dir == 1)     { proj[i-1] = R[i-1]; --i; }      // deletion -> ref fill
        else if (j > 0 && dir == 2)     { --j; }                          // insertion -> drop
        else if (i > 0)                 { proj[i-1] = R[i-1]; --i; }       // safety
        else                            { --j; }
    }
    return true;
}

int main() {
    auto refrec = read_fasta("data/sarscov2_ref.fasta");
    if (refrec.empty()) { std::cerr << "missing ref\n"; return 1; }
    const std::string ref = refrec[0];
    const size_t rref = r_ref_of(ref);

    auto raw = read_fasta("data/sarscov2_collection.fasta");
    std::vector<std::string> good;
    for (auto& s : raw) {
        if (s.size() < 29000) continue;
        size_t bad = 0; for (char ch : s) if (ch!='A'&&ch!='C'&&ch!='G'&&ch!='T') ++bad;
        if (bad * 100 > s.size()) continue;
        for (char& ch : s) if (ch!='A'&&ch!='C'&&ch!='G'&&ch!='T') ch = 'A';
        good.push_back(std::move(s));
    }

    std::cout << "=== Part C: REFERENCE-GUIDED ALIGNED then collapse (real SARS-CoV-2) ===\n";
    std::cout << "reference NC_045512.2: " << ref.size() << " bp, r_ref = " << rref << "\n";

    // Project every genome onto reference coordinates.
    auto t0 = clk::now();
    std::vector<std::string> proj;
    std::vector<int> dists;
    for (auto& g : good) {
        std::string p; int e;
        if (project_to_ref(ref, g, p, e)) { proj.push_back(std::move(p)); dists.push_back(e); }
    }
    double align_ms = ms_since(t0);
    double mean_id = 0;
    if (!dists.empty()) {
        double me = std::accumulate(dists.begin(), dists.end(), 0.0) / dists.size();
        mean_id = 100.0 * (1.0 - me / ref.size());
    }
    std::cout << "aligned " << proj.size() << "/" << good.size()
              << " genomes in " << std::fixed << std::setprecision(0) << align_ms
              << " ms; mean identity to ref = " << std::setprecision(2) << mean_id << "%\n\n";

    std::cout << std::left << std::setw(5) << "k" << std::setw(11) << "N"
              << std::setw(10) << "r_concat" << std::setw(11) << "r_collapse"
              << std::setw(8) << "r_ref" << std::setw(7) << "ratio"
              << std::setw(8) << "V" << std::setw(11) << "build(ms)" << "ok\n";
    std::cout << std::string(78, '-') << "\n";

    std::mt19937 rng(7);
    std::vector<int> ks;
    for (int k : {10, 30, 60, (int)proj.size()}) if (k <= (int)proj.size()) ks.push_back(k);
    for (int k : ks) {
        std::vector<std::string> H(proj.begin(), proj.begin() + k);
        auto tb = clk::now();
        MsRIndex idx; idx.build(H);
        double bms = ms_since(tb);
        auto st = idx.stats();
        bool ok = true;
        std::uniform_int_distribution<int> sd(0, (int)H[0].size() - 32);
        for (int q = 0; q < 12; ++q) {
            std::string p = H[0].substr(sd(rng), 32);
            if (idx.count(p) != naive_count(H, p)) ok = false;
        }
        std::cout << std::left << std::fixed << std::setprecision(2)
                  << std::setw(5) << k << std::setw(11) << st.total_length
                  << std::setw(10) << st.r_concat << std::setw(11) << st.r_collapse
                  << std::setw(8) << rref << std::setw(7) << (double)st.r_collapse/st.r_concat
                  << std::setw(8) << st.num_variants << std::setw(11) << bms
                  << (ok ? "yes" : "NO") << "\n";
    }
    return 0;
}
