/**
 * @file test_goals.cpp
 * @brief Correctness tests for the three goals:
 *   Goal 1: eBWT ingestion via build_from_bwt() (addresses ISSUES T7).
 *   Goal 2: exact document listing via a wavelet tree on the document array.
 *   Goal 3: O(1) LF-mapping via a Move structure with virtual variant splits.
 *
 * Every claim is checked against an independent baseline; nothing is asserted
 * without a numeric / structural verification.
 */

#include "../include/ms_r_index.hpp"
#include "../include/ebwt.hpp"
#include "../include/pfp.hpp"

#include <iostream>
#include <string>
#include <vector>
#include <set>
#include <random>
#include <cstdint>

using namespace msridx;

static int tests_passed = 0;
static int tests_failed = 0;

static void check(bool cond, const std::string& name) {
    if (cond) { std::cout << "  PASS: " << name << "\n"; ++tests_passed; }
    else      { std::cout << "  FAIL: " << name << "\n"; ++tests_failed; }
}

// Generate k equal-length strings from a reference with d substitutions each.
static std::vector<std::string> gen_equal_len(const std::string& ref, int k, int d,
                                              std::mt19937& rng) {
    const std::string alpha = "ACGT";
    std::vector<std::string> out;
    std::uniform_int_distribution<int> pos_dist(0, (int)ref.size() - 1);
    for (int i = 0; i < k; ++i) {
        std::string s = ref;
        std::set<int> used;
        for (int j = 0; j < d && (int)used.size() < (int)ref.size(); ++j) {
            int p; do { p = pos_dist(rng); } while (used.count(p));
            used.insert(p);
            char o = s[p], r;
            do { r = alpha[rng() % 4]; } while (r == o);
            s[p] = r;
        }
        out.push_back(s);
    }
    return out;
}

// ============================================================
// Goal 1: eBWT ingestion
// ============================================================
void test_goal1_ebwt() {
    std::cout << "\n=== Goal 1: eBWT ingestion (build_from_bwt) ===\n";

    std::mt19937 rng(2026);
    std::string ref;
    const std::string alpha = "ACGT";
    for (int i = 0; i < 40; ++i) ref += alpha[rng() % 4];

    for (int k : {2, 4, 8, 16}) {
        auto strings = gen_equal_len(ref, k, 3, rng);

        // Build the eBWT and ingest it through the generic interface.
        EBWTResult e = build_ebwt(strings);
        MsRIndex idx;
        idx.build_from_bwt(e.ebwt, e.source_array, e.offsets, e.sa, e.boundaries, e.k);

        // Count correctness against the cyclic-naive baseline (sentinel-free
        // eBWT counts cyclic occurrences).
        bool all_ok = true;
        std::vector<std::string> pats;
        for (int t = 0; t < 12; ++t) {
            int len = 2 + (rng() % 4);
            int start = rng() % (int)ref.size();
            std::string p;
            for (int t2 = 0; t2 < len; ++t2) p += ref[(start + t2) % ref.size()];
            pats.push_back(p);
        }
        pats.push_back("ZZZ"); // absent
        for (const auto& p : pats) {
            uint64_t got = idx.count(p);
            uint64_t exp = cyclic_naive_count(strings, p);
            if (got != exp) {
                std::cout << "    MISMATCH k=" << k << " p=\"" << p
                          << "\" got=" << got << " exp=" << exp << "\n";
                all_ok = false;
            }
        }
        check(all_ok, "eBWT-path count == cyclic-naive (k=" + std::to_string(k) + ")");

        // T7 empirical relationship: r_collapse vs r_eBWT.
        size_t r_ebwt = e.num_runs();
        size_t r_collapse = idx.r_collapse();
        std::cout << "    k=" << k << ": r_eBWT=" << r_ebwt
                  << " r_collapse=" << r_collapse
                  << " r_concat(eBWT-path)=" << idx.r_concat() << "\n";
        // The collapsed structure should never have more runs than the eBWT it
        // was built from (collapsing only merges homologous runs).
        check(r_collapse <= r_ebwt,
              "r_collapse <= r_eBWT (k=" + std::to_string(k) + ")");

        // The Move structure (Goal 3) must also be correct on the eBWT path.
        MoveStructure mv = idx.move_structure();
        bool mv_ok = mv.verify_and_measure(
            [&](uint64_t p) { return idx.lf_mapping(p); });
        check(mv_ok, "eBWT-path Move-LF == lf_mapping (k=" + std::to_string(k) + ")");
    }
}

static uint64_t naive_count_collection_(const std::vector<std::string>& strings,
                                        const std::string& p) {
    uint64_t total = 0;
    for (const auto& s : strings) {
        size_t pos = 0;
        while ((pos = s.find(p, pos)) != std::string::npos) { ++total; ++pos; }
    }
    return total;
}

static std::set<uint32_t> naive_docs(const std::vector<std::string>& strings,
                                     const std::string& p) {
    std::set<uint32_t> d;
    for (uint32_t i = 0; i < strings.size(); ++i)
        if (strings[i].find(p) != std::string::npos) d.insert(i);
    return d;
}

// Naive locate matching build()'s concatenation layout (each string + 1 sentinel).
static std::vector<LocateResult> naive_locate(const std::vector<std::string>& strings,
                                              const std::string& p) {
    std::vector<LocateResult> out;
    uint64_t off = 0;
    for (uint32_t i = 0; i < strings.size(); ++i) {
        const std::string& s = strings[i];
        size_t pos = 0;
        while ((pos = s.find(p, pos)) != std::string::npos) {
            out.push_back({off + pos, i});
            ++pos;
        }
        off += s.size() + 1; // +1 for the sentinel
    }
    std::sort(out.begin(), out.end());
    return out;
}

// ============================================================
// Goal 2: exact document listing via wavelet tree
// ============================================================
void test_goal2_doclisting() {
    std::cout << "\n=== Goal 2: exact document listing (wavelet tree) ===\n";

    std::mt19937 rng(99);
    std::string ref;
    const std::string alpha = "ACGT";
    for (int i = 0; i < 50; ++i) ref += alpha[rng() % 4];

    int exact_ok = 0, exact_total = 0;
    int superset_strictly_larger = 0;
    bool all_exact = true, all_superset_valid = true;

    for (int k : {3, 6, 12}) {
        auto strings = gen_equal_len(ref, k, 4, rng);
        // Distinct strings layout: use the linear (sentinel) build path so the
        // baseline is ordinary (non-cyclic) substring containment.
        MsRIndex idx;
        idx.build(strings);

        std::vector<std::string> pats;
        for (int t = 0; t < 25; ++t) {
            int len = 2 + (rng() % 4);
            int start = rng() % ((int)ref.size() - len);
            pats.push_back(ref.substr(start, len));
        }
        for (const auto& p : pats) {
            auto exact = idx.list_documents(p);
            auto superset = idx.list_documents_run_superset(p);
            auto expected = naive_docs(strings, p);

            ++exact_total;
            if (exact == expected) ++exact_ok; else all_exact = false;

            // The run-superset must contain the exact answer.
            for (auto d : expected)
                if (superset.find(d) == superset.end()) all_superset_valid = false;
            if (superset.size() > exact.size()) ++superset_strictly_larger;
        }
    }

    std::cout << "    exact matches: " << exact_ok << "/" << exact_total << "\n";
    std::cout << "    cases where run-superset was strictly larger: "
              << superset_strictly_larger << "\n";
    check(all_exact, "wavelet-tree document listing is EXACT (== naive)");
    check(all_superset_valid, "run-level method is a valid superset");
    check(superset_strictly_larger > 0,
          "run-superset is sometimes strictly larger (motivates exact method)");
}

// ============================================================
// Goal 3: O(1) LF-mapping via Move structure with variant splits
// ============================================================
void test_goal3_move() {
    std::cout << "\n=== Goal 3: O(1) LF-mapping (Move structure) ===\n";

    std::mt19937 rng(424242);
    std::string ref;
    const std::string alpha = "ACGT";
    for (int i = 0; i < 60; ++i) ref += alpha[rng() % 4];

    bool all_lf_ok = true, all_locate_ok = true, all_scan_bounded = true;
    uint64_t global_max_scan = 0;

    for (int k : {2, 4, 8, 16, 32}) {
        auto strings = gen_equal_len(ref, k, 4, rng);
        MsRIndex idx;
        idx.build(strings);

        // (a) Exhaustive LF equivalence: Move-LF(i) == lf_mapping(i) for all i,
        //     and the returned interval index always contains the result.
        MoveStructure mv = idx.move_structure(); // copy for measurement sweep
        bool ok = mv.verify_and_measure(
            [&](uint64_t p) { return idx.lf_mapping(p); });
        if (!ok) all_lf_ok = false;

        uint64_t max_scan = mv.measured_max_scan();
        global_max_scan = std::max(global_max_scan, max_scan);
        // With balance_d = 4 the forward scan must stay below 4.
        if (max_scan >= 4) all_scan_bounded = false;

        // (b) Move-based locate must match the reference locate exactly.
        std::vector<std::string> pats;
        for (int t = 0; t < 15; ++t) {
            int len = 2 + (rng() % 4);
            int start = rng() % ((int)ref.size() - len);
            pats.push_back(ref.substr(start, len));
        }
        for (const auto& p : pats) {
            auto a = idx.locate(p);
            auto b = idx.locate_via_move(p);
            if (a != b) all_locate_ok = false;
            // Also verify against the naive baseline (locate was untested before).
            if (a != naive_locate(strings, p)) all_locate_ok = false;
        }

        std::cout << "    k=" << k
                  << ": intervals " << mv.num_intervals_unbalanced()
                  << " -> " << mv.num_intervals()
                  << " (+" << mv.num_added_by_balancing() << " by balancing)"
                  << ", r_collapse=" << idx.r_collapse()
                  << ", V=" << idx.stats().num_variants
                  << ", max_scan=" << max_scan << "\n";
    }

    check(all_lf_ok, "Move-LF(i) == lf_mapping(i) for ALL i (exhaustive)");
    check(all_locate_ok, "locate == locate_via_move == naive (exact)");
    check(all_scan_bounded,
          "forward scan < balance_d (=4): max observed = "
          + std::to_string(global_max_scan));
}

// ============================================================
// Large k (> 64): human-pangenome scale in k. Exercises ALL operations.
// ============================================================
void test_large_k() {
    std::cout << "\n=== Large k (> 64): count / locate / doclisting / Move ===\n";

    std::mt19937 rng(20260602);
    std::string ref;
    const std::string alpha = "ACGT";
    for (int i = 0; i < 24; ++i) ref += alpha[rng() % 4];

    bool count_ok = true, locate_ok = true, exact_ok = true;
    bool superset_ok = true, move_ok = true, scan_ok = true;

    // 94 = HPRC chr20 haplotypes; 128 = exactly 2 words; 130 = spills to 3 words.
    for (int k : {94, 128, 130, 200}) {
        auto strings = gen_equal_len(ref, k, 3, rng);
        MsRIndex idx;
        idx.build(strings);

        auto st = idx.stats();
        size_t wpr = idx.merged_rlbwt().source_bits().words_per_run();

        std::vector<std::string> pats;
        for (int t = 0; t < 12; ++t) {
            int len = 2 + (rng() % 4);
            int start = rng() % ((int)ref.size() - len);
            pats.push_back(ref.substr(start, len));
        }

        for (const auto& p : pats) {
            if (idx.count(p) != naive_count_collection_(strings, p)) count_ok = false;
            if (idx.locate(p) != naive_locate(strings, p)) locate_ok = false;

            auto exact = idx.list_documents(p);
            auto superset = idx.list_documents_run_superset(p);
            auto expected = naive_docs(strings, p);
            if (exact != expected) exact_ok = false;
            for (auto d : expected)
                if (superset.find(d) == superset.end()) superset_ok = false;
        }

        // Move structure: exhaustive LF equality + bounded scan, at large k.
        MoveStructure mv = idx.move_structure();
        if (!mv.verify_and_measure([&](uint64_t q) { return idx.lf_mapping(q); }))
            move_ok = false;
        if (mv.measured_max_scan() >= 4) scan_ok = false;

        std::cout << "    k=" << k << ": words/run=" << wpr
                  << ", r_collapse=" << st.r_collapse
                  << ", srcbits=" << idx.merged_rlbwt().source_bits().space_bytes()
                  << " B, total~" << st.space_bytes << " B"
                  << ", max_scan=" << mv.measured_max_scan() << "\n";
    }

    check(count_ok, "count correct for k > 64");
    check(locate_ok, "locate (position+source) correct for k > 64");
    check(exact_ok, "exact document listing correct for k > 64");
    check(superset_ok, "run-superset valid (>= exact) for k > 64");
    check(move_ok, "Move-LF == lf_mapping for k > 64 (exhaustive)");
    check(scan_ok, "Move forward scan bounded (< 4) for k > 64");
}

// Concatenate strings with a single 0x01 sentinel each (as MsRIndex::build does).
static std::string concat_with_sentinel(const std::vector<std::string>& S) {
    std::string T;
    for (const auto& s : S) { T += s; T += '\x01'; }
    return T;
}

// ============================================================
// PFP front-end: lossless parse + repetition-aware compression
// ============================================================
void test_pfp() {
    std::cout << "\n=== PFP front-end (parser + compression) ===\n";

    std::mt19937 rng(13);
    const std::string alpha = "ACGT";
    std::string ref;
    for (int i = 0; i < 150; ++i) ref += alpha[rng() % 4];

    bool recon_ok = true;

    // Repetitive collection: many near-identical strings (pangenome-like). The
    // dictionary saturates (bounded by the reference + variants), so |D| stays
    // small while N grows -- the property PFP exploits at genome scale.
    auto rep = gen_equal_len(ref, 60, 3, rng);
    std::string T_rep = concat_with_sentinel(rep);
    PFPParser pr; pr.parse(T_rep, 4, 16);
    if (pr.reconstruct() != T_rep) recon_ok = false;
    PFPStats sr = pr.stats();

    // Random collection of the SAME total length (non-repetitive).
    std::string T_rand;
    while (T_rand.size() < T_rep.size()) {
        if (rng() % 25 == 0) T_rand += '\x01'; else T_rand += alpha[rng() % 4];
    }
    T_rand.resize(T_rep.size());
    if (!T_rand.empty() && T_rand.back() == '\x00') T_rand.back() = '\x01';
    PFPParser pq; pq.parse(T_rand, 4, 16);
    if (pq.reconstruct() != T_rand) recon_ok = false;
    PFPStats sq = pq.stats();

    std::cout << "    repetitive : N=" << sr.text_length
              << " |D|=" << sr.dict_size << " |P|=" << sr.num_phrases
              << " pfp_bytes=" << sr.pfp_bytes() << "\n";
    std::cout << "    random     : N=" << sq.text_length
              << " |D|=" << sq.dict_size << " |P|=" << sq.num_phrases
              << " pfp_bytes=" << sq.pfp_bytes() << "\n";

    check(recon_ok, "PFP reconstruction is lossless (T rebuilt from D,P)");
    check(sr.dict_size < sq.dict_size,
          "PFP dictionary smaller on repetitive than random data");
    check(sr.pfp_bytes() < sq.pfp_bytes(),
          "PFP footprint smaller on repetitive than random data");

    // The PFP parse must encode exactly the text MsRIndex::build() indexes, so
    // the parse is a faithful front-end for that construction.
    std::vector<std::string> tiny = {"ACGTACGT", "ACGTTCGT", "ACGAACGT"};
    PFPParser pt; pt.parse(concat_with_sentinel(tiny), 4, 8);
    check(pt.reconstruct() == concat_with_sentinel(tiny),
          "PFP parse matches the text MsRIndex indexes (faithful front-end)");
}

// ============================================================
// PFP merge: dictionary-only construction == naive SA, and an index built via
// PFP is identical to one built via the direct path.
// ============================================================
void test_pfp_construction() {
    std::cout << "\n=== PFP dictionary-only construction (build_via_pfp) ===\n";

    std::mt19937 rng(2027);
    const std::string alpha = "ACGT";
    std::string ref;
    for (int i = 0; i < 60; ++i) ref += alpha[rng() % 4];

    bool sa_ok = true, index_ok = true;

    for (int k : {3, 8, 20, 50}) {
        auto strings = gen_equal_len(ref, k, 3, rng);

        // The PFP-merge SA must equal the ground-truth SA of the concatenation.
        std::string T = concat_with_sentinel(strings);
        if (pfp_build_sa(T, 4, 16) != build_suffix_array(T)) sa_ok = false;

        // An index built via PFP must answer identically to the direct build.
        MsRIndex a; a.build(strings);
        MsRIndex b; b.build_via_pfp(strings, 4, 16);

        std::vector<std::string> pats;
        for (int t = 0; t < 15; ++t) {
            int len = 2 + (rng() % 4);
            int start = rng() % ((int)ref.size() - len);
            pats.push_back(ref.substr(start, len));
        }
        for (const auto& pat : pats) {
            if (a.count(pat) != b.count(pat)) index_ok = false;
            if (a.locate(pat) != b.locate(pat)) index_ok = false;
            if (a.list_documents(pat) != b.list_documents(pat)) index_ok = false;
        }
        if (a.r_collapse() != b.r_collapse()) index_ok = false;
    }

    check(sa_ok, "PFP-merge SA == ground-truth SA (dictionary-only)");
    check(index_ok, "build_via_pfp index == build index (count/locate/listing)");
}

// ============================================================
// I8: equal-length detection + correctness under variable lengths
// ============================================================
void test_variable_length() {
    std::cout << "\n=== I8: variable-length collections ===\n";

    std::mt19937 rng(909);
    const std::string alpha = "ACGT";
    std::string ref;
    for (int i = 0; i < 40; ++i) ref += alpha[rng() % 4];

    // Equal-length collection: the homology coordinate is meaningful.
    auto eq = gen_equal_len(ref, 6, 3, rng);
    MsRIndex idx_eq; idx_eq.build(eq);
    check(idx_eq.equal_length_collection(),
          "equal_length_collection() == true for equal-length input");

    // Variable-length collection: truncate some strings to differing lengths.
    std::vector<std::string> var = eq;
    var[1] = var[1].substr(0, 30);
    var[3] = var[3].substr(0, 25);
    var[5] = var[5].substr(0, 35);
    MsRIndex idx_var; idx_var.build(var);
    check(!idx_var.equal_length_collection(),
          "equal_length_collection() == false for variable-length input");

    // Correctness must still hold for variable-length input (count/locate/docs).
    bool cnt_ok = true, loc_ok = true, doc_ok = true;
    std::vector<std::string> pats;
    for (int t = 0; t < 20; ++t) {
        int len = 2 + (rng() % 4);
        int start = rng() % ((int)ref.size() - len);
        pats.push_back(ref.substr(start, len));
    }
    for (const auto& p : pats) {
        if (idx_var.count(p) != naive_count_collection_(var, p)) cnt_ok = false;
        auto got = idx_var.locate(p); std::sort(got.begin(), got.end());
        if (got != naive_locate(var, p)) loc_ok = false;
        if (idx_var.list_documents(p) != naive_docs(var, p)) doc_ok = false;
    }
    check(cnt_ok, "count correct under variable lengths");
    check(loc_ok, "locate correct under variable lengths");
    check(doc_ok, "exact document listing correct under variable lengths");
}

int main() {
    std::cout << "========================================\n";
    std::cout << "ms-r-index: Three-Goals Test Suite\n";
    std::cout << "========================================\n";

    test_goal1_ebwt();
    test_goal2_doclisting();
    test_goal3_move();
    test_large_k();
    test_pfp();
    test_pfp_construction();
    test_variable_length();

    std::cout << "\n========================================\n";
    std::cout << "Results: " << tests_passed << " passed, "
              << tests_failed << " failed\n";
    std::cout << "========================================\n";
    return tests_failed > 0 ? 1 : 0;
}
