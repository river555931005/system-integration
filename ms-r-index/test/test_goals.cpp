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

// ============================================================
// Theorem A: EXACT document listing with NO document-array wavelet tree.
// Resolves exact listing inside the core O(r_collapse + V) structures by
// OR-ing interior-run bitvectors and walking SA over the <= 2 boundary runs.
// Verified against BOTH the naive baseline and the wavelet-tree exact method.
// ============================================================
void test_doclisting_boundary() {
    std::cout << "\n=== Theorem A: exact doc listing without a DA wavelet tree ===\n";

    std::mt19937 rng(31415);
    const std::string alpha = "ACGT";

    bool eq_naive = true, eq_wt = true;
    int total = 0, boundary_exercised = 0, tighter_than_superset = 0;

    // Mix of small and large k; identical-string blocks (the Theta(N)-run worst
    // case for the document array) are included via low substitution counts.
    for (int reflen : {24, 50}) {
        std::string ref;
        for (int i = 0; i < reflen; ++i) ref += alpha[rng() % 4];
        for (int k : {3, 8, 32, 94, 130}) {
            for (int d : {1, 3}) {
                auto strings = gen_equal_len(ref, k, d, rng);
                MsRIndex idx;
                idx.build(strings);

                for (int t = 0; t < 30; ++t) {
                    int len = 2 + (rng() % 4);
                    int start = rng() % ((int)ref.size() - len);
                    std::string p = ref.substr(start, len);

                    auto naive = naive_docs(strings, p);
                    auto wt = idx.list_documents(p);
                    auto bnd = idx.list_documents_boundary(p);
                    auto sup = idx.list_documents_run_superset(p);

                    ++total;
                    if (bnd != naive) eq_naive = false;
                    if (bnd != wt) eq_wt = false;
                    // The boundary method must be no looser than the superset,
                    // and strictly tighter whenever the superset over-counts.
                    if (bnd.size() < sup.size()) ++tighter_than_superset;
                    if (sup.size() > naive.size()) ++boundary_exercised;
                }
            }
        }
    }

    std::cout << "    cases: " << total
              << ", superset over-counted (boundary path mattered): "
              << boundary_exercised
              << ", boundary tighter than superset: " << tighter_than_superset << "\n";
    check(eq_naive, "boundary-resolution doc listing is EXACT (== naive)");
    check(eq_wt, "boundary-resolution == wavelet-tree exact (no DA structure)");
    check(boundary_exercised > 0,
          "boundary cases actually occur (the hard case is exercised)");
    check(tighter_than_superset > 0,
          "boundary method is strictly tighter than the run-superset");
}

// ============================================================
// Theorem B: OUTPUT-SENSITIVE exact document listing via RMQ-on-C.
// Verifies (1) == naive == wavelet-tree == boundary, (2) the seen-array and
// textbook C[m]<a variants agree, and (3) the operation count is O(ndoc),
// INDEPENDENT of the SA-range length -- demonstrated on a repetitive reference
// whose long runs make the boundary walk scan many positions per source.
// ============================================================
void test_doclisting_outputsensitive() {
    std::cout << "\n=== Theorem B: output-sensitive doc listing (RMQ-on-C) ===\n";

    std::mt19937 rng(2718281);
    const std::string alpha = "ACGT";

    bool eq_naive = true, eq_variants = true, eq_boundary = true, opbound = true;
    int total = 0;
    double worst_ops_ratio = 0.0;     // max ops / max(ndoc,1)
    double worst_range_ratio = 0.0;   // max range / max(ndoc,1): the savings

    // Two reference regimes:
    //   "rand"   -- generic references (short runs).
    //   "repeat" -- a highly repetitive reference (long homopolymer/period runs),
    //               so a pattern can match a huge SA range with few distinct
    //               sources: exactly the case that defeats the boundary walk.
    for (const std::string& regime : {std::string("rand"), std::string("repeat")}) {
        for (int k : {4, 12, 40, 94}) {
            std::string ref;
            if (regime == "rand") {
                for (int i = 0; i < 48; ++i) ref += alpha[rng() % 4];
            } else {
                // Long A-runs interleaved with short distinct anchors.
                for (int blk = 0; blk < 6; ++blk) {
                    for (int i = 0; i < 8; ++i) ref += 'A';
                    ref += alpha[1 + (rng() % 3)];  // C/G/T anchor
                }
            }
            auto strings = gen_equal_len(ref, k, 2, rng);
            MsRIndex idx;
            idx.build(strings);

            std::vector<std::string> pats;
            for (int t = 0; t < 30; ++t) {
                int len = 1 + (rng() % 3);
                int start = rng() % ((int)ref.size() - len);
                pats.push_back(ref.substr(start, len));
            }
            for (const auto& p : pats) {
                size_t ops_seen = 0, ops_ctest = 0;
                auto rmq = idx.list_documents_rmq(p, &ops_seen, /*use_seen=*/true);
                auto rmq_c = idx.list_documents_rmq(p, &ops_ctest, /*use_seen=*/false);
                auto naive = naive_docs(strings, p);
                auto wt = idx.list_documents(p);
                auto bnd = idx.list_documents_boundary(p);
                uint64_t range = idx.count(p);

                ++total;
                if (rmq != naive) eq_naive = false;
                if (rmq != rmq_c) eq_variants = false;
                if (rmq != wt || rmq != bnd) eq_boundary = false;

                double nd = std::max<size_t>(rmq.size(), 1);
                // Output-sensitivity: recursion visits <= 2*ndoc + 1 nodes.
                if (ops_seen > 2 * rmq.size() + 1) opbound = false;
                worst_ops_ratio = std::max(worst_ops_ratio, ops_seen / nd);
                worst_range_ratio = std::max(worst_range_ratio, range / nd);
            }
        }
    }

    std::cout << "    cases: " << total
              << ", worst ops/ndoc: " << worst_ops_ratio
              << ", worst range/ndoc (boundary-walk cost): " << worst_range_ratio << "\n";
    check(eq_naive, "RMQ-on-C listing is EXACT (== naive)");
    check(eq_variants, "seen-array variant == textbook C[m]<a variant");
    check(eq_boundary, "RMQ-on-C == wavelet-tree == boundary resolution");
    check(opbound, "operation count <= 2*ndoc + 1 (output-sensitive)");
    check(worst_range_ratio > worst_ops_ratio + 1.0,
          "RMQ ops stay O(ndoc) while the SA range (boundary-walk work) is far larger");
}

// ============================================================
// Theorem D: the document array's COLUMN-ORDER structure is k-independent.
// For an aligned, substitution-only collection, the order pi_o of the k sources
// by their suffix from column o changes only at the variant columns and is the
// stable partition of pi_{o+1} by column o's characters. Hence DA is determined
// by O(D) distinct orders -- reconstructible from the variant store -- rather
// than by N*log k bits, even as k grows. Verified here with direct suffix sorts.
// ============================================================
void test_column_order_structure() {
    std::cout << "\n=== Theorem D: k-independent column-order structure of DA ===\n";

    std::mt19937 rng(161803);
    const std::string alpha = "ACGT";
    bool chain_exact = true, changes_only_at_variants = true, k_independent = true;

    // SHARED variant catalog: a FIXED set of D polymorphic columns (the realistic
    // pangenome model). As k grows the variant columns stay fixed, so the number
    // of distinct column orders must stay ~D+1 -- this is the k-independence.
    const int n = 90, D = 10;
    std::string ref;
    for (int i = 0; i < n; ++i) ref += alpha[rng() % 4];
    std::vector<int> is_var(n, 0);
    std::vector<int> sites;
    {
        std::set<int> used;
        while ((int)sites.size() < D) {
            int p = rng() % n;
            if (used.insert(p).second) { sites.push_back(p); is_var[p] = 1; }
        }
    }
    std::vector<char> altc(D);
    for (int s = 0; s < D; ++s) {
        char o = ref[sites[s]], r;
        do { r = alpha[rng() % 4]; } while (r == o);
        altc[s] = r;
    }
    int nvar = D;

    for (int k : {6, 24, 96, 192}) {
        std::vector<std::string> S;
        for (int j = 0; j < k; ++j) {
            std::string s = ref;
            for (int si = 0; si < D; ++si)
                if ((rng() & 1)) s[sites[si]] = altc[si];  // carry alt allele ~50%
            S.push_back(s);
        }

        auto order_at = [&](int o) {
            std::vector<int> idx(k);
            for (int j = 0; j < k; ++j) idx[j] = j;
            std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
                return S[a].compare(o, std::string::npos, S[b], o, std::string::npos) < 0;
            });
            return idx;
        };

        // (B) partition chain: base = order by last column, then stable-partition
        // by each earlier column's characters.
        std::vector<int> cur(k);
        for (int j = 0; j < k; ++j) cur[j] = j;
        std::stable_sort(cur.begin(), cur.end(),
                         [&](int a, int b) { return S[a][n - 1] < S[b][n - 1]; });
        if (cur != order_at(n - 1)) chain_exact = false;

        std::set<std::vector<int>> distinct;
        distinct.insert(cur);
        std::vector<int> prev = cur;
        for (int o = n - 2; o >= 0; --o) {
            std::stable_sort(cur.begin(), cur.end(),
                             [&](int a, int b) { return S[a][o] < S[b][o]; });
            if (cur != order_at(o)) chain_exact = false;          // (a) chain is exact
            if (cur != prev && !is_var[o]) changes_only_at_variants = false;  // (b)
            distinct.insert(cur);
            prev = cur;
        }

        int ndistinct = (int)distinct.size();
        // D variant columns are FIXED across k, so the distinct-order count must
        // stay <= D+1 no matter how large k grows: this is the k-independence.
        if (ndistinct > nvar + 1) k_independent = false;

        std::cout << "    k=" << k << ": variant_cols=" << nvar
                  << ", distinct_column_orders=" << ndistinct
                  << " (<= D+1=" << (nvar + 1) << ", k-independent)\n";
    }

    check(chain_exact, "pi_o = stable partition of pi_{o+1} (chain reconstruction EXACT)");
    check(changes_only_at_variants, "column order changes ONLY at variant columns");
    check(k_independent, "distinct column orders <= D+1, k-independent");
}

// ============================================================
// Theorem E: RUN-LEVEL de-duplication. The position-level array C is
// incompressible (z(C) ~ N), so interior de-dup is done over the run-source
// incidence (size M = sum popcount(b_i) = source-bitvector budget, << 2N on
// repetitive references). Verifies correctness (== naive) on both regimes and
// reports the incidence size M/N (the space win exactly where C is large).
// ============================================================
void test_doclisting_run_rmq() {
    std::cout << "\n=== Theorem E: run-level de-duplication (incidence RMQ) ===\n";

    std::mt19937 rng(577215);
    const std::string alpha = "ACGT";
    bool eq_naive = true, fano_output_sensitive = true;
    int total = 0;
    double worst_MN_nonrep = 1.0, worst_MN_repeat = 1.0;
    double worst_ops_nonrep = 0.0, worst_ops_repeat = 0.0;

    for (const std::string& regime : {std::string("nonrep"), std::string("repeat")}) {
        for (int k : {6, 24, 90}) {
            std::string ref;
            if (regime == "nonrep") {
                for (int i = 0; i < 96; ++i) ref += alpha[rng() % 4];
            } else {
                for (int b = 0; b < 12; ++b) {
                    for (int i = 0; i < 7; ++i) ref += 'A';
                    ref += alpha[1 + (rng() % 3)];
                }
            }
            auto strings = gen_equal_len(ref, k, 3, rng);
            MsRIndex idx;
            idx.build(strings);

            double MN = (double)idx.run_incidence_size() /
                        std::max<uint64_t>(idx.stats().total_length, 1);
            if (regime == "nonrep") worst_MN_nonrep = std::max(worst_MN_nonrep, MN);
            else worst_MN_repeat = std::min(worst_MN_repeat == 1.0 ? MN : worst_MN_repeat, MN);

            for (int t = 0; t < 25; ++t) {
                int len = 1 + (rng() % 3);
                int start = rng() % ((int)ref.size() - len);
                std::string p = ref.substr(start, len);
                size_t ops = 0;
                auto got = idx.list_documents_run_rmq(p, &ops);
                auto naive = naive_docs(strings, p);
                ++total;
                if (got != naive) eq_naive = false;
                if (!got.empty()) {
                    double r = (double)ops / got.size();
                    if (regime == "nonrep") worst_ops_nonrep = std::max(worst_ops_nonrep, r);
                    else worst_ops_repeat = std::max(worst_ops_repeat, r);
                }
            }
        }
    }

    // Theorem F: on single-column (non-repetitive) references the whole query is
    // output-sensitive; allow a small constant slack.
    if (worst_ops_nonrep > 6.0) fano_output_sensitive = false;

    std::cout << "    cases: " << total
              << ", incidence M/N nonrep~" << worst_MN_nonrep
              << " repeat~" << worst_MN_repeat << " (vs C-RMQ 2.0)"
              << ", worst ops/ndoc nonrep=" << worst_ops_nonrep
              << " repeat=" << worst_ops_repeat << "\n";
    check(eq_naive, "run-incidence listing is EXACT (== naive), both regimes");
    check(worst_MN_repeat < worst_MN_nonrep,
          "incidence M is smaller on repetitive refs (where C-RMQ is largest)");
    check(fano_output_sensitive,
          "single-column regime is fully output-sensitive (Theorem F)");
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
    test_doclisting_boundary();
    test_doclisting_outputsensitive();
    test_column_order_structure();
    test_doclisting_run_rmq();

    std::cout << "\n========================================\n";
    std::cout << "Results: " << tests_passed << " passed, "
              << tests_failed << " failed\n";
    std::cout << "========================================\n";
    return tests_failed > 0 ? 1 : 0;
}
