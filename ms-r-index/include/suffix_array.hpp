#pragma once
/**
 * @file suffix_array.hpp
 * @brief Scalable suffix-array construction (replaces the naive O(N^2 log N)
 *        comparator-sort, ISSUES I4 / D2).
 *
 * The naive build sorted suffixes with an O(N) comparator -> O(N^2 log N),
 * which caps usable N at a few thousand. This module provides a prefix-doubling
 * construction in O(N log^2 N) time and O(N) space, producing the IDENTICAL
 * order to the previous comparator (standard suffix order with an implicit
 * end-of-text marker smaller than every real symbol). It is a drop-in for the
 * sort in MsRIndex::build(), verified byte-for-byte against the naive SA.
 *
 * This is the first step toward genome-scale construction; the PFP front-end
 * (pfp.hpp) builds on top for space proportional to the parse on repetitive
 * collections.
 */

#include <cstdint>
#include <string>
#include <vector>
#include <algorithm>
#include <numeric>

namespace msridx {

/**
 * @brief Build the suffix array of `text` by prefix doubling.
 *
 * Order: suffix a < suffix b iff, at the first position where they differ,
 * a's symbol is smaller; a suffix that ends first (a prefix of the other) is
 * smaller. This matches comparing bytes with out-of-range treated as a unique
 * smallest terminator -- identical to the previous naive comparator.
 *
 * @param text Input text (bytes; sentinels are ordinary small bytes here).
 * @return Suffix array sa with sa.size() == text.size().
 */
inline std::vector<uint64_t> build_suffix_array(const std::string& text) {
    const int64_t n = static_cast<int64_t>(text.size());
    std::vector<uint64_t> sa(n);
    if (n == 0) return sa;
    std::iota(sa.begin(), sa.end(), 0);
    if (n == 1) return sa;

    std::vector<int64_t> rank(n), tmp(n);
    // Initial rank = byte value (>= 0). Out-of-range positions rank as -1,
    // smaller than every byte, realizing the implicit smallest terminator.
    for (int64_t i = 0; i < n; ++i) rank[i] = static_cast<uint8_t>(text[i]);

    for (int64_t k = 1; ; k <<= 1) {
        auto key2 = [&](uint64_t i) -> int64_t {
            return (static_cast<int64_t>(i) + k < n) ? rank[i + k] : -1;
        };
        auto cmp = [&](uint64_t a, uint64_t b) {
            if (rank[a] != rank[b]) return rank[a] < rank[b];
            return key2(a) < key2(b);
        };
        std::sort(sa.begin(), sa.end(), cmp);

        // Recompute ranks from the sorted order.
        tmp[sa[0]] = 0;
        for (int64_t i = 1; i < n; ++i) {
            tmp[sa[i]] = tmp[sa[i - 1]] + (cmp(sa[i - 1], sa[i]) ? 1 : 0);
        }
        for (int64_t i = 0; i < n; ++i) rank[i] = tmp[i];

        if (rank[sa[n - 1]] == n - 1) break; // all ranks distinct -> done
        if (k >= n) break;                   // safety
    }

    return sa;
}

} // namespace msridx
