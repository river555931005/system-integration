#pragma once
/**
 * @file ebwt.hpp
 * @brief Extended Burrows-Wheeler Transform (eBWT) builder for the
 *        Multi-String r-Index (Goal 1: build the collapsed index on a
 *        theoretically-grounded eBWT foundation, addressing ISSUES T7).
 *
 * Motivation (ISSUES T7):
 *   The default build() path forms the BWT of a concatenation with DISTINCT
 *   sentinels ($_0, $_1, ..., $_{k-1}). Its suffix order differs from the eBWT
 *   near sentinel boundaries, so the lemma  r_collapse <= r_eBWT + 1  lacks a
 *   formal proof. This module provides:
 *
 *     1. A genuine eBWT construction for a multiset of equal-length strings,
 *        under the omega-order on cyclic rotations (no artificial sentinels),
 *        with deterministic tie-breaking so identical rotations are grouped
 *        contiguously (which is all that count-correctness requires).
 *
 *     2. The auxiliary arrays (source ids, homology offsets, SA values,
 *        boundaries) needed to feed the eBWT into MsRIndex::build_from_bwt(),
 *        so the collapsed structure is built ON the eBWT rather than on the
 *        distinct-sentinel concatenation BWT.
 *
 * The eBWT here is sentinel-free, so backward search counts CYCLIC occurrences.
 * Tests compare against a cyclic-naive baseline (not the linear baseline) --
 * that is the correct semantics for a sentinel-free eBWT.
 *
 * Equal-length strings are required (Definition 3.4 / ISSUES I8): the homology
 * coordinate is the rotation offset modulo the common length.
 */

#include <cstdint>
#include <string>
#include <vector>
#include <utility>
#include <numeric>
#include <algorithm>
#include <cassert>

namespace msridx {

/**
 * @brief Output of the eBWT builder, shaped for MsRIndex::build_from_bwt().
 */
struct EBWTResult {
    std::string ebwt;                                  ///< eBWT characters
    std::vector<uint32_t> source_array;                ///< source id per position
    std::vector<uint64_t> offsets;                     ///< rotation offset per position
    std::vector<uint64_t> sa;                          ///< absolute text position per position
    std::vector<std::pair<uint64_t, uint64_t>> boundaries; ///< (start,end) per source
    uint64_t string_length = 0;                        ///< common length n
    uint32_t k = 0;                                    ///< number of strings

    /// Count the runs of the (projected) eBWT: r_eBWT.
    size_t num_runs() const {
        if (ebwt.empty()) return 0;
        size_t runs = 1;
        for (size_t i = 1; i < ebwt.size(); ++i) {
            if (ebwt[i] != ebwt[i - 1]) ++runs;
        }
        return runs;
    }
};

/**
 * @brief Compare two cyclic rotations of equal-length strings under omega-order.
 *
 * Rotation (a) starts at offset oa in string sa; rotation (b) at ob in sb.
 * Both strings have length n. We compare up to n characters cyclically; if all
 * n agree the rotations are identical cyclic words (omega-equal) and we
 * tie-break deterministically by (source, offset) so identical rotations form
 * a contiguous block (required for a valid BWT / correct rank).
 *
 * @return true iff rotation (a) < rotation (b).
 */
inline bool ebwt_rotation_less(
    const std::vector<std::string>& strings, uint64_t n,
    uint32_t sa, uint64_t oa, uint32_t sb, uint64_t ob)
{
    const std::string& A = strings[sa];
    const std::string& B = strings[sb];
    for (uint64_t t = 0; t < n; ++t) {
        uint8_t ca = static_cast<uint8_t>(A[(oa + t) % n]);
        uint8_t cb = static_cast<uint8_t>(B[(ob + t) % n]);
        if (ca != cb) return ca < cb;
    }
    // Omega-equal: deterministic tie-break.
    if (sa != sb) return sa < sb;
    return oa < ob;
}

/**
 * @brief Build the eBWT of a multiset of equal-length strings.
 *
 * The strings must be non-empty and all of the same length n. The result has
 * N = k * n positions (no sentinels). For each position i in eBWT order:
 *   - ebwt[i]         = the character preceding the i-th sorted rotation,
 *                       i.e. strings[src][(off + n - 1) % n].
 *   - source_array[i] = src
 *   - offsets[i]      = off  (homology coordinate)
 *   - sa[i]           = src * n + off  (absolute position in the sentinel-free
 *                       layout S_0 S_1 ... S_{k-1})
 *
 * @param strings Equal-length string collection.
 * @return EBWTResult ready for MsRIndex::build_from_bwt().
 */
inline EBWTResult build_ebwt(const std::vector<std::string>& strings) {
    EBWTResult R;
    R.k = static_cast<uint32_t>(strings.size());
    assert(R.k > 0);

    uint64_t n = strings[0].size();
    assert(n > 0);
    for (const auto& s : strings) {
        assert(s.size() == n && "build_ebwt requires equal-length strings");
        (void)s;
    }
    R.string_length = n;

    // Boundaries in the sentinel-free layout.
    R.boundaries.resize(R.k);
    for (uint32_t j = 0; j < R.k; ++j) {
        R.boundaries[j] = {static_cast<uint64_t>(j) * n,
                           static_cast<uint64_t>(j) * n + n};
    }

    // Enumerate all rotations as (source, offset) pairs.
    uint64_t N = static_cast<uint64_t>(R.k) * n;
    std::vector<std::pair<uint32_t, uint64_t>> rot(N);
    for (uint32_t j = 0; j < R.k; ++j) {
        for (uint64_t o = 0; o < n; ++o) {
            rot[static_cast<size_t>(j) * n + o] = {j, o};
        }
    }

    // Sort rotations under omega-order.
    std::sort(rot.begin(), rot.end(),
        [&](const std::pair<uint32_t, uint64_t>& a,
            const std::pair<uint32_t, uint64_t>& b) {
            return ebwt_rotation_less(strings, n, a.first, a.second,
                                              b.first, b.second);
        });

    // Materialize eBWT and auxiliary arrays.
    R.ebwt.resize(N);
    R.source_array.resize(N);
    R.offsets.resize(N);
    R.sa.resize(N);
    for (uint64_t i = 0; i < N; ++i) {
        uint32_t src = rot[i].first;
        uint64_t off = rot[i].second;
        R.ebwt[i] = strings[src][(off + n - 1) % n]; // preceding (cyclic) char
        R.source_array[i] = src;
        R.offsets[i] = off;
        R.sa[i] = R.boundaries[src].first + off;
    }

    return R;
}

/**
 * @brief Cyclic-naive count: number of positions p in each length-n string
 *        where the cyclic substring of length |P| starting at p equals P.
 *        This is the correct reference semantics for a sentinel-free eBWT.
 */
inline uint64_t cyclic_naive_count(const std::vector<std::string>& strings,
                                   const std::string& pattern) {
    if (pattern.empty()) return 0;
    uint64_t total = 0;
    for (const auto& s : strings) {
        uint64_t n = s.size();
        if (pattern.size() > n) continue; // a cyclic factor longer than n
        for (uint64_t p = 0; p < n; ++p) {
            bool match = true;
            for (uint64_t t = 0; t < pattern.size(); ++t) {
                if (s[(p + t) % n] != pattern[t]) { match = false; break; }
            }
            if (match) ++total;
        }
    }
    return total;
}

} // namespace msridx
