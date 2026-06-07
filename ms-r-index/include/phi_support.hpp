#pragma once
/**
 * @file phi_support.hpp
 * @brief The phi-inverse function for r-index style locate (Gagie-Navarro-Prezza,
 *        JACM 2020), adapted to the Variant-Corrected Collapsed RLBWT.
 *
 * Motivation
 * ----------
 * The naive locate walks LF from EVERY row of the matched SA interval [sp, ep]
 * until it hits a sampled position: O(occ * walk * (log r + log V)). The r-index
 * locate instead computes ONE suffix-array value (a "toehold", e.g. SA[sp]) and
 * then derives the remaining occurrences with the phi-inverse function:
 *
 *     phi^{-1}(SA[i]) = SA[i+1]            (successor in suffix-array order)
 *
 * applied occ-1 times. Each application is a single predecessor query, so locate
 * becomes O(walk + occ * log r): the per-occurrence LF walk is eliminated.
 *
 * Why a small structure suffices
 * ------------------------------
 * phi^{-1}, as a function of the text position p = SA[i], is piecewise linear
 * with slope 1. Its breakpoints (where phi^{-1}(p) != phi^{-1}(p-1) + 1) are
 * exactly the original BWT run boundaries, so there are only O(r) of them. We do
 * NOT rely on that theorem for correctness: we discover the breakpoints DIRECTLY
 * from the full suffix array at construction time, so the table is minimal and
 * correct by construction. The number of stored breakpoints equals the true
 * number of run boundaries (O(r)), giving the claimed O(r) space empirically.
 *
 * Construction:  O(N) time, O(r) space (full SA needed once, as for SA samples).
 * Query:         O(log r) via binary search over the breakpoints.
 */

#include <cstdint>
#include <vector>
#include <algorithm>
#include <cassert>

namespace msridx {

/**
 * @brief Minimal piecewise-linear representation of phi^{-1}.
 *
 * For each breakpoint we store (src, val): on the interval starting at text
 * position `src` (up to the next breakpoint) the function is
 *     phi^{-1}(p) = val + (p - src).
 */
class PhiInverse {
public:
    PhiInverse() = default;

    /**
     * @brief Build from the full suffix array.
     *
     * @param sa  The suffix array of the concatenation, SA[0..N-1].
     *
     * Discovers the minimal set of slope-1 breakpoints of
     *     succ(p) = SA[(ISA[p] + 1) mod N]
     * by a single ascending scan over text positions p = 0..N-1.
     */
    void build(const std::vector<uint64_t>& sa) {
        n_ = sa.size();
        src_.clear();
        val_.clear();
        if (n_ == 0) return;

        // ISA[p] = position i with SA[i] = p.
        std::vector<uint64_t> isa(n_);
        for (uint64_t i = 0; i < n_; ++i) isa[sa[i]] = i;

        // Scan text positions in increasing order; open a new linear segment
        // whenever the successor value departs from the slope-1 prediction.
        uint64_t prev_succ = 0;
        for (uint64_t p = 0; p < n_; ++p) {
            uint64_t succ = sa[(isa[p] + 1) % n_];
            if (p == 0 || succ != prev_succ + 1) {
                src_.push_back(p);
                val_.push_back(succ);
            }
            prev_succ = succ;
        }
        // src_ is ascending by construction and src_[0] == 0, so every query
        // position has a predecessor breakpoint.
        assert(!src_.empty() && src_.front() == 0);
    }

    /**
     * @brief phi^{-1}(p): given text position p = SA[i], return SA[i+1]
     *        (cyclically SA[0] when i == N-1).
     *
     * Time: O(log r).
     */
    uint64_t query(uint64_t p) const {
        // Largest breakpoint src_[idx] <= p.
        auto it = std::upper_bound(src_.begin(), src_.end(), p);
        assert(it != src_.begin());
        size_t idx = static_cast<size_t>((it - src_.begin()) - 1);
        return val_[idx] + (p - src_[idx]);
    }

    /// Number of breakpoints (== number of original BWT run boundaries, O(r)).
    size_t num_breakpoints() const { return src_.size(); }

    /// Approximate space in bytes.
    size_t space_bytes() const {
        return (src_.size() + val_.size()) * sizeof(uint64_t);
    }

private:
    uint64_t n_ = 0;
    std::vector<uint64_t> src_; ///< sorted breakpoint text positions
    std::vector<uint64_t> val_; ///< phi^{-1}(src_[i]) at each breakpoint
};

} // namespace msridx
