#pragma once
/**
 * @file move_structure.hpp
 * @brief Move data structure (Nishimoto-Tabei 2021 / Bertram et al. 2024) for
 *        O(1)-amortized LF-mapping, adapted to the Variant-Corrected Collapsed
 *        RLBWT (Goal 3).
 *
 * The corrected LF-mapping of the collapsed index is piecewise affine with
 * slope 1 on a partition of [0, N) into "input intervals" whose boundaries are:
 *
 *     {start of every collapsed run} U {p, p+1 : p is a variant position}
 *
 * Within one such interval the effective original character is constant and the
 * variant correction is constant (no variant lies strictly inside), so
 *
 *     LF(i) = LF(start) + (i - start)        for i in [start, next).
 *
 * Therefore each interval needs only its start and its image LF(start). A Move
 * query returns both LF(i) and the index of the interval CONTAINING LF(i), so a
 * walk performs no binary search after the first step. The interval index is
 * found by following a stored pointer to the interval containing LF(start) and
 * scanning forward; Nishimoto-Tabei balancing splits intervals so that this
 * forward scan is bounded by a constant -> O(1) per step.
 *
 * Correctness is INDEPENDENT of balancing: the scan always walks forward until
 * the containing interval is found, so the returned position is always exactly
 * LF(i). Balancing only shortens the scan. We verify LF-equality exhaustively
 * and measure the achieved maximum scan length and interval-count growth.
 */

#include <cstdint>
#include <vector>
#include <functional>
#include <algorithm>
#include <cassert>

namespace msridx {

/// A Move query carries a position together with the interval that contains it.
struct MoveState {
    uint64_t pos;   ///< position in [0, N)
    uint32_t idx;   ///< index of the interval containing pos
};

class MoveStructure {
public:
    MoveStructure() = default;

    /**
     * @brief Build the Move structure.
     *
     * @param N           Total length (number of BWT positions).
     * @param cut_points  Interval boundaries (need not be sorted/unique; 0 is
     *                    added automatically). Each must be < N.
     * @param lf          Callable computing LF(pos) for any pos in [0, N).
     * @param balance_d   Balancing parameter: after balancing, each image
     *                    segment contains < balance_d input boundaries, bounding
     *                    the forward scan by balance_d. Use 0 to disable.
     */
    void build(uint64_t N,
               std::vector<uint64_t> cut_points,
               const std::function<uint64_t(uint64_t)>& lf,
               int balance_d = 4)
    {
        N_ = N;
        balance_d_ = balance_d;
        unbalanced_intervals_ = 0;
        added_by_balancing_ = 0;

        // Sorted, unique starts including 0.
        cut_points.push_back(0);
        for (auto& c : cut_points) assert(c < N_);
        std::sort(cut_points.begin(), cut_points.end());
        cut_points.erase(std::unique(cut_points.begin(), cut_points.end()),
                         cut_points.end());
        start_ = std::move(cut_points);
        unbalanced_intervals_ = start_.size();

        recompute_dest(lf);

        if (balance_d_ >= 2) {
            balance(lf);
        }

        recompute_dest(lf);
        compute_dst_idx();
    }

    uint64_t total_length() const { return N_; }
    size_t num_intervals() const { return start_.size(); }
    size_t num_intervals_unbalanced() const { return unbalanced_intervals_; }
    size_t num_added_by_balancing() const { return added_by_balancing_; }

    /// Length of interval i.
    uint64_t interval_length(uint32_t i) const {
        uint64_t hi = (i + 1 < start_.size()) ? start_[i + 1] : N_;
        return hi - start_[i];
    }

    /// Index of the interval containing position pos (binary search, O(log r)).
    uint32_t find_interval(uint64_t pos) const {
        auto it = std::upper_bound(start_.begin(), start_.end(), pos);
        return static_cast<uint32_t>((it - start_.begin()) - 1);
    }

    /// Entry point for a walk: pairs pos with its interval index.
    MoveState start_state(uint64_t pos) const {
        return {pos, find_interval(pos)};
    }

    /**
     * @brief Move query: returns (LF(pos), interval containing LF(pos)).
     *        O(balance_d) forward scan after balancing.
     */
    MoveState move(const MoveState& s) const {
        uint32_t x = s.idx;
        uint64_t off = s.pos - start_[x];
        uint64_t p = dest_[x] + off;
        uint32_t j = dst_idx_[x];
        while (j + 1 < start_.size() && start_[j + 1] <= p) ++j;
        return {p, j};
    }

    /// Convenience: LF(pos) value via a single entry + move.
    uint64_t lf(uint64_t pos) const {
        return move(start_state(pos)).pos;
    }

    /// Largest forward-scan length over a full sweep (call measure_max_scan).
    uint64_t measured_max_scan() const { return measured_max_scan_; }

    /**
     * @brief Sweep all positions, verifying move() == reference lf and
     *        recording the maximum forward-scan length encountered.
     * @return true iff move() matches the reference on every position AND the
     *         returned interval index always contains the returned position.
     */
    bool verify_and_measure(const std::function<uint64_t(uint64_t)>& lf_ref) {
        measured_max_scan_ = 0;
        for (uint64_t i = 0; i < N_; ++i) {
            MoveState s = start_state(i);
            // Replicate move() but count the scan.
            uint64_t off = i - start_[s.idx];
            uint64_t p = dest_[s.idx] + off;
            uint32_t j = dst_idx_[s.idx];
            uint64_t scan = 0;
            while (j + 1 < start_.size() && start_[j + 1] <= p) { ++j; ++scan; }
            measured_max_scan_ = std::max(measured_max_scan_, scan);

            if (p != lf_ref(i)) return false;
            // Returned interval must contain p.
            uint64_t hi = (j + 1 < start_.size()) ? start_[j + 1] : N_;
            if (!(p >= start_[j] && p < hi)) return false;
        }
        return true;
    }

private:
    uint64_t N_ = 0;
    int balance_d_ = 4;
    std::vector<uint64_t> start_;   ///< sorted interval starts
    std::vector<uint64_t> dest_;    ///< dest_[i] = LF(start_[i])
    std::vector<uint32_t> dst_idx_; ///< interval index containing dest_[i]
    size_t unbalanced_intervals_ = 0;
    size_t added_by_balancing_ = 0;
    uint64_t measured_max_scan_ = 0;

    void recompute_dest(const std::function<uint64_t(uint64_t)>& lf) {
        dest_.resize(start_.size());
        for (size_t i = 0; i < start_.size(); ++i) dest_[i] = lf(start_[i]);
    }

    void compute_dst_idx() {
        dst_idx_.resize(start_.size());
        for (size_t i = 0; i < start_.size(); ++i)
            dst_idx_[i] = find_interval(dest_[i]);
    }

    /**
     * @brief Nishimoto-Tabei balancing: while some image segment contains
     *        >= balance_d input boundaries, split the interval so the leading
     *        sub-segment carries exactly balance_d-1 of them. Each split adds
     *        one boundary; the process is bounded (NT Theorem 1).
     *
     * Correctness of queries does not depend on this converging; it only
     * shortens the forward scan. A generous iteration cap guards against
     * pathological inputs, after which the achieved scan is measured honestly.
     */
    void balance(const std::function<uint64_t(uint64_t)>& lf) {
        const uint32_t d = static_cast<uint32_t>(balance_d_);
        const size_t cap = 50 * start_.size() + 1000;
        size_t iters = 0;
        bool changed = true;
        while (changed && iters < cap) {
            changed = false;
            ++iters;
            for (size_t x = 0; x < start_.size(); ++x) {
                uint64_t img_lo = dest_[x];
                uint64_t img_hi = dest_[x] + interval_length(static_cast<uint32_t>(x));

                // Input boundaries strictly inside (img_lo, img_hi).
                auto lo_it = std::upper_bound(start_.begin(), start_.end(), img_lo);
                auto hi_it = std::lower_bound(start_.begin(), start_.end(), img_hi);
                size_t inside = static_cast<size_t>(hi_it - lo_it);
                if (inside < d) continue;

                // The d-th boundary inside (0-indexed d-1) becomes the split
                // target in image space; map it back to input space.
                uint64_t b = *(lo_it + (d - 1));
                uint64_t s_new = start_[x] + (b - img_lo);
                if (s_new <= start_[x] || s_new >= N_) continue;

                // Insert s_new keeping start_ sorted/unique.
                auto pos = std::lower_bound(start_.begin(), start_.end(), s_new);
                if (pos != start_.end() && *pos == s_new) continue; // already a boundary
                size_t ins = static_cast<size_t>(pos - start_.begin());
                start_.insert(pos, s_new);
                dest_.insert(dest_.begin() + ins, lf(s_new));
                ++added_by_balancing_;
                changed = true;
                break; // restart scan with updated arrays
            }
        }
    }
};

} // namespace msridx
