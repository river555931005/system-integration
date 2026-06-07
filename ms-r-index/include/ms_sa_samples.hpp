#pragma once
/**
 * @file ms_sa_samples.hpp
 * @brief Suffix Array sampling for the Multi-String r-Index (v3 architecture).
 *
 * Sampling strategy for v3 (Variant-Corrected Collapsed RLBWT):
 *   1. Primary samples: at collapsed run boundaries (2 * r_collapse samples).
 *   2. Secondary samples: at original BWT run boundaries, stored for
 *      locate queries that need to walk through variant positions.
 *
 * For locate queries, LF-walk until a sampled position is reached.
 */

#include <cstdint>
#include <vector>
#include <unordered_map>
#include <algorithm>
#include <cassert>

namespace msridx {

/**
 * @brief A suffix array sample with source information.
 */
struct SASample {
    uint64_t sa_value;    ///< Suffix array value
    uint32_t source_id;   ///< Source string ID

    SASample() : sa_value(0), source_id(0) {}
    SASample(uint64_t sa, uint32_t src) : sa_value(sa), source_id(src) {}
};

/**
 * @brief SA sampling at run boundaries.
 *
 * In v3 architecture, stores samples at:
 *   - Collapsed run boundaries (primary)
 *   - Original BWT run boundaries (secondary)
 * This ensures that LF-walk from any position reaches a sample
 * within O(N / r_total) steps.
 */
class MsSASamples {
public:
    MsSASamples() = default;

    /**
     * @brief Build primary samples from collapsed run boundaries.
     *
     * @param run_starts   Start positions of each collapsed run.
     * @param run_lengths  Lengths of each collapsed run.
     * @param sa           Full suffix array (needed during construction).
     * @param source_array Source string ID for each SA position.
     * @param num_runs     Number of collapsed runs.
     */
    void build_primary(
        const std::vector<uint64_t>& run_starts,
        const std::vector<uint64_t>& run_lengths,
        const std::vector<uint64_t>& sa,
        const std::vector<uint32_t>& source_array,
        size_t num_runs);

    /**
     * @brief Add secondary samples from original BWT run boundaries.
     *
     * @param original_run_starts  Start positions of original runs.
     * @param original_run_lengths Lengths of original runs.
     * @param sa                   Full suffix array.
     * @param source_array         Source string ID for each SA position.
     * @param r_concat             Number of original runs.
     */
    void add_secondary(
        const std::vector<uint64_t>& original_run_starts,
        const std::vector<uint64_t>& original_run_lengths,
        const std::vector<uint64_t>& sa,
        const std::vector<uint32_t>& source_array,
        size_t r_concat);

    /**
     * @brief Force-sample a set of BWT rows (anchors), with their true SA.
     *
     * Used to sample every string-start row (offset 0). Those rows have
     * BWT[i] = sentinel, and with a single shared sentinel their LF is not
     * uniquely determined by rank (all sentinels share one symbol). Sampling
     * them guarantees a locate walk STOPS on arrival and never takes the
     * ill-defined LF step out of a sentinel row.
     */
    void add_anchors(const std::vector<uint64_t>& rows,
                     const std::vector<uint64_t>& sa,
                     const std::vector<uint32_t>& source_array) {
        for (uint64_t i : rows) {
            if (i < sa.size() && samples_.find(i) == samples_.end()) {
                samples_[i] = SASample(sa[i], source_array[i]);
            }
        }
    }

    /**
     * @brief Check if position i has a sample.
     */
    bool is_sampled(uint64_t i) const {
        return samples_.find(i) != samples_.end();
    }

    /**
     * @brief Get sample at position i. Requires is_sampled(i) == true.
     */
    const SASample& get(uint64_t i) const {
        auto it = samples_.find(i);
        assert(it != samples_.end());
        return it->second;
    }

    /// Number of primary samples
    size_t num_primary() const { return num_primary_; }

    /// Total number of samples (primary + secondary)
    size_t num_total() const { return samples_.size(); }

    /// Space in bytes (approximate)
    size_t space_bytes() const {
        return samples_.size() * (sizeof(uint64_t) + sizeof(SASample));
    }

private:
    std::unordered_map<uint64_t, SASample> samples_;
    size_t num_primary_ = 0;
};

// ============================================================
// Implementation
// ============================================================

inline void MsSASamples::build_primary(
    const std::vector<uint64_t>& run_starts,
    const std::vector<uint64_t>& run_lengths,
    const std::vector<uint64_t>& sa,
    const std::vector<uint32_t>& source_array,
    size_t num_runs)
{
    samples_.clear();
    num_primary_ = 0;

    for (size_t i = 0; i < num_runs; ++i) {
        uint64_t run_start = run_starts[i];
        uint64_t run_end = run_start + run_lengths[i] - 1;

        // Sample at run start
        if (run_start < sa.size()) {
            samples_[run_start] = SASample(sa[run_start], source_array[run_start]);
            ++num_primary_;
        }

        // Sample at run end
        if (run_end < sa.size() && run_end != run_start) {
            samples_[run_end] = SASample(sa[run_end], source_array[run_end]);
            ++num_primary_;
        }
    }
}

inline void MsSASamples::add_secondary(
    const std::vector<uint64_t>& original_run_starts,
    const std::vector<uint64_t>& original_run_lengths,
    const std::vector<uint64_t>& sa,
    const std::vector<uint32_t>& source_array,
    size_t r_concat)
{
    for (size_t i = 0; i < r_concat; ++i) {
        uint64_t run_start = original_run_starts[i];
        uint64_t run_end = run_start + original_run_lengths[i] - 1;

        // Add if not already present (primary sample takes precedence)
        if (run_start < sa.size() && samples_.find(run_start) == samples_.end()) {
            samples_[run_start] = SASample(sa[run_start], source_array[run_start]);
        }
        if (run_end < sa.size() && run_end != run_start &&
            samples_.find(run_end) == samples_.end()) {
            samples_[run_end] = SASample(sa[run_end], source_array[run_end]);
        }
    }
}

} // namespace msridx
