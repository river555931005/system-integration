#pragma once
/**
 * @file merged_rlbwt.hpp
 * @brief Collapsed Run-Length BWT for the Multi-String r-Index (v3 architecture).
 *
 * Implements the "Variant-Corrected Collapsed RLBWT":
 *   1. Group BWT positions by their offset within source strings (homology groups).
 *   2. For each homology group, compute consensus character (most frequent non-sentinel).
 *   3. Replace variant characters with consensus to produce the collapsed BWT.
 *   4. Run-length encode the collapsed BWT -> r_collapse runs (typically << r_concat).
 *   5. Store variant entries separately for correction during queries.
 *
 * Each collapsed run stores:
 *   - character c (the consensus character at that position)
 *   - run length l
 *   - source bitvector b in {0,1}^k (which strings contribute)
 */

#include "source_bitvectors.hpp"

#include <cstdint>
#include <vector>
#include <string>
#include <algorithm>
#include <cassert>
#include <numeric>
#include <set>
#include <unordered_map>

namespace msridx {

/// Maximum number of strings supported. With dynamic-width source bitvectors
/// (source_bitvectors.hpp) this is only a sanity bound, NOT a hardware limit:
/// k may exceed 64 (e.g. HPRC chr20 has k = 94, full pangenomes thousands).
constexpr uint32_t MAX_SUPPORTED_STRINGS = 1u << 24; // ~16.7M haplotypes

/// Sentinel character used in projection BWT
constexpr uint8_t SENTINEL_PROJ = 0x01;

/**
 * @brief A single run in the original (unmerged) RLBWT.
 */
struct OriginalRun {
    uint8_t character;   ///< BWT character
    uint64_t length;     ///< Run length
    uint32_t source_id;  ///< Source string ID (for single-source runs)
};

/**
 * @brief A collapsed run in the v3 collapsed BWT.
 *
 * Source membership (which strings contribute to this run) is stored separately
 * in the flat SourceBitvectors of the owning MergedRLBWT, indexed by run id, so
 * that arbitrary k (> 64) is supported. Query it via the MergedRLBWT accessors
 * run_has_source() / run_source_count() / for_each_source().
 */
struct MergedRun {
    uint8_t character;    ///< Collapsed (consensus) character
    uint64_t length;      ///< Total run length
    uint64_t start_pos;   ///< Start position in collapsed BWT (0-indexed)

    MergedRun() : character(0), length(0), start_pos(0) {}

    MergedRun(uint8_t c, uint64_t len, uint64_t pos)
        : character(c), length(len), start_pos(pos) {}
};

/**
 * @brief Check if a character is a sentinel (any of $1, $2, ..., $k).
 *
 * Convention: sentinel characters have values < 0x20 (space).
 * Regular alphabet characters start from 'A' (0x41) or higher.
 */
inline bool is_sentinel(uint8_t c) {
    return c < 0x20;
}

/**
 * @brief Project a character: sentinels -> unified sentinel, else identity.
 */
inline uint8_t project_char(uint8_t c) {
    return is_sentinel(c) ? SENTINEL_PROJ : c;
}

/**
 * @brief The Collapsed RLBWT data structure (v3 architecture).
 *
 * Stores the run-length encoded collapsed BWT with source bitvectors,
 * along with rank support for queries. The C-array is NOT stored here
 * in v3 -- it must be the original text's C-array, stored in MsRIndex.
 */
class MergedRLBWT {
public:
    MergedRLBWT() = default;

    /**
     * @brief Build collapsed RLBWT from a collapsed BWT character array
     *        and source labels.
     *
     * @param collapsed_bwt The collapsed BWT string (consensus characters).
     * @param source_labels For each position in BWT, the source string ID.
     * @param k Number of strings in the collection.
     */
    void build_from_bwt(const std::string& collapsed_bwt,
                        const std::vector<uint32_t>& source_labels,
                        uint32_t k);

    /**
     * @brief Build from original runs and source labels (legacy path).
     */
    void build(const std::vector<OriginalRun>& original_runs,
               const std::vector<uint32_t>& source_labels,
               uint32_t k);

    /// Number of collapsed runs (r_collapse)
    size_t num_runs() const { return runs_.size(); }

    /// Total length of the text
    uint64_t total_length() const { return total_length_; }

    /// Number of strings in collection
    uint32_t num_strings() const { return k_; }

    /// Access the i-th collapsed run
    const MergedRun& run(size_t i) const { return runs_[i]; }

    /// Access all collapsed runs
    const std::vector<MergedRun>& runs() const { return runs_; }

    /// Access the flat per-run source bitvectors (dynamic-width, any k).
    const SourceBitvectors& source_bits() const { return source_bits_; }

    /// Whether source j contributes to run.
    bool run_has_source(size_t run, uint32_t j) const {
        return source_bits_.test(run, j);
    }

    /// Number of sources contributing to run.
    uint32_t run_source_count(size_t run) const {
        return source_bits_.popcount(run);
    }

    /// Invoke f(j) for each source j contributing to run.
    template <class F>
    void for_each_source(size_t run, F&& f) const {
        source_bits_.for_each(run, std::forward<F>(f));
    }

    /**
     * @brief rank_c(collapsed_bwt, i): count occurrences of c in collapsed BWT[0..i-1].
     *
     * Uses binary search over run boundaries: O(log r_collapse).
     */
    uint64_t rank(uint8_t c, uint64_t i) const;

    /**
     * @brief Find which collapsed run contains position i.
     * @return Run index (0-based).
     */
    size_t find_run(uint64_t i) const;

    /**
     * @brief Get the collapsed character at position i.
     */
    uint8_t char_at(uint64_t i) const;

private:
    std::vector<MergedRun> runs_;              ///< Collapsed runs
    std::vector<uint64_t> run_starts_;         ///< Prefix sums of run lengths
    std::unordered_map<uint8_t, std::vector<uint64_t>> char_prefix_sums_;
        ///< For each character c, prefix_sums_[c][j] = total c's in runs [0..j-1]
    SourceBitvectors source_bits_;             ///< Per-run source bitvectors
    uint64_t total_length_ = 0;
    uint32_t k_ = 0;

    /// Build prefix sums for rank queries
    void build_rank_support();

    /// Fill source_bits_ from per-position source labels, given runs_ already
    /// populated with (start_pos, length). O(N + r) via an incremental run
    /// pointer. Supports arbitrary k.
    void fill_source_bits(const std::vector<uint32_t>& source_labels) {
        source_bits_.init(runs_.size(), k_);
        if (source_labels.empty() || runs_.empty()) return;
        size_t run_idx = 0;
        for (size_t i = 0; i < source_labels.size(); ++i) {
            while (run_idx + 1 < runs_.size() &&
                   i >= runs_[run_idx].start_pos + runs_[run_idx].length) {
                ++run_idx;
            }
            source_bits_.set(run_idx, source_labels[i]);
        }
    }
};

// ============================================================
// Implementation
// ============================================================

inline void MergedRLBWT::build_from_bwt(
    const std::string& collapsed_bwt,
    const std::vector<uint32_t>& source_labels,
    uint32_t k)
{
    k_ = k;
    runs_.clear();
    total_length_ = collapsed_bwt.size();

    if (collapsed_bwt.empty()) {
        source_bits_.init(0, k_);
        return;
    }

    // Run-length encode the collapsed BWT (character/length/start only).
    uint8_t cur_char = static_cast<uint8_t>(collapsed_bwt[0]);
    uint64_t cur_len = 1;

    for (size_t i = 1; i < collapsed_bwt.size(); ++i) {
        uint8_t c = static_cast<uint8_t>(collapsed_bwt[i]);
        if (c == cur_char) {
            cur_len++;
        } else {
            uint64_t start = runs_.empty() ? 0 :
                runs_.back().start_pos + runs_.back().length;
            runs_.emplace_back(cur_char, cur_len, start);
            cur_char = c;
            cur_len = 1;
        }
    }

    // Emit last run
    uint64_t start = runs_.empty() ? 0 :
        runs_.back().start_pos + runs_.back().length;
    runs_.emplace_back(cur_char, cur_len, start);

    // Fill per-run source bitvectors (dynamic-width, supports k > 64).
    fill_source_bits(source_labels);

    build_rank_support();
}

inline void MergedRLBWT::build(
    const std::vector<OriginalRun>& original_runs,
    const std::vector<uint32_t>& source_labels,
    uint32_t k)
{
    k_ = k;
    runs_.clear();

    if (original_runs.empty()) {
        total_length_ = 0;
        source_bits_.init(0, k_);
        return;
    }

    // Phase 1: Merge runs via projection (legacy path). Build character/length/
    // start only; source membership is filled afterwards (supports k > 64).
    uint8_t cur_char = project_char(original_runs[0].character);
    uint64_t cur_len = original_runs[0].length;
    uint64_t bwt_pos = original_runs[0].length;

    for (size_t i = 1; i < original_runs.size(); ++i) {
        uint8_t proj_c = project_char(original_runs[i].character);

        if (proj_c == cur_char) {
            // Merge: same projected character
            cur_len += original_runs[i].length;
        } else {
            // Emit current merged run
            uint64_t start_val = (runs_.empty()) ? 0 :
                runs_.back().start_pos + runs_.back().length;
            runs_.emplace_back(cur_char, cur_len, start_val);

            // Start new run
            cur_char = proj_c;
            cur_len = original_runs[i].length;
        }
        bwt_pos += original_runs[i].length;
    }

    // Emit last run
    uint64_t start_val = (runs_.empty()) ? 0 :
        runs_.back().start_pos + runs_.back().length;
    runs_.emplace_back(cur_char, cur_len, start_val);

    total_length_ = bwt_pos;

    fill_source_bits(source_labels);

    build_rank_support();
}

inline void MergedRLBWT::build_rank_support() {
    // Build run_starts_ for binary search
    run_starts_.resize(runs_.size());
    for (size_t i = 0; i < runs_.size(); ++i) {
        run_starts_[i] = runs_[i].start_pos;
    }

    // Build per-character prefix sums for rank queries
    char_prefix_sums_.clear();

    // Collect all distinct characters
    std::set<uint8_t> chars_set;
    for (const auto& r : runs_) {
        chars_set.insert(r.character);
    }

    for (uint8_t c : chars_set) {
        auto& psums = char_prefix_sums_[c];
        psums.resize(runs_.size() + 1, 0);
        for (size_t i = 0; i < runs_.size(); ++i) {
            psums[i + 1] = psums[i] +
                ((runs_[i].character == c) ? runs_[i].length : 0);
        }
    }
}

inline uint64_t MergedRLBWT::rank(uint8_t c, uint64_t i) const {
    if (i == 0) return 0;

    // Find which run position i-1 falls in
    size_t run_idx = find_run(i - 1);

    // Count c in runs [0..run_idx-1] (complete runs)
    auto it = char_prefix_sums_.find(c);
    if (it == char_prefix_sums_.end()) return 0;

    const auto& psums = it->second;
    uint64_t count = psums[run_idx];

    // Add partial count in current run
    if (runs_[run_idx].character == c) {
        uint64_t offset_in_run = (i - 1) - runs_[run_idx].start_pos;
        count += offset_in_run + 1;
    }

    return count;
}

inline size_t MergedRLBWT::find_run(uint64_t i) const {
    // Binary search: find the last run whose start_pos <= i
    auto it = std::upper_bound(run_starts_.begin(), run_starts_.end(), i);
    assert(it != run_starts_.begin());
    return static_cast<size_t>(std::prev(it) - run_starts_.begin());
}

inline uint8_t MergedRLBWT::char_at(uint64_t i) const {
    return runs_[find_run(i)].character;
}

} // namespace msridx
