#pragma once
/**
 * @file ms_r_index.hpp
 * @brief The Multi-String r-Index v3: Variant-Corrected Collapsed RLBWT.
 *
 * Architecture overview:
 *   1. Concatenate k strings with distinct sentinels.
 *   2. Build SA, BWT, source array.
 *   3. Group BWT positions by offset within source strings (homology groups).
 *   4. For each group, compute consensus character (most frequent non-sentinel).
 *   5. Build collapsed BWT by replacing variants with consensus.
 *   6. Run-length encode collapsed BWT -> r_collapse runs.
 *   7. Store variant entries in VariantCorrectionStore for O(log V) corrections.
 *
 * Queries:
 *   - corrected_rank(c, i) = rank_c(collapsed, i) + variant_correction_c(i)
 *   - count(P): backward search using corrected_rank with original C-array
 *   - locate(P): LF-walk using corrected LF-mapping + SA samples
 *   - list_documents(P): source bitvectors from collapsed runs
 *
 * Space: O(r_collapse + V) words, where V = number of variant positions.
 */

#include "merged_rlbwt.hpp"
#include "ms_sa_samples.hpp"

#include <string>
#include <vector>
#include <set>
#include <utility>
#include <algorithm>
#include <numeric>
#include <stdexcept>
#include <cassert>
#include <unordered_map>
#include <map>

namespace msridx {

// ============================================================
// Variant Correction Store
// ============================================================

/**
 * @brief A single variant entry: a BWT position where the original character
 *        differs from the collapsed (consensus) character.
 */
struct VariantEntry {
    uint64_t pos;           ///< Position in BWT
    uint8_t orig_char;      ///< Original BWT character at this position
    uint8_t collapsed_char; ///< Collapsed (consensus) character at this position

    bool operator<(const VariantEntry& o) const {
        return pos < o.pos;
    }
};

/**
 * @brief Stores variant positions and provides O(log V) correction queries.
 *
 * For each character c, the correction at position i is:
 *   correction_c(i) = positives_c(i) - negatives_c(i)
 *
 * where:
 *   positives_c(i) = number of variants before position i with orig_char == c
 *                     (these are c's in the original BWT that were replaced by
 *                      something else in the collapsed BWT, so collapsed rank
 *                      undercounts them)
 *   negatives_c(i) = number of variants before position i with collapsed_char == c
 *                     (these are NOT c's in the original BWT but appear as c
 *                      in the collapsed BWT, so collapsed rank overcounts them)
 */
class VariantCorrectionStore {
public:
    VariantCorrectionStore() = default;

    /**
     * @brief Build from a vector of variant entries.
     *        Entries must have orig_char != collapsed_char.
     */
    void build(std::vector<VariantEntry> entries);

    /**
     * @brief Compute correction_c(i): adjustment to collapsed rank for character c
     *        at position i in the BWT.
     *
     *        corrected_rank(c, i) = collapsed_rank(c, i) + correction(c, i)
     *
     * Time: O(log V) via binary search.
     */
    int64_t correction(uint8_t c, uint64_t i) const;

    /**
     * @brief Look up whether position i is a variant.
     * @return Pointer to the VariantEntry if i is a variant, nullptr otherwise.
     */
    const VariantEntry* lookup(uint64_t i) const;

    /// Number of variant entries
    size_t size() const { return entries_.size(); }

    /// Space in bytes (approximate)
    size_t space_bytes() const;

private:
    /// Sorted variant entries
    std::vector<VariantEntry> entries_;

    /// Per-character prefix sums for positives (orig_char == c)
    /// positives_prefix_[c][j] = number of entries in entries_[0..j-1] with orig_char == c
    std::unordered_map<uint8_t, std::vector<int64_t>> positives_prefix_;

    /// Per-character prefix sums for negatives (collapsed_char == c)
    /// negatives_prefix_[c][j] = number of entries in entries_[0..j-1] with collapsed_char == c
    std::unordered_map<uint8_t, std::vector<int64_t>> negatives_prefix_;

    /// All distinct characters appearing in variants (union of orig and collapsed chars)
    std::set<uint8_t> variant_chars_;

    /// Find index of first entry with pos >= i (bisect_left)
    size_t bisect_left(uint64_t i) const;
};

// ============================================================
// Result and Statistics Types
// ============================================================

/**
 * @brief Result of a locate query: position in concatenation + source string ID.
 */
struct LocateResult {
    uint64_t position;   ///< Position in concatenation text T
    uint32_t source_id;  ///< Source string index (0-based)

    bool operator<(const LocateResult& o) const {
        return position < o.position ||
               (position == o.position && source_id < o.source_id);
    }
    bool operator==(const LocateResult& o) const {
        return position == o.position && source_id == o.source_id;
    }
};

/**
 * @brief Statistics about the ms-r-index v3.
 */
struct MsRIndexStats {
    uint64_t total_length;    ///< N + k (total length of concatenation)
    uint32_t num_strings;     ///< k
    size_t r_concat;          ///< Number of BWT runs before collapsing
    size_t r_collapse;        ///< Number of collapsed runs
    size_t num_variants;      ///< V: number of variant positions
    double compression_ratio; ///< r_collapse / r_concat
    size_t num_sa_samples;    ///< Total SA samples stored
    size_t space_bytes;       ///< Approximate total space in bytes
};

// ============================================================
// The Multi-String r-Index v3
// ============================================================

/**
 * @brief The Multi-String r-Index (v3: Variant-Corrected Collapsed RLBWT).
 */
class MsRIndex {
public:
    MsRIndex() = default;

    /**
     * @brief Build the ms-r-index from a collection of strings.
     *
     * v3 construction algorithm:
     *   1. Concatenate with distinct sentinels
     *   2. Build suffix array and BWT (naive O(N^2 log N) for correctness)
     *   3. Compute source labels and string boundaries
     *   4. Group BWT positions by offset within source strings (homology groups)
     *   5. Compute consensus character per group, identify variants
     *   6. Build collapsed BWT (replace variants with consensus)
     *   7. Run-length encode collapsed BWT -> r_collapse runs
     *   8. Build VariantCorrectionStore from variant entries
     *   9. Build SA samples at collapsed + original run boundaries
     *  10. Build original C-array (from original BWT, not collapsed)
     *
     * @param strings The string collection S = {S_1, ..., S_k}.
     */
    void build(const std::vector<std::string>& strings);

    /**
     * @brief Count occurrences of pattern P in the collection.
     *
     * Uses backward search with corrected_rank on the collapsed BWT.
     * Returns the total number of occurrences across all strings.
     *
     * Time: O(m * (log r_collapse + log V)).
     *
     * @param pattern The pattern to search for.
     * @return Number of occurrences.
     */
    uint64_t count(const std::string& pattern) const;

    /**
     * @brief Locate all occurrences of pattern P.
     *
     * Returns a list of (position, source_id) pairs.
     * Position is relative to the start of the concatenation text T.
     *
     * Time: O(m * log r + occ * walk_distance * log r).
     *
     * @param pattern The pattern to search for.
     * @return Vector of (position, source_id) pairs, sorted by position.
     */
    std::vector<LocateResult> locate(const std::string& pattern) const;

    /**
     * @brief Document listing: which source strings contain pattern P?
     *
     * Collects source bitvectors from collapsed runs overlapping the SA range.
     *
     * @param pattern The pattern to search for.
     * @return Set of source string indices containing P.
     */
    std::set<uint32_t> list_documents(const std::string& pattern) const;

    /**
     * @brief Get index statistics.
     */
    MsRIndexStats stats() const;

    /// Access the collapsed RLBWT
    const MergedRLBWT& merged_rlbwt() const { return collapsed_rlbwt_; }

    /// Access the variant correction store
    const VariantCorrectionStore& variant_store() const { return variant_store_; }

    /// Access the SA samples
    const MsSASamples& sa_samples() const { return sa_samples_; }

    /// Number of strings
    uint32_t num_strings() const { return k_; }

    /// Total text length (including sentinels)
    uint64_t total_length() const { return total_length_; }

    /// r_collapse (number of collapsed runs)
    size_t r_collapse() const { return collapsed_rlbwt_.num_runs(); }

    /// r_concat (number of original BWT runs)
    size_t r_concat() const { return r_concat_; }

    // Legacy compatibility alias
    size_t r_ms() const { return r_collapse(); }

    /**
     * @brief Corrected rank: rank_c in the original BWT, computed via
     *        collapsed BWT rank + variant correction.
     *
     *        corrected_rank(c, i) = collapsed_rank(c, i) + correction_c(i)
     */
    uint64_t corrected_rank(uint8_t c, uint64_t i) const;

    /**
     * @brief Get the original character at BWT position i.
     *        If i is a variant position, returns the original character.
     *        Otherwise, returns the collapsed character.
     */
    uint8_t original_char_at(uint64_t i) const;

    /**
     * @brief LF-mapping using corrected rank and original C-array.
     *
     *        LF(i) = C_orig[BWT_orig[i]] + corrected_rank(BWT_orig[i], i)
     */
    uint64_t lf_mapping(uint64_t i) const;

    /**
     * @brief C-array value for character c (from the original BWT).
     *        C[c] = number of characters in original text strictly less than c.
     */
    uint64_t c_value(uint8_t c) const {
        auto it = c_array_orig_.find(c);
        return (it != c_array_orig_.end()) ? it->second : total_length_;
    }

private:
    MergedRLBWT collapsed_rlbwt_;            ///< Collapsed RLBWT (v3)
    VariantCorrectionStore variant_store_;    ///< Variant entries for correction
    MsSASamples sa_samples_;                 ///< SA samples at run boundaries
    std::unordered_map<uint8_t, uint64_t> c_array_orig_; ///< Original C-array
    uint32_t k_ = 0;
    uint64_t total_length_ = 0;
    size_t r_concat_ = 0;

    /**
     * @brief Backward search on collapsed BWT with corrected rank.
     * @return (sp, ep) interval in SA, or (1, 0) if pattern not found.
     */
    std::pair<uint64_t, uint64_t> backward_search(const std::string& pattern) const;
};

// ============================================================
// VariantCorrectionStore Implementation
// ============================================================

inline void VariantCorrectionStore::build(std::vector<VariantEntry> entries) {
    // Sort by position
    std::sort(entries.begin(), entries.end());
    entries_ = std::move(entries);

    // Collect all distinct characters
    variant_chars_.clear();
    for (const auto& e : entries_) {
        variant_chars_.insert(e.orig_char);
        variant_chars_.insert(e.collapsed_char);
    }

    // Build per-character prefix sums
    positives_prefix_.clear();
    negatives_prefix_.clear();

    for (uint8_t c : variant_chars_) {
        auto& pos_psum = positives_prefix_[c];
        auto& neg_psum = negatives_prefix_[c];
        pos_psum.resize(entries_.size() + 1, 0);
        neg_psum.resize(entries_.size() + 1, 0);

        for (size_t j = 0; j < entries_.size(); ++j) {
            pos_psum[j + 1] = pos_psum[j] + (entries_[j].orig_char == c ? 1 : 0);
            neg_psum[j + 1] = neg_psum[j] + (entries_[j].collapsed_char == c ? 1 : 0);
        }
    }
}

inline int64_t VariantCorrectionStore::correction(uint8_t c, uint64_t i) const {
    if (entries_.empty()) return 0;

    // Find number of variant entries with pos < i
    size_t idx = bisect_left(i);

    // positives: variants before i where orig_char == c
    // (these c's exist in original but NOT in collapsed -> collapsed undercounts)
    int64_t positives = 0;
    {
        auto it = positives_prefix_.find(c);
        if (it != positives_prefix_.end() && idx <= it->second.size() - 1) {
            positives = it->second[idx];
        }
    }

    // negatives: variants before i where collapsed_char == c
    // (these are NOT c in original but ARE c in collapsed -> collapsed overcounts)
    int64_t negatives = 0;
    {
        auto it = negatives_prefix_.find(c);
        if (it != negatives_prefix_.end() && idx <= it->second.size() - 1) {
            negatives = it->second[idx];
        }
    }

    return positives - negatives;
}

inline const VariantEntry* VariantCorrectionStore::lookup(uint64_t i) const {
    if (entries_.empty()) return nullptr;

    // Binary search for exact position
    size_t idx = bisect_left(i);
    if (idx < entries_.size() && entries_[idx].pos == i) {
        return &entries_[idx];
    }
    return nullptr;
}

inline size_t VariantCorrectionStore::space_bytes() const {
    size_t space = entries_.size() * sizeof(VariantEntry);
    for (const auto& [c, psum] : positives_prefix_) {
        space += psum.size() * sizeof(int64_t);
    }
    for (const auto& [c, psum] : negatives_prefix_) {
        space += psum.size() * sizeof(int64_t);
    }
    return space;
}

inline size_t VariantCorrectionStore::bisect_left(uint64_t i) const {
    // Find first entry with pos >= i
    auto it = std::lower_bound(entries_.begin(), entries_.end(), i,
        [](const VariantEntry& e, uint64_t val) {
            return e.pos < val;
        });
    return static_cast<size_t>(it - entries_.begin());
}

// ============================================================
// MsRIndex Implementation
// ============================================================

inline void MsRIndex::build(const std::vector<std::string>& strings) {
    k_ = static_cast<uint32_t>(strings.size());
    assert(k_ > 0 && k_ <= MAX_INLINE_STRINGS);

    // Phase 1: Concatenate with distinct sentinels
    std::string text;
    std::vector<std::pair<uint64_t, uint64_t>> boundaries; // (start, end) for each string
    std::vector<uint64_t> string_lengths; // length of each string (excluding sentinel)
    uint64_t pos = 0;
    for (uint32_t i = 0; i < k_; ++i) {
        uint64_t start = pos;
        text += strings[i];
        text += static_cast<char>(SENTINEL_PROJ + i); // Distinct sentinels
        pos += strings[i].size() + 1;
        boundaries.emplace_back(start, pos);
        string_lengths.push_back(strings[i].size() + 1); // include sentinel
    }
    total_length_ = text.size();

    // Phase 2: Build suffix array (naive sort for correctness)
    std::vector<uint64_t> sa(total_length_);
    std::iota(sa.begin(), sa.end(), 0);
    std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) {
        for (uint64_t i = 0; i < total_length_; ++i) {
            uint64_t ca = (a + i < total_length_) ?
                static_cast<uint8_t>(text[a + i]) : 0;
            uint64_t cb = (b + i < total_length_) ?
                static_cast<uint8_t>(text[b + i]) : 0;
            if (ca != cb) return ca < cb;
        }
        return false;
    });

    // Phase 3: Build BWT and source labels
    std::string bwt(total_length_, '\0');
    std::vector<uint32_t> source_array(total_length_);

    for (uint64_t i = 0; i < total_length_; ++i) {
        // BWT[i] = T[SA[i] - 1] (with wraparound)
        bwt[i] = text[(sa[i] + total_length_ - 1) % total_length_];

        // Source label: which string does SA[i] belong to?
        for (uint32_t j = 0; j < k_; ++j) {
            if (sa[i] >= boundaries[j].first && sa[i] < boundaries[j].second) {
                source_array[i] = j;
                break;
            }
        }
    }

    // Project sentinels in BWT
    std::string bwt_proj(total_length_, '\0');
    for (uint64_t i = 0; i < total_length_; ++i) {
        bwt_proj[i] = static_cast<char>(project_char(static_cast<uint8_t>(bwt[i])));
    }

    // Phase 4: Compute original BWT runs (before collapse)
    {
        size_t runs = 1;
        for (uint64_t i = 1; i < total_length_; ++i) {
            if (bwt_proj[i] != bwt_proj[i - 1]) {
                ++runs;
            }
        }
        r_concat_ = runs;
    }

    // Phase 5: Build the original C-array from the projected BWT
    // This must reflect the ORIGINAL text's character frequencies.
    {
        c_array_orig_.clear();
        std::unordered_map<uint8_t, uint64_t> counts;
        for (uint64_t i = 0; i < total_length_; ++i) {
            counts[static_cast<uint8_t>(bwt_proj[i])]++;
        }

        std::vector<uint8_t> chars;
        for (const auto& [c, cnt] : counts) {
            chars.push_back(c);
        }
        std::sort(chars.begin(), chars.end());

        uint64_t cum = 0;
        for (uint8_t c : chars) {
            c_array_orig_[c] = cum;
            cum += counts[c];
        }
    }

    // Phase 6: Group BWT positions by offset within source strings (homology groups)
    // Two SA positions i,j are in the same homology group if they have the same
    // offset within their respective source strings.
    //
    // For variable-length strings: offset = SA[bwt_pos] - boundaries[source].first
    // Group by offset.
    std::map<uint64_t, std::vector<uint64_t>> homology_groups;
    for (uint64_t i = 0; i < total_length_; ++i) {
        uint32_t src = source_array[i];
        uint64_t offset = sa[i] - boundaries[src].first;
        homology_groups[offset].push_back(i);
    }

    // Phase 7: For each homology group, compute consensus character.
    // Consensus = most frequent non-sentinel character among the group members.
    // If all are sentinels, consensus = SENTINEL_PROJ.
    std::string collapsed_bwt(total_length_, '\0');
    std::vector<VariantEntry> variant_entries;

    for (const auto& [offset, positions] : homology_groups) {
        // Count character frequencies in this group
        std::unordered_map<uint8_t, uint64_t> char_counts;
        for (uint64_t bwt_pos : positions) {
            uint8_t c = static_cast<uint8_t>(bwt_proj[bwt_pos]);
            char_counts[c]++;
        }

        // Find consensus: most frequent non-sentinel character
        uint8_t consensus = SENTINEL_PROJ;
        uint64_t max_count = 0;

        for (const auto& [c, cnt] : char_counts) {
            if (!is_sentinel(c)) {
                if (cnt > max_count || (cnt == max_count && c < consensus)) {
                    consensus = c;
                    max_count = cnt;
                }
            }
        }

        // If only sentinels in this group, consensus is SENTINEL_PROJ
        if (max_count == 0) {
            consensus = SENTINEL_PROJ;
        }

        // Assign consensus to all positions in this group;
        // record variants where original differs from consensus
        for (uint64_t bwt_pos : positions) {
            uint8_t orig = static_cast<uint8_t>(bwt_proj[bwt_pos]);
            collapsed_bwt[bwt_pos] = static_cast<char>(consensus);

            if (orig != consensus) {
                variant_entries.push_back({bwt_pos, orig, consensus});
            }
        }
    }

    // Phase 8: Build collapsed RLBWT from collapsed BWT
    collapsed_rlbwt_.build_from_bwt(collapsed_bwt, source_array, k_);

    // Phase 9: Build VariantCorrectionStore
    variant_store_.build(std::move(variant_entries));

    // Phase 10: Build SA samples
    // Primary samples at collapsed run boundaries
    std::vector<uint64_t> collapsed_starts, collapsed_lengths;
    for (const auto& r : collapsed_rlbwt_.runs()) {
        collapsed_starts.push_back(r.start_pos);
        collapsed_lengths.push_back(r.length);
    }
    sa_samples_.build_primary(collapsed_starts, collapsed_lengths, sa, source_array,
                              collapsed_rlbwt_.num_runs());

    // Secondary samples at original BWT run boundaries
    std::vector<uint64_t> orig_starts, orig_lengths;
    {
        uint64_t opos = 0;
        uint64_t olen = 1;
        for (uint64_t i = 1; i < total_length_; ++i) {
            if (bwt_proj[i] != bwt_proj[i - 1]) {
                orig_starts.push_back(opos);
                orig_lengths.push_back(olen);
                opos = i;
                olen = 1;
            } else {
                ++olen;
            }
        }
        orig_starts.push_back(opos);
        orig_lengths.push_back(olen);
    }
    sa_samples_.add_secondary(orig_starts, orig_lengths, sa, source_array,
                              orig_starts.size());
}

inline uint64_t MsRIndex::corrected_rank(uint8_t c, uint64_t i) const {
    // Rank in the collapsed BWT
    uint64_t collapsed_r = collapsed_rlbwt_.rank(c, i);

    // Variant correction
    int64_t corr = variant_store_.correction(c, i);

    // The corrected rank should never be negative in a valid index
    int64_t result = static_cast<int64_t>(collapsed_r) + corr;
    assert(result >= 0);

    return static_cast<uint64_t>(result);
}

inline uint8_t MsRIndex::original_char_at(uint64_t i) const {
    // Check if this position is a variant
    const VariantEntry* v = variant_store_.lookup(i);
    if (v != nullptr) {
        return v->orig_char;
    }
    // Otherwise, collapsed character = original character
    return collapsed_rlbwt_.char_at(i);
}

inline uint64_t MsRIndex::lf_mapping(uint64_t i) const {
    uint8_t c = original_char_at(i);
    return c_value(c) + corrected_rank(c, i);
}

inline std::pair<uint64_t, uint64_t>
MsRIndex::backward_search(const std::string& pattern) const {
    uint64_t sp = 0;
    uint64_t ep = total_length_ - 1;

    for (int i = static_cast<int>(pattern.size()) - 1; i >= 0; --i) {
        uint8_t c = static_cast<uint8_t>(pattern[i]);

        uint64_t c_val = c_value(c);
        if (c_val == total_length_) {
            // Character not in text
            return {1, 0};
        }

        uint64_t rank_sp = corrected_rank(c, sp);
        uint64_t rank_ep1 = corrected_rank(c, ep + 1);

        if (rank_ep1 == 0 || rank_sp >= rank_ep1) {
            // No occurrences of c in range [sp, ep]
            return {1, 0};
        }

        uint64_t new_sp = c_val + rank_sp;
        uint64_t new_ep = c_val + rank_ep1 - 1;

        if (new_sp > new_ep || new_ep >= total_length_) {
            return {1, 0};
        }

        sp = new_sp;
        ep = new_ep;
    }

    return {sp, ep};
}

inline uint64_t MsRIndex::count(const std::string& pattern) const {
    if (pattern.empty()) return 0;
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return 0;
    return ep - sp + 1;
}

inline std::vector<LocateResult>
MsRIndex::locate(const std::string& pattern) const {
    if (pattern.empty()) return {};

    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::vector<LocateResult> results;
    results.reserve(ep - sp + 1);

    for (uint64_t i = sp; i <= ep; ++i) {
        uint64_t j = i;
        uint64_t steps = 0;

        // Walk via LF until we hit a sampled position
        while (!sa_samples_.is_sampled(j)) {
            j = lf_mapping(j);
            ++steps;
            if (steps > total_length_) {
                throw std::runtime_error("LF-walk exceeded text length");
            }
        }

        const auto& sample = sa_samples_.get(j);
        uint64_t position = (sample.sa_value + steps) % total_length_;
        uint32_t source_id = sample.source_id;

        results.push_back({position, source_id});
    }

    std::sort(results.begin(), results.end());
    return results;
}

inline std::set<uint32_t>
MsRIndex::list_documents(const std::string& pattern) const {
    if (pattern.empty()) return {};

    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::set<uint32_t> doc_set;

    // Iterate over collapsed runs overlapping [sp, ep]
    const auto& runs = collapsed_rlbwt_.runs();
    for (size_t i = 0; i < runs.size(); ++i) {
        uint64_t run_start = runs[i].start_pos;
        uint64_t run_end = run_start + runs[i].length - 1;

        if (run_end < sp) continue;
        if (run_start > ep) break;

        // This run overlaps [sp, ep]. Extract sources.
        uint64_t sources = runs[i].sources;
        for (uint32_t j = 0; j < k_; ++j) {
            if ((sources >> j) & 1ULL) {
                doc_set.insert(j);
            }
        }
    }

    return doc_set;
}

inline MsRIndexStats MsRIndex::stats() const {
    MsRIndexStats s;
    s.total_length = total_length_;
    s.num_strings = k_;
    s.r_concat = r_concat_;
    s.r_collapse = collapsed_rlbwt_.num_runs();
    s.num_variants = variant_store_.size();
    s.compression_ratio = (r_concat_ > 0) ?
        static_cast<double>(s.r_collapse) / r_concat_ : 0.0;
    s.num_sa_samples = sa_samples_.num_total();

    // Approximate space calculation
    s.space_bytes =
        s.r_collapse * sizeof(MergedRun) +       // Collapsed RLBWT
        variant_store_.space_bytes() +             // Variant store
        sa_samples_.space_bytes() +                // SA samples
        s.r_collapse * sizeof(uint64_t);           // Run starts for binary search

    return s;
}

} // namespace msridx
