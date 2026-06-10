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
#include "wavelet_tree.hpp"
#include "doclist_rmq.hpp"
#include "move_structure.hpp"
#include "suffix_array.hpp"
#include "phi_support.hpp"
#include "pfp.hpp"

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

    /// Access the (sorted) variant entries (needed for Move virtual splits).
    const std::vector<VariantEntry>& entries() const { return entries_; }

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
     *   1. Concatenate with a single shared sentinel
     *   2. Build suffix array via prefix doubling (O(N log^2 N) time, O(N)
     *      space; see suffix_array.hpp) and derive the BWT
     *   3. Compute source labels and string boundaries
     *   4. Group BWT positions by offset within source strings (homology groups)
     *   5. Compute consensus character per group, identify variants
     *   6. Build collapsed BWT (replace variants with consensus)
     *   7. Run-length encode collapsed BWT -> r_collapse runs
     *   8. Build VariantCorrectionStore from variant entries
     *   9. Build SA samples at collapsed + original run boundaries
     *  10. Build original C-array (from original BWT, not collapsed)
     *
     * @note The homology grouping in step 4 groups BWT positions by their raw
     *       offset within the source string (Definition 3.4 of the paper, which
     *       is stated for EQUAL-LENGTH collections). For collections of unequal
     *       length, a fixed offset names semantically unrelated positions across
     *       strings, so collapse may merge non-homologous positions: this only
     *       degrades the compression ratio r_collapse and never affects query
     *       correctness (the variant correction store records every position
     *       where collapsed != original regardless of grouping; cf. paper
     *       Remark "Grouping granularity vs. correctness"). Use
     *       equal_length_collection() to test whether the homology coordinate is
     *       semantically meaningful for the built collection.
     *
     * @param strings The string collection S = {S_1, ..., S_k}.
     */
    void build(const std::vector<std::string>& strings);

    /**
     * @brief Build the index using Prefix-Free Parsing for the suffix array.
     *
     * Identical result to build(), but the suffix array is produced by the PFP
     * dictionary-only merge (pfp_build_sa): only the dictionary suffixes and the
     * parse are sorted, never the N full-text suffixes. On repetitive
     * collections the dictionary + parse are far smaller than the text, so this
     * is the repetition-aware construction path toward genome scale.
     *
     * @param strings The string collection.
     * @param w PFP window size.
     * @param p PFP trigger modulus.
     */
    void build_via_pfp(const std::vector<std::string>& strings,
                       uint32_t w = 4, uint32_t p = 20);

    /**
     * @brief Build the ms-r-index directly from a pre-computed BWT (Goal 1).
     *
     * This is the generic ingestion interface. It decouples the index from the
     * internal naive suffix-array construction so the collapsed structure can be
     * built on top of a theoretically-grounded BWT produced by an external tool
     * (e.g. the eBWT from BigBWT / PFP, or RLPBWT output).
     *
     * The caller supplies, for every BWT position i (0..N-1):
     *   - bwt[i]          : the BWT character (sentinels may be distinct;
     *                       they are projected internally).
     *   - source_array[i] : the source string that SA[i] belongs to.
     *   - offsets[i]      : the offset of SA[i] within its source string
     *                       (the homology coordinate; for the eBWT this is the
     *                       rotation offset modulo the source length).
     *   - sa[i]           : the suffix-array value at position i (absolute
     *                       position in the conceptual concatenation), used for
     *                       SA samples / locate.
     *   - boundaries      : (start,end) half-open ranges of each source string
     *                       in the concatenation coordinate system; used to map
     *                       a text position back to a source id during locate.
     *
     * All position-indexed vectors must have length N = bwt.size(); `boundaries`
     * has length k. Phases 4-10 run identically to build().
     */
    void build_from_bwt(const std::string& bwt,
                        const std::vector<uint32_t>& source_array,
                        const std::vector<uint64_t>& offsets,
                        const std::vector<uint64_t>& sa,
                        const std::vector<std::pair<uint64_t, uint64_t>>& boundaries,
                        uint32_t k);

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
     * @brief Exact document listing: which source strings contain pattern P?
     *
     * Uses a wavelet tree over the document array DA[i] = source of SA position
     * i. After backward search yields the SA interval [sp, ep], the answer is
     * exactly the distinct values in DA[sp..ep]. EXACT (not a superset).
     *
     * Time: O(m * (log r + log V) + ndoc * log k).
     *
     * @param pattern The pattern to search for.
     * @return Set of source string indices containing P.
     */
    std::set<uint32_t> list_documents(const std::string& pattern) const;

    /**
     * @brief Document listing via run-level source bitvectors (legacy).
     *
     * Collects source bitvectors from collapsed runs overlapping the SA range.
     * This is a SUPERSET of the true answer (a run may span sources not present
     * within [sp, ep]); kept for comparison against the exact wavelet-tree
     * method. Use list_documents() for exact results.
     */
    std::set<uint32_t> list_documents_run_superset(const std::string& pattern) const;

    /**
     * @brief EXACT document listing using only the core O(r_collapse + V)
     *        structures -- NO document-array wavelet tree (Theorem A,
     *        "boundary resolution").
     *
     * By Lemma (run-granularity superset), the only over-approximation in the
     * run-level method comes from the (at most two) runs that PARTIALLY overlap
     * the SA range [sp, ep]. Every run fully contained in [sp, ep] contributes
     * only true members, so its source bitvector can be OR-ed directly. For the
     * <= 2 boundary runs we resolve the exact in-range sources by walking the
     * suffix-array values of just those positions (toehold + phi^{-1}, the same
     * machinery as locate) and mapping each to its source. This yields the exact
     * answer using only the per-run source bitvectors, SA samples, and phi^{-1}
     * -- all already part of the core index -- with no Theta(N log k)-bit
     * document array. Query cost: O(m(log r + log V)) + O(r_overlap * ceil(k/w))
     * for interior OR + O((L_l + L_r) * t_phi) for the two boundary walks, where
     * L_l, L_r are the boundary-run overlap lengths.
     */
    std::set<uint32_t> list_documents_boundary(const std::string& pattern) const;

    /**
     * @brief EXACT, OUTPUT-SENSITIVE document listing (Theorem B).
     *
     * Resolves the entire SA range [sp, ep] with a range-distinct query over the
     * previous-occurrence array C (RMQ + already-seen pruning), reporting the
     * ndoc distinct sources in O(ndoc) range-minimum queries and O(ndoc) DA
     * accesses -- INDEPENDENT of the range length. This removes the boundary-run
     * length dependence (L_l + L_r) of list_documents_boundary(): a long,
     * source-poor boundary run is still resolved in O(ndoc) work.
     *
     * @param pattern Pattern to list sources for.
     * @param ops     If non-null, receives the number of RMQ recursion nodes
     *                visited (for verifying output-sensitivity in tests).
     * @param use_seen If true (default) use the seen-array variant that reads no
     *                 C values; if false use the textbook C[m] < a cross-check.
     */
    std::set<uint32_t> list_documents_rmq(const std::string& pattern,
                                          size_t* ops = nullptr,
                                          bool use_seen = true) const;

    /**
     * @brief EXACT listing via RUN-LEVEL de-duplication (Theorem E).
     *
     * Interior runs (fully inside [sp, ep]) are de-duplicated by a range-distinct
     * query over the run-source incidence array -- O(M) bits with
     * M = sum popcount(b_i) (the source-bitvector budget, << 2N on repetitive
     * references), output-sensitive in the interior. The <= 2 boundary runs are
     * resolved by the phi^{-1} walk of Theorem A. Avoids the incompressible
     * position-level array C entirely.
     *
     * @param ops If non-null, receives RMQ recursion nodes + boundary-walk steps.
     */
    std::set<uint32_t> list_documents_run_rmq(const std::string& pattern,
                                              size_t* ops = nullptr) const;

    /// Access the RMQ-on-C document-listing structure (Theorem B).
    const DocListRMQ& doc_rmq() const { return doc_rmq_; }

    /// Total run-incidence size M = sum popcount(b_i) (Theorem E space).
    uint64_t run_incidence_size() const {
        return run_incidence_prefix_.empty() ? 0 : run_incidence_prefix_.back();
    }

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

    /// Access the Move structure (O(1) LF-mapping).
    const MoveStructure& move_structure() const { return move_; }

    /// Access the phi^{-1} support used by locate.
    const PhiInverse& phi_inverse() const { return phi_inv_; }

    /**
     * @brief Locate using the Move structure for LF-mapping (Goal 3).
     *
     * Identical results to locate(), but each LF step is an O(1) Move query
     * (bounded forward scan) instead of a binary-search rank. Used to
     * demonstrate the O(1)-amortized LF-mapping end to end.
     */
    std::vector<LocateResult> locate_via_move(const std::string& pattern) const;

    /// Number of strings
    uint32_t num_strings() const { return k_; }

    /**
     * @brief Whether all source strings have equal length.
     *
     * The offset-based homology grouping (Definition 3.4) is only semantically
     * meaningful for equal-length collections. When this returns false, the
     * index is still CORRECT for count/locate/listing, but r_collapse may not
     * reflect true homology and the k-independence bound (Theorem 3.6) does not
     * apply. See the build() note.
     */
    bool equal_length_collection() const { return equal_length_; }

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
    WaveletTree doc_wt_;                     ///< Document array WT (exact doc listing)
    DocListRMQ doc_rmq_;                      ///< RMQ-on-C output-sensitive listing (Thm B)
    DocListRMQ doc_run_rmq_;                  ///< Run-incidence range-distinct (Thm E)
    std::vector<uint64_t> run_incidence_prefix_; ///< prefix sums of per-run popcount
    MoveStructure move_;                     ///< Move structure (O(1) LF-mapping)
    PhiInverse phi_inv_;                      ///< phi^{-1} for r-index locate
    std::unordered_map<uint8_t, uint64_t> c_array_orig_; ///< Original C-array
    std::vector<std::pair<uint64_t, uint64_t>> boundaries_; ///< (start,end) of each source
    uint32_t k_ = 0;
    uint64_t total_length_ = 0;
    size_t r_concat_ = 0;
    bool equal_length_ = false;             ///< All sources equal length? (Def 3.4 / I8)

    /**
     * @brief Map an absolute text position to the source string that owns it.
     *        Uses boundaries_ (sorted, non-overlapping) via binary search.
     *        Fixes the locate source_id bug (ISSUES I1): the source must be
     *        derived from SA[i] = sample.sa_value + steps, not from the sample's
     *        own source (which is SA[j] after the LF-walk).
     */
    uint32_t source_of_position(uint64_t text_pos) const;

    /**
     * @brief Compute SA[i] by walking LF until a sampled row is reached.
     *        This is the locate "toehold": one walk yields a single SA value
     *        from which phi^{-1} derives the rest of the interval.
     */
    uint64_t toehold_sa(uint64_t i) const;

    /**
     * @brief Backward search on collapsed BWT with corrected rank.
     * @return (sp, ep) interval in SA, or (1, 0) if pattern not found.
     */
    std::pair<uint64_t, uint64_t> backward_search(const std::string& pattern) const;

    /// Concatenate strings with shared sentinels; fills boundaries.
    static std::string make_text(
        const std::vector<std::string>& strings,
        std::vector<std::pair<uint64_t, uint64_t>>& boundaries);

    /// Derive BWT/source/offsets from (text, sa) and build the index.
    void build_indexed(const std::string& text,
                       const std::vector<uint64_t>& sa,
                       const std::vector<std::pair<uint64_t, uint64_t>>& boundaries,
                       uint32_t k);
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

// Concatenate the collection with a SINGLE shared sentinel byte. Distinct
// per-string sentinels cannot be encoded in one byte once k exceeds ~31 (they
// collide with the control-char range and then with the alphabet). A single
// sentinel value (SENTINEL_PROJ) with the STANDARD suffix order (comparing past
// sentinels, with an implicit smallest end-of-text) is k-independent and --
// crucially -- LF-consistent, so both count and locate are correct. Patterns
// never contain a sentinel, so occurrences stay confined within individual
// strings (count/listing semantics unchanged).
inline std::string MsRIndex::make_text(
    const std::vector<std::string>& strings,
    std::vector<std::pair<uint64_t, uint64_t>>& boundaries) {
    std::string text;
    boundaries.clear();
    uint64_t pos = 0;
    for (const auto& s : strings) {
        uint64_t start = pos;
        text += s;
        text += static_cast<char>(SENTINEL_PROJ);
        pos += s.size() + 1;
        boundaries.emplace_back(start, pos);
    }
    return text;
}

// Phase 3+: from a text and its suffix array, derive BWT / source / homology
// offsets and delegate to the generic build_from_bwt() ingestion path. Shared by
// build() (prefix-doubling SA) and build_via_pfp() (PFP-merge SA).
inline void MsRIndex::build_indexed(
    const std::string& text,
    const std::vector<uint64_t>& sa,
    const std::vector<std::pair<uint64_t, uint64_t>>& boundaries,
    uint32_t k) {
    uint64_t N = text.size();
    std::string bwt(N, '\0');
    std::vector<uint32_t> source_array(N);
    std::vector<uint64_t> offsets(N);

    for (uint64_t i = 0; i < N; ++i) {
        bwt[i] = text[(sa[i] + N - 1) % N]; // BWT[i] = T[SA[i] - 1] (wraparound)

        uint32_t src = 0;
        for (uint32_t j = 0; j < k; ++j) {
            if (sa[i] >= boundaries[j].first && sa[i] < boundaries[j].second) {
                src = j;
                break;
            }
        }
        source_array[i] = src;
        offsets[i] = sa[i] - boundaries[src].first; // homology coordinate
    }

    build_from_bwt(bwt, source_array, offsets, sa, boundaries, k);
}

inline void MsRIndex::build(const std::vector<std::string>& strings) {
    uint32_t k = static_cast<uint32_t>(strings.size());
    assert(k > 0 && k <= MAX_SUPPORTED_STRINGS);

    std::vector<std::pair<uint64_t, uint64_t>> boundaries;
    std::string text = make_text(strings, boundaries);

    // Suffix array via prefix doubling, O(N log^2 N) / O(N) space.
    std::vector<uint64_t> sa = build_suffix_array(text);

    build_indexed(text, sa, boundaries, k);
}

inline void MsRIndex::build_via_pfp(const std::vector<std::string>& strings,
                                    uint32_t w, uint32_t p) {
    uint32_t k = static_cast<uint32_t>(strings.size());
    assert(k > 0 && k <= MAX_SUPPORTED_STRINGS);

    std::vector<std::pair<uint64_t, uint64_t>> boundaries;
    std::string text = make_text(strings, boundaries);

    // Suffix array via the PFP dictionary-only merge: sorts only the dictionary
    // suffixes and the parse, not the N full-text suffixes. Identical result to
    // build_suffix_array(text) (verified), so the index is identical to build().
    std::vector<uint64_t> sa = pfp_build_sa(text, w, p);

    build_indexed(text, sa, boundaries, k);
}

inline void MsRIndex::build_from_bwt(
    const std::string& bwt,
    const std::vector<uint32_t>& source_array,
    const std::vector<uint64_t>& offsets,
    const std::vector<uint64_t>& sa,
    const std::vector<std::pair<uint64_t, uint64_t>>& boundaries,
    uint32_t k)
{
    k_ = k;
    assert(k_ > 0 && k_ <= MAX_SUPPORTED_STRINGS);
    total_length_ = bwt.size();
    boundaries_ = boundaries;

    // I8: detect whether all sources are equal length. The offset-based
    // homology grouping (Phase 6) is only semantically meaningful in that case
    // (Definition 3.4). Unequal lengths remain CORRECT but may collapse
    // non-homologous positions, so we record the flag and expose it via
    // equal_length_collection() rather than silently assuming equal length.
    equal_length_ = true;
    if (!boundaries.empty()) {
        const uint64_t len0 = boundaries[0].second - boundaries[0].first;
        for (const auto& b : boundaries) {
            if (b.second - b.first != len0) { equal_length_ = false; break; }
        }
    }

    assert(source_array.size() == total_length_);
    assert(offsets.size() == total_length_);
    assert(sa.size() == total_length_);
    assert(boundaries.size() == k_);

    // Project sentinels in BWT (distinct sentinels -> unified SENTINEL_PROJ).
    // This makes the path agnostic to whether the input is a concatenation BWT
    // (distinct sentinels) or an eBWT (single/no sentinel).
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
    // offset within their respective source strings. The offset (homology
    // coordinate) is supplied by the caller; for the concatenation BWT it is
    // SA[i] - boundaries[source].first, for the eBWT it is the rotation offset.
    // NOTE (I8): this raw-offset grouping is homology-meaningful only when all
    // sources are equal length (equal_length_); otherwise it stays correct but
    // may merge non-homologous offsets. See build() doc.
    std::map<uint64_t, std::vector<uint64_t>> homology_groups;
    for (uint64_t i = 0; i < total_length_; ++i) {
        homology_groups[offsets[i]].push_back(i);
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

    // Phase 10.5: Anchor-sample every string-start row (offset 0). These are
    // exactly the rows with BWT = sentinel, whose LF is ill-defined under a
    // shared sentinel; sampling them makes the locate walk halt on arrival.
    {
        std::vector<uint64_t> anchors;
        for (uint64_t i = 0; i < total_length_; ++i) {
            if (offsets[i] == 0) anchors.push_back(i);
        }
        sa_samples_.add_anchors(anchors, sa, source_array);
    }

    // Phase 11: Build the document-array wavelet tree for exact document
    // listing. DA[i] = source_array[i] (the source of SA position i), so the
    // distinct values in DA[sp..ep] are exactly the documents containing P.
    doc_wt_.build(source_array, k_);

    // Phase 11.5: Build the RMQ-on-C structure for OUTPUT-SENSITIVE exact
    // document listing (Theorem B). DA = source_array; the structure answers
    // range-distinct in O(ndoc) operations, independent of the range length.
    doc_rmq_.build(source_array);

    // Phase 11.6: Build the RUN-LEVEL incidence structure (Theorem E). The
    // previous-occurrence array C over positions is incompressible (z(C)~N), but
    // interior-run de-duplication needs only the run-source incidence: the sorted
    // sources of each run concatenated, of total size M = sum popcount(b_i) (the
    // source-bitvector budget, << 2N on repetitive references where r_collapse
    // collapses). A range-distinct query over an incidence sub-range lists the
    // distinct sources of a contiguous run-range output-sensitively.
    {
        std::vector<uint32_t> incidence;
        run_incidence_prefix_.assign(collapsed_rlbwt_.runs().size() + 1, 0);
        for (size_t i = 0; i < collapsed_rlbwt_.runs().size(); ++i) {
            std::vector<uint32_t> srcs;
            collapsed_rlbwt_.for_each_source(i, [&](uint32_t j) { srcs.push_back(j); });
            std::sort(srcs.begin(), srcs.end());
            for (uint32_t j : srcs) incidence.push_back(j);
            run_incidence_prefix_[i + 1] = incidence.size();
        }
        doc_run_rmq_.build(incidence);
    }

    // Phase 12: Build the Move structure for O(1) LF-mapping. Cut points are
    // the collapsed run starts together with each variant position split out as
    // a singleton (p and p+1), so the corrected LF is affine within each
    // interval. The image LF(start) is computed with the fully-built index.
    {
        std::vector<uint64_t> cuts;
        for (const auto& r : collapsed_rlbwt_.runs()) cuts.push_back(r.start_pos);
        for (const auto& v : variant_store_.entries()) {
            cuts.push_back(v.pos);
            if (v.pos + 1 < total_length_) cuts.push_back(v.pos + 1);
        }
        move_.build(total_length_, std::move(cuts),
                    [this](uint64_t p) { return this->lf_mapping(p); }, 4);
    }

    // Phase 13: Build phi^{-1} from the full SA for r-index style locate. It
    // turns the per-occurrence LF walk into a single toehold walk plus one
    // predecessor query per additional occurrence (O(walk + occ*log r)).
    phi_inv_.build(sa);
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

inline uint32_t MsRIndex::source_of_position(uint64_t text_pos) const {
    // boundaries_ is sorted by start and non-overlapping; find the last range
    // whose start <= text_pos via binary search, then check containment.
    auto it = std::upper_bound(
        boundaries_.begin(), boundaries_.end(), text_pos,
        [](uint64_t p, const std::pair<uint64_t, uint64_t>& b) { return p < b.first; });
    if (it != boundaries_.begin()) {
        --it;
        if (text_pos >= it->first && text_pos < it->second) {
            return static_cast<uint32_t>(it - boundaries_.begin());
        }
    }
    // Fallback (should not happen for valid positions): linear scan.
    for (uint32_t j = 0; j < boundaries_.size(); ++j) {
        if (text_pos >= boundaries_[j].first && text_pos < boundaries_[j].second) {
            return j;
        }
    }
    return 0;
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

inline uint64_t MsRIndex::toehold_sa(uint64_t i) const {
    uint64_t j = i;
    uint64_t steps = 0;
    // Walk via LF until we hit a sampled position.
    while (!sa_samples_.is_sampled(j)) {
        j = lf_mapping(j);
        ++steps;
        if (steps > total_length_) {
            throw std::runtime_error("LF-walk exceeded text length");
        }
    }
    const auto& sample = sa_samples_.get(j);
    // LF-walk from i took `steps` steps to reach j, so SA[j] = SA[i] - steps
    // (mod N), i.e. SA[i] = SA[j] + steps.
    return (sample.sa_value + steps) % total_length_;
}

inline std::vector<LocateResult>
MsRIndex::locate(const std::string& pattern) const {
    if (pattern.empty()) return {};

    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::vector<LocateResult> results;
    results.reserve(ep - sp + 1);

    // r-index locate: walk LF ONCE to obtain the toehold SA[sp], then derive the
    // remaining occurrences SA[sp+1], ..., SA[ep] with phi^{-1}. This replaces
    // the old per-occurrence LF walk (O(occ * walk)) with O(walk + occ * log r).
    // ISSUES I1: the source is derived from each SA value via boundaries, not
    // from the sample reached by the walk.
    uint64_t cur = toehold_sa(sp);
    for (uint64_t i = sp; ; ++i) {
        results.push_back({cur, source_of_position(cur)});
        if (i == ep) break;
        cur = phi_inv_.query(cur); // SA[i] -> SA[i+1]
    }

    std::sort(results.begin(), results.end());
    return results;
}

inline std::vector<LocateResult>
MsRIndex::locate_via_move(const std::string& pattern) const {
    if (pattern.empty()) return {};

    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::vector<LocateResult> results;
    results.reserve(ep - sp + 1);

    for (uint64_t i = sp; i <= ep; ++i) {
        MoveState st = move_.start_state(i);
        uint64_t steps = 0;

        // Walk via Move (O(1) LF per step) until a sampled position is reached.
        while (!sa_samples_.is_sampled(st.pos)) {
            st = move_.move(st);
            ++steps;
            if (steps > total_length_) {
                throw std::runtime_error("Move LF-walk exceeded text length");
            }
        }

        const auto& sample = sa_samples_.get(st.pos);
        uint64_t position = (sample.sa_value + steps) % total_length_;
        uint32_t source_id = source_of_position(position);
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

    // Exact: distinct values of the document array over the SA interval [sp,ep].
    std::set<uint32_t> doc_set;
    doc_wt_.range_distinct(sp, ep + 1, doc_set);
    return doc_set;
}

inline std::set<uint32_t>
MsRIndex::list_documents_run_superset(const std::string& pattern) const {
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

        // This run overlaps [sp, ep]. Extract sources (dynamic-width, any k).
        collapsed_rlbwt_.for_each_source(i, [&](uint32_t j) { doc_set.insert(j); });
    }

    return doc_set;
}

inline std::set<uint32_t>
MsRIndex::list_documents_boundary(const std::string& pattern) const {
    if (pattern.empty()) return {};

    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::set<uint32_t> doc_set;
    const auto& runs = collapsed_rlbwt_.runs();

    for (size_t i = 0; i < runs.size(); ++i) {
        uint64_t run_start = runs[i].start_pos;
        uint64_t run_end = run_start + runs[i].length - 1;

        if (run_end < sp) continue;     // run entirely left of range
        if (run_start > ep) break;      // runs are sorted; no further overlap

        const bool partial = (run_start < sp) || (run_end > ep);
        if (!partial) {
            // Interior run: fully contained in [sp, ep], so every source that
            // appears anywhere in the run genuinely occurs in range. Exact.
            collapsed_rlbwt_.for_each_source(i, [&](uint32_t j) { doc_set.insert(j); });
            continue;
        }

        // Boundary run: resolve the exact sources of just the in-range slice
        // [a, b] by walking SA[a..b] (toehold + phi^{-1}) and mapping to source.
        uint64_t a = std::max(run_start, sp);
        uint64_t b = std::min(run_end, ep);
        uint64_t cur = toehold_sa(a);   // SA[a]
        for (uint64_t p = a; ; ++p) {
            doc_set.insert(source_of_position(cur));
            if (p == b) break;
            cur = phi_inv_.query(cur);  // SA[p] -> SA[p+1]
        }
    }

    return doc_set;
}

inline std::set<uint32_t>
MsRIndex::list_documents_rmq(const std::string& pattern, size_t* ops,
                             bool use_seen) const {
    if (pattern.empty()) return {};
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};
    return use_seen ? doc_rmq_.range_distinct_seen(sp, ep, ops)
                    : doc_rmq_.range_distinct_ctest(sp, ep, ops);
}

inline std::set<uint32_t>
MsRIndex::list_documents_run_rmq(const std::string& pattern, size_t* ops) const {
    if (pattern.empty()) return {};
    auto [sp, ep] = backward_search(pattern);
    if (sp > ep) return {};

    std::set<uint32_t> doc_set;
    const auto& runs = collapsed_rlbwt_.runs();

    // Identify the contiguous range of INTERIOR runs (fully inside [sp,ep]) and
    // walk the <= 2 partially-overlapping boundary runs.
    int64_t first_interior = -1, last_interior = -1;
    for (size_t i = 0; i < runs.size(); ++i) {
        uint64_t run_start = runs[i].start_pos;
        uint64_t run_end = run_start + runs[i].length - 1;
        if (run_end < sp) continue;
        if (run_start > ep) break;

        if (run_start >= sp && run_end <= ep) {
            if (first_interior < 0) first_interior = static_cast<int64_t>(i);
            last_interior = static_cast<int64_t>(i);
        } else {
            // Boundary run: resolve in-range sources by the Theorem A walk.
            uint64_t a = std::max(run_start, sp);
            uint64_t b = std::min(run_end, ep);
            uint64_t cur = toehold_sa(a);
            for (uint64_t p = a; ; ++p) {
                doc_set.insert(source_of_position(cur));
                if (ops) ++*ops;
                if (p == b) break;
                cur = phi_inv_.query(cur);
            }
        }
    }

    // Interior runs: one range-distinct query over the incidence sub-array.
    if (first_interior >= 0) {
        uint64_t lo = run_incidence_prefix_[first_interior];
        uint64_t hi = run_incidence_prefix_[last_interior + 1];  // exclusive
        if (hi > lo) {
            auto interior = doc_run_rmq_.range_distinct_seen(lo, hi - 1, ops);
            doc_set.insert(interior.begin(), interior.end());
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
        s.r_collapse * sizeof(MergedRun) +              // Collapsed RLBWT runs
        collapsed_rlbwt_.source_bits().space_bytes() +  // Source bitvectors O(r*k/w)
        variant_store_.space_bytes() +                  // Variant store
        sa_samples_.space_bytes() +                     // SA samples
        phi_inv_.space_bytes() +                        // phi^{-1} breakpoints O(r)
        s.r_collapse * sizeof(uint64_t);                // Run starts for binary search

    return s;
}

} // namespace msridx
