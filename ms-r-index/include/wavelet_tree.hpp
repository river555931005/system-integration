#pragma once
/**
 * @file wavelet_tree.hpp
 * @brief Balanced wavelet tree over a sequence of small integers, with exact
 *        range-distinct reporting (Goal 2: exact document listing).
 *
 * The document array is DA[i] = source string of SA position i. After backward
 * search yields the SA interval [sp, ep], the set of documents containing the
 * pattern is exactly the set of distinct values in DA[sp..ep]. A wavelet tree
 * answers this exactly:
 *
 *   - range_distinct(lo, hi): the distinct symbols in DA[lo, hi) in
 *     O(ndoc * log sigma) time, where ndoc is the number of distinct symbols
 *     reported (Muthukrishnan / Sadakane document-listing descent: a child is
 *     visited only when its mapped sub-interval is non-empty).
 *
 * This is EXACT, unlike the run-granularity source-bitvector union (which is a
 * superset). The cost is space: the wavelet tree over the full document array
 * uses N * ceil(log2 sigma) bits (plus rank overhead here, since this is a
 * reference implementation using explicit prefix sums). A production system
 * would use succinct bitvectors and may run-length compress the highly
 * repetitive document array; that does not change the query semantics.
 */

#include <cstdint>
#include <vector>
#include <set>
#include <cassert>

namespace msridx {

class WaveletTree {
public:
    WaveletTree() = default;

    /**
     * @brief Build over `seq` whose symbols lie in [0, sigma).
     */
    void build(const std::vector<uint32_t>& seq, uint32_t sigma) {
        nodes_.clear();
        n_ = seq.size();
        sigma_ = sigma;
        if (sigma_ == 0 || n_ == 0) { root_ = -1; return; }
        root_ = build_node(0, sigma_ - 1, seq);
    }

    /// Symbol at position i.
    uint32_t access(uint64_t i) const {
        assert(i < n_);
        int node = root_;
        while (nodes_[node].a != nodes_[node].b) {
            const Node& nd = nodes_[node];
            uint8_t bit = nd.bits[i];
            if (bit == 0) { i = zeros_upto(nd, i); node = nd.left; }
            else          { i = ones_upto(nd, i);  node = nd.right; }
        }
        return nodes_[node].a;
    }

    /// Number of occurrences of symbol c in seq[0, i).
    uint64_t rank(uint32_t c, uint64_t i) const {
        if (root_ < 0 || c >= sigma_) return 0;
        int node = root_;
        while (nodes_[node].a != nodes_[node].b) {
            const Node& nd = nodes_[node];
            uint32_t mid = nd.a + (nd.b - nd.a) / 2;
            if (c <= mid) { i = zeros_upto(nd, i); node = nd.left; }
            else          { i = ones_upto(nd, i);  node = nd.right; }
        }
        return i;
    }

    /**
     * @brief Report the distinct symbols occurring in seq[lo, hi) (half-open).
     *        Exact; each distinct symbol inserted exactly once.
     */
    void range_distinct(uint64_t lo, uint64_t hi, std::set<uint32_t>& out) const {
        if (root_ < 0 || lo >= hi) return;
        descend(root_, lo, hi, out);
    }

    uint64_t size() const { return n_; }
    uint32_t sigma() const { return sigma_; }

    /// Approximate space in bytes of this reference implementation.
    size_t space_bytes() const {
        size_t s = 0;
        for (const auto& nd : nodes_) {
            s += nd.bits.size() * sizeof(uint8_t);
            s += nd.ones_prefix.size() * sizeof(uint32_t);
        }
        return s;
    }

private:
    struct Node {
        uint32_t a = 0, b = 0;             ///< symbol range covered [a, b]
        std::vector<uint8_t> bits;         ///< per-element bit (0=left,1=right)
        std::vector<uint32_t> ones_prefix; ///< ones_prefix[i] = #1s in bits[0,i)
        int left = -1, right = -1;
    };

    std::vector<Node> nodes_;
    int root_ = -1;
    uint32_t sigma_ = 0;
    uint64_t n_ = 0;

    static uint64_t ones_upto(const Node& nd, uint64_t i) {
        return nd.ones_prefix[i];
    }
    static uint64_t zeros_upto(const Node& nd, uint64_t i) {
        return i - nd.ones_prefix[i];
    }

    int build_node(uint32_t a, uint32_t b, const std::vector<uint32_t>& seq) {
        int idx = static_cast<int>(nodes_.size());
        nodes_.emplace_back();
        nodes_[idx].a = a;
        nodes_[idx].b = b;

        if (a == b) {
            return idx; // leaf: no bits needed
        }

        uint32_t mid = a + (b - a) / 2;
        std::vector<uint8_t> bits(seq.size());
        std::vector<uint32_t> ones_prefix(seq.size() + 1, 0);
        std::vector<uint32_t> left_seq, right_seq;
        left_seq.reserve(seq.size());
        right_seq.reserve(seq.size());

        for (size_t i = 0; i < seq.size(); ++i) {
            uint8_t bit = (seq[i] > mid) ? 1 : 0;
            bits[i] = bit;
            ones_prefix[i + 1] = ones_prefix[i] + bit;
            if (bit == 0) left_seq.push_back(seq[i]);
            else          right_seq.push_back(seq[i]);
        }

        // Store bits/prefix on this node, then recurse (children appended after).
        nodes_[idx].bits = std::move(bits);
        nodes_[idx].ones_prefix = std::move(ones_prefix);

        int l = build_node(a, mid, left_seq);
        int r = build_node(mid + 1, b, right_seq);
        // Re-fetch idx node (vector may have reallocated during recursion).
        nodes_[idx].left = l;
        nodes_[idx].right = r;
        return idx;
    }

    void descend(int node, uint64_t lo, uint64_t hi, std::set<uint32_t>& out) const {
        const Node& nd = nodes_[node];
        if (nd.a == nd.b) { out.insert(nd.a); return; }
        uint64_t lo0 = zeros_upto(nd, lo), hi0 = zeros_upto(nd, hi);
        uint64_t lo1 = ones_upto(nd, lo),  hi1 = ones_upto(nd, hi);
        if (lo0 < hi0) descend(nd.left,  lo0, hi0, out);
        if (lo1 < hi1) descend(nd.right, lo1, hi1, out);
    }
};

} // namespace msridx
